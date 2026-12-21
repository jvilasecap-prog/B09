"""
Main file for running strength-limited design simulations
"""

from scipy import integrate as ig
from scipy import interpolate as ip
import numpy as np

class Line:
    def __init__(self, x, y, L, theta, t):
        self.x = x
        self.y = y
        self.L = L
        self.theta = theta
        self.t = t
    
    def Ixx(self, D_CEN):
        # calculation of moment of inertia term
        if abs(self.theta) == np.pi/2:
            Ixx_s = (1/12)*self.t*(self.L**3)
        elif self.theta == 0:
            Ixx_s = (1/12)*self.L*(self.t**3)
        else:
            Ixx_s = (1/12)*self.t*(self.L**3)*((np.sin(self.theta))**2)
        # calculation of steiner terms
        Area = self.L*self.t
        Ixx_st = Area * abs(self.y-D_CEN[1]) ** 2
        # summing both components
        Ixx = Ixx_s + Ixx_st
        return Ixx
    def Iyy(self, D_CEN):
        # calculation of moment of inertia term
        if abs(self.theta) == np.pi/2:
            Iyy_s = (1/12)*self.L*(self.t**3)
        elif self.theta == 0:
            Iyy_s = (1/12)*self.t*(self.L**3)            
        else:
            Iyy_s = (1/12)*self.t*(self.L**3)*((np.cos(self.theta))**2)
        # calculation of steiner terms
        Area = self.L*self.t
        Iyy_st = Area * abs(self.x-D_CEN[0]) ** 2
        # summing both components
        Iyy = Iyy_s + Iyy_st
        return Iyy

class Point:
    def __init__(self, x, y, A):
        self.x = x
        self.y = y
        self.area = A # m^2
    def Ixx(self, D_CEN):
        I_xx = self.area * (abs(self.y-D_CEN[1])) ** 2
        return I_xx
    def Iyy(self, D_CEN):
        I_yy = self.area * (abs(self.x-D_CEN[0])) ** 2
        return I_yy

class Stringer:
    def __init__(self, 
                 x, y, # m - location of the centroid of base plate
                 l_web, l_base, t, # m - dimensions 
                 base_theta = 0, # rad - angle of base plate w.r.t x-axis 
                 orientation = "normal" # orientation of stringer ("normal" L or "flipped" J)
                ):
        self.x = x
        self.y = y
        self.l_web = l_web # m
        self.l_base = l_base # m
        self.t = t # m
        self.base_theta = base_theta
        self.orientation = orientation
        self.area = l_web*t + l_base*t - t**2

        # define line elements for different parts of the stringer 
        d_1 = (l_base - t)/2 
        d_2 = (l_web - t)/2
        if orientation == "normal":
            web_theta = base_theta + np.pi/2
        elif orientation == "flipped":
            web_theta = base_theta - np.pi/2

        centroid_corner = [x - d_1*np.cos(base_theta), y - d_1*np.sin(base_theta)]
        [x_c, y_c] = centroid_corner
        centroid_web = [x_c + d_2*np.cos(web_theta), y_c + d_2*np.sin(web_theta)]

        self.elements = [
            Line(x, y, l_base, base_theta, t),
            Line(*centroid_web, l_web, web_theta, t),
            Line(*centroid_corner, t, base_theta, t), 
        ] 
    def centroid(self):
        superposition_array = [1, 1, -1]
        D_CEN = [0,0]
        i = 0
        for element in self.elements:
            D_CEN[0] += element.x * element.L * element.t * superposition_array[i]
            D_CEN[1] += element.y * element.L * element.t * superposition_array[i]
            i += 1
        D_CEN[0] /= self.area
        D_CEN[1] /= self.area
        return D_CEN
    def Ixx(self, y_cen):
        D_CEN = self.centroid()
        return self.elements[0].Ixx(D_CEN) + self.elements[1].Ixx(D_CEN) - self.elements[2].Ixx(D_CEN) + self.area * (self.y - y_cen)**2

    def Ixx_nosteiner(self):
        D_CEN = self.centroid()
        return self.elements[0].Ixx(D_CEN) + self.elements[1].Ixx(D_CEN) - self.elements[2].Ixx(D_CEN)


