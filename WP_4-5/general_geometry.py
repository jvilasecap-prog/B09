import numpy as np
from geometry_properties import Line, Point
import scipy as sp

#Get the centroid, Ixx and Iyy of a geometry
#The convention is x left y down, the wing box is a trapezoid with the following points
#A - B
#D - C

#Chord is a function of the c

#MAKE A CODE TO GET THE LENGTH, X, Y, THETA POSITIONS OF AB, BC, CD, AD
#SO THAT IT CAN BE USED BY THE CLASSES

#AB, BC, CD, AD are arrays of 2 numbers (x, y)
def get_L(A, B):
  L = np.sqrt((B[0]-A[0])**2+(B[1]-A[1])**2)
  return L
def get_theta(A, B):
  theta = np.arctan2(B[1]-A[1],B[0]-A[0])
  return theta

def get1_L_value(A, B, t):
    L = get_L(A, B)
    theta = get_theta(A, B)
    x_mid = (A[0] + B[0]) / 2
    y_mid = (A[1] + B[1]) / 2
    line_added = Line(x_mid, y_mid, L, theta, t)
    return line_added

def get_L_values(A, B, C, D, t_a, t_b, t_c, t_d):
  Line_AB = get1_L_value(A, B, t_a)
  Line_BC = get1_L_value(B, C, t_b)
  Line_CD = get1_L_value(C, D, t_c)
  Line_DA = get1_L_value(D, A, t_d)
  return Line_AB, Line_BC, Line_CD, Line_DA

# there will be an array size [N, 3] where N is the number of area points and [3] is [x, y, A]
def get_A_values(A_array):
    return [Point(float(x), float(y), float(a)) for x, y, a in A_array]
  
def global_Centroid(Lines, Points):
  Qx = sum(Line.x*Line.L*Line.t for Line in Lines) + sum(Point.x*Point.area for Point in Points)
  Qy = sum(Line.y*Line.L*Line.t for Line in Lines) + sum(Point.y*Point.area for Point in Points)
  x_cen = Qx/(sum(Line.L*Line.t for Line in Lines) + sum(Point.area for Point in Points))
  y_cen = Qy/(sum(Line.L*Line.t for Line in Lines) + sum(Point.area for Point in Points))
  return np.array([x_cen, y_cen])
 
def global_I(Lines, Points, x_cen):
  Ixx = sum(Line.Ixx(x_cen) for Line in Lines) + sum(Point.Ixx(x_cen) for Point in Points)
  Iyy = sum(Line.Iyy(x_cen) for Line in Lines) + sum(Point.Iyy(x_cen) for Point in Points)
  return Ixx, Iyy


def get_Area(A, B, C, D):
  area = 0
  area += (A[1] + B[1])*(A[0] - B[0])
  area += (B[1] + C[1])*(B[0] - C[0])
  area += (C[1] + D[1])*(C[0] - D[0])  
  area += (D[1] + A[1])*(D[0] - A[0])
  return 0.5 * area

def get_Area_array(A, B, C, D):
  area = 0
  area += (A[:,1] + B[:,1])*(A[:,0] - B[:,0])
  area += (B[:,1] + C[:,1])*(B[:,0] - C[:,0])
  area += (C[:,1] + D[:,1])*(C[:,0] - D[:,0])  
  area += (D[:,1] + A[:,1])*(D[:,0] - A[:,0])
  return 0.5 * area

def global_J(Lines, A, B, C, D):
  Area = get_Area(A, B, C, D)
  lineintegral = sum(line.L/ line.t for line in Lines)
  J = 4*Area**2 / lineintegral
  return J

def get_deflection(M, Ixx, E, z_span):
   dv = -sp.integrate.cumulative_simpson(M/(E*Ixx), x=z_span, initial=0)
   v_dist = sp.integrate.cumulative_simpson(dv, x=z_span, initial=0)
   return v_dist
def get_twist(T, J, G, z_span):
  delta_theta  = T / (J * G)
  theta_distr = sp.integrate.cumulative_simpson(delta_theta, x=z_span, initial=0)
  return theta_distr 