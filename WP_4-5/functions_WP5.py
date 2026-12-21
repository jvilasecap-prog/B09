import numpy as np
import matplotlib.pyplot as plt
import scipy as sp

import geometry_properties as gp
import general_geometry as gg

from geometry_properties import Stringer, Point

def geometry_definition(n_stations):
    filename = 'ms313.dat'
    with open(filename) as f:
        title = f.readline().strip()
        n_upper, n_lower = (int(float(v)) for v in f.readline().split())

    # loadtxt skips the blank lines automatically
    data = np.loadtxt(filename, skiprows=2)   # shape (90, 2)

    upper = data[:n_upper]                    # x, y of the upper surface
    lower = data[n_upper:n_upper + n_lower]   # x, y of the lower surface

    x_upper, y_upper = upper[:, 0], upper[:, 1]
    x_lower, y_lower = lower[:, 0], lower[:, 1]

    c_LE = 0.2
    c_TE = 0.8 

    yLE= np.array([np.interp(c_LE, x_lower, y_lower), np.interp(c_LE, x_upper, y_upper)])
    yTE= np.array([np.interp(c_TE, x_lower, y_lower), np.interp(c_TE, x_upper, y_upper)])


    #COMPUTE IXX DIAGRAMS

    S = 26.65185874983523
    AR = 11
    b = np.sqrt(AR*S)
    taper = 0.4
    c_r = 2*S/(b*(1+taper))
    c_t = taper*c_r

    z_span = np.linspace(0, b / 2, n_stations)

    #Points for unit chord with coordinate system LE
    A = np.array([c_LE, yLE[1]])
    B = np.array([c_TE, yTE[1]])
    C = np.array([c_TE, yTE[0]])
    D = np.array([c_LE, yLE[0]])


    # new points (origin at B, x left, y down)
    A_new = B - A
    B_new = B - B   # -> [0, 0]
    C_new = B - C
    D_new = B - D

    #Design 1
    # n_stringers_surface = 4
    # A_stringer = 2*10**(-4)
    # t_upper = 0.005
    # t_sides = 0.004

    #Design 2
    # n_stringers_surface = 4
    # A_stringer = 5*10**(-4)
    # t_upper = 0.0025
    # t_sides = 0.003
    #Design 3
    # n_stringers_surface = 10
    # A_stringer = 2*10**(-4)
    # t_upper = 0.0025
    # t_sides = 0.003
    #Compute Stringers
    return z_span, A_new, B_new, C_new, D_new, c_r, c_t, b

def uniform_stringer_list(n_stringers_surface, A_new, B_new, C_new, D_new, l_web, l_base, t, base_theta, orientation):
    Stringers_list = []
    #Stringers of the upper surface
    for i in range(n_stringers_surface):
        x = float(A_new[0] + i*(B_new[0] - A_new[0])/(n_stringers_surface-1))
        y = float(A_new[1] + i*(B_new[1] - A_new[1])/(n_stringers_surface-1))
        Stringer = [x, y, l_web, l_base, t, base_theta, orientation]
        Stringers_list.append(Stringer)
        #Stringers of the lower surface

    for i in range(n_stringers_surface):
        x = float(C_new[0] + i*(D_new[0] - C_new[0])/(n_stringers_surface-1))
        y = float(C_new[1] + i*(D_new[1] - C_new[1])/(n_stringers_surface-1))
        Stringer = [x, y, l_web, l_base, t, base_theta, orientation]#ask adrian about wheter to use these values or not (Technically it should not matter for Ixx)
        Stringers_list.append(Stringer)
    return Stringers_list
def get_ABCD_pos(A_new, B_new, C_new, D_new, c_r, c_t, b, z_span):
    c_local = c_r + (c_t - c_r) * (z_span / (b / 2))
    A = c_local[:, None] * A_new
    B = c_local[:, None] * B_new
    C = c_local[:, None] * C_new
    D = c_local[:, None] * D_new
    return A,B,C,D
def global_Ixx(n_stations, t_AB, t_BC, t_CD, t_DA, z_span, A_new, B_new, C_new, D_new, c_r, c_t, b, Stringers_list):
    #GET VALUES FROM AIRFOIL

    Ixx_list = np.zeros(n_stations)
    J_list = np.zeros(n_stations)
    pos_cen_list = np.zeros((n_stations, 2))
    i = 0

    for y in z_span: 
        #Scale the points
        c_local = c_r + (c_t - c_r) * (y / (b / 2))
        A = A_new*c_local
        B = B_new*c_local
        C = C_new*c_local
        D = D_new*c_local
        #Scale array of stringers with respect to chord but keep A constnat
        A_array = [[row[0] * c_local, row[1] * c_local, row[2], row[3], row[4], row[5], row[6]] for row in Stringers_list]

        Lines = gg.get_L_values(A, B, C, D, t_AB[i], t_BC[i], t_CD[i], t_DA[i])
        Stringers = [Stringer(float(x), float(y), float(l_web), float(l_base), float(t), float(base_theta), orientation) for x, y, l_web, l_base, t, base_theta, orientation in A_array]
        Points = [Point(float(x), float(y), float(l_web*t + l_base*t - t**2))for x, y, l_web, l_base, t, base_theta, orientation in A_array]
     
        pos_cen = gg.global_Centroid(Lines, Points)
        Ixx = sum(Line.Ixx(pos_cen) for Line in Lines) + sum(Stringer.Ixx(pos_cen[1]) for Stringer in Stringers)
        J = gg.global_J(Lines, A, B, C, D)

        Ixx_list[i] = Ixx
        J_list[i] = J
        pos_cen_list[i] = pos_cen

        i += 1
    return Ixx_list, J_list, pos_cen_list


