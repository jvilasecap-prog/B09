import numpy as np

import general_geometry as gg
from geometry_properties import Stringer
import scipy as sp
import functions_WP5 as um
import buckling_MoS as bm

def get_normalstress(M, I_xx, A, B, C, D, pos_cen_list):
    y_A = A[:,1]-pos_cen_list[:,1]
    y_B = B[:,1]-pos_cen_list[:,1]
    y_C = C[:,1]-pos_cen_list[:,1]
    y_D = D[:,1]-pos_cen_list[:,1]
    sigma_A = M*y_A/I_xx
    sigma_B = M*y_B/I_xx
    sigma_C = M*y_C/I_xx
    sigma_D = M*y_D/I_xx
    return sigma_A,sigma_B,sigma_C,sigma_D
def get_max_shearstress(V, T, A, B ,C, D, t_BC, t_DA, k):
    #t is an array
    shear_torsion = T/(2*gg.get_Area_array(A, B, C, D))
    stress_shear = V/((D[:,1]-A[:,1])*t_DA + (C[:,1]-B[:,1])*t_BC)
    #Positivie torsion will give a counterclockwise stress distribution
    #Positive shear stress is pointing down
    #The final sign of the shear stress is positive since it only matters the absolute value
    
    stress_DA = abs(shear_torsion/t_DA + k*stress_shear) 
    stress_BC = abs(-shear_torsion/t_BC + k*stress_shear)

    #Return shear stress multiplied by a constant, it is an array
    return stress_BC, stress_DA

def get_margin(M, I_xx, c_r, c_t, b, z_span, A_new, B_new, C_new, D_new, pos_cen_list, V, T, t_AB, t_BC, t_CD, t_DA, k_shear_stress, k_shear_buckling, k_column, E, v, length_wing, width_wing, stringer, L_stringer, length_side, width_side):
    #Get array of points A,B,C,D for each section of the wing
    A,B,C,D = um.get_ABCD_pos(A_new, B_new, C_new, D_new, c_r, c_t, b, z_span)
    #Real normal stress of the structure
    sigma_A, sigma_B, sigma_C, sigma_D = get_normalstress(M, I_xx, A, B, C, D, pos_cen_list)
    #Real shear stress of the structure, only vertical wals are checked
    tau_BC, tau_DA = get_max_shearstress(V, T, A, B ,C, D, t_BC, t_DA, k_shear_stress)

    #Only 1 stringer is needed to compute all of the stringer characteristics since all of them have the web in contact with the surface
    stringer1 = Stringer(stringer[0], stringer[1], stringer[2], stringer[3], stringer[4], stringer[5], stringer[6])
    #If the moment is positive the upper side will be in tension and if it is negative it will be in compression
    #It is only necessary to inspect the sign of the first element because since there are no free moments and the lift is always positive since there is no twist
    if M[0] >0:
        #Get maximum normal stress due to skin buckling, it only matters in the upper face since it is in compression
        sigma_A_max = bm.skin_buckling(E, length_wing, width_wing, t_AB, v, loading_edge_type="clamped")
        sigma_B_max = bm.skin_buckling(E, length_wing, width_wing, t_AB, v, loading_edge_type="clamped")
        #Get maximum normal stress due to column buckling it only matters in the upper face since it is in compression
        sigma_stringer_max = bm.column_buckling(E, L_stringer, stringer1.area, stringer1.Ixx_nosteiner(), k_column)
        #Get maximum shear stress for shear buckling, only side faces matter
        tau_BC_max = bm.shear_buckling(E, length_side, width_side, t_BC, v, edge_type="clamped")
        tau_DA_max = bm.shear_buckling(E, length_side, width_side, t_DA, v, edge_type="clamped")
        
        #Get maximum normal stress due to skin tension, it only matters in the lower face since it is in tension
        # sigma_C_max = sigma_tension
        # sigma_D_max = sigma_tension

        #Get the margin of safety for each mode
        print(f"tau_BC_max: {tau_BC_max}, tau_DA_max: {tau_DA_max}")
        print(f"sigma_A_max: {sigma_A_max}, sigma_B_max: {sigma_B_max}")
        MoS_web_buck = np.minimum(tau_BC_max/abs(tau_BC), tau_DA_max/abs(tau_DA))
        MoS_skin_buck = np.minimum(sigma_A_max/abs(sigma_A), sigma_B_max/abs(sigma_B))
        #For the stringer the maximum stress at A or B is used since the stringer on the corners will experience the higher normal stress
        MoS_column_buck = np.minimum(sigma_stringer_max/abs(sigma_A), sigma_stringer_max/abs(sigma_B))
        return MoS_web_buck,MoS_skin_buck, MoS_column_buck
    else:
        #Get maximum normal stress due to skin buckling, it only matters in the lower face since it is in compression
        sigma_C_max = bm.skin_buckling(E, length_wing, width_wing, t_CD, v, loading_edge_type="clamped")
        sigma_D_max = bm.skin_buckling(E, length_wing, width_wing, t_CD, v, loading_edge_type="clamped")
        #Get maximum normal stress due to column buckling it only matters in the upper face since it is in compression
        sigma_stringer_max = bm.column_buckling(E, L_stringer, stringer1.area, stringer1.Ixx_nosteiner(), k_column)
        #Get maximum shear stress for shear buckling, only side faces matter
        tau_BC_max = bm.shear_buckling(E, length_side, width_side, t_BC, v, edge_type="clamped")
        tau_DA_max = bm.shear_buckling(E, length_side, width_side, t_DA, v, edge_type="clamped")
        #Get maximum normal stress due to skin tension, it only matters in the lower face since it is in tension
        # sigma_C_max = sigma_tension
        # sigma_D_max = sigma_tension

        #Get the margin of safety for each mode
        MoS_web_buck = np.minimum(tau_BC_max/abs(tau_BC), tau_DA_max/abs(tau_DA))
        MoS_skin_buck = np.minimum(sigma_C_max/abs(sigma_C), sigma_D_max/abs(sigma_D))
        #For the stringer the maximum stress at C or D is used since the stringer on the corners will experience the higher compressive normal stress
        MoS_column_buck = np.minimum(sigma_stringer_max/abs(sigma_C), sigma_stringer_max/abs(sigma_D))
        return MoS_web_buck,MoS_skin_buck, MoS_column_buck