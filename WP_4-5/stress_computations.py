import numpy as np

import general_geometry as gg
from geometry_properties import Line
import scipy as sp

def get_normalstress(M, y, I_xx):
    normal_stress = M*y/I_xx
    return normal_stress

#Since the structure is idealized the I_x won't be exactly the same
#In theory I_xx has to be recomputed but if there are many elements it may not be necessary

# def idealize_structure(A, B, C, D, n_elements):
#     n_sub = n_elements//4
#     n_elements = n_sub*4

#     Bi = np.zeros(n_elements)
#     pos = np.zeros((n_elements, 2))
#     #Start idealization at point A and end just before point A
#     t_values = np.linspace(0.0, 1.0, n_sub, endpoint=False)[:, None]
#     pos[0:n_sub] = A + t_values * (B - A)
#     pos[n_sub:2*n_sub] = B + t_values * (C - B)
#     pos[2*n_sub:3*n_sub] = C + t_values * (D - C)
#     pos[3*n_sub:4*n_sub] = D + t_values * (A - D)
    
#     L[:] = 
#     #Each element makes an apportion to the next element and to the its own
#     Bi[:] = pos[:]
    
    
#     return pos

def get_shearstress(V, T, A, B ,C, D, t_BC, t_DA, k):
    shear_torsion = T/(2*gg.get_Area(A, B, C, D))
    stress_shear = V/((A[1]-D[1])*t_DA + (B[1]-C[1])*t_BC)
    #Positivie torsion will give a counterclockwise stress distribution
    #Positive shear is pointing down
    #The sign convention for the shear stress is negative if pointing up positive if pointing down
    
    stress_DA = shear_torsion/t_DA + k*stress_shear 
    stress_BC = -shear_torsion/t_BC + k*stress_shear

    #Return shear stress multiplied by a constant
    return stress_DA, stress_BC

    # A = np.array([1.0, 2.0])
    # B = np.array([5.0, 10.0])
    # C = np.array([4.0, 0.0])
    # D = np.array([0.0, 0.0])
    # n_elements = 16

    # pos = idealize_structure(A, B, C, D, n_elements)