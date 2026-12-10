import numpy as np
import geometry_properties as gp
import buckling_MoS as b
import stress_computations as sc
import general_geometry as gg
import main_42 as m

def main():
  #1 Get maximum shear and normal stress
  #2 get the lowest critical condition
  #3 compute the margin of safety for normal and shear stress by dividing the maximum by the lowest critical condition
  #4 Final margin of safety is the lowest one
  #5 Evaluate this for the whole wingspan

  #GET A,B,C,D VALUES FROM AIRFOIL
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

  n_stations = 100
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
  n_stringers_surface = 10
  A_stringer = 2*10**(-4)
  t_upper = 0.0025
  t_sides = 0.003

  #Number of wing subdivisions
  n_stations = 100
  
  #GENERATE THE STRINGER LIST
  Stringers_list = []
  #Stringers of the upper surface
  for i in range(n_stringers_surface):
    x = float(A_new[0] + i*(B_new[0] - A_new[0])/(n_stringers_surface-1))
    y = float(A_new[1] + i*(B_new[1] - A_new[1])/(n_stringers_surface-1))
    Stringer = [x, y, A_stringer]
    Stringers_list.append(Stringer)
  #Stringers of the lower surface

  for i in range(n_stringers_surface):
    x = float(C_new[0] + i*(D_new[0] - C_new[0])/(n_stringers_surface-1))
    y = float(C_new[1] + i*(D_new[1] - C_new[1])/(n_stringers_surface-1))
    Stringer = [x, y, A_stringer]
    Stringers_list.append(Stringer)

  #Get Ixx and centroid for each position of the wing
  Ixx_list = np.zeros(n_stations)
  y_centroid = np.zeros(n_stations)
  
  i = 0
  for y in z_span: 
    #Scale the points
    c_local = c_r + (c_t - c_r) * (y / (b / 2))
    A = A_new*c_local
    B = B_new*c_local
    C = C_new*c_local
    D = D_new*c_local
    #Scale array of stringers with respect to chord but keep A constnat
    A_array = [[row[0] * c_local, row[1] * c_local, row[2]] for row in Stringers_list]
    
    Lines = gg.get_L_values(A, B, C, D, t_upper, t_sides, t_upper, t_sides)
    Points = gg.get_A_values(A_array)

    pos_cen = gg.global_Centroid(Lines, Points)
    Ixx, Iyy = gg.global_I(Lines, Points, pos_cen)

    Ixx_list[i] = Ixx
    y_centroid[i] = pos_cen[1]

    i += 1

  #COMPUTE MAX SHEAR STRESS AND NORMAL STRESS (TAKE INTO ACCOUNT POSITION)
  
  #Load case
  T = np.array([-27068.6821, -26585.6876, -26105.0356, -25626.993, -25151.8001, -24679.6902, -24210.8689, -23745.5319, -23283.8518, -22825.9876, -22372.0854, -21922.2731, -21476.6645, -21035.359, -20598.4442, -20165.9935, -19738.0675, -19314.7188, -18895.9858, -18481.8961, -18072.4679, -17667.7043, -17267.6205, -16872.2062, -16481.5575, -16095.4095, -15714.0296, -15337.3244, -14965.3036, -14597.9661, -14235.3129, -13877.3452, -13524.0617, -13175.4549, -12831.5249, -12492.2684, -12157.666, -11827.7186, -11502.4176, -11181.7479, -10865.703, -10554.2619, -10247.4194, -9945.1718, -9647.4925, -9354.3722, -9065.8032, -8781.765, -8502.2449, -8227.2264, -7956.6945, -7690.6343, -7429.025, -7171.8536, -6919.1002, -6670.7507, -6426.7849, -6187.1865, -5951.9371, -5721.0196, -5494.4136, -5272.1048, -5054.0764, -4840.3073, -4630.7816, -4425.4826, -4224.3925, -4027.4962, -3834.7768, -3646.2202, -3461.8115, -3281.5357, -3105.3775, -2933.3314, -2765.3837, -2601.5281, -2441.7593, -2286.0747, -2134.4718, -1986.9517, -1843.5172, -1704.1712, -1568.9218, -1437.7877, -1310.7992, -1187.9973, -1069.4298, -955.1492, -845.2082, -739.6591, -638.5711, -542.09, -450.4808, -364.1035, -283.2841, -208.1811, -139.2519, -78.7165, -30.8718, 0.0])
  M = np.array([273303.0504, 266869.9412, 260521.1242, 254256.9389, 248077.5602, 241983.103, 235973.6699, 230049.2852, 224209.9461, 218455.6034, 212786.2283, 207201.5423, 201701.5506, 196286.0278, 190954.7481, 185707.5315, 180544.0761, 175464.0821, 170467.3175, 165553.4762, 160722.1968, 155973.1662, 151306.0732, 146720.6005, 142216.3156, 137792.9199, 133450.127, 129187.2836, 125004.3039, 120900.6731, 116875.9961, 112929.9495, 109062.0296, 105271.8475, 101558.981, 97922.9802, 94363.4618, 90879.549, 87471.9384, 84139.0658, 80880.7807, 77696.6757, 74586.2655, 71549.0381, 68584.5706, 65692.3098, 62871.7842, 60122.4869, 57443.9015, 54835.5096, 52296.8048, 49827.2405, 47426.294, 45093.4237, 42828.0867, 40629.7199, 38497.7815, 36431.6919, 34430.8854, 32494.7907, 30622.7963, 28814.3425, 27068.8144, 25385.6009, 23764.1, 22203.6784, 20703.7059, 19263.5383, 17882.5362, 16560.0393, 15295.3542, 14087.8244, 12936.7502, 11841.4258, 10801.1238, 9815.1178, 8882.6537, 8002.9725, 7175.278, 6398.7682, 5672.6085, 4995.9464, 4367.8989, 3787.5513, 3253.9556, 2766.1236, 2323.0273, 1923.5831, 1566.6543, 1251.0244, 975.3901, 738.346, 538.3725, 373.8183, 242.8542, 143.3712, 72.8597, 28.347, 6.0946, 0.0])
  
  k = 1.5 # Coefficient for maximum shear stress with respect to average
  t_AB = t_upper
  t_CD = t_upper
  y_MAX = 0 # TBD?
  
  #Shear_max and normal_max are an array with 100 values
  shear_max = sc.get_shearstress(M, T, A, B ,C, D, t_AB, t_CD, k)
  normal_max = sc.get_normalstress(M, y_MAX, Ixx_list)

  print(shear_max)

if __name__ == "__main__":
      main()