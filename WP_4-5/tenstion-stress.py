import matplotlib.pyplot as plt
import numpy as np
import scipy as sp
import airfoil_computation as ac
import main_42 as m42
import os

# defining constants

tr = 0.40
rc = 2.224
G = 1e9
E = 2*G
n_station = 100
c_LE = 0.2
c_TE = 0.8
half_b = 8.56111
sigma_y = 450e6         # obtained from aerospacemetals

# obtaining array with chord over n_stations

chord4span = np.zeros(n_station)

for i in range(n_station):
    mf = (1 - i/n_station)*(1 - tr) + tr
    chord4span[i] = mf * rc

# setting up extreme points, y coordinate only

A_z = np.zeros(n_station)
C_z = np.zeros(n_station)
D_z = np.zeros(n_station)

for i in range(n_station):

    A_z[i] = ac.upper[12][1]*chord4span[i]        # 12 is pos of chord 0.2 in list
    C_z[i] = ac.lower[35][1]*chord4span[i]
    D_z[i] = ac.lower[12][1]*chord4span[i]

# flipping signs of coordinates, to match coord system defined in WP4

A_z *= -1
C_z *= -1
D_z *= -1

# stress calculations

M = np.array([273303.0504, 266869.9412, 260521.1242, 254256.9389, 248077.5602, 241983.103, 235973.6699, 230049.2852, 224209.9461, 218455.6034, 212786.2283, 207201.5423, 201701.5506, 196286.0278, 190954.7481, 185707.5315, 180544.0761, 175464.0821, 170467.3175, 165553.4762, 160722.1968, 155973.1662, 151306.0732, 146720.6005, 142216.3156, 137792.9199, 133450.127, 129187.2836, 125004.3039, 120900.6731, 116875.9961, 112929.9495, 109062.0296, 105271.8475, 101558.981, 97922.9802, 94363.4618, 90879.549, 87471.9384, 84139.0658, 80880.7807, 77696.6757, 74586.2655, 71549.0381, 68584.5706, 65692.3098, 62871.7842, 60122.4869, 57443.9015, 54835.5096, 52296.8048, 49827.2405, 47426.294, 45093.4237, 42828.0867, 40629.7199, 38497.7815, 36431.6919, 34430.8854, 32494.7907, 30622.7963, 28814.3425, 27068.8144, 25385.6009, 23764.1, 22203.6784, 20703.7059, 19263.5383, 17882.5362, 16560.0393, 15295.3542, 14087.8244, 12936.7502, 11841.4258, 10801.1238, 9815.1178, 8882.6537, 8002.9725, 7175.278, 6398.7682, 5672.6085, 4995.9464, 4367.8989, 3787.5513, 3253.9556, 2766.1236, 2323.0273, 1923.5831, 1566.6543, 1251.0244, 975.3901, 738.346, 538.3725, 373.8183, 242.8542, 143.3712, 72.8597, 28.347, 6.0946, 0.0])

def tension_stress(y_coord, moment, I_xx):
    sigma = y_coord*moment/I_xx
    return sigma

span_pos = np.zeros(n_station)
sA_span = np.zeros(n_station)
sC_span = np.zeros(n_station)
sD_span = np.zeros(n_station)

for i in range(n_station):
    span_pos[i] = (i/n_station)*half_b

    # stress calculatoin
    sigma_b_A = tension_stress(A_z[i], M[i], m42.Ixx_list[i])
    sA_span[i] = sigma_b_A

# calculating margin of safety

sigma_y_array = np.ones(n_station) * sigma_y

sA_span = np.where(sA_span == 0, np.nan, sA_span)


mos_array = np.abs(sigma_y_array / sA_span)


# plotting spanwise mos (margin of safety)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(span_pos, mos_array, label="$mos$", linewidth=2)
ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
ax.set_xlabel("Spanwise position y [m]")
ax.set_ylabel("Absolute value safety margin")
ax.set_title("Safety margin in function of spanwise position")
ax.grid(True, alpha=0.3)
ax.legend()
plt.tight_layout()
print(type(ax), type(fig))
plt.show()



