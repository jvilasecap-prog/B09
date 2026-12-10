import matplotlib.pyplot as plt
import numpy as np
import scipy as sp
import airfoil_computation as ac

# defining constants

tr = 0.40
rc = 2.224
G = 1e9
E = 2*G
n_station = 100
c_LE = 0.2
c_TE = 0.8

# obtaining array with chord over n_stations

chord4span = np.zeros(n_station+1)

for i in range(n_station+1):
    mf = (1 - i/n_station)*(1 - tr) + tr
    chord4span[i] = mf * rc

print(chord4span)