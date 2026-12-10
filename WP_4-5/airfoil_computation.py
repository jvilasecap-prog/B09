import numpy as np
from pathlib import Path
import os

# setting up path for ms313.dat

script_dir = os.path.dirname(os.path.abspath(__file__))
file_path = os.path.join(script_dir, 'ms313.dat')

#  running 'airfoil computations' code

with open(file_path) as f:
    title = f.readline().strip()
    n_upper, n_lower = (int(float(v)) for v in f.readline().split())

# loadtxt skips the blank lines automatically
data = np.loadtxt(file_path, skiprows=2)   # shape (90, 2)

upper = data[:n_upper]                    # x, y of the upper surface
lower = data[n_upper:n_upper + n_lower]   # x, y of the lower surface

x_upper, y_upper = upper[:, 0], upper[:, 1]
x_lower, y_lower = lower[:, 0], lower[:, 1]

print(title)
print(upper.shape, lower.shape)

c_LE = 0.2
c_TE = 0.8 

yLE= np.array([np.interp(c_LE, x_lower, y_lower), np.interp(c_LE, x_upper, y_upper)])
yTE= np.array([np.interp(c_TE, x_lower, y_lower), np.interp(c_TE, x_upper, y_upper)])
