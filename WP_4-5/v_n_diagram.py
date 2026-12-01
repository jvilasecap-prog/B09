import numpy as np
import matplotlib.pyplot as plt

OEW = 4628.68
MPW = 1010.0
MTOW = 7990.18
MLW = 0.85 * MTOW
S = 26.65

CLmax_clean = 1.5307
CLmax_TO = 1.9
CLmax_app = 1.9 # assumed same as take-off
CLmax_land = 2.5

M_cruise = 0.68
h_cruise = 41000
h_cruise = h_cruise * 0.3048 #convert to meters

g = 9.80665
rho0 = 1.225

n_min = -1.0
n_flaps = 2.0
safety_factor = 1.5

# 1 = OEW sea level, 2 = MTOW sea level, 3 = ZFW sea level
# 4 = OEW cruise,    5 = MTOW cruise,    6 = ZFW cruise
# 0 = all six, one after the other
case_number = 2

# 1 = VC = 0.8 VD, 2 = MC = 0.8 MD
vd_rule = 1

def atmosphere(h):
    if h <= 11000:
        T = 288.15 - 0.0065 * h
        p = 101325 * (T / 288.15) ** 5.2559
    else:
        T = 216.65
        p = 22632 * np.exp(-g * (h - 11000) / (287.05 * T))
    rho = p / (287.05 * T)
    a = np.sqrt(1.4 * 287.05 * T)
    return rho, a

def stall_speed(mass, CLmax):
    return np.sqrt(2 * mass * g / (rho0 * S * CLmax))

W_lb = MTOW / 0.454
n_max = 2.1 + 24000 / (W_lb + 10000)
if n_max < 2.5:
    n_max = 2.5
if n_max > 3.8:
    n_max = 3.8

rho_cr, a_cr = atmosphere(h_cruise)
VC = M_cruise * a_cr * np.sqrt(rho_cr / rho0)

VF_TO = 1.6 * stall_speed(MTOW, CLmax_TO)
VF_app = 1.8 * stall_speed(MLW, CLmax_app)
VF_land = 1.8 * stall_speed(MLW, CLmax_land)
VF = max(VF_TO, VF_app, VF_land)

print("n_max =", round(n_max, 2))
print("VC =", round(VC, 1), "m/s")
print("VF =", round(VF, 1), "m/s (TO", round(VF_TO, 1), ", app", round(VF_app, 1),
      ", land", round(VF_land, 1), ")")
print()

def dive_speed(h):
    VD = VC / 0.8
    rho, a = atmosphere(h)
    if vd_rule == 2:
        VD = (M_cruise / 0.8) * a * np.sqrt(rho / rho0)
    return VD

def vn_diagram(name, mass, h, filename):
    VS1 = stall_speed(mass, CLmax_clean)
    VS0 = stall_speed(mass, CLmax_land)
    VA = VS1 * np.sqrt(n_max)
    VD = dive_speed(h)
    VH = VS1 * np.sqrt(-n_min)

    V1 = np.linspace(0, VA, 200)
    n1 = (V1 / VS1) ** 2
    V2 = np.linspace(0, VH, 200)
    n2 = -(V2 / VS1) ** 2

    V_clean = list(V1) + [VD, VD, VC, VH] + list(V2[::-1])
    n_clean = list(n1) + [n_max, 0, n_min, n_min] + list(n2[::-1])

    V3 = np.linspace(0, VS0 * np.sqrt(n_flaps), 200)
    n3 = (V3 / VS0) ** 2
    V_merge = VS1 * np.sqrt(n_flaps)
    if VF >= V_merge:
        V_flap = list(V3) + [V_merge]
        n_flap = list(n3) + [n_flaps]
        V_flap_end = V_merge
    else:
        V_flap = list(V3) + [VF, VF]
        n_flap = list(n3) + [n_flaps, (VF / VS1) ** 2]
        V_flap_end = VF

    plt.figure(figsize=(10, 6))
    plt.plot(V_clean, n_clean, "k-", linewidth=2, label="Clean")
    plt.plot(V_flap, n_flap, "b-", linewidth=2, label="Flaps down")
    plt.axhline(0, color="k", linewidth=0.8)

    speeds = [VS0, VS1, VA, VF, VC, VD]
    names = ["VS0", "VS1", "VA", "VF", "VC", "VD"]
    for i in range(len(speeds)):
        plt.axvline(speeds[i], color="grey", linestyle="--", linewidth=0.6)
        plt.text(speeds[i], n_min - 0.5 - 0.25 * (i % 2), names[i], ha="center")

    plt.text(VA, n_max + 0.1, "A", ha="center", fontweight="bold")
    plt.text(VD, n_max + 0.1, "D", ha="center", fontweight="bold")
    plt.text(VC, n_min - 0.25, "F", ha="center", fontweight="bold")
    plt.text(VH, n_min - 0.25, "H", ha="center", fontweight="bold")

    plt.xlim(0, VD * 1.08)
    plt.ylim(n_min - 1.1, n_max + 0.5)
    plt.xlabel("V_EAS [m/s]")
    plt.ylabel("n [-]")
    plt.title(name)
    plt.legend(loc="upper left")
    plt.grid(alpha=0.3)
    plt.savefig(filename, dpi=200)
    if case_number == 0 or name == cases[case_number - 1][0]:
        plt.show()
    plt.close()

    print(name)
    print("  VS0 =", round(VS0, 1), " VS1 =", round(VS1, 1), " VA =", round(VA, 1),
          " VD =", round(VD, 1))

    points = [["A", VA, n_max],
              ["D", VD, n_max],
              ["E", VD, 0],
              ["F", VC, n_min],
              ["H", VH, n_min],
              ["Flaps", V_flap_end, n_flaps]]
    return points


ZFW = OEW + MPW

cases = [["OEW - sea level", OEW, 0, "vn_oew_sl.png"],
         ["MTOW - sea level", MTOW, 0, "vn_mtow_sl.png"],
         ["ZFW - sea level", ZFW, 0, "vn_zfw_sl.png"],
         ["OEW - cruise", OEW, h_cruise, "vn_oew_cruise.png"],
         ["MTOW - cruise", MTOW, h_cruise, "vn_mtow_cruise.png"],
         ["ZFW - cruise", ZFW, h_cruise, "vn_zfw_cruise.png"]]

print("VD per rule [m/s EAS]:")
for case in cases:
    rule_used = vd_rule
    VDs = []
    for r in [1, 2, 3]:
        vd_rule = r
        VDs.append(round(dive_speed(case[2]), 1))
    vd_rule = rule_used
    print(" ", case[0].ljust(18), "rule 1:", VDs[0], " rule 2:", VDs[1], " rule 3:", VDs[2])
print("using rule", vd_rule)
print()

f = open("load_cases.csv", "w")
f.write("case,point,mass [kg],altitude [m],V_EAS [m/s],V_TAS [m/s],n_limit,n_ult\n")
for case in cases:
    points = vn_diagram(case[0], case[1], case[2], case[3])
    rho, a = atmosphere(case[2])
    for p in points:
        V_TAS = p[1] / np.sqrt(rho / rho0)
        f.write(case[0] + "," + p[0] + "," + str(round(case[1], 1)) + "," + str(case[2]) + ","
                + str(round(p[1], 1)) + "," + str(round(V_TAS, 1)) + ","
                + str(round(p[2], 2)) + "," + str(round(safety_factor * p[2], 2)) + "\n")
f.close()