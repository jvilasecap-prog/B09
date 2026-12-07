import numpy as np
import matplotlib.pyplot as plt
import os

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
case_number = 6

# 1 = VD = VC / 0.8 everywhere
# 2 = VD = VC / 0.8 at sea level, MD = MC + 0.05 at cruise
vd_rule = 2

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


def dive_speed(h):
    VD = VC / 0.8
    rho, a = atmosphere(h)
    if vd_rule == 2 and h == h_cruise:
        VD = (M_cruise + 0.05) * a * np.sqrt(rho / rho0)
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
    plt.show()
    plt.close()


    points = [["A", VA, n_max],
              ["D", VD, n_max],
              ["E", VD, 0.0],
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

case = cases[case_number - 1]
folder = case[0].replace(" - ", "_").replace(" ", "_")
folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), folder)
os.makedirs(folder, exist_ok=True)

<<<<<<< HEAD
    ZFW = OEW + MPW

    VS1_ZFW = stall_speed(ZFW, CLmax_clean, RHO0)    
    VA = VS1_ZFW * np.sqrt(n_max)
    VD = dive_speed(0) # should be the same at cruise alt according to diagrams

    VS1_MTOM = stall_speed(MTOW, CLmax_clean, RHO0)    
    VH = VS1_MTOM * np.sqrt(-n_min)
    VF = VC


    V = [VA, VD, VH, VF]
    M = [ZFW, ZFW, MTOW, MTOW]
    n = [n_max, n_max, n_min, n_min] 

    CL_req_arr = []
    for i in range(len(V)):
        CL_req = (2*M[i]*n[i]*G)/(RHO0*V[i]**2*S)
        CL_req_arr.append(CL_req)

    out = [[RHO0, V[i], CL_req_arr[i], n[i], M[i]] for i in range(len(V))]
    return out


if __name__ == "__main__":
    # --------- create v-n diagrams --------------

    # cases = [["OEW - sea level", OEW, 0, "vn_oew_sl.png"],
    #          ["MTOW - sea level", MTOW, 0, "vn_mtow_sl.png"],
    #          ["ZFW - sea level", ZFW, 0, "vn_zfw_sl.png"],
    #          ["OEW - cruise", OEW, h_cruise, "vn_oew_cruise.png"],
    #          ["MTOW - cruise", MTOW, h_cruise, "vn_mtow_cruise.png"],
    #          ["ZFW - cruise", ZFW, h_cruise, "vn_zfw_cruise.png"]]

    # print("VD per rule [m/s EAS]:")
    # for case in cases:
    #     rule_used = vd_rule
    #     VDs = []
    #     for r in [1, 2, 3]:
    #         vd_rule = r
    #         VDs.append(round(dive_speed(case[2]), 1))
    #     vd_rule = rule_used
    #     print(" ", case[0].ljust(18), "rule 1:", VDs[0], " rule 2:", VDs[1], " rule 3:", VDs[2])
    # print("using rule", vd_rule)
    # print()

    # f = open("load_cases.csv", "w")
    # f.write("case,point,mass [kg],altitude [m],V_EAS [m/s],V_TAS [m/s],n_limit,n_ult\n")
    # for case in cases:
    #     points = vn_diagram(case[0], case[1], case[2], case[3])
    #     rho, a = atmosphere(case[2])
    #     for p in points:
    #         V_TAS = p[1] / np.sqrt(rho / rho0)
    #         f.write(case[0] + "," + p[0] + "," + str(round(case[1], 1)) + "," + str(case[2]) + ","
    #                 + str(round(p[1], 1)) + "," + str(round(V_TAS, 1)) + ","
    #                 + str(round(p[2], 2)) + "," + str(round(safety_factor * p[2], 2)) + "\n")
    # f.close()

    # --------- test critical loading cases for lift --------------
    cases = find_load_cases()



    for case in cases:
        half_span = 8.55
        y_check = np.linspace(0.0, half_span, 2000)

        L_integrated = 2 * simpson(
            aero.lift(y_check, *case[:3]), x=y_check
        )

        n = case[3]
        M = case[4]

        L_required = M * G * n 
        lift_error_pct = 100 * (L_integrated - L_required) / L_required

        print("\nWhole-wing lift validation")
        print(f"rho = {case[0]}; V = {float(case[1])}; CL = {float(case[2])}")
        print(f"Required lift = {L_required:.2f} N")
        print(f"Integrated lift = {L_integrated:.2f} N")
        print(f"Difference = {lift_error_pct:.2f}%")
        print("Note: check the lift mismatch before using final loads.")

        plt.show()
=======
points = vn_diagram(case[0], case[1], case[2], os.path.join(folder, case[3]))
rho, a = atmosphere(case[2])

f = open(os.path.join(folder, "load_cases.csv"), "w")
f.write("point,V_EAS [m/s],V_TAS [m/s],n_limit,n_ult\n")
print(case[0])
print("point   V_EAS   V_TAS   n_limit   n_ult")
for p in points:
    V_TAS = p[1] / np.sqrt(rho / rho0)
    print(p[0].ljust(7), str(round(p[1], 1)).ljust(7), str(round(V_TAS, 1)).ljust(7),
          str(round(p[2], 2)).ljust(9), round(safety_factor * p[2], 2))
    f.write(p[0] + "," + str(round(p[1], 1)) + "," + str(round(V_TAS, 1)) + ","
            + str(round(p[2], 2)) + "," + str(round(safety_factor * p[2], 2)) + "\n")
f.close()
print("saved in:", folder)
>>>>>>> d3a40a96c2b554cfa09781768b1e8107fc41a066
