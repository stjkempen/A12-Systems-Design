import math
import matplotlib.pyplot as plt
import numpy as np
from parameters import *


def rho(H):
    return 1.225 if H == 0 else 0.3796


def a(H):
    GAMMA_AIR = 1.4
    R = 287.0
    T = 288.15 if H == 0 else 218.81
    return math.sqrt(GAMMA_AIR * R * T)


# Sort masses from lightest to heaviest and pair with their mass type labels
MASS_CASES = sorted(
    [("OEW", MASS_1), ("MZFW", MASS_2), ("MTOW", MASS_3)],
    key=lambda item: item[1],
)
MTOW = MASS_CASES[-1][1]

# Constant V_C (EAS)
H_CRUISE = max(altitudes)
sigma_cruise = rho(H_CRUISE) / rho(0)
V_CR = round(M_C * a(H_CRUISE) * math.sqrt(sigma_cruise), 2)

# Constant V_F (EAS), sized at MTOW
V_S1_MTOW = math.sqrt((2 * MTOW * gravity) / (rho(0) * CL_CLEAN * wing_surface))
V_S0_MTOW = math.sqrt((2 * MTOW * gravity) / (rho(0) * CL_MAX_L * wing_surface))
V_F = round(max(1.6 * V_S1_MTOW, 1.8 * V_S0_MTOW), 2)

CL_MAX_NEG = -1.0
N_NEG = -1.0
N_MAX_FLAPS = 2.0

fig, axes = plt.subplots(
    len(altitudes), len(MASS_CASES), figsize=(16, 9), sharex=True, sharey=True
)

V_D_MAX = V_CR / 0.8

for i, H in enumerate(altitudes):
    sigma = rho(H) / rho(0)

    # Convert altitude in meters to Flight Level (1 FL = 100 ft; 1 m = 3.28084 ft)
    fl = round((H * 3.28084) / 100)
    fl_label = f"FL{fl}"  # Produces FL0 for 0 m and FL350 for 10668 m
    if fl==0:
        fl_label="SL"
    

    # Altitude-dependent V_D (EAS)
    if H == 0:
        V_D = round(V_CR / 0.8, 2)
    else:
        M_D = M_C + 0.05
        V_D = round(M_D * a(H) * math.sqrt(sigma), 2)

    for j, (mass_label, mass) in enumerate(MASS_CASES):
        V_S0 = round(math.sqrt((2 * mass * gravity) / (rho(0) * CL_MAX_L * wing_surface)), 2)
        V_S1 = round(math.sqrt((2 * mass * gravity) / (rho(0) * CL_CLEAN * wing_surface)), 2)
        V_A = round(V_S1 * math.sqrt(N_MAX), 2)

        k = 0.5 * rho(0) * wing_surface / (mass * gravity)
        V_neg = math.sqrt(abs(N_NEG) / (k * abs(CL_MAX_NEG)))
        V_Af = V_S0 * math.sqrt(N_MAX_FLAPS)

        v_pos = np.linspace(0, V_A, 100)
        n_pos = k * CL_CLEAN * v_pos**2
        v_ng = np.linspace(0, V_neg, 100)
        n_ng = -k * abs(CL_MAX_NEG) * v_ng**2
        clean_v = np.concatenate([v_pos, [V_D, V_D, V_CR], v_ng[::-1]])
        clean_n = np.concatenate([n_pos, [N_MAX, 0, N_NEG], n_ng[::-1]])

        v_f = np.linspace(0, V_Af, 100)
        n_f = k * CL_MAX_L * v_f**2
        flap_v = np.concatenate([v_f, [V_F, V_F]])
        flap_n = np.concatenate([n_f, [N_MAX_FLAPS, 0]])

        ax = axes[i, j]
        ax.plot(clean_v, clean_n, "b-", lw=2, label="Clean")
        ax.plot(flap_v, flap_n, "r--", lw=1.5, label="Flaps extended")

        for v, col in [(V_A, "gray"), (V_CR, "gray"), (V_D, "gray"), (V_F, "red")]:
            ax.axvline(v, color=col, ls=":", lw=0.8)
        ax.text(V_F, N_MAX_FLAPS + 0.1, f"$V_F$ = {V_F:.0f} m/s", ha="left", color="red", fontsize=7.5)

        # Critical corner points
        crit = [
            (V_A,   N_MAX, "$V_A$",     (-4,  6), "right",  "bottom"),
            (V_D,   N_MAX, "$V_D$",     (-4,  6), "right",  "bottom"),
            (V_neg, N_NEG, "$V_{neg}$", ( 0, -6), "center", "top"),
            (V_CR,  N_NEG, "$V_C$",     ( 0, -6), "center", "top"),
        ]
        for v, n, name, off, ha, va in crit:
            ax.plot(v, n, "ko", ms=5, zorder=5)
            ax.annotate(
                f"{name} = {v:.0f} m/s\n$n$ = {n:.2f}",
                xy=(v, n),
                xytext=off,
                textcoords="offset points",
                ha=ha,
                va=va,
                fontsize=7.5,
            )

        # 1g stall points (V_S0 on flapped curve, V_S1 on clean curve)
        # Corner/reference points at n = 2.0 (N_MAX_FLAPS)
        V_S0_n2 = V_S0 * math.sqrt(N_MAX_FLAPS)  # Flapped envelope corner at n = 2.0
        V_S1_n2 = V_S1 * math.sqrt(N_MAX_FLAPS)  # Clean envelope point at n = 2.0

        n2_pts = [
            (V_S0_n2, N_MAX_FLAPS, r"$\sqrt{2}V_{S0}$", "ro", (-5,  5), "right", "bottom"),
            (V_S1_n2, N_MAX_FLAPS, r"$\sqrt{2}V_{S1}$", "bo", ( 5, -5), "left",  "top"),
        ]
        for v, n, name, style, off, ha, va in n2_pts:
            ax.plot(v, n, style, ms=5, zorder=5)
            ax.annotate(
                f"{name} = {v:.0f} m/s",
                xy=(v, n),
                xytext=off,
                textcoords="offset points",
                ha=ha,
                va=va,
                fontsize=7.5,
                color=style[0],
            )

        ax.axhline(0, color="k", lw=0.5)
        ax.axhline(1.0, color="k", ls=":", lw=0.5, alpha=0.5)
        ax.set_title(f"{mass_label}, {fl_label}", fontsize=10)
        ax.set_xlabel("$V_{EAS}$ [m/s]", fontsize=9)
        ax.set_ylabel("$n$ [-]", fontsize=9)
        ax.set_xlim(0, V_D_MAX * 1.12)
        ax.set_ylim(N_NEG - 0.9, N_MAX + 0.9)

        ax.tick_params(labelbottom=True, labelleft=True, labelsize=8)
        ax.locator_params(axis="y", nbins=7)
        ax.grid(alpha=0.3)
        if i == 0 and j == 0:
            ax.legend(loc="lower right", fontsize=8)

fig.tight_layout()
fig.savefig("vn_diagrams.png", dpi=200)
plt.show()