import math

import matplotlib.pyplot as plt
import numpy as np

from parameters import (
    CL_CLEAN,
    CL_MAX_L,
    M_C,
    MASS_1,
    MPW,
    MTOW,
    altitudes,
    gravity,
    wing_surface,
)


def rho(H):
    return 1.225 if H == 0 else 0.3796


def a(H):
    GAMMA_AIR = 1.4
    R = 287.0
    T = 288.15 if H == 0 else 218.81
    return math.sqrt(GAMMA_AIR * R * T)


# Weight configurations (WP4.3), in a fixed order that matches the load case tables
OEW = MASS_1                 # operational empty weight
MZFW = MASS_1 + MPW          # OEW + MPW, zero fuel
MASS_CASES = [("OEW", OEW), ("MTOW", MTOW), ("MZFW", MZFW)]
assert OEW < MZFW <= MTOW, "MZFW must lie between OEW and MTOW - check the masses in parameters.py"

# Positive limit load factor, CS 25.337(b): W = MTOW in lb, not rounded
N_MAX = min(max(2.1 + 24000 / (MTOW / 0.45359237 + 10000), 2.5), 3.8)

# Constant V_C (EAS)
H_CRUISE = max(altitudes)
sigma_cruise = rho(H_CRUISE) / rho(0)
V_CR = round(M_C * a(H_CRUISE) * math.sqrt(sigma_cruise), 2)

# Constant V_F (EAS), sized at MTOW
V_S1_MTOW = math.sqrt((2 * MTOW * gravity) / (rho(0) * CL_CLEAN * wing_surface))
V_S0_MTOW = math.sqrt((2 * MTOW * gravity) / (rho(0) * CL_MAX_L * wing_surface))
V_F = round(max(1.6 * V_S1_MTOW, 1.8 * V_S0_MTOW), 2)

CL_MAX_NEG = -CL_CLEAN       # assumption C_Lmin = -C_Lmax (Appendix E), so V_neg = V_S1
N_NEG = -1.0
N_MAX_FLAPS = 2.0

fig, axes = plt.subplots(
    len(altitudes), len(MASS_CASES), figsize=(16, 9), sharex=True, sharey=True
)

V_D_MAX = V_CR / 0.8

print(f"n_max = {N_MAX:.3f}, V_C = {V_CR:.1f} m/s, V_F = {V_F:.1f} m/s")
print(f"{'mass':6s} {'alt':4s} {'kg':>7s} {'V_S0':>6s} {'V_S1':>6s} {'rt2VS0':>6s} "
      f"{'V_A':>6s} {'V_neg':>6s} {'V_D':>6s}")

for i, H in enumerate(altitudes):
    sigma = rho(H) / rho(0)

    # Convert altitude in meters to Flight Level (1 FL = 100 ft; 1 m = 3.28084 ft)
    fl = round((H * 3.28084) / 100)
    fl_label = "Sea level" if fl == 0 else f"FL{fl}"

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

        print(f"{mass_label:6s} {'SL' if H == 0 else 'FL':4s} {mass:7.0f} {V_S0:6.1f} {V_S1:6.1f} "
              f"{V_Af:6.1f} {V_A:6.1f} {V_neg:6.1f} {V_D:6.1f}")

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

        # Corner points of the clean envelope (= load cases in the tables)
        crit = [
            (V_A,   N_MAX, "$V_A$",     (-4,  6), "right",  "bottom"),
            (V_CR,  N_MAX, "$V_C$",     (-4,  6), "right",  "bottom"),
            (V_D,   N_MAX, "$V_D$",     ( 4,  6), "left",   "bottom"),
            (V_D,   0.0,   "$V_D$",     ( 5,  0), "left",   "center"),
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

        # Corner points of the flaps-extended envelope at n = 2.0
        flap_pts = [
            (V_Af, N_MAX_FLAPS, r"$\sqrt{2}V_{S0}$", (-5,  5), "right", "bottom"),
            (V_F,  N_MAX_FLAPS, "$V_F$",             ( 5, -5), "left",  "top"),
        ]
        for v, n, name, off, ha, va in flap_pts:
            ax.plot(v, n, "ro", ms=5, zorder=5)
            ax.annotate(
                f"{name} = {v:.0f} m/s",
                xy=(v, n),
                xytext=off,
                textcoords="offset points",
                ha=ha,
                va=va,
                fontsize=7.5,
                color="r",
            )

        ax.axhline(0, color="k", lw=0.5)
        ax.axhline(1.0, color="k", ls=":", lw=0.5, alpha=0.5)
        ax.set_title(f"{mass_label} ({mass:.0f} kg), {fl_label}", fontsize=10)
        ax.set_xlabel("$V_{EAS}$ [m/s]", fontsize=9)
        ax.set_ylabel("$n$ [-]", fontsize=9)
        ax.set_xlim(0, V_D_MAX * 1.15)
        ax.set_ylim(N_NEG - 0.9, N_MAX + 0.9)

        ax.tick_params(labelbottom=True, labelleft=True, labelsize=8)
        ax.locator_params(axis="y", nbins=7)
        ax.grid(alpha=0.3)

handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=2, fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig("vn_diagrams.png", dpi=200)
plt.show()
