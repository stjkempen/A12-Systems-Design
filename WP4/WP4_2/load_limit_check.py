import numpy as np
import matplotlib.pyplot as plt

from parameters import (shear_strength, tensile_strength_yield, fatique_factor, S_F, poisson, E)
from WP4_2.root_interface import chord, moments_from_elements
from WP4_2.read_airfoil_thickness import get_airfoil_thickness

try:
    from parameters import rho_material      # [kg/m^3], add this to parameters.py
except ImportError:
    rho_material = 2780.0                    # Al 2024 default

_trapz = getattr(np, "trapezoid", None) or np.trapz


def stress_check(y, M, T, V, elements, pos_frontspar, pos_rearspar, thickness,
                 rear_offset=0, use_safety_factor=False, kv=1):
    """
    y         spanwise stations [m]
    M, T, V   bending moment [Nm], torque [Nm], shear force [N] (M signed: positive = upward lift,
              i.e. lower skin in tension)
    elements  `trap + string` from main.py
    thickness skin/spar thickness at the root [m] (tapers with chord)
    """
    y = np.asarray(y, dtype=float)
    lf = S_F if use_safety_factor else 1.0
    M = np.asarray(M) * lf
    T = np.abs(np.asarray(T)) * lf
    V = np.abs(np.asarray(V)) * lf

    # --- geometry ---
    c = chord(y)
    h_f = get_airfoil_thickness(pos_frontspar) * c
    h_r = get_airfoil_thickness(pos_rearspar) * c
    off = rear_offset * c
    dx = (pos_rearspar - pos_frontspar) * c
    t = thickness * c / chord(0)

    # --- bending: stress at each extreme fibre, tension and compression separated ---
    _, Ixx, _ , _= moments_from_elements(*elements)
    total_area = sum(e["area"] for e in elements)
    cy = sum(e["area"] * e["centroid"][1] for e in elements) / total_area

    z_top = np.maximum(h_f, h_r + off) - cy
    z_bot = cy - np.minimum(0.0, off)
    sigma_bot = M * z_bot / Ixx          # + = tension for M > 0 (lift)
    sigma_top = -M * z_top / Ixx         # - = compression for M > 0
    sigma_t = np.maximum(np.maximum(sigma_bot, sigma_top), 0.0)    # peak tension
    sigma_c = np.maximum(np.maximum(-sigma_bot, -sigma_top), 0.0)  # peak compression

    # --- shear ---
    A_m = 0.5 * dx * (h_f + h_r)
    tau_torsion = T / (2 * A_m * t)
    tau_shear = V / ((h_f + h_r) * t)
    tau = tau_torsion + tau_shear
    tau_max = kv*tau
    dh=np.max([h_r , h_f], axis=0)
    ks=tau_max * 12*(1-poisson**2)/(np.pi**2*E*(t/dh)**2)
    # --- allowables ---
    sigma_allow = fatique_factor * tensile_strength_yield
    tau_allow = fatique_factor * shear_strength

    # --- box mass estimate (semi-wing, box only: no ribs, LE/TE, fasteners) ---
    m_semi = rho_material * _trapz(total_area, y)

    res = {
        "y": y, "sigma": sigma_t, "sigma_comp": sigma_c, "tau": tau,
        "tau_torsion": tau_torsion, "tau_shear": tau_shear,
        "sigma_allow": sigma_allow, "tau_allow": tau_allow,
        "sigma_max": sigma_t.max(), "tau_max": tau.max(),
        "y_sigma_max": y[np.argmax(sigma_t)], "y_tau_max": y[np.argmax(tau)],
        "mass_semi": m_semi, "ks":ks,
        "sigma_comp_max": sigma_c.max(),
        "y_sigma_comp_max": y[np.argmax(sigma_c)],
    }

    print("max tensile stress (lower skin): %.1f MPa at y = %.2f m, allowable: %.1f MPa, OK: %s"
          % (res["sigma_max"] / 1e6, res["y_sigma_max"], sigma_allow / 1e6, res["sigma_max"] <= sigma_allow))
    print("max compressive stress (upper skin): %.1f MPa (no buckling check)" % (sigma_c.max() / 1e6))
    print("max shear stress: %.1f MPa at y = %.2f m, allowable: %.1f MPa, OK: %s"
          % (res["tau_max"] / 1e6, res["y_tau_max"], tau_allow / 1e6, res["tau_max"] <= tau_allow))
    print("margin of safety: tensile %.2f, shear %.2f"
          % (sigma_allow / res["sigma_max"] - 1, tau_allow / res["tau_max"] - 1))
    print("wing box mass: %.0f kg per semi-wing, %.0f kg both" % (m_semi, 2 * m_semi))
    print("max ks found:", float(np.max(ks)))
    print(
    "max compressive stress: %.1f MPa at y = %.2f m"
    % (
        res["sigma_comp_max"] / 1e6,
        res["y_sigma_comp_max"]))
    return res


def plot_stress(res):
    plt.figure()
    plt.plot(res["y"], res["sigma"] / 1e6, label="tension (lower skin)")
    plt.plot(res["y"], res["sigma_comp"] / 1e6, label="compression (upper skin)", ls=":")
    plt.scatter(
    res["y_sigma_comp_max"],
    res["sigma_comp_max"] / 1e6,
    color="black",
    zorder=5,
    label="overall maximum compression")
    plt.axhline(res["sigma_allow"] / 1e6, color="r", ls="--", label="allowable (tension)")
    plt.xlabel("y [m]"); plt.ylabel("sigma [MPa]"); plt.title("Normal stress")
    plt.legend(); plt.grid(True)


    plt.figure()
    plt.plot(res["y"], res["tau"] / 1e6, label="total")
    plt.plot(res["y"], res["tau_torsion"] / 1e6, label="torsion", ls=":")
    plt.plot(res["y"], res["tau_shear"] / 1e6, label="vertical shear", ls=":")
    plt.axhline(res["tau_allow"] / 1e6, color="r", ls="--", label="allowable")
    plt.xlabel("y [m]"); plt.ylabel("tau [MPa]"); plt.title("Shear stress")
    plt.legend(); plt.grid(True)
    plt.show()

    plt.figure()
    plt.plot(res["y"], res["ks"], label="ks value per spar pos")
    plt.xlabel("y [m]")
    plt.ylabel("ks [...]")
    plt.legend()
    plt.show()
