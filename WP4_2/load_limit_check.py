import numpy as np
import matplotlib.pyplot as plt

from parameters import (shear_strength, tensile_strength_yield, fatique_factor, S_F)
from WP4_2.root_interface import chord, moments_from_elements
from WP4_2.read_airfoil_thickness import get_airfoil_thickness


def stress_check(y, M, T, V, elements, pos_frontspar, pos_rearspar, thickness,
                 rear_offset=0, use_safety_factor=False):
    """
    Checks max normal (bending) stress and max shear stress along the span.

    y         spanwise stations [m]
    M, T, V   bending moment [Nm], torque [Nm], shear force [N] on the y grid
    elements  the list `trap + string` from main.py (used for centroid and Ixx)
    thickness skin/spar thickness at the root [m] (tapers with chord, as in trap_elements)
    use_safety_factor  multiply the loads by S_F (ultimate load) if True
    """
    y = np.asarray(y, dtype=float)
    load_factor = S_F if use_safety_factor else 1.0
    M = np.abs(np.asarray(M)) * load_factor
    T = np.abs(np.asarray(T)) * load_factor
    V = np.abs(np.asarray(V)) * load_factor

    # --- geometry (same definitions as root_interface) ---
    c = chord(y)
    h_f = get_airfoil_thickness(pos_frontspar) * c
    h_r = get_airfoil_thickness(pos_rearspar) * c
    off = rear_offset * c
    dx = (pos_rearspar - pos_frontspar) * c
    t = thickness * c / chord(0)

    # --- bending (normal) stress: sigma = M * z / Ixx ---
    _, Ixx, _ = moments_from_elements(*elements)
    total_area = sum(e["area"] for e in elements)
    cy = sum(e["area"] * e["centroid"][1] for e in elements) / total_area  # neutral axis height

    z_top = np.maximum(h_f, h_r + off) - cy      # distance to highest fibre
    z_bot = cy - np.minimum(0.0, off)            # distance to lowest fibre
    z_max = np.maximum(z_top, z_bot)
    sigma = M * z_max / Ixx

    # --- shear stress ---
    # torsion: Bredt-Batho, single closed cell, tau = T / (2 A_m t)
    A_m = 0.5 * dx * (h_f + h_r)
    tau_torsion = T / (2 * A_m * t)
    # vertical shear: assumed carried by the two spar webs, average tau = V / (A_webs)
    tau_shear = V / ((h_f + h_r) * t)
    # both are added in the same web (conservative)
    tau = tau_torsion + tau_shear

    # --- allowables (fatigue factor applied to both) ---
    sigma_allow = fatique_factor * tensile_strength_yield
    tau_allow = fatique_factor * shear_strength

    res = {
        "y": y, "sigma": sigma, "tau": tau,
        "tau_torsion": tau_torsion, "tau_shear": tau_shear,
        "sigma_allow": sigma_allow, "tau_allow": tau_allow,
        "sigma_max": sigma.max(), "tau_max": tau.max(),
        "y_sigma_max": y[np.argmax(sigma)], "y_tau_max": y[np.argmax(tau)],
    }

    sigma_ok = res["sigma_max"] <= sigma_allow
    tau_ok = res["tau_max"] <= tau_allow
    print("max tensile stress: %.1f MPa at y = %.2f m, allowable: %.1f MPa, OK: %s"
          % (res["sigma_max"] / 1e6, res["y_sigma_max"], sigma_allow / 1e6, sigma_ok))
    print("max shear stress:   %.1f MPa at y = %.2f m, allowable: %.1f MPa, OK: %s"
          % (res["tau_max"] / 1e6, res["y_tau_max"], tau_allow / 1e6, tau_ok))
    print("margin of safety: tensile %.2f, shear %.2f"
          % (sigma_allow / res["sigma_max"] - 1, tau_allow / res["tau_max"] - 1))
    return res


def plot_stress(res):
    plt.figure()
    plt.plot(res["y"], res["sigma"] / 1e6, label="bending stress")
    plt.axhline(res["sigma_allow"] / 1e6, color="r", ls="--", label="allowable")
    plt.xlabel("y [m]")
    plt.ylabel("sigma [MPa]")
    plt.title("Normal stress")
    plt.legend()
    plt.grid(True)

    plt.figure()
    plt.plot(res["y"], res["tau"] / 1e6, label="total")
    plt.plot(res["y"], res["tau_torsion"] / 1e6, label="torsion", ls=":")
    plt.plot(res["y"], res["tau_shear"] / 1e6, label="vertical shear", ls=":")
    plt.axhline(res["tau_allow"] / 1e6, color="r", ls="--", label="allowable")
    plt.xlabel("y [m]")
    plt.ylabel("tau [MPa]")
    plt.title("Shear stress")
    plt.legend()
    plt.grid(True)
    plt.show()