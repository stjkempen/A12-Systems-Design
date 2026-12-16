import numpy as np
import matplotlib.pyplot as plt

from parameters import (shear_strength, tensile_strength_yield, fatique_factor, S_F, poisson, E)
from root_interface import chord, moments_from_elements, centroid_from_elements
from read_airfoil_thickness import get_airfoil_thickness
from matplotlib.ticker import FuncFormatter, LogLocator
import parameters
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

        # --- bending: full unsymmetric formula, evaluated at the four box corners ---
    _, Ixx, Iyy, Ixy = moments_from_elements(*elements)
    x_c, z_c = centroid_from_elements(*elements)
    total_area = sum(e["area"] for e in elements)
    D = Ixx * Iyy - Ixy**2

    x_f, x_r = pos_frontspar * c, pos_rearspar * c
    # corners: front-bottom, rear-bottom, rear-top, front-top (absolute coordinates)
    x_corners = np.array([x_f, x_r,        x_r,           x_f])
    z_corners = np.array([0*c, off,        h_r + off,     h_f])

    x_rel = x_corners - x_c           # shape (4, n_span), measured from centroid
    z_rel = z_corners - z_c
    sigma_corners = -M * (Iyy * z_rel - Ixy * x_rel) / D

    sigma_t = np.maximum(sigma_corners.max(axis=0), 0.0)    # peak tension
    sigma_c = np.maximum((-sigma_corners).max(axis=0), 0.0)  # peak compression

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
    max_compression = sigma_c
    b=c*0.45/12
    req_skin_coeff = max_compression * 12*(1-poisson**2)/(np.pi**2*E*(b/t*c/c[0])**2)
    # column buckling
    Areastringer=700*10**-6 * (1+(parameters.taper**2-1)*2*y/parameters.b) #square meters
    #I assumed the L stringer length to be 15 times the thickness, check this though. Also, I neglected the contribution of the horizontal plate by the thin walled assumption
    
    l = np.sqrt(Areastringer*7.5) 
    tstringer = l/15
    Istringer = tstringer*l**3/3

    Lneeded = np.pi**2*E*Istringer / (max_compression*Areastringer)
    Lneeded = Lneeded**0.5

    res = {
        "y": y, "sigma": sigma_t, "sigma_comp": sigma_c, "tau": tau,
        "tau_torsion": tau_torsion, "tau_shear": tau_shear,
        "sigma_allow": sigma_allow, "tau_allow": tau_allow,
        "sigma_max": sigma_t.max(), "tau_max": tau.max(),
        "y_sigma_max": y[np.argmax(sigma_t)], "y_tau_max": y[np.argmax(tau)],
        "mass_semi": m_semi, "ks":ks,
        "sigma_comp_max": sigma_c.max(),
        "y_sigma_comp_max": y[np.argmax(sigma_c)],
        "req_skin_coeff": req_skin_coeff,
        "Lneeded": Lneeded,
    }
    
    print(np.max(req_skin_coeff))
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

def MOS(applied_load):
    with np.errstate(divide="ignore"):       # stress is 0 at the tip -> avoid a warning
        mos = tensile_strength_yield / applied_load
    return mos

def plot_MOS(res, x_range=None, y_cap=None):
    """
    x_range : (y_min, y_max) in m, or None for the full span
    y_cap   : optional upper limit for the y-axis (None = fit to the visible data)
    """
    y_all = res["y"]
    mos = MOS(res["sigma"])

    x_lo, x_hi = x_range if x_range is not None else (y_all[0], y_all[-1])

    # only the stations that are visible AND finite (sigma = 0 gives inf)
    vis = np.isfinite(mos) & (y_all >= x_lo) & (y_all <= x_hi)
    if not vis.any():
        print("plot_MOS: no finite MOS values in x-range", x_range)
        return
    y_v, mos_v = y_all[vis], mos[vis]

    # min / max of the visible part only
    i = np.argmin(mos_v)
    mos_min, y_min = mos_v[i], y_v[i]
    mos_max = mos_v.max()

    top = mos_max if y_cap is None else min(mos_max, y_cap)
    y_bottom = min(0.8 * mos_min, 0.8)       # always leaves room for the MOS = 1 line
    y_top = max(1.3 * top, 1.5)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(y_v, mos_v, linewidth=2, label=r"$\mathrm{MOS}=\sigma_{yield}/\sigma_{max,i}$")
    ax.axhline(1.0, color="r", ls="--", label=r"$\mathrm{MOS}=1$")
    ax.plot(y_min, mos_min, "ko",
            label=rf"minimum: {mos_min:.2f} at $y={y_min:.2f}$ m")

    ax.set_xlim(x_lo, x_hi)
    ax.set_yscale("log")
    ax.set_ylim(y_bottom, y_top)

    # tick labels adapt to how many decades are visible
    decades = np.log10(y_top / y_bottom)
    if decades < 1.5:
        minor_subs = tuple(range(2, 10))
    elif decades < 3:
        minor_subs = (2, 5)
    else:
        minor_subs = ()
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0,)))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=minor_subs, numticks=20))
    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    ax.yaxis.set_major_formatter(fmt)
    ax.yaxis.set_minor_formatter(fmt if minor_subs else NullFormatter())

    ax.set_xlabel(r"Spanwise position $y$ [m]")
    ax.set_ylabel(r"$\mathrm{MOS}$ [-]")
    ax.set_title("Margin of safety (tension)")
    ax.grid(True, which="both", linestyle="--", alpha=0.6)
    ax.legend(loc="upper right")
    fig.tight_layout()

    print("minimum MOS: %.2f at y = %.2f m (range y = %.2f to %.2f m)"
          % (mos_min, y_min, x_lo, x_hi))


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
    plt.figure()

    plt.plot(res["y"], res["req_skin_coeff"], label="Required skin buckling coefficient")
    i_max = np.argmax(res["req_skin_coeff"])
    plt.scatter(res["y"][i_max], res["req_skin_coeff"][i_max], color="black", zorder=5, label="Maximum required coefficient")
    plt.xlabel("Spanwise position y [m]")
    plt.ylabel("Required skin coefficient kc [-]")
    plt.title("Spanwise required skin buckling coefficient")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()

    plt.figure()
    plt.plot(res["y"], res["Lneeded"], label="Critical stringer length")
    plt.xlabel("Spanwise position y [m]")
    plt.ylabel("Critical stringer length L [m]")
    plt.title("Maximum unsupported stringer length against column buckling")
    plt.ylim(0, 10)
    plt.grid(True)
    plt.legend()
    plt.tight_layout()

    plt.show()


