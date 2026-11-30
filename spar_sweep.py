"""Sweep front and rear spar position and plot the trade-offs.

Put this next to your main file and run it from the same folder.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from WP4_1.loading_calc import plotLoads
from WP4_2.root_interface import trap_elements, skin_stringers, moments_from_elements, torsion_constant
from WP4_2.ODE_solver import deflection, verify
from parameters import thickness, Density_AL

# ---------------- SETTINGS: CHECK THESE ----------------
FRONT = np.linspace(0.10, 0.30, 21)   # front spar position, x/c
REAR = np.linspace(0.55, 0.75, 21)    # rear spar position, x/c
N_TOP, N_BOTTOM, A_STR_ROOT = 5, 4, 450e-6
DENSITY = Density_AL                     # kg/m^3
MAX_DEFL_FRACTION = 0.15              # allowed tip deflection / full span
MAX_TWIST_DEG = 10.0                  # allowed twist
# -------------------------------------------------------


def evaluate(y, bending, torque, front, rear):
    """Run one spar configuration."""
    elements = (trap_elements(y, pos_frontspar=front, pos_rearspar=rear, thickness=thickness)
                + skin_stringers(y, pos_frontspar=front, pos_rearspar=rear,
                                 n_top=N_TOP, n_bottom=N_BOTTOM, A_str_root=A_STR_ROOT))
    _, Ix, _ = moments_from_elements(*elements)
    J = torsion_constant(y, pos_frontspar=front, pos_rearspar=rear, thickness=thickness)
    res = deflection(y, bending, torque, Ix, J,verbal=False)

    v = np.asarray(res["v"])
    twist = np.asarray(res["phi"])  # phi is in degrees

    # mass of one half wing (elements in the list only, so no ribs)
    area = sum(np.broadcast_to(e["area"], y.shape) for e in elements)
    mass = DENSITY * abs(np.trapezoid(area, y) if hasattr(np, "trapezoid") else np.trapz(area, y))

    return {"y": np.asarray(res["y"]), "v": v, "twist": twist,
            "defl_max": np.max(np.abs(v)), "twist_max": np.max(np.abs(twist)), "mass": mass}


def pareto_mask(points):
    """True where no other design is at least as good in everything and better in something."""
    return np.array([not np.any(np.all(points <= p, axis=1) & np.any(points < p, axis=1))
                     for p in points])


def main():
    verify()  # solver check against hand calculation

    y, _, bending, torque = plotLoads()
    y = np.asarray(y)
    plt.close("all")

    # all grids are indexed [rear, front]
    runs = [[evaluate(y, bending, torque, f, r) for f in FRONT] for r in REAR]
    grid = lambda key: np.array([[run[key] for run in row] for row in runs])
    defl, twist, mass = grid("defl_max"), grid("twist_max"), grid("mass")

    defl_lim = MAX_DEFL_FRACTION * 2 * np.max(y)
    util = np.maximum(defl / defl_lim, twist / MAX_TWIST_DEG)  # <= 1 means allowed
    feasible = util <= 1

    F, R = np.meshgrid(FRONT, REAR)
    if feasible.any():
        best = np.unravel_index(np.argmin(np.where(feasible, mass, np.inf)), mass.shape)
        best_label = "lightest feasible"
    else:
        best = np.unravel_index(np.argmin(util), util.shape)
        best_label = "least over limit (none feasible)"

    limits = [(defl, defl_lim, "red", "//", f"deflection > {defl_lim:.2f} m"),
              (twist, MAX_TWIST_DEG, "black", "\\\\", f"twist > {MAX_TWIST_DEG:g} deg")]
    point = (f"front {F[best]:.3f}, rear {R[best]:.3f}\nv {defl[best]:.3f} m, "
             f"twist {twist[best]:.2f} deg, mass {mass[best]:.1f} kg")

    def show_limits(ax):
        """Hatch the region that breaks each limit and mark the optimum."""
        handles = []
        for values, limit, color, hatch, label in limits:
            if values.max() <= limit:
                label += " (never reached)"
            else:
                cs = ax.contourf(F, R, values, levels=[limit, values.max()],
                                 colors="none", hatches=[hatch])
                cs.set_edgecolor(color)
                cs.set_linewidth(0)
                if values.min() < limit:
                    ax.contour(F, R, values, levels=[limit], colors=color, linewidths=2)
            handles.append(Patch(fc="white", ec=color, hatch=hatch, label=label))
        star, = ax.plot(F[best], R[best], "*", ms=18, mfc="red", mec="white", ls="none",
                        clip_on=False, zorder=5, label=best_label)
        return handles + [star]

    # ---- Figure 1: allowed region and optimum ----
    fig, ax = plt.subplots(figsize=(9, 7.5), constrained_layout=True)
    fig.colorbar(ax.contourf(F, R, mass, levels=20, cmap="viridis_r"), ax=ax,
                 label="half-wing mass [kg]")
    handles = show_limits(ax)
    fig.legend(handles=handles, loc="outside lower center", ncols=3)
    ax.set_xlabel("front spar x/c")
    ax.set_ylabel("rear spar x/c")
    ax.set_title(f"Hatched = not allowed\n{best_label}: {point}")

    # ---- Figure 1b: design maps ----
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True,
                             constrained_layout=True)
    maps = [(defl, "Max deflection [m]"), (twist, "Max twist [deg]"),
            (mass, "Half-wing mass [kg]"), (util, "Worst limit usage [-] (<1 is OK)")]
    for ax, (data, title) in zip(axes.flat, maps):
        fig.colorbar(ax.contourf(F, R, data, levels=20, cmap="viridis_r"), ax=ax)
        show_limits(ax)
        ax.set_title(title)
    for ax in axes[1]:
        ax.set_xlabel("front spar x/c")
    for ax in axes[:, 0]:
        ax.set_ylabel("rear spar x/c")
    fig.suptitle(f"Star = {best_label}. Hatched = over a limit")

    # ---- Figure 2: line cuts, to see sensitivity ----
    fig, axes = plt.subplots(3, 2, figsize=(12, 10), sharex="col", sharey="row",
                             constrained_layout=True)
    picks_r = np.linspace(0, len(REAR) - 1, 5).astype(int)
    picks_f = np.linspace(0, len(FRONT) - 1, 5).astype(int)
    rows = [(defl, "max deflection [m]", defl_lim), (twist, "max twist [deg]", MAX_TWIST_DEG),
            (mass, "mass [kg]", None)]
    for row, (data, label, limit) in enumerate(rows):
        for i in picks_r:
            axes[row, 0].plot(FRONT, data[i, :], label=f"rear {REAR[i]:.2f}")
        for j in picks_f:
            axes[row, 1].plot(REAR, data[:, j], label=f"front {FRONT[j]:.2f}")
        axes[row, 0].set_ylabel(label)
        for ax in axes[row]:
            ax.grid(alpha=0.3)
            if limit is not None:
                ax.axhline(limit, color="red", ls="--")
                ax.axhspan(limit, max(1.1 * limit, 1.05 * data.max()), color="red", alpha=0.08)
        axes[row, 0].plot(F[best], data[best], "r*", ms=14, zorder=5)
        axes[row, 1].plot(R[best], data[best], "r*", ms=14, zorder=5)
    axes[0, 0].legend()
    axes[0, 1].legend()
    axes[2, 0].set_xlabel("front spar x/c")
    axes[2, 1].set_xlabel("rear spar x/c")

    # ---- Figure 3: trade-off and Pareto front ----
    points = np.column_stack([mass.ravel(), defl.ravel(), twist.ravel()])
    front_mask = pareto_mask(points)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for ax, values, label, limit in [(axes[0], defl, "max deflection [m]", defl_lim),
                                     (axes[1], twist, "max twist [deg]", MAX_TWIST_DEG)]:
        ax.scatter(mass.ravel(), values.ravel(), s=12, c="lightgrey", label="all designs")
        sc = ax.scatter(mass.ravel()[front_mask], values.ravel()[front_mask], s=25,
                        c=F.ravel()[front_mask], label="Pareto (mass, deflection, twist)")
        ax.plot(mass[best], values[best], "r*", ms=16, label=best_label)
        ax.axhline(limit, color="red", ls="--", label="limit")
        ax.axhspan(limit, max(1.1 * limit, 1.05 * values.max()), color="red", alpha=0.08)
        ax.set_xlabel("half-wing mass [kg]")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[0].legend()
    fig.colorbar(sc, ax=axes, label="front spar x/c of Pareto points")

    # ---- Figure 4: spanwise shape of the chosen design vs the corners ----
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    chosen = [(best, best_label), ((0, 0), "front min, rear min"),
              ((len(REAR) - 1, 0), "widest box"), ((0, len(FRONT) - 1), "narrowest box")]
    for (i, j), name in chosen:
        run = runs[i][j]
        label = f"{name} ({FRONT[j]:.2f}, {REAR[i]:.2f})"
        axes[0].plot(run["y"], run["v"], label=label)
        axes[1].plot(run["y"], run["twist"], label=label)
    for ax, label in zip(axes, ["deflection [m]", "twist [deg]"]):
        ax.set_xlabel("spanwise position y [m]")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    for ax, limit in zip(axes, [defl_lim, MAX_TWIST_DEG]):
        for sign in (1, -1):
            data = np.concatenate([line.get_ydata() for line in ax.lines[:len(chosen)]])
            if sign == 1 and data.max() > 0 or sign == -1 and data.min() < 0:
                ax.axhline(sign * limit, color="red", ls="--")
    axes[0].legend()

    # ---- Summary ----
    print(f"Deflection limit: {defl_lim:.3f} m, twist limit: {MAX_TWIST_DEG} deg")
    print(f"Feasible designs: {feasible.sum()} of {feasible.size}")
    for name, idx in [(best_label, best),
                      ("min deflection", np.unravel_index(np.argmin(defl), defl.shape)),
                      ("min twist", np.unravel_index(np.argmin(twist), twist.shape)),
                      ("min mass", np.unravel_index(np.argmin(mass), mass.shape))]:
        edge = F[idx] in (FRONT[0], FRONT[-1]) or R[idx] in (REAR[0], REAR[-1])
        print(f"{name:34s} front {F[idx]:.3f}  rear {R[idx]:.3f}  v {defl[idx]:.3f} m  "
              f"twist {twist[idx]:.2f} deg  mass {mass[idx]:.1f} kg"
              + ("  [on edge of sweep]" if edge else ""))

    plt.show()


if __name__ == "__main__":
    main()