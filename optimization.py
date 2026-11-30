"""Lightest wing box that meets the deflection and twist limits.

Optimises spar positions, stringer count, stringer area and wall thickness.
Needs spar_sweep.py in the same folder; limits are taken from there.
"""

import itertools

import numpy as np
import matplotlib.pyplot as plt

import spar_sweep as sw

# ------------- BOUNDS: SET FROM YOUR DESIGN RULES -------------
CHOICES = {
    "front":    np.round(np.arange(0.20, 0.401, 0.005), 3),   # x/c
    "rear":     np.round(np.arange(0.45, 0.751, 0.005), 3),   # x/c
    "n_top":    np.arange(3, 11),
    "n_bottom": np.arange(3, 11),
    "a_str":    np.arange(150, 901, 50) * 1e-6,               # root stringer area, m^2
}
T_VALUES = np.round(np.arange(1, 12.01, 0.1), 1) * 1e-3     # wall thickness, m
# --------------------------------------------------------------

NAMES = list(CHOICES)
SIZES = [len(CHOICES[n]) for n in NAMES]


class Problem:
    def __init__(self):
        y, _, self.bending, self.torque = sw.plotLoads()
        plt.close("all")
        self.y = np.asarray(y)
        self.defl_lim = sw.MAX_DEFL_FRACTION * 2 * self.y.max()
        self.runs, self.best_t = {}, {}

    def run(self, index, it):
        """Evaluate design `index` (one position per variable) at thickness number `it`."""
        key = (*index, it)
        if key not in self.runs:
            d = {n: CHOICES[n][i] for n, i in zip(NAMES, index)}
            sw.N_TOP, sw.N_BOTTOM = int(d["n_top"]), int(d["n_bottom"])
            sw.A_STR_ROOT, sw.thickness = float(d["a_str"]), float(T_VALUES[it])
            r = sw.evaluate(self.y, self.bending, self.torque, float(d["front"]), float(d["rear"]))
            r["util"] = max(r["defl_max"] / self.defl_lim, r["twist_max"] / sw.MAX_TWIST_DEG)
            self.runs[key] = r
        return self.runs[key]

    def thinnest(self, index):
        """Bisect for the thinnest allowed wall (stiffness rises with thickness).

        Returns (score, thickness number). Lower score is better: any allowed
        design beats any design that breaks a limit.
        """
        if index not in self.best_t:
            lo, hi = 0, len(T_VALUES) - 1
            if self.run(index, hi)["util"] > 1:
                self.best_t[index] = ((1, self.run(index, hi)["util"]), hi)
            else:
                while lo < hi:
                    mid = (lo + hi) // 2
                    if self.run(index, mid)["util"] <= 1:
                        hi = mid
                    else:
                        lo = mid + 1
                self.best_t[index] = ((0, self.run(index, hi)["mass"]), hi)
        return self.best_t[index]

    def search(self, start):
        """Pattern search: change one or two variables at a time while it helps."""
        current = start
        for step in (8, 4, 2, 1):
            improved = True
            while improved:
                improved = False
                moves = []
                for k in (1, 2):
                    for which in itertools.combinations(range(len(NAMES)), k):
                        for signs in itertools.product((-step, step), repeat=k):
                            new = list(current)
                            for w, s in zip(which, signs):
                                new[w] = int(np.clip(new[w] + s, 0, SIZES[w] - 1))
                            moves.append(tuple(new))
                candidate = min(moves, key=lambda m: self.thinnest(m)[0])
                if self.thinnest(candidate)[0] < self.thinnest(current)[0]:
                    current, improved = candidate, True
        return current


def main():
    sw.verify()
    problem = Problem()

    # check that thickness really reaches your functions
    mid = tuple(s // 2 for s in SIZES)
    thin, thick = problem.run(mid, 0), problem.run(mid, len(T_VALUES) - 1)
    if np.isclose(thin["mass"], thick["mass"]) or np.isclose(thin["twist_max"], thick["twist_max"]):
        raise RuntimeError("Changing thickness has no effect on mass or twist: check that "
                           "trap_elements and torsion_constant use their thickness argument.")

    # several starting points, to avoid ending in a local optimum
    rng = np.random.default_rng(0)
    starts = [mid] + [tuple(int(rng.integers(s)) for s in SIZES) for _ in range(1)]
    results = []
    for number, start in enumerate(starts, 1):
        results.append(problem.search(start))
        score, _ = problem.thinnest(results[-1])
        print(f"start {number}/{len(starts)}: " +
              (f"{score[1]:.1f} kg" if score[0] == 0 else "no allowed design"))

    best = min(results, key=lambda r: problem.thinnest(r)[0])
    score, it = problem.thinnest(best)
    if score[0]:
        raise RuntimeError("No design meets the limits. Widen the bounds or check the limits.")
    run = problem.run(best, it)
    values = {n: CHOICES[n][i] for n, i in zip(NAMES, best)}

    print("\n----- OPTIMUM -----")
    print(f"front spar      {values['front']:.3f} x/c")
    print(f"rear spar       {values['rear']:.3f} x/c")
    print(f"N_TOP           {values['n_top']}")
    print(f"N_BOTTOM        {values['n_bottom']}")
    print(f"A_STR_ROOT      {values['a_str'] * 1e6:.0f}e-6 m^2")
    print(f"thickness       {T_VALUES[it] * 1e3:.1f} mm")
    print(f"deflection      {run['defl_max']:.3f} m  (limit {problem.defl_lim:.3f})")
    print(f"twist           {run['twist_max']:.2f} deg (limit {sw.MAX_TWIST_DEG})")
    print(f"half-wing mass  {run['mass']:.1f} kg")
    for name, i, size in zip(NAMES, best, SIZES):
        if i in (0, size - 1):
            print(f"NOTE: {name} is at the end of its allowed range")
    if it == 0:
        print("NOTE: thickness is at its minimum")

    # ---- mass and required thickness when one variable is moved off the optimum ----
    fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
    labels = ["front spar x/c", "rear spar x/c", "stringers top", "stringers bottom",
              "root stringer area [mm^2]"]
    for k, (ax, name, label) in enumerate(zip(axes.flat, NAMES, labels)):
        x = CHOICES[name] * (1e6 if name == "a_str" else 1)
        mass, t_req = [], []
        for i in range(SIZES[k]):
            s, j = problem.thinnest(best[:k] + (i,) + best[k + 1:])
            mass.append(s[1] if s[0] == 0 else np.nan)
            t_req.append(T_VALUES[j] * 1e3 if s[0] == 0 else np.nan)
        ax.plot(x, mass, ".-")
        ax.plot(x[best[k]], run["mass"], "r*", ms=15)
        twin = ax.twinx()
        twin.step(x, t_req, where="mid", color="grey", alpha=0.6)
        twin.set_ylabel("required thickness [mm]", color="grey")
        ax.set_xlabel(label)
        ax.set_ylabel("mass [kg]", color="C0")

    # last panel: effect of the wall thickness itself
    ax = axes.flat[5]
    t_mm = T_VALUES * 1e3
    runs = [problem.run(best, j) for j in range(len(T_VALUES))]
    ax.plot(t_mm, [r["defl_max"] / problem.defl_lim for r in runs], label="deflection / limit")
    ax.plot(t_mm, [r["twist_max"] / sw.MAX_TWIST_DEG for r in runs], label="twist / limit")
    ax.axhline(1, color="red", ls="--")
    ax.axvline(t_mm[it], color="red", alpha=0.4, label=f"optimum {t_mm[it]:.1f} mm")
    ax.set_xlabel("wall thickness [mm]")
    ax.set_ylabel("limit usage [-]")
    ax.set_ylim(0, 2)
    ax.legend()
    fig.suptitle("Star = optimum. Each panel varies one variable; thickness is re-optimised")

    # ---- spar maps from spar_sweep.py, at the optimised stringers and thickness ----
    sw.N_TOP, sw.N_BOTTOM = int(values["n_top"]), int(values["n_bottom"])
    sw.A_STR_ROOT, sw.thickness = float(values["a_str"]), float(T_VALUES[it])
    sw.FRONT = np.union1d(sw.FRONT.round(3), values["front"])
    sw.REAR = np.union1d(sw.REAR.round(3), values["rear"])
    keep = plt.show
    plt.show = lambda *a, **k: None       # collect all figures, show them together
    real_close = plt.close
    plt.close = lambda *a, **k: None      # keep the sensitivity figure open
    try:
        sw.main()
    finally:
        plt.show, plt.close = keep, real_close
    plt.show()


if __name__ == "__main__":
    main()
