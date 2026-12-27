"""python file with main calculations"""
import numpy as np
import matplotlib
matplotlib.use("TkAgg")  # needed so the Tk menu and the plots share one event loop
import matplotlib.pyplot as plt
import tkinter as tk
from tkinter import ttk
from WP4_1.loading_calc import plotLoads
from root_interface import trap_elements, skin_stringers, moments_from_elements, torsion_constant, centroid_from_elements
from WP4_2.ODE_solver import deflection, plot_deflection, verify
from parameters import thickness as t
from parameters import *
import pandas as pd
from root_interface import chord
from read_airfoil_thickness import get_airfoil_thickness
from load_limit_check import stress_check, plot_stress, plot_MOS

# from vn diagram, i think this is most critical load case and thus leading in design?
# sea level
V_d = 159
n = 2.54
y = np.linspace(0.0, b / 2.0, n_of_spanwise_pos)

# param
pos_frontspar = 0.15  # fraction of chord from LE
pos_rearspar = 0.60   # fraction of chord from LE
t = 9e-3              # thickness of thin trapezoid in m at the root (slopes towards the tip)
n_top = 11            # number of stringers equally spaced at top
n_bottom = 11         # number of stringers equally spaced at bottom edge of trapezoid
A_root = 700e-6       # point area per stringer

# --- section related to WP4.2: cross-section geometry ---
trap = trap_elements(y, pos_frontspar=pos_frontspar, pos_rearspar=pos_rearspar, thickness=t)
string = skin_stringers(y, pos_frontspar=pos_frontspar, pos_rearspar=pos_rearspar,
                        n_top=n_top, n_bottom=n_bottom, A_str_root=A_root)
elements = trap + string
centroid = centroid_from_elements(*elements)
x_centroid = centroid[0]
z_centroid = centroid[1]
_, Ix, Iy, Ixy = moments_from_elements(*elements)
J_t = torsion_constant(y, pos_frontspar=pos_frontspar, pos_rearspar=pos_rearspar, thickness=t)

print("I_xx: ", Ix)
print("I_yy: ", Iy)
print("I_xy: ", Ixy)


# ------------------------------------------------------------------
# Lazy, cached heavy computations (only run when a plot needs them)
# ------------------------------------------------------------------
_cache = {}


def _call_plotLoads(keep_figures):
    """Run plotLoads; optionally close the figures it creates and block any internal plt.show()."""
    before = set(plt.get_fignums())
    real_show = plt.show
    plt.show = lambda *a, **k: None
    try:
        out = plotLoads(n=n, V=V_d, x_centroid=x_centroid)
    finally:
        plt.show = real_show
    if not keep_figures:
        for num in set(plt.get_fignums()) - before:
            plt.close(num)
    return out


def get_loads():
    if "loads" not in _cache:
        _cache["loads"] = _call_plotLoads(keep_figures=False)   # numbers only, no windows
    return _cache["loads"]


def get_deflection():
    if "defl" not in _cache:
        _, shear, bending, torque = get_loads()
        # note: solver uses v'' = -M/(EI); flip the sign of `bending` here if needed
        _cache["defl"] = deflection(y, bending, torque, Ix, J_t)
    return _cache["defl"]


def get_stress():
    if "stress" not in _cache:
        _, shear, bending, torque = get_loads()
        _cache["stress"] = stress_check(y, bending, torque, shear, elements,
                                        pos_frontspar, pos_rearspar, t)
    return _cache["stress"]


# ------------------------------------------------------------------
# Individual plot functions
# ------------------------------------------------------------------
def _single_plot(data, color, title, ylabel):
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.plot(y, data, color=color, linewidth=2)
    ax.set_title(title)
    ax.set_xlabel(r"Spanwise position $y$ [m]")
    ax.set_ylabel(ylabel)
    ax.grid(True, linestyle="--", alpha=0.6)
    ax.set_xlim(0, 14)
    fig.tight_layout()


def plot_MOS_graph():
    plot_MOS(get_stress(), x_range=(0, 10.5))


def plot_Ixx():
    _single_plot(Ix, "tab:blue", r"Area Moment of Inertia $I_{xx}$ along Span", r"$I_{xx}$ [$\mathrm{m}^4$]")


def plot_Iyy():
    _single_plot(Iy, "tab:orange", r"Area Moment of Inertia $I_{yy}$ along Span", r"$I_{yy}$ [$\mathrm{m}^4$]")


def plot_Ixy():
    _single_plot(Ixy, "tab:green", r"Area Moment of Inertia $I_{xy}$ along Span", r"$I_{xy}$ [$\mathrm{m}^4$]")


def plot_all_inertias():
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.5), sharex=True)
    items = [(Ix, "tab:blue", "xx"), (Iy, "tab:orange", "yy"), (Ixy, "tab:green", "xy")]
    for ax, (data, color, sub) in zip(axes, items):
        ax.plot(y, data, color=color, linewidth=2)
        ax.set_title(rf"Area Moment of Inertia $I_{{{sub}}}$ along Span")
        ax.set_xlabel(r"Spanwise position $y$ [m]")
        ax.set_ylabel(rf"$I_{{{sub}}}$ [$\mathrm{{m}}^4$]")
        ax.grid(True, linestyle="--", alpha=0.6)
    fig.tight_layout()


def plot_loads_diagrams():
    _call_plotLoads(keep_figures=True)     # plotLoads draws its own figures


def plot_deflection_graphs():
    plot_deflection(get_deflection())


def plot_stress_graphs():
    plot_stress(get_stress())


# ------------------------------------------------------------------
# Registry: label -> function. Add new plots here.
# ------------------------------------------------------------------
PLOTS = {
    "I_xx along span":                 plot_Ixx,
    "I_yy along span":                 plot_Iyy,
    "I_xy along span":                 plot_Ixy,
    "I_xx, I_yy, I_xy (combined)":     plot_all_inertias,
    "Wing Loads (shear, bending, torque)":  plot_loads_diagrams,
    "Deflection / twist":              plot_deflection_graphs,
    "Stress check":                    plot_stress_graphs,
    "Stress check":                    plot_stress_graphs,
    "Margin of safety (Tensile) (MOS_T)":          plot_MOS_graph,

}


# ------------------------------------------------------------------
# Selection interface
# ------------------------------------------------------------------
def launch_menu():
    root = tk.Tk()
    root.title("Select plots")
    root.geometry("340x400")
    root.configure(bg="#ffffff")

    style = ttk.Style()
    style.theme_use("clam")
    style.configure("TFrame", background="#ffffff")
    style.configure("TLabel", background="#ffffff", foreground="#FF0000")
    style.configure("TCheckbutton", background="#ffffff", foreground="black")
    style.map("TCheckbutton", background=[("active", "#bbbbbc")])

    ttk.Label(root, text="Choose the plots to display:",
              font=("TkDefaultFont", 11, "bold")).pack(pady=(12, 6))

    frame = ttk.Frame(root)
    frame.pack(fill="both", expand=True, padx=15)

    vars_ = {}
    for label in PLOTS:
        v = tk.BooleanVar(value=False)
        ttk.Checkbutton(frame, text=label, variable=v).pack(anchor="w", pady=2)
        vars_[label] = v

    def set_all(value):
        for v in vars_.values():
            v.set(value)

    def show_selected():
        selected = [lbl for lbl, v in vars_.items() if v.get()]
        if not selected:
            return
        for lbl in selected:
            try:
                PLOTS[lbl]()
            except Exception:
                print(f"Could not create '{lbl}':")
        plt.show(block=False)

    def close_all_figs():
        plt.close("all")

    btns = ttk.Frame(root)
    btns.pack(pady=10)
    ttk.Button(btns, text="Select all", command=lambda: set_all(True)).grid(row=0, column=0, padx=4)
    ttk.Button(btns, text="Clear", command=lambda: set_all(False)).grid(row=0, column=1, padx=4)
    ttk.Button(btns, text="Close figures", command=close_all_figs).grid(row=0, column=2, padx=4)

    # the funky button: must come AFTER show_selected is defined, and inside launch_menu
    show_btn = tk.Button(
        root, text="Show selected", command=show_selected,
        bg="#ff1744", fg="white",
        activebackground="#00e5ff", activeforeground="black",
        font=("Segoe UI", 12, "bold"),
        relief="raised", bd=4, cursor="hand2",
    )
    show_btn.pack(pady=(0, 12), ipadx=14, ipady=4)
    show_btn.bind("<Enter>", lambda e: show_btn.config(bg="#9c1c13", fg="white"))
    show_btn.bind("<Leave>", lambda e: show_btn.config(bg="#d9291c", fg="white"))

    root.mainloop()


if __name__ == "__main__":
    launch_menu()
