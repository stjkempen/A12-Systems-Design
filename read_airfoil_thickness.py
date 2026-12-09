import os
from pathlib import Path
import numpy as np
from scipy.interpolate import interp1d

AIRFOIL_FILE = "NASA SC(2)-0612 AIRFOIL.dat"

def _find_airfoil_file():
    here = Path(__file__).resolve().parent
    # look next to this script, then in each parent folder (and everything below it)
    for base in [here, *here.parents[:3]]:
        for p in base.rglob("*"):
            if p.name.lower() == AIRFOIL_FILE.lower():
                return p
    raise FileNotFoundError(
        f"'{AIRFOIL_FILE}' not found under {here} or its parent folders. "
        "Copy it into the project folder."
    )

filepath = _find_airfoil_file()
print("airfoil file:", filepath)

data = np.genfromtxt(filepath, skip_header=1)

data = np.genfromtxt(filepath, skip_header=1)
x = data[:, 0]
y = data[:, 1]

# split upper and lower surface at the leading edge
le_index = np.argmin(x)

x_upper, y_upper = x[:le_index + 1], y[:le_index + 1]
x_lower, y_lower = x[le_index:], y[le_index:]

# sort so x is increasing for interpolation
idx = np.argsort(x_upper)
x_upper, y_upper = x_upper[idx], y_upper[idx]
idx = np.argsort(x_lower)
x_lower, y_lower = x_lower[idx], y_lower[idx]

f_upper = interp1d(x_upper, y_upper, kind="linear", bounds_error=False, fill_value="extrapolate")
f_lower = interp1d(x_lower, y_lower, kind="linear", bounds_error=False, fill_value="extrapolate")


def get_airfoil_thickness(target_xc):
    """Thickness-to-chord ratio at x/c = target_xc."""
    return f_upper(target_xc) - f_lower(target_xc)