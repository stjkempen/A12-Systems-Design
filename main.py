""""python file with main calculations"""
import numpy as np
from WP4_1.loading_calc import plotLoads
from WP4_2.root_interface import trap_elements, skin_stringers,moments_from_elements, torsion_constant , centroid_from_elements
from WP4_2.ODE_solver import deflection, plot_deflection, verify
from WP4_2.load_limit_check import stress_check, plot_stress
from parameters import thickness as t
from parameters import *

# from vn diagram, i think this is most critical load case and thus leading in design?
#sea level
V_d=159
n=2.54

#param
pos_frontspar=0.15 # fraction of chord from LE
pos_rearspar=0.60 #fraction of chord from LE
t=9e-3 # thickness of thin trapezoid in m inputted at the root (this slopes with moving towards the tip)
n_top= 11 # number of stringer equally space at top 
n_bottom=11 # number of stringer equally spaced at bottem edge of trapezoid
A_root=700e-6 # point area per stringer, the type of string is not relevanant and its local contribution can be ignored


"""#param
pos_frontspar=0.2 # fraction of chord from LE
pos_rearspar=0.65 #fraction of chord from LE
t=7e-3 # thickness of thin trapezoid in m inputted at the root (this slopes with moving towards the tip)
n_top=10 # number of stringer equally space at top 
n_bottom=10 # number of stringer equally spaced at bottem edge of trapezoid
A_root=600e-6 # point area per stringer, the type of string is not relevanant and its local contribution can be ignored

"""

"""pos_frontspar = 0.20   # fraction of chord from LE
pos_rearspar  = 0.65   # fraction of chord from LE
t        = 5e-3        # m at root, tapering with chord toward the tip
n_top    = 10          # stringers, equally spaced
n_bottom = 10
A_root   = 450e-6      # m^2 per stringer"""

# --- section related to WP4.1 ---"""
y, shear, bending, torque = plotLoads(n=n,V=V_d) #hard-coded parameter n, check what value of n you guys want

# --- section related to WP4.2 ---

# - defening the geometry of the wing cross-section -


trap=trap_elements(y,pos_frontspar=pos_frontspar, pos_rearspar=pos_rearspar,thickness=t)
string=skin_stringers(y,pos_frontspar=pos_frontspar,pos_rearspar=pos_rearspar,n_top=n_top,n_bottom=n_bottom,A_str_root=A_root)
elements=trap+string
centroid = centroid_from_elements(*elements) 
x_centroid = centroid[0] 
z_centroid = centroid[1]
_,Ix, Iy=moments_from_elements(*elements)
J_t=torsion_constant(y,pos_frontspar=pos_frontspar,pos_rearspar=pos_rearspar,thickness=t)

y_loads, shear, bending, torque = plotLoads( n=n, V=V_d ,x_centroid=x_centroid)
# - ODE solver -
# the solver uses v'' = -M/(EI), i.e. upward lift must give a negative moment;
# plotLoads returns bending positive for upward lift, so flip the sign here
results=deflection(y, bending,torque,Ix,J_t)
plot_deflection(results)

# - stress check -
stress = stress_check(y, bending, torque, shear, elements,
                      pos_frontspar, pos_rearspar, t)
plot_stress(stress)