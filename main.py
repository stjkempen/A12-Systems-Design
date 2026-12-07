""""python file with main calculations"""
import numpy as np
from WP4_1.loading_calc import plotLoads
from WP4_2.root_interface import trap_elements, skin_stringers,moments_from_elements, torsion_constant , centroid_from_elements
from WP4_2.ODE_solver import deflection, plot_deflection, verify
from parameters import thickness as t
from parameters import *

# from vn diagram, i think this is most critical load case and thus leading in design?
#sea level
V_d=159
n=2.54

y = np.linspace( 0.0, b / 2.0, n_of_spanwise_pos )
# --- section related to WP4.1 ---
#y, shear, bending, torque = plotLoads(n=n,V=V_d) #hard-coded parameter n, check what value of n you guys want

# --- section related to WP4.2 ---

# - defening the geometry of the wing cross-section -


trap=trap_elements(y,pos_frontspar=pos_frontspar, pos_rearspar=pos_rearspar,thickness=t)
string=skin_stringers(y,pos_frontspar=pos_frontspar,pos_rearspar=pos_rearspar,n_top=5,n_bottom=4,A_str_root=450e-6)
elements=trap+string
centroid = centroid_from_elements(*elements) 
x_centroid = centroid[0] 
z_centroid = centroid[1]
_,Ix, Iy=moments_from_elements(*elements)
J_t=torsion_constant(y,pos_frontspar=pos_frontspar,pos_rearspar=pos_rearspar,thickness=thickness)

y_loads, shear, bending, torque = plotLoads( n=n, V=V_d ,x_centroid=x_centroid)
# - ODE solver -
# the solver uses v'' = -M/(EI), i.e. upward lift must give a negative moment;
# plotLoads returns bending positive for upward lift, so flip the sign here
results=deflection(y, bending,torque,Ix,J_t)
plot_deflection(results)


# --- plotting of results ---


"""plt.plot(y,J_t)
plt.plot(y,Ix)
plt.plot(y,Iy)

plt.show()

#--- clipping of area ---
plt.plot(y,string[0]["area"])
plt.show()"""