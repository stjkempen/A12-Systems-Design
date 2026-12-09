from parameters import *
import matplotlib as plt
from root_interface import moments_from_elements as moments_of_inertia
from load_limit_check import stress_check as stresses

def MOS(applied_load):
    mos=tensile_strength_yield/applied_load
    return mos

print
