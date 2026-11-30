import numpy as np
from src.constants import ureg, RIVER, ECOLI

def compute_courant_numbers(dx, dt, river=RIVER):
    Ca = (river.U * dt / dx).to_base_units()
    Cd = (river.D * dt / dx**2).to_base_units()
    return Ca, Cd

Ca_q, Cd_q = compute_courant_numbers(dx, dt, river)
