import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
import scipy.constants as const

# data
u1_rot, u1_schwarz = np.genfromtxt("data/u1.txt", unpack=True)

# calculate u1
U1_rot = np.mean(np.diff(u1_rot))
U1_schwarz = np.mean(np.diff(u1_schwarz))
dU1_schwarz = np.std(np.diff(u1_schwarz)) * (1 / np.sqrt(len(np.diff(u1_schwarz))))

print(f"U1 = {U1_rot}")
print(f"U1 = {U1_schwarz} +/- {dU1_schwarz}")
print(
    f"lambda = {const.h * const.speed_of_light / (ufloat(U1_schwarz,dU1_schwarz) * const.elementary_charge)}"
)
print(f"K = {u1_schwarz[0]-ufloat(U1_schwarz,dU1_schwarz)}")
np.savetxt("data/du1.txt", np.column_stack([np.diff(u1_schwarz)]), fmt="%.2f")
