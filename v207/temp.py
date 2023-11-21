import numpy as np
import uncertainties as u
import uncertainties.unumpy as unp
import matplotlib.pyplot as plt

# data
T_, t_runter, t_hoch = np.genfromtxt("data/temperatur.txt", unpack=True)
l = int(len(T_) / 2)
T = np.array([T_[2 * i] for i in range(l)])  # temperatures
t = unp.uarray(np.zeros(l), np.zeros(l))
for i in range(l):
    h = [t_runter[i], t_runter[i + 1], t_hoch[i], t_hoch[i + 1]]
    t[i] = u.ufloat(np.mean(h), np.std(h))  # falltime with error
data = np.array([T, unp.nominal_values(t), unp.std_devs(t)])

# save temperatures and falltime
np.savetxt("data/temp.txt", np.column_stack(data))
