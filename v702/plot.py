import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
#from ucurve_fit import ucurve_fit

####            Vanadium Auswertung             ####
#data
N = np.genfromtxt("data/vanadium.txt", unpack=True)
dN = np.sqrt(N)
N = unp.uarray(N, dN)
dT, measurment_Count = 30, 30 #30 meassurements with time Intervall 30s
time_stamps = np.arange(dT, (dT * measurment_Count + 1), dT)

fig, ax = plt.subplots(1, 1, layout="constrained")
ax.errorbar(time_stamps, unp.nominal_values(N), yerr=unp.std_devs(N))
fig.savefig("build/vanadium.pdf")


####            Rhodium Auswertung             ####
N = np.genfromtxt("data/rhodium.txt", unpack=True)
dN = np.sqrt(N)
N = unp.uarray(N, dN)
dT, measurment_Count = 20, 37 #36 meassurements with time Intervall 20s
time_stamps = np.arange(dT, (dT * measurment_Count + 1), dT)

fig, ax = plt.subplots(1, 1, layout="constrained")
ax.plot(time_stamps, unp.nominal_values(N))
fig.savefig("build/rhodium.pdf")