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


# Mittlere Weglänge
def p(T):
    return 5.5e7 * np.exp(-6876/T)

def w(p):
    return 0.0029/p

def Celcius_to_Kelvin(C):
    return C + 273.15

temperatures = Celcius_to_Kelvin(np.asarray([25.2, 150, 177, 186, 193]))  #hard coded the used temperatures
a = 1 #in centi meters

p = p(temperatures)
w = w(p)
print(f"Temperatur in Kelvin: {temperatures}")
print(f"mittlere Weglänge in cm: {w}")
print(f"p_sät in mbar: {p}")
print(f"Verhältnis a/w: {a/w}")

#x Skalen der Messungen 1 und 2
volts1 = np.asarray([0, 2, 4, 6, 8, 10])
Le1 = np.asarray([0, 44, 92, 142, 192, 245]) #Längeneinheiten zu den jeweils eingestellten volt
d_Le1 = Le1[1:] - Le1[:-1]
d_volts1 = volts1[1:] - volts1[:-1]
volt_per_Le1 = d_volts1 / d_Le1
print(f"Volt pro Längeneinheit: {volt_per_Le1} \n auf dem Intervall {volts1}")

volts2 = np.asarray([0, 1, 2, 3, 4, 5])
Le2 = np.asarray([0, 43, 90, 138, 186, 236])
d_Le2 = Le2[1:] - Le2[:-1]
d_volts2 = volts2[1:] - volts2[:-1]
volt_per_Le2 = d_volts2 / d_Le2
print(f"Volt pro Längeneinheit: {volt_per_Le2} \n auf dem Intervall {volts2}") 


x, y = np.genfromtxt("data/T1.txt", unpack=True)

result = x.copy()
for i in range(1,len(Le1)):
    for j in range(len(x)):
        if Le1[i - 1] - 0.01 <= x[j] < Le1[i] + 0.01:
            result[j] = volts1[i-1] + (result[j]-Le1[i-1]) * volt_per_Le1[i-1]
#Differentialer Strom
dI = y[:-1] - y[1:]
index = np.argmax(dI)
print(result, x)
print(f"Der differenzielle Strom ist maximal für U_A = {(result[index] + result[index+1])/2}")
print(d_Le1)

fig, ax = plt.subplots(1, 1, layout="constrained")
ax.plot((result[:-1] + result[1:])/2, dI, "x", label="Messdaten")
ax.set(
    xlabel=r"Bremsspannung $ U_\text{A} \mathbin{/} \unit{\volt}$",
    ylabel=r"$\increment I_\text{A} \mathbin{/} \text{LE}$",
)
ax.legend()
fig.savefig("build/dI1.pdf")



x, y = np.genfromtxt("data/T2.txt", unpack=True)

result = x.copy()
for i in range(1,len(Le2)):
    for j in range(len(x)):
        if Le2[i - 1] - 0.01 <= x[j] < Le2[i] + 0.01:
            result[j] = volts2[i-1] + (result[j]-Le2[i-1]) * volt_per_Le2[i-1]
#Differentialer Strom
dI = y[:-1] - y[1:]
index = np.argmax(dI)
print(result, x)
print(f"Der differenzielle Strom ist maximal für U_A = {(result[index] + result[index+1])/2}")
print(d_Le2)

fig, ax = plt.subplots(1, 1, layout="constrained")
ax.plot((result[:-1] + result[1:])/2, dI, "x", label="Messdaten")
ax.set(
    xlabel=r"Bremsspannung $ U_\text{A} \mathbin{/} \unit{\volt}$",
    ylabel=r"$\increment I_\text{A} \mathbin{/} \text{LE}$",
)
ax.legend()
fig.savefig("build/dI2.pdf")