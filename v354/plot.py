import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from ucurve_fit import ucurve_fit
from uncertainties import ufloat as uf


# theory functions
def amplitude(t, A, B):
    return A * np.exp(-B * t)


# data
t, V = np.genfromtxt("data/a.txt", unpack=True)
L, dL, C, dC, R1, dR1, R2, dR2 = np.genfromtxt("data/geraet1.txt", unpack=True)

# errors
dt = 0.2 * 50 * 1e-6
dV = 0.2 * 5

# scale data
t *= 50 * 1e-6
V *= 5
L *= 1e-3
dL *= 1e-3
C *= 1e-9
dC *= 1e-9

# create ufloats
L = uf(L, dL)
C = uf(C, dC)
R1 = uf(R1, dR1)
R2 = uf(R2, dR2)

# get upper and lower curve
t_upper = t[0::2]
V_upper = V[0::2]
t_lower = t[1::2]
V_lower = V[1::2]

# t_upper = unp.uarray(t_upper, dt)
V_upper = unp.uarray(V_upper, dV)
# t_lower = unp.uarray(t_lower, dt)
V_lower = unp.uarray(V_lower, dV)

# curve fit
params_upper = ucurve_fit(amplitude, t_upper, V_upper)
params_lower = ucurve_fit(amplitude, t_lower, V_lower)

# plots
fig, ax = plt.subplots(layout="constrained")
t_plot = np.linspace(t[0], t[-1])
ax.errorbar(t * 1e6, V, xerr=dt * 1e6, yerr=dV, fmt=".", label="Messwerte")
ax.set(
    xlabel=r"$t \mathbin{/} \unit{\micro\second}$",
    ylabel=r"$U \mathbin{/} \unit{\volt}$",
    xlim=(0, 230),
    ylim=(-15, 15),
)
ax.plot(
    t * 1e6,
    amplitude(
        t, unp.nominal_values(params_upper[0]), unp.nominal_values(params_upper[1])
    ),
    label="Fit",
)
ax.plot(
    t * 1e6,
    amplitude(
        t, unp.nominal_values(params_lower[0]), unp.nominal_values(params_upper[1])
    ),
    label="Fit",
)
ax.legend()
ax.grid()
fig.savefig("build/a.pdf")

# write data
data = np.array([t * 1e6, V])
np.savetxt("data/a_2.txt", np.column_stack(data), fmt="%.2f")
print(f"Parameter A_upper = {params_upper[0]}")
print(f"Parameter B_upper = {params_upper[1]}")
print(f"Parameter A_lower = {params_lower[0]}")
print(f"Parameter B_lower = {params_lower[1]}")

A = np.mean([params_upper[0], -params_lower[0]])
B = np.mean([params_upper[1], params_lower[1]])
R = 2 * B * L
R_ap = 2 * unp.sqrt(L / C)

print(f"Parameter A = {A}")
print(f"Parameter B = {B}")
print(f"R = {R}")
print(f"R_ap = {R_ap}")
