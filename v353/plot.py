import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties.unumpy as unp


# functions
def linreg(x, a, b):
    return a * x + b


def Amp(w, a):
    return 1 / (unp.nominal_values(unp.sqrt(1 + w * w * a * a)))


# get data
t, U = np.genfromtxt("data/a.txt", unpack=True)
f, U_C, dU_C = np.genfromtxt("data/b.txt", unpack=True)
U_0 = 3.8

# scale data
t *= 0.5 * 1e-3

# create ufloats
U = unp.uarray(U, 0.2)
U = unp.log(U)
A = unp.uarray(U_C / U_0, dU_C / U_0)

# write data
data = np.array([t, unp.nominal_values(U), unp.std_devs(U)])
np.savetxt("data/a_.txt", np.column_stack(data), fmt="%.2f")

# linreg for tau
params = ucurve_fit(linreg, t, U)
t_plot = np.linspace(t[0], t[-1])
fig, ax = plt.subplots(layout="constrained")
ax.set(
    xlabel=r"$t \mathbin{/} \unit{\milli\second}$",
    ylabel=r"$\ln(\frac{U}{\unit{V}})$",
)
ax.plot(1e3 * t_plot, unp.nominal_values(linreg(t_plot, *params)), label="Fit")
ax.errorbar(
    1e3 * t, unp.nominal_values(U), yerr=unp.std_devs(U), fmt="x", label="Messwerte"
)
ax.legend()
fig.savefig("build/rc_linreg.pdf")
a = params[0]
b = params[1]
print(f"a = {a}")
print(f"b = {b}")
print(f"RC_a = {1/a}")

# fit for tau
params = ucurve_fit(Amp, f, A)
ax.clear()
f_plot = np.linspace(f[0], f[-1], 200)
ax.set(
    xlabel=r"$f \mathbin{/} \unit{\kilo\hertz}$",
    ylabel=r"$\frac{U_C}{U_0}$",
)
ax.set_yscale("log")
ax.plot(1e-3 * f_plot, unp.nominal_values(Amp(f_plot, *params)), label="Fit")
ax.errorbar(
    1e-3 * f, unp.nominal_values(A), yerr=unp.std_devs(A), fmt="x", label="Messwerte"
)
ax.legend()
fig.savefig("build/rc_fit.pdf")
print(f"RC_a = {params[0]}")
