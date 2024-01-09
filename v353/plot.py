import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties.unumpy as unp


# functions
def linreg(x, a, b):
    return a * x + b


# get data
t, U = np.genfromtxt("data/a.txt", unpack=True)

# scale data
t *= 0.5 * 1e-3

# create ufloats
U = unp.uarray(U, 0.2)
U = unp.log(U)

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
print(f"RC = {1/a}")

#
