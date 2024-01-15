import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties.unumpy as unp
import scipy.optimize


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
tau_1 = 1 / a

# fit for tau
params = ucurve_fit(Amp, f, A)
ax.clear()
f_plot = np.concatenate(
    (np.linspace(1, 100, 5000), np.linspace(100, f[-1] + 1e5, 7000))
)
ax.set(
    xlabel=r"$f \mathbin{/} \unit{\hertz}$",
    ylabel=r"$\frac{U_C}{U_0}$",
)
ax.set_xscale("log")
ax.plot(f_plot, unp.nominal_values(Amp(f_plot, *params)), label="Fit")
ax.errorbar(f, unp.nominal_values(A), yerr=unp.std_devs(A), fmt="x", label="Messwerte")
ax.legend()
fig.savefig("build/rc_fit.pdf")
print(f"RC_a = {params[0]}")


tau_2 = params[0]
f, a, b = np.genfromtxt("data/c.txt", unpack=True)
a *= 1e-3  # change to seconds from milli seconds
b *= 1e-3  # change to seconds from milli seconds
phi = [a[i] / b[i] * 2 * np.pi for i in range(len(a))]
tanPhi = np.tan(phi)
omega = 2 * np.pi * f


# Tau is -RC
def function(omega, tau):
    return np.arctan(omega * tau)


def phi_of_f(f, tau):
    return np.arctan(-2 * np.pi * f * tau)


def f_of_phi(phi, tau):
    return np.tan(phi) / (-2 * np.pi * tau)


# curvefit for tau
#params, _ = scipy.optimize.curve_fit(function, omega, phi)
params = ucurve_fit(function, omega, phi)
tau_3 = unp.nominal_values(-params[0])
print("params  ", params)

fig, ax = plt.subplots(layout="constrained")
ax.set(
    xlabel=r"$f \mathbin{/} \unit{\hertz}$",
    ylabel=r"$\varphi \mathbin{/} \text{rad}$",
    xlim=(1, f[-1] + 1e5),
)
x = np.concatenate((np.linspace(1, 100, 5000), np.linspace(100, f[-1] + 1e5, 7000)))
plt.xscale("log")
ax.errorbar(f, phi, fmt="x", label="Messwerte")
ax.plot(x, phi_of_f(x, unp.nominal_values(tau_1)), label="Theorie1")
ax.plot(x, phi_of_f(x, unp.nominal_values(tau_2)), label="Theorie2")
ax.plot(x, phi_of_f(x, tau_3), label="Theorie3")
y_ticks = [np.pi / 8, np.pi / 4, 3 * np.pi / 8, np.pi / 2]
y_ticklabels = [
    r"$\frac{\pi}{8}$",
    r"$\frac{\pi}{4}$",
    r"$\frac{3\cdot\pi}{8}$",
    r"$\frac{\pi}{2}$",
]
ax.set_yticks(y_ticks)
ax.set_yticklabels(y_ticklabels)
ax.legend(loc="upper left")
ax.grid()
fig.savefig("build/Phase.pdf")


fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
x = np.linspace(0, np.pi / 2, 200)
ax.errorbar(phi, unp.nominal_values(A), fmt="x", label="Messwerte")
ax.plot(
    x,
    Amp(2 * np.pi * f_of_phi(x, unp.nominal_values(tau_2)), unp.nominal_values(tau_2)),
    label="Theorie",
)
ax.set_rmax(1.1)
ax.set_rticks([0.2, 0.4, 0.6, 0.8, 1.0])
ax.grid(True)
ax.legend()
fig.savefig("build/Polar.pdf")

# print("phi:")
# for i in phi:
#    print(i)
