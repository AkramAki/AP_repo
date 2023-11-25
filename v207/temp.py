import numpy as np
import uncertainties as u
import uncertainties.unumpy as unp
import matplotlib.pyplot as plt
from ucurve_fit import ucurve_fit


# theory formula
def ln_eta(T_1, A, B):
    return A + B * T_1


def eta(K, pk, pfl, t):
    return K * (pk - pfl) * t


def e_eta(T, A, B):
    return A * np.exp(B / T)


# known values
K = u.ufloat(0.0238, 0.0013)  # apparatekonstante
pk = u.ufloat(2.41, 0.05)  # density ball
d = 15.9417  # diameter of the fallingpipe

# data
T_, t_runter, t_hoch, pfl = np.genfromtxt("data/temperatur.txt", unpack=True)
dt, dd = np.genfromtxt("data/messunsicherheiten.txt", unpack=True)
v_theory = np.genfromtxt("data/theorie.txt", unpack=True)
i = [2 * i for i in range(int(len(pfl) / 2))]
pfl = pfl[i]
l = int(len(T_) / 2)
T = np.array([T_[2 * i] for i in range(l)])  # temperatures
T = T + 273.5  # calculate T in kelvin
T_1 = np.array(1 / T)
t = unp.uarray(np.zeros(l), np.zeros(l))
for i in range(l):
    h = [t_runter[2 * i], t_runter[2 * i + 1], t_hoch[2 * i], t_hoch[2 * i + 1]]
    t[i] = u.ufloat(np.mean(h), np.std(h) + dt)  # falltime with error

# calculate data
viscoity = eta(K, pk, pfl, t)
print("Viscosity is ", viscoity[-1], "    For T = ", T[-1] - 273.5)
ln_v = unp.log(viscoity * 1e-3)

# write data
data = np.array(
    [
        T,
        T_1 * 1e3,
        pfl,
        unp.nominal_values(t),
        unp.std_devs(t),
        unp.nominal_values(viscoity),
        unp.std_devs(viscoity),
        unp.nominal_values(ln_v),
        unp.std_devs(ln_v),
    ]
)
np.savetxt("data/temp.txt", np.column_stack(data), fmt="%.3f")

# linear regression
params = ucurve_fit(ln_eta, np.flip(T_1), np.flip(ln_v))
A = unp.exp(params[0])
B = params[1]
print("Parameter b =", params[0])
print("Parameter m =", params[1])
print("Parameter A =", A)
print("Parameter B =", params[1])

# plot linreg
fig, ax = plt.subplots(layout="constrained")
x = np.linspace(T_1[-1], T_1[0])
ax.plot(x, unp.nominal_values(ln_eta(x, *params)), label="Regressionsgerade")
ax.errorbar(
    np.flip(T_1),
    unp.nominal_values(np.flip(ln_v)),
    yerr=unp.std_devs(np.flip(ln_v)),
    fmt="x",
    label="Messwerte",
)
ax.set(
    xlabel=r"$\frac{1}{T} \mathbin{/} \unit{\kelvin}^{-1}$",
    ylabel=r"$\ln\left(\frac{\eta}{\unit{\pascal\second}}\right)$",
)
ax.legend()
ax.set_xticks(np.arange(0.00305, 0.0034, 0.00005))
ax.grid()
fig.savefig("build/linreg.pdf")

# plot linreg
fig2, ax2 = plt.subplots(layout="constrained")
ax2.plot(T, v_theory, "x", label="Theoriewerte")
ax2.errorbar(
    T,
    unp.nominal_values(viscoity),
    yerr=unp.std_devs(viscoity),
    fmt="x",
    label="Messwerte",
)
ax2.set(
    xlabel=r"$T \mathbin{/} \unit{\kelvin}$",
    ylabel=r"$ \eta \mathbin{/} \unit{\milli\pascal\second}$",
)
ax2.grid()
ax2.legend()
ax2.set_xticks(T)
fig2.savefig("build/viskos.pdf")
