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


# known values
K = 1
pk = 1000

# data
T_, t_runter, t_hoch, pfl = np.genfromtxt("data/temperatur.txt", unpack=True)
dt, dT, dd = np.genfromtxt("data/messunsicherheiten.txt", unpack=True)
pfl *= 1e3
i = [2 * i for i in range(int(len(pfl) / 2))]
pfl = pfl[i]
l = int(len(T_) / 2)
T = unp.uarray([T_[2 * i] for i in range(l)], dT)  # temperatures
T = T + 273.5
T_1 = np.array(1 / unp.nominal_values(T) * 1e3)
t = unp.uarray(np.zeros(l), np.zeros(l))
for i in range(l):
    h = [t_runter[i], t_runter[i + 1], t_hoch[i], t_hoch[i + 1]]
    t[i] = u.ufloat(np.mean(h), np.std(h) + dt)  # falltime with error

# calculate data
viscoity = eta(K, pk, pfl, t)
ln_v = unp.log(viscoity)

# write data
data = np.array(
    [
        unp.nominal_values(T),
        T_1,
        pfl * 1e-3,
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
params = ucurve_fit(ln_eta, np.flip(T_1), ln_v)
A = unp.exp(params[0])
print("Parameter b =", params[0])
print("Parameter m =", params[1])
print("Parameter A =", A)
print("Parameter B =", params[1])

# plot
fig, ax = plt.subplots(layout="constrained")
x = np.linspace(T_1[-1], T_1[0])
ax.plot(x, unp.nominal_values(ln_eta(x, *params)), label="Regressionsgerade")
ax.errorbar(
    np.flip(T_1),
    unp.nominal_values(ln_v),
    yerr=unp.std_devs(ln_v),
    fmt="x",
    label="Messwerte",
)
ax.set(
    xlabel=r"$\frac{1}{T} \mathbin{/} (\unit{\milli\kelvin})^{-1}$",
    ylabel=r"$\ln\left(\frac{\eta}{\unit{\pascal\second}}\right)$",
)
ax.legend()
ax.set_xticks(np.arange(3.05, 3.35, 0.05))
ax.grid()
fig.savefig("figures/linreg.pdf")
