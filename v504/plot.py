import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties.unumpy as unp
import scipy.constants as const


# theory functions
def lagmuir(x, c, e):
    return c * x**e

def lin(x, m, b):
    return m * x + b


# kennlinienschar
filenames = ["data/kennlinie" + str(i) + ".txt" for i in range(1, 5)]
du_heiz = 0.5
di_heiz = 0.1
du_1 = 1
di_1 = 0.001

for j, file in enumerate(filenames):
    u, i = np.genfromtxt(file, unpack=True)
    fig, ax = plt.subplots(layout="constrained")
    ax.errorbar(u, i, yerr=di_1, fmt=".", label=f"Kennlinie {j+1}")
    ax.set(
        xlabel=r"$U_{\text{S}} \mathbin{/} \unit{\volt}$",
        ylabel=r"$I_{\text{A}} \mathbin{/} \unit{\milli\ampere}$",
    )
    ax.legend()
    fig.savefig("build/kennlinie" + str(j + 1) + ".pdf")

# kennlinie 5
u, i = np.genfromtxt("data/kennlinie5.txt", unpack=True)
cut = 13
params = ucurve_fit(lagmuir, u[:cut], i[:cut])
print(f"c = {params[0]}", f"e = {params[1]}", f"de = {(1.5-params[1])/1.5}")
u_plot = np.linspace(u[0], u[cut])

fig, ax = plt.subplots(layout="constrained")
ax.errorbar(u, i, yerr=di_1, fmt=".", label=f"Kennlinie 5")
ax.plot(u_plot, unp.nominal_values(lagmuir(u_plot, *params)), label="Fit")
ax.set(
    xlabel=r"$U_{\text{S}} \mathbin{/} \unit{\volt}$",
    ylabel=r"$I_{\text{A}} \mathbin{/} \unit{\milli\ampere}$",
)
ax.legend()
fig.savefig("build/kennlinie5.pdf")

####        Anlauf        ####
U, I = np.genfromtxt("data/anlauf.txt", unpack=True)
fig, ax = plt.subplots(1, 1, layout="constrained")
ax.plot(U, I)
fig.savefig("build/anlauf.pdf")
ln_I = np.log(I)
params = ucurve_fit(lin, U, ln_I)
print(f"Steigung = {params[0]}", f"y-Achsenabschnitt = {params[1]}")
temperatur = const.elementary_charge / (np.abs(params[0]) * const.Boltzmann)
print(f"Temperatur = {temperatur}")

I_heiz = np.asarray([2, 2.1, 2.2, 2.3, 2.4])
U_heiz = [4, 5, 5, 5, 6]
U_heiz = unp.uarray(U_heiz, 5 * [1])
N_wl = unp.uarray(0.95, 0.05)
sigma = 5.7e-12
f = 0.32
eta = 0.28
T_pow4 = (I_heiz * U_heiz - N_wl) / (eta * sigma)
T = T_pow4 ** (1/4)
print(f"Energiebilanz Temperaturen = {T}")

I_s = [0.059, 0.137, 0.323, 0.613, 0.987]
I_s = unp.uarray(I_s, 5*[0.001])

numerator = I_s * const.Planck**3
denominator = 4 * np.pi * const.elementary_charge * const.electron_mass * const.Boltzmann**2 * T**2 * f
A = -const.Boltzmann * T * unp.log(numerator / denominator)/const.elementary_charge
A = np.mean(A)
print(f"Austrittsarbeit Wolfram = {A}")
A_wolfram = 4.54
print(f"Relative Abweichung = {(A_wolfram - A)/A_wolfram}")