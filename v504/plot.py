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