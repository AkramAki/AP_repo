import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties.unumpy as unp


# theory functions
def lagmuir(x, c, e):
    return c * x**e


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
