import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from ucurve_fit import ucurve_fit


# theory
def lin(x, m, b):
    return m * x + b


# get wavelenghts
violett, green, yellow, red, blue = np.genfromtxt("data/lambda.txt")

######### a #########

# data
U, I, dI = np.genfromtxt("data/a.txt", unpack=True)
U_linreg = np.array(U[0:21])
I_linreg = unp.uarray(np.sqrt(I[0:21]), np.sqrt(dI[0:21]))
a = [(u, i) for u, i in zip(U, I)]

# linreg
params = ucurve_fit(lin, U_linreg, I_linreg)
U_plot = np.linspace(-1.2, 0)
print(f"m = {params[0]}")
print(f"b = {params[1]}")

# plot data
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(U, I, yerr=dI, fmt=".", label="Messwerte")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$I \mathbin{/} \unit{\nano\ampere}$",
)
ax.legend()
fig.savefig("build/a1.pdf")

ax.clear()
ax.errorbar(
    U_linreg,
    unp.nominal_values(I_linreg),
    yerr=unp.std_devs(I_linreg),
    fmt="x",
    label="Messwerte",
)
ax.plot(U_plot, lin(U_plot, *unp.nominal_values(params)), label="Fit")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$\sqrt{I} \mathbin{/} \sqrt{\unit{\nano\ampere}}$",
)
ax.legend()
fig.savefig("build/a2.pdf")

######### b #########

# data
U, dU, I, dI = np.genfromtxt("data/b.txt", unpack=True)
b = [(u, i) for u, i in zip(U, I)]

# plot data
ax.clear()
ax.errorbar(U, I, yerr=dI, fmt=".", label="Messwerte")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$I \mathbin{/} \unit{\nano\ampere}$",
)
ax.legend()
fig.savefig("build/b.pdf")

ratio = []
u = []
for A in a:
    for B in b:
        if A[0] == B[0]:
            ratio.append(A[1] / B[1])
            u.append(A[0])
data = np.array([u, ratio])
np.savetxt("data/ratio.txt", np.column_stack(data), fmt="%2.2f")
