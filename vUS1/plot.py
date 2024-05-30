import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from ucurve_fit import ucurve_fit


# theory functions
def linreg(x, a, b):
    return a * x + b


def decibel(x, db):
    return x * 10 ** (-db / 20)


def exponetial(x, c, a):
    return c * np.exp(-a * x)


# sound velocity
filenames = ["data/schall" + str(i) + ".txt" for i in range(1, 3)]

for i, file in enumerate(filenames):
    i += 1
    h, t = np.genfromtxt(file, unpack=True)
    t /= 2
    params = ucurve_fit(linreg, t, h)
    print(f"a{i} = {params[0] * 1e3}", f"b{i} = {params[1]}")

    fig, ax = plt.subplots(layout="constrained")
    t_plot = np.linspace(t[0], t[-1])
    ax.plot(t_plot, linreg(t_plot, *unp.nominal_values(params)), label="Fit")
    ax.plot(t, h, "x", label="Messwerte")
    ax.set(
        xlabel=r"$T \mathbin{/} \unit{\micro\second}$",
        ylabel=r"$h \mathbin{/} \unit{\milli\meter}$",
    )
    ax.legend()
    fig.savefig("build/schall" + str(i) + ".pdf")

# absorption
filenames = ["data/absorption" + str(i) + ".txt" for i in range(1, 3)]

for i, file in enumerate(filenames):
    i += 1
    h, a1, a2, db = np.genfromtxt(file, unpack=True)
    h *= 2
    h_plot = np.linspace(h[0], h[-1])
    a2[db == 1] = decibel(a2[db == 1], 30)
    ratio = (a2 / a1) ** 2
    params = ucurve_fit(exponetial, h, ratio, p0=[1, 1e-3])
    print(f"c{i} = {params[0]}", f"a{i} = {params[1] * 1e3}")

    fig, ax = plt.subplots(layout="constrained")
    ax.plot(h_plot, exponetial(h_plot, *unp.nominal_values(params)), label="Fit")
    ax.plot(h, ratio, "x", label="Messwerte")
    ax.set(
        xlabel=r"$\chi \mathbin{/} \unit{\milli\meter}$",
        ylabel=r"$\left(\frac{A_2}{A_1} \right)^2$",
    )
    ax.legend()
    fig.savefig("build/absoption" + str(i) + ".pdf")
