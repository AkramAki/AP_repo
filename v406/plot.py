import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
from ucurve_fit import ucurve_fit

# sizes
l = 635 * 1e-9
L = 98.4 * 1e-2


# theory functions
def single_slit(x, a, b):
    return a * b**2 * np.sinc(np.pi * b * np.sin(x / L) / l) ** 2


def single_slit2(x, a, b):
    phi = x / L
    return (
        a * (l / (np.pi * np.sin(phi))) ** 2 * np.sin(np.pi * b * np.sin(phi) / l) ** 2
    )


def single_slit3(x, a, b):
    phi = x / L
    return (
        a
        * b**2
        * (l / (b * np.pi * np.sin(phi))) ** 2
        * np.sin(np.pi * b * np.sin(phi) / l) ** 2
    )


def double_slit(x, a, s, b):
    phi = x / L
    return (
        a
        * np.cos(np.pi * s * np.sin(phi) / l) ** 2
        * (l / (b * np.pi * np.sin(phi))) ** 2
        * np.sin(np.pi * b * np.sin(phi) / l) ** 2
    )


# evaluation
filenames = [f"data/spalt{i}.txt" for i in range(1, 4)]
functions = [single_slit2, single_slit2, double_slit]
# p0 = [[1e-5, 1e-5], [1e-5, 4e-5]]
p0 = [[10, 7.5e-5], [100, 1.5e-4], [10, 4.1 * 1e-4, 1e-4]]

for j, file in enumerate(filenames):
    x, i, di = np.genfromtxt(file, unpack=True)
    index_max = np.where(i == np.max(i))
    x = x - x[index_max]
    mask = x != 0
    x = x[mask]
    x *= 1e-3

    i = unp.uarray(i, di)
    i = i[mask]
    i *= 1e-9
    params = ucurve_fit(functions[j], x, i, p0=p0[j])
    print(f"a{j+1} = {params[0]}", f"b{j+1} = {params[1] * 1e3}")

    fig, ax = plt.subplots(layout="constrained")
    x_plot = np.linspace(x[0], x[-1], 1000)

    ax.plot(
        x_plot * 1e3,
        functions[j](x_plot, *unp.nominal_values(params)) * 1e9,
        label="Fit",
    )
    ax.errorbar(
        x * 1e3,
        unp.nominal_values(i) * 1e9,
        yerr=unp.std_devs(i) * 1e9,
        fmt=".",
        label="Messwerte",
    )
    ax.set(
        xlabel=r"$x-x_{\text{max}} \mathbin{/} \unit{\milli\meter} $",
        ylabel=r"$I \mathbin{/} \unit{\nano\ampere}$",
    )
    ax.legend()
    fig.savefig(f"build/spalt{j+1}.pdf")

berechneteWerte = unp.uarray([0.0779, 0.1528, 0.1045, 0.5007], [0.0004, 0.0006, 0.0011, 0.0016])
referenzWerte = np.asarray([0.075, 0.15, 0.1, 0.4])
print("Abweichungen in Protzent \n spalt 1, spalt 2, doppelspalt(erst b dann s)" )
print((berechneteWerte - referenzWerte) / referenzWerte)