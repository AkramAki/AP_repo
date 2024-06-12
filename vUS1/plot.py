import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from ucurve_fit import ucurve_fit


# theory functions
def linreg(x, a, b):
    return a * x + b


def decibel(x, db):
    return x * 10 ** (-db / 20)


def exponetial(x, a, b, c):
    return a * np.exp(-b * x) + c


# sound velocity
filenames = ["data/schall" + str(i) + ".txt" for i in range(1, 3)]
materialien = ["Aluminuim", "Acrly"]
c = []

for i, file in enumerate(filenames):
    i += 1
    h, t = np.genfromtxt(file, unpack=True)
    t /= 2
    params = ucurve_fit(linreg, t, h)
    print(f"a{i} = {params[0] * 1e3}", f"b{i} = {params[1]}")
    c.append(params[0] * 1e3)

    fig, ax = plt.subplots(layout="constrained")
    t_plot = np.linspace(t[0], t[-1])
    ax.plot(t_plot, linreg(t_plot, *unp.nominal_values(params)), label="Fit")
    ax.plot(t, h, "x", label="Messwerte")
    ax.set(
        xlabel=r"$t \mathbin{/} \unit{\micro\second}$",
        ylabel=r"$h \mathbin{/} \unit{\milli\meter}$",
    )
    ax.set_title(materialien[i - 1])
    ax.legend()
    fig.savefig("build/schall" + str(i) + ".pdf")

print(f"delta_alu = {(c[0]-6320)/6320}")
print(f"delta_acryl = {(c[1]-2730)/2730}")

# absorption
filenames = ["data/absorption" + str(i) + ".txt" for i in range(1, 3)]

for i, file in enumerate(filenames):
    i += 1
    h, a1, a2, db = np.genfromtxt(file, unpack=True)
    h *= 2
    h_plot = np.linspace(h[0], h[-1])
    a2[db == 1] = decibel(a2[db == 1], 30)
    ratio = a2 / a1
    params = ucurve_fit(exponetial, h, ratio, p0=[0, 0, 0])
    print(f"a{i} = {params[0]}", f"b{i} = {params[1] * 1e3}", f"c{i} = {params[2]}")

    fig, ax = plt.subplots(layout="constrained")
    ax.plot(h_plot, exponetial(h_plot, *unp.nominal_values(params)), label="Fit")
    ax.plot(h, ratio, "x", label="Messwerte")
    ax.set(
        xlabel=r"$\chi \mathbin{/} \unit{\milli\meter}$",
        ylabel=r"$\frac{A_2}{A_1}$",
    )
    ax.set_title(materialien[i - 1])
    ax.legend()
    fig.savefig("build/absoption" + str(i) + ".pdf")


print(f"Print zur Aufgabe, mit Gerät vertraut machen")
T = np.asarray([0.4, 23.5, 46.4, 69])  # in micro seconds
T = np.mean(np.diff(T))
print(f"Gemittelte Periodendauer: {T}")
s = 31.1  # in milli meter
c = 2 * s / T
c = c * 1e3
print(f"Schallgeschwindigkeit Acryl: {c}")
c_lit = 2670
print(f"Abweichung c_acryl zu Literaturwert: {(c - c_lit) / c_lit}\n")


T = np.asarray([0.4, 0.5, 0.4, 0.5, 0.5])
print(f"Frequenz HF Modus: {1/T}")
wavelenght = c * T * 1e-6#c is m/s and T is micro seconds 
print(f"lambda in meters HF Modus: {wavelenght}")
T_mean = np.mean(T)
wavelenght_mean = np.mean(wavelenght)
print(f"mean Frequenz HF Modus: {1/T_mean}")
print(f"mean lambda HF Modus: {wavelenght_mean}")



# Kalibrierkurve
def poly3(x, a, b, c, d):
    return a * x**3 + b * x**2 + c * x + d


V, T = np.genfromtxt(
    "data/kalibrierkurve.txt", unpack=True
)  # in    milli liter   and    micro seconds
V = V[:-1]
T = np.diff(T)

a, b, c, d = ucurve_fit(poly3, T, V)

x_plot = np.linspace(np.min(T), np.max(T), 100)

fig, ax = plt.subplots(layout="constrained")
ax.plot(T, V, "x", label="Messwerte")
ax.plot(x_plot,  unp.nominal_values(poly3(x_plot, a, b, c, d)), label="Fit")
ax.set(
    xlabel=r"$\increment T \mathbin{/} \unit{\micro\second}$",
    ylabel=r"$V \mathbin{/} \unit{\milli\liter}$",
)
ax.legend()
fig.savefig("build/kalibrier.pdf")
print(f"a, b, c, d = {a}, {b}, {c}, {d}")
