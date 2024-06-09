import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
from ucurve_fit import ucurve_fit


def linreg(x, a, b):
    return a * x + b

# Einfach Methode
f = 10 #cm
G = 3 #cm
G_pos, Linse_pos, Schirm_pos = np.genfromtxt("data/einfachMethode.txt", unpack=True)
g = unp.uarray(Linse_pos, 0.5) - unp.uarray(G_pos, 0.5) 
b = Schirm_pos - Linse_pos
f_LinsenGleichung = np.mean(g * b / (g + b))

g = Linse_pos - G_pos
b = Schirm_pos - Linse_pos
#np.savetxt(
#        "data/einfach.txt",
#        np.column_stack([g, b, g * b / (g + b)]),
#        fmt="%.2f",
#    )

fig, ax = plt.subplots(1, 1, layout="constrained")

for g_i, b_i in zip(g,b):
    ax.plot([g_i, 0], [0, b_i])
ax.plot(g, [0] * len(g), 'x', color='green', label=r"Gegenstandsweite $g_i$")
ax.plot([0] * len(b), b, 'x', color='red', label=r"Bildweite $b_i$")
ax.plot(10, 9.426, 'x', color='black', label="Schnittpunkt (10cm|9.426cm)")

ax.set(
    xlabel=r"Gegenstandsweite $g_i \mathbin{/} \unit{\centi\meter}$", 
    ylabel=r"Bildweite $b_i \mathbin{/} \unit{\centi\meter}$"
    )
ax.legend()
fig.savefig("build/einfache.pdf")

f_graphisch = unp.uarray(np.mean([10, 9.4]), 0.2)

print(f"f Herstellerangabe: {f}")
print(f"f durch Linsengleichung: {f_LinsenGleichung}    Abweichung: {(f - f_LinsenGleichung) / f}")
print(f"f Graphisch: {f_graphisch} Ablesegenauigkeit = 0.2cm      Abweichung: {(f - f_graphisch) / f}")


# Bessel
filenames = ["rot", "weiss", "blau"]
fs = []

for file in filenames:
    x_bild, x_linse1, x_linse2, x_schirm = np.genfromtxt(
        "data/" + file + ".txt", unpack=True
    )
    g1 = x_linse1 - x_bild
    g2 = x_linse2 - x_bild
    b1 = x_schirm - x_linse1
    b2 = x_schirm - x_linse2

    e = g1 + b1
    d1 = g1 - b1
    d2 = g2 - b2
    f1 = (e**2 - d1**2) / (4 * e)
    f2 = (e**2 - d2**2) / (4 * e)

    data = [g1, b1, g2, b2, e, np.abs(d1), np.abs(d2), f1, f2]
    np.savetxt(
        "data/" + file + "_all.txt",
        np.column_stack(data),
        fmt="%.2f",
    )
    f = np.concatenate((f1, f2))
    fs.append(ufloat(np.mean(f), np.std(f)))
    print(file + f" f_mean = {fs[-1]}")

print(f"delta_f = {fs[0] - fs[2]}")
for f, color in zip(fs, filenames):
    print(color + f"df = {(10 - f)/10} ")

# Abbe
x_linse, x_schirm, B, G = np.genfromtxt("data/abbe.txt", unpack=True)
f1 = 10
f2 = -10
d = 4.5
f_theo = (1 / f1 + 1 / f2 - d / (f1 * f2)) ** (-1)
print(f"f_theo = {f_theo}")

g = x_linse - 25
b = x_schirm - x_linse
V = B / G
x_g = 1 + 1 / V
x_b = 1 + V
data = [B, g, b, V, x_b, x_g]
np.savetxt(
    "data/abbe_all.txt",
    np.column_stack(data),
    fmt="%.2f",
)


params_g = ucurve_fit(linreg, x_g, g)
params_b = ucurve_fit(linreg, x_b, b)
f_mean = np.mean([params_b[0], params_g[0]])

print(f"a_g = {params_g[0]} b_g = {params_g[1]}")
print(f"a_b = {params_b[0]} b_b = {params_b[1]}")
print(f"f_mean = {f_mean}")
print(f"deltaf_abbe = {(f_mean - f_theo) / f_theo}")

fig, ax = plt.subplots(layout="constrained")
g_plot = np.linspace(x_g[0], x_g[-1])
b_plot = np.linspace(x_b[0], x_b[-1])

ax.plot(g_plot, linreg(g_plot, *unp.nominal_values(params_g)), label="fit")
ax.plot(x_g, g, ".", label="Messwerte")
ax.set(xlabel=r"$1 + \frac{1}{V}$", ylabel=r"$g' \mathbin{/} \unit{\centi\meter}$")
ax.legend()
fig.savefig("build/g.pdf")

ax.clear()
ax.plot(b_plot, linreg(b_plot, *unp.nominal_values(params_b)), label="fit")
ax.plot(x_b, b, ".", label="Messwerte")
ax.set(xlabel=r"$1 + V$", ylabel=r"$b' \mathbin{/} \unit{\centi\meter}$")
ax.legend()
fig.savefig("build/b.pdf")
