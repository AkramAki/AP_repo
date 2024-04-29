import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
from ucurve_fit import ucurve_fit


# theory
def xi(dR, R, F, Q):
    return (2 * dR * F) / (R * Q)


# get data
f, U, dU = np.genfromtxt("data/data1.txt", unpack=True)
materials = ["Dy230", "Gd230", "Nd230"]
R_ohne, R_mit, U_ohne, U_mit, U_minimiert, gewicht = np.genfromtxt(
    "data/data2.txt", unpack=True
)
l_gesamt = ufloat(5.6, 0.1)  # Länge der Probe gesamt #nach Pascal Gedächnis
l = 13.5  # Länge der Probe in Spule in mm
d = ufloat(0.7, 0.1)  # Durchmesser der Probe in mm
F = 86.6 * 1e-2  # Querschnittsfläche Spule in qm
R3 = 998
rho_w = np.array([7.8, 7.4, 7.24])  # Literaturwerte

# scale data
R_ohne *= 5e-3
R_mit *= 5e-3

# calculate delta R for every Material
gewicht = gewicht[::3]
R_ohne = R_ohne.reshape(3, 3)
R_mit = R_mit.reshape(3, 3)
U_ohne = U_ohne.reshape(3, 3)
U_mit = U_mit.reshape(3, 3)
U_minimiert = U_minimiert.reshape(3, 3)

# write data
data_R = np.array(
    [
        R_ohne[0][:],
        R_mit[0][:],
        R_ohne[0][:] - R_mit[0][:],
        R_mit[1][:],
        R_ohne[1][:],
        R_ohne[1][:] - R_mit[1][:],
        R_mit[2][:],
        R_ohne[2][:],
        R_ohne[2][:] - R_mit[2][:],
    ]
)
np.savetxt("data/R.txt", np.column_stack(data_R), fmt="%.3f")

R_ohne = np.mean(R_ohne, axis=1)
R_mit = np.mean(R_mit, axis=1)
U_ohne = np.mean(U_ohne, axis=1)
U_mit = np.mean(U_mit, axis=1)
U_minimiert = np.mean(U_minimiert, axis=1)

delta_R = R_ohne - R_mit

fig, ax = plt.subplots(layout="constrained")
ax.errorbar(f, U, yerr=dU, fmt=".", label="Messwerte")
ax.set(
    xlabel=r"$\nu \mathbin{/} \unit{\kilo\hertz}$",
    ylabel=r"$U \mathbin{/} \unit{\milli\volt}$",
)
ax.legend()
fig.savefig("build/filterkurve.pdf")

# write data
data_mean = np.array([R_ohne, R_mit, delta_R])
np.savetxt("data/mean.txt", np.column_stack(data_mean), fmt="%.3f")

# calculate cross section
Q = np.pi * (d / 2) ** 2
V = Q * l
rho_p = gewicht / V
print(f"Q = {Q}")
print(f"rho_p = {rho_p}")
Q_real = Q * rho_p / rho_w

# calculate xi
sus = xi(delta_R, R3, F, Q_real)
print(sus)
#["Dy230", "Gd230", "Nd230"]
chi_theo = np.asarray([0.0254, 0.0138, 0.00302])
print(np.abs(sus - chi_theo) / chi_theo)