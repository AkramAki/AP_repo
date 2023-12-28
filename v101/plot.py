import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from ucurve_fit import ucurve_fit
from uncertainties import ufloat


# theory
def linreg(x, m, b):
    return m * x + b


# get data
phi, F = np.genfromtxt("data/d.txt", unpack=True)  # for D
a, T = np.genfromtxt("data/i_d.txt", unpack=True)  # for I_D
T_k = np.genfromtxt("data/kugel.txt", unpack=True)  # for I_k
T_z = np.genfromtxt("data/zylinder.txt", unpack=True)  # for I_z
dF = np.array([0.002, 0.002, 0.002, 0.002, 0.002, 0.02, 0.02, 0.02, 0.02, 0.02])
m_zyl = ufloat(222.5 * 1e-3, 0.1 * 1e-3)
R_zyl = ufloat(3.45 * 1e-2 / 2, 0.005 * 1e-2)
h_zyl = ufloat(3 * 1e-2, 0.005 * 1e-2)
r_D = 11.925 * 1e-2
m_k = ufloat(634.2 * 1e-3, 0.1 * 1e-3)
R_k = ufloat(6 * 1e-2, 0.005 * 1e-2)
m_z = ufloat(367.5 * 1e-3, 0.1 * 1e-3)
R_z = ufloat(9.83 / 2 * 1e-2, 0.005 * 1e-2)

# scale data
phi *= np.pi / 180
a *= 1e-2
a2 = a * a
T2 = np.array(T * T)

# write data
data = np.array([phi, F * r_D])
data2 = np.array([a2 * 1e4, T2])
np.savetxt("data/d_.txt", np.column_stack(data), fmt="%.2f")
np.savetxt("data/i_d_.txt", np.column_stack(data2), fmt="%.2f")

# create ufloats
M = unp.uarray(r_D * F, r_D * dF)

# linreg for D
params = ucurve_fit(linreg, phi, M)
fig, ax = plt.subplots(layout="constrained")
phi_plot = np.linspace(phi[0], phi[-1])
ax.plot(phi_plot, linreg(phi_plot, *unp.nominal_values(params)), label="Fit")
ax.errorbar(
    phi, unp.nominal_values(M), yerr=unp.std_devs(M), fmt="x", label="Messwerte"
)
ax.legend()
ax.set(
    xlabel=r"$\varphi \mathbin{/} \unit{rad}$",
    ylabel=r"$M \mathbin{/} \unit{\newton\meter}$",
)
fig.savefig("build/d_linreg.pdf")
D = params[0]
print(f"D = {params[0]}")
print(f"b = {params[1]}")

# Detemrination of I_D
ax.clear()
params = ucurve_fit(linreg, a * a, T2)
a2_plot = np.linspace(a2[0], a2[-1])
ax.plot(a2_plot * 1e4, linreg(a2_plot, *unp.nominal_values(params)), label="Fit")
ax.plot(a * a * 1e4, T2, "x", label="Messwerte")
ax.legend()
ax.set(
    xlabel=r"$a^2 \mathbin{/} \unit{\centi\meter}^{2}$",
    ylabel=r"$T^2 \mathbin{/} \unit{\second}^2$",
)
fig.savefig("build/i_d_linreg.pdf")
I_D = (D * params[1]) / (4 * np.pi**2) - m_zyl * (R_zyl**2 / 2 + h_zyl**2 / 6)
D_ = (8 * np.pi**2 * m_zyl) / params[0]
print(f"m = {params[0]}")
print(f"b = {params[1]}")
print(f"I_D = {I_D}")
print(f"D = {D_}")

# Deternination of I_k and I_z
T_k = np.mean(T_k)
I_k = (T_k / (2 * np.pi)) ** 2 * D - I_D
I_ktheo = 2 / 5 * m_k * R_k**2
print(f"I_k = {I_k}")
print(f"I_ktheo = {I_ktheo}")
print(f"I_k + I_D = {I_k + I_D}")
T_z = np.mean(T_z)
I_z = (T_z / (2 * np.pi)) ** 2 * D - I_D
I_ztheo = m_z * R_z**2 / 2
print(f"I_z = {I_z}")
print(f"I_ztheo = {I_ztheo}")
print(f"I_z + I_D = {I_z + I_D}")

T_up = np.genfromtxt("data/puppe_up.txt", unpack=True)
T_down = np.genfromtxt("data/puppe_down.txt", unpack=True)

T_up = np.mean(T_up)
T_down = np.mean(T_down)
I_up_ = (T_up / (2 * np.pi)) ** 2 * D
I_down_ = (T_down / (2 * np.pi)) ** 2 * D
I_up = (T_up / (2 * np.pi)) ** 2 * D - I_D
I_down = (T_down / (2 * np.pi)) ** 2 * D - I_D
print(f"I_puppe_up = {I_up}")
print(f"I_puppe_down = {I_down}")
print(f"I_puppe_up + I_D = {I_up_}")
print(f"I_puppe_down + I_D = {I_down_}")
