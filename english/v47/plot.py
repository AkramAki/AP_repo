import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as const


# read data
(
    R,
    m,
    s,
    I,
    U,
) = np.genfromtxt("data/data.txt", unpack=True)


# calculation of needed values
I *= 1e-3  # in A
T = (lambda R: 0.00134 * R**2 + 2.296 * R - 243.02)(R)  # in C
T_K = T + 273.15  # in K
t = 60 * m + s  # in seconds
m = 342  # mass of the copper probe in grams
M = 63.546 * const.Avogadro * const.u * 1e3  # molar mass of copper in g/mol
mol = m / M  # in mol

# calculate the molar heat capacity for constant pressure
C_p = (U[1:] * I[1:] * (np.diff(t))) / ((np.diff(T)) * mol)
dulong_petit = np.array([3 * const.R for i in range(len(T[1:]))])  # in J/(K mol)

# plot the values
fig, ax = plt.subplots(layout="constrained")
ax.plot(T[1:], C_p, "x", label=r"$C_{\text{p}}$")
ax.set(
    xlabel=r"$T \mathbin{/} \unit{\celsius}$",
    ylabel=r"$C_{\text{p}} \mathbin{/} \unit{\joule \per \kelvin \per \mole}$",
)
ax.legend()
fig.savefig("build/c_p.pdf")

# write a file with the values
data = [T[1:], C_p]
print(f"T[0] = {T[0]} C")
np.savetxt("data/a.txt", np.column_stack(data), header="T C_p", fmt="%.2f")

# calculate the molar heat capacity for constant volume

# interpolate between the expansion coefficients
alphas = [
    7,
    8.5,
    9.75,
    10.7,
    11.5,
    12.1,
    12.65,
    13.15,
    13.6,
    13.9,
    14.25,
    15.5,
    14.75,
    14.95,
    15.2,
    15.4,
    15.6,
    15.75,
    15.9,
    16.1,
    16.25,
    16.35,
    16.5,
    16.65,
]
alphas = np.array(alphas)
alphas *= 1e-6  # in 1/K

alpha_temperatures = [
    70,
    80,
    90,
    100,
    110,
    120,
    130,
    140,
    150,
    160,
    170,
    180,
    190,
    200,
    210,
    220,
    230,
    240,
    250,
    260,
    270,
    280,
    290,
    300,
]
alpha = lambda T: np.interp(T, alpha_temperatures, alphas)  # in 1/K

# https://www.engineeringtoolbox.com/bulk-modulus-metals-d_1351.html?utm_source=chatgpt.com
kappa_1 = 123e9  # bulk modulus of copper in Pa

# https://mateck.com/en/content/26-copper-single-crystal-29cu63-54?utm_source=chatgpt.com
kappa_2 = 0  # 137.8e9  # bulk modulus of copper in Pa

kappa = (kappa_1 + kappa_2) / 2  # in Pa

# https://www.chemie.de/lexikon/Kupfer.html
V_0 = 7.11e-6  # molar volume of copper in m^3/mol

# calculate the molar heat capacity for constant volume
C_v = C_p - 9 * alpha(T_K[1:]) ** 2 * kappa * V_0 * T_K[1:]

# plot the values
fig, ax = plt.subplots(layout="constrained")
ax.plot(T[1:], C_v, "x", label=r"$C_{\text{V}}$")
ax.plot(T[1:], dulong_petit, "r--", label=r"$C_{\text{DP}}$")
ax.set(
    xlabel=r"$T \mathbin{/} \unit{\celsius}$",
    ylabel=r"$C_{\text{V}} \mathbin{/} \unit{\joule \per \kelvin \per \mole}$",
)
ax.legend()
fig.savefig("build/c_v.pdf")
print(C_v)

# write the values to a file
data = [T_K[1:], alpha(T_K[1:]) * 1e6, C_v]
np.savetxt("data/b.txt", np.column_stack(data), header="T alpha C_v", fmt="%.2f")

# look up theta over T in tab 1
theta_over_T = np.array(
    [
        3.3,
        3.1,
        2.8,
        2.5,
        2.3,
        2.2,
        2,
        1.8,
        2.1,
        1.6,
        1.3,
        1.7,
        1.2,
        1.7,
        1.2,
        1.7,
        2.2,
        0.6,
        1.4,
        1.4,
    ]
)
debeye = theta_over_T * T_K[1:]  # in K

# write the values to a file
data = [T_K[1:], C_v, theta_over_T, debeye]
np.savetxt(
    "data/debeeye.txt", np.column_stack(data), header="T_K C_v, debye_over_T, debye", fmt="%.2f"
)
print(f"Debeye temperature mean: {np.mean(debeye)} K")
print(f"Debeye temperature std: {np.std(debeye)} K")

# compute the debeye frequency and temperature
v_l = 4.7e3  # in m/s
v_tr = 2.26e3  # in m/s
debeye_frequency = np.cbrt(
    (18 * np.pi**2 * const.Avogadro) / V_0 * (1 / (1 / (v_l**3) + 2 / (v_tr**3)))
)
debeye_theo = const.hbar * debeye_frequency / (const.k)  # in K

# print the values
print(f"Debeye frequency: {debeye_frequency} Hz")
print(f"Debeye temperature theory: {debeye_theo} K")
