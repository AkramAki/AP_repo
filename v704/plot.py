import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties as unc
import uncertainties.unumpy as unp
import scipy.constants as const


# theory
def lin(x, a, b):
    return a * x + b


def linreg(x, y):
    params = ucurve_fit(lin, x, y)
    x_plot = np.linspace(x[0], x[-1])
    fig, ax = plt.subplots(layout="constrained")
    ax.errorbar(
        x * 1e2, unp.nominal_values(y), yerr=unp.std_devs(y), fmt=".", label="Messwerte"
    )
    ax.plot(x_plot * 1e2, lin(x_plot, *unp.nominal_values(params)), label="Fit")
    ax.legend()
    return fig, ax, params[0], params[1]


def sigma(r, e):
    return (
        2
        * np.pi
        * r**2
        * (
            (1 + e) / e**2 * (2 * (1 + e) / (1 + 2 * e) - np.log(1 + 2 * e) / e)
            + np.log(1 + 2 * e) / (2 * e)
            - (1 + 3 * e) / (1 + 2 * e) ** 2
        )
    )


# data
t_0, n_0 = np.genfromtxt("data/nulleffekt.txt", unpack=True)
t_Fe, d_Fe, n_Fe = np.genfromtxt("data/eisen_gamma.txt", unpack=True)
t_Pb, d_Pb, n_Pb = np.genfromtxt("data/blei_gamma.txt", unpack=True)
d_beta, t_beta, n_beta = np.genfromtxt("data/beta.txt", unpack=True)

d_Fe *= 1e-2  # cm to m
d_Pb *= 1e-2  # cm to m
d_beta *= 1e-6  # µm to m
d_left = d_beta[0:5]
d_right = d_beta[7:]
d_trash = d_beta[5:7]

n_0 = unp.uarray(n_0, np.sqrt(n_0))
n_Fe = unp.uarray(n_Fe, np.sqrt(n_Fe))
n_Pb = unp.uarray(n_Pb, np.sqrt(n_Pb))
n_beta = unp.uarray(n_beta, np.sqrt(n_beta))

count_0 = n_0 / t_0
print(f"count_0 = {count_0}")
count_Fe_raw = n_Fe / t_Fe - count_0
count_Pb_raw = n_Pb / t_Pb - count_0
count_beta_raw = n_beta / t_beta
count_Fe = unp.log((n_Fe) / t_Fe - count_0)
count_Pb = unp.log((n_Pb) / t_Pb - count_0)
count_beta = unp.log(n_beta / t_beta)
count_left = count_beta[0:5]
count_right = count_beta[7:]
count_trash = count_beta[5:7]

e = 1.295
r = 2.82 * 1e-15
Nl = const.Avogadro

z_Pb = 82
V_Pb = 18.26 * 1e-6
n_Pb = z_Pb * Nl / V_Pb
print(f"mu_compton_Pb = {n_Pb * sigma(r,e)}")

z_Fe = 26
V_Fe = 7.09 * 1e-6
n_Fe = z_Fe * Nl / V_Fe
print(f"mu_compton_FE = {n_Fe * sigma(r,e)} ")

rho_alu = 2.7 * 1e3

# write data
np.savetxt(
    "data/count_Fe.txt",
    np.column_stack([unp.nominal_values(count_Fe_raw), unp.std_devs(count_Fe_raw)]),
    fmt="%.2f",
)
np.savetxt(
    "data/count_Pb.txt",
    np.column_stack([unp.nominal_values(count_Pb_raw), unp.std_devs(count_Pb_raw)]),
    fmt="%.2f",
)
np.savetxt(
    "data/count_beta.txt",
    np.column_stack([unp.nominal_values(count_beta_raw), unp.std_devs(count_beta_raw)]),
    fmt="%.2f",
)


# fit and plot
# Eisen
fig, ax, a_Fe, b_Fe = linreg(d_Fe, count_Fe)
print(f"a_Fe = {a_Fe}", f"b_Fe = {b_Fe}", f"a_0 = {unp.exp(b_Fe)}")
ax.set(
    xlabel=r"$d \mathbin{/} \unit{\centi\meter}$",
    ylabel=r"$\ln \l(A [\unit{\second}]\r) $",
)
fig.savefig("build/eisen_gamma.pdf")

# Blei
fig, ax, a_Pb, b_Pb = linreg(d_Pb, count_Pb)
print(f"a_Pb = {a_Pb}", f"b_Pb = {b_Pb}", f"a_0 = {unp.exp(b_Pb)}")
ax.set(
    xlabel=r"$d \mathbin{/} \unit{\centi\meter}$",
    ylabel=r"$\ln \l(A [\unit{\second}\r)] $",
)
fig.savefig("build/blei_gamma.pdf")

# beta
params_left = ucurve_fit(lin, d_left * rho_alu, count_left)
params_right = ucurve_fit(lin, d_right * rho_alu, count_right)
Rmax = (params_right[1] - params_left[1]) / (params_left[0] - params_right[0]) * 1e-1
Emax = 1.92 * unp.sqrt(Rmax**2 + 0.22 * Rmax)
print(f"A1 = {params_left[0]}", f"B1 = {params_left[1]}")
print(f"A2 = {params_right[0]}", f"B2 = {params_right[1]}")
print(f"Rmax = {Rmax}")
print(f"Emax = {Emax}")

fig, ax = plt.subplots(layout="constrained")
ax.set(
    xlabel=r"$R \mathbin{/} \unit{\kilo\gram\meter}^{-2}$",
    ylabel=r"$\ln \l(A [\unit{\second}] \r) $",
)
d_left_plot = np.linspace(d_left[0] * rho_alu, 0.00025 * rho_alu)
d_right_plot = np.linspace(0, d_right[-1] * rho_alu)
d_trash_plot = np.linspace(d_trash[0] * rho_alu, d_trash[-1] * rho_alu)

ax.errorbar(
    d_left * rho_alu,
    unp.nominal_values(count_left),
    yerr=unp.std_devs(count_left),
    fmt=".",
    color="#1f77b4",
    label="Messwerte: Aktivität",
)
ax.plot(
    d_left_plot,
    lin(d_left_plot, *unp.nominal_values(params_left)),
    color="#1f77b4",
    label="Fit: Aktivität",
)

ax.errorbar(
    d_trash * rho_alu,
    unp.nominal_values(count_trash),
    yerr=unp.std_devs(count_trash),
    fmt="k.",
    label="Messwerte: nicht gewertet",
)

ax.errorbar(
    d_right * rho_alu,
    unp.nominal_values(count_right),
    yerr=unp.std_devs(count_right),
    fmt=".",
    color="#ff7f0e",
    label="Messwerte: Untergrund",
)
ax.plot(
    d_right_plot,
    lin(d_right_plot, *unp.nominal_values(params_right)),
    color="#ff7f0e",
    label="Fit: Untergrund",
)

ax.legend()
fig.savefig("build/beta.pdf")

temp = unp.uarray(0.255, 0.007)
print((0.29 - temp) / 0.29)