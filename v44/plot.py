import numpy as np
import matplotlib.pyplot as plt
import scipy
import uncertainties as unc
import scipy.signal as find_peaks
import scipy.constants as const

# some settings
lam = 1.5406 * 1e-10  # wavelength in m

# a)

# read data
theta, I = np.genfromtxt("data/detectorscan.txt", unpack=True)


# define gauss function
def gauss(x, a, b, c, d):
    return a / (2 * np.pi * c**2) * np.exp(-((x - b) ** 2) / (2 * c**2)) + d


# fit gauss function to data
popt, pcov = scipy.optimize.curve_fit(gauss, theta, I, p0=[3e5, 0, 0.1, 0])
a, b, c, d = unc.correlated_values(popt, pcov)

# print fit parameters
print(f"Fit parameters for a):\n a = {a} \n b = {b} \n c = {c} \n d = {d}")

# determine FWHM
fwhm_p = b.nominal_value + np.sqrt(2 * np.log(2)) * c.nominal_value
fwhm_n = b.nominal_value - np.sqrt(2 * np.log(2)) * c.nominal_value
print(f"FWHM = {fwhm_p - fwhm_n}")

# plot data and fit
fig, ax = plt.subplots(layout="constrained")
ax.plot(theta, I, "x", label="data")
theta_plot = np.linspace(min(theta), max(theta), 1000)
ax.plot(
    theta_plot,
    gauss(theta_plot, *popt),
    label="fit",
)
ax.axvline(fwhm_p, color="green", label="FWHM")
ax.axvline(fwhm_n, color="green")
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$I \mathbin{/} \unit{\hertz}$",
)
ax.legend()
fig.savefig("build/a.pdf")

# b)

# read data
theta_reflection, I_reflection = np.genfromtxt("data/reflektivität.txt", unpack=True)
theta_diffuse, I_diffuse = np.genfromtxt("data/diffus.txt", unpack=True)

# plot data of reflection and diffuse
fig, ax = plt.subplots(layout="constrained")
ax.plot(theta_reflection, I_reflection, label="Reflektivitätsscan")
ax.plot(theta_diffuse, I_diffuse, label="Diffuser Scan")
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$\ln R$",
)
ax.set_yscale("log")
ax.legend()
fig.savefig("build/b1.pdf")

# ideal reflectivity


def fresnel_refelectivity(theta, n1, n2):
    result = []
    for theta1 in theta:
        theta1 = 90 - theta1
        theta1 = np.deg2rad(theta1)
        h = n1 / n2 * np.sin(theta1)
        if np.abs(h) > 1:
            result.append(1)
        else:
            theta_2 = np.arcsin(h)
            result.append(
                (
                    (n1 * np.cos(theta1) - n2 * np.cos(theta_2))
                    / (n1 * np.cos(theta1) + n2 * np.cos(theta_2))
                )
                ** 2
            )
    return np.array(result)


# claculate the refrection indices
n_air = 1
rho_delta = (
    14 * 5e28
)  # https://www.pveducation.org/es/fotovoltaica/materials/general-properties-of-silicon
delta_silicon = 0.5 * lam**2 * (20e14 / np.pi)
print(f"Delta silicon: {delta_silicon}")
rho_poly = 3.432e29  # https://medizinphysik.wiki/teletherapie/praktische-absolutdosimetrie/?utm_source=chatgpt.com
delta_poly = (
    0.5 * lam**2 * (const.physical_constants["classical electron radius"][0] * 3.432e29 / np.pi)
)
print(f"Delta poly: {delta_poly}")
n_silicon = 1 - delta_silicon
I_corrected = I_reflection - I_diffuse
I_norm = a.nominal_value / (2 * np.pi * c.nominal_value**2) + d.nominal_value
print(f"I_max: {I_norm}")
# I_norm = I_corrected.max()
I_corrected = I_corrected / I_norm

# plot corrected data and ideal reflectivity
fig, ax = plt.subplots(layout="constrained")
ax.plot(
    theta_diffuse,
    I_corrected,
    label="Korrigierte Reflektivität",
)
ax.plot(
    theta_diffuse,
    fresnel_refelectivity(theta_diffuse, n_air, n_silicon),
    label="Ideale Reflektivität",
)
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$\ln R$",
)
ax.set_yscale("log")
ax.legend()
fig.savefig("build/b2.pdf")

# c)

# read data
theta_rocking, I_rocking = np.genfromtxt("data/rockingscan.txt", unpack=True)
theta_z, I_z = np.genfromtxt("data/zscan.txt", unpack=True)
theta_x, I_x = np.genfromtxt("data/xscan.txt", unpack=True)

# plot rocking scan
fig, ax = plt.subplots(layout="constrained")
ax.plot(theta_rocking, I_rocking, "x", label="Rockingscan")
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$I \mathbin{/} \unit{\hertz}$",
)
ax.axvline(theta_rocking[6], color="green", label="Peakgrenzen")
ax.axvline(theta_rocking[27], color="green")
theta_g = (theta_rocking[27] + abs(theta_rocking[6])) / 2
print(f"Geometrc angle exp: {theta_g}")
ax.legend()
fig.savefig("build/c1.pdf")

# plot z scan
fig, ax = plt.subplots(layout="constrained")
ax.plot(theta_z, I_z, "x", label="Z-Scan")
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$I \mathbin{/} \unit{\hertz}$",
)
ax.axvline(theta_z[22], color="green", label="Strahlungsgrenzen")
ax.axvline(theta_z[30], color="green")
ax.legend()
fig.savefig("build/c2.pdf")
print(f"Strahlungsgrenzen z: {theta_z[22]} und {theta_z[30]}")
d_0 = theta_z[30] - theta_z[22]
print(f"Strahlenbreite: {d_0}")

# plot x scan
fig, ax = plt.subplots(layout="constrained")
ax.plot(theta_x, I_x, "x", label="X-Scan")
ax.axvline(theta_x[9], color="green", label="Strahlungsgrenzen")
ax.axvline(theta_x[53], color="green")
print(f"Strahlungsgrenzen x: {theta_x[22]} und {theta_x[30]}")
D = theta_x[53] - theta_x[9]
print(f"Strahlenbreite: {D}")
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$I \mathbin{/} \unit{\hertz}$",
)
ax.legend()
fig.savefig("build/c3.pdf")

# Determine the geometric angle
theta_g_theo = np.arcsin(d_0 / D)
theta_g_theo = np.rad2deg(theta_g_theo)
print(f"Geometric angle theo: {theta_g_theo}")

# Correctiong the reflection measurements


def correction(thetas, theta_g):
    result = []
    for theta in thetas:
        if theta >= theta_g:
            result.append(1)
        else:
            result.append(D / d_0 * np.sin(np.deg2rad(theta)))
    return np.array(result)


fig, ax = plt.subplots(layout="constrained")
ax.plot(
    theta_diffuse,
    I_corrected,
    label="Korrigierte Reflektivität",
)
ax.plot(
    theta_diffuse,
    fresnel_refelectivity(theta_diffuse, n_air, n_silicon),
    label="Ideale Reflektivität",
)
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$\ln R$",
)
ax.set_yscale("log")
I_corrected = I_corrected * I_norm * correction(theta_diffuse, theta_g)
I_corrected = I_corrected / np.max(I_corrected)

ax.plot(
    theta_reflection,
    I_corrected,
    label="Korriegierte Reflektivität mit Geometriefaktor",
)

# d)

# find peaks in corrected data

peaks, _ = find_peaks.find_peaks(I_corrected, height=[1e-3, 1e-1])

# plot corrected data and peaks
ax.plot(
    theta_diffuse[peaks],
    I_corrected[peaks],
    ".",
    label="Peaks",
)
ax.legend()
fig.savefig("build/c4.pdf")

# calculate the thickness of the layer

delta_theta = np.mean(np.diff(theta_diffuse[peaks]))
print(f"Delta theta: {delta_theta}")
d = 1.5406e-10 / (2 * np.deg2rad(delta_theta))
print(f"Layer thickness: {d}")
