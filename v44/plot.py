import numpy as np
import matplotlib.pyplot as plt
import scipy
import uncertainties as unc
import scipy.signal as find_peaks
import scipy.constants as const
from scipy.optimize import curve_fit

# some settings
lam = 1.5406 * 1e-10  # wavelength in m


########################     Task a)     ########################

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

######################     End Task a)     ######################


########################     Task b)     ########################
print()  # make a new line in output

# read data
theta_reflection, I_reflection = np.genfromtxt(
    "data/reflektivität.txt", unpack=True)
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
rho_silicon = (  # 14 electrons per atom. 5e28 is atom density from link below
    14 * 5e28
)  # https://www.pveducation.org/es/fotovoltaica/materials/general-properties-of-silicon
# 20e14 = rho_silicon * electron_radius
delta_silicon = 0.5 * lam**2 * (20e14 / np.pi)
print(f"Delta silicon: {delta_silicon}")
rho_poly = 3.432e29  # https://medizinphysik.wiki/teletherapie/praktische-absolutdosimetrie/
delta_poly = (
    0.5 * lam**2 *
    (const.physical_constants["classical electron radius"]
     [0] * 3.432e29 / np.pi)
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

######################     End Task b)     ######################


########################     Task c)     ########################
print()  # make a new line in output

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
        elif theta == 0:
            result.append(1)
        else:
            result.append(d_0 / (np.sin(np.deg2rad(theta)) * D))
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
I_corrected = I_corrected / I_norm

ax.plot(
    theta_reflection,
    I_corrected,
    label="Korriegierte Reflektivität mit Geometriefaktor",
)
# Peaks are added in the task d) and e)-f) section

######################     End Task c)     ######################


########################     Task d)     ########################
print()  # make a new line in output

# find peaks in corrected data

peaks, _ = find_peaks.find_peaks(I_corrected, height=[1e-3, 1e-1])

# plot corrected data and peaks
ax.plot(
    theta_diffuse[peaks],
    I_corrected[peaks],
    ".",
    label="Peaks",
)

# calculate the thickness of the layer

delta_theta = np.mean(np.diff(theta_diffuse[peaks]))
print(f"Delta theta: {delta_theta}")
d = 1.5406e-10 / (2 * np.deg2rad(delta_theta))
print(f"Layer thickness: {d}")

######################     End Task d)     ######################


#####################     Task e) and f)     #####################
print()  # make a new line in output

# from task b) we have "delta_silicon" and "delta_poly" already defined
theta_critical_silicon_theory = np.sqrt(2 * delta_silicon)
theta_critical_poly_theory = np.sqrt(2 * delta_poly)

_index = 43  # Abgelesen vom plot
theta_critical_silicon = theta_diffuse[_index] * np.pi / 180
delta_silicon_experimental = 0.5 * theta_critical_silicon**2

ax.plot(
    theta_diffuse[_index],
    I_corrected[_index],
    ".",
    label="Kritischer Winkel",
)
ax.legend()
fig.savefig("build/c4.pdf")

print("Experimental Values")
print(f"Critical Theta for Silicon: {theta_critical_silicon * 180 / np.pi}")
print(f"Dispersion for Silicon: {delta_silicon_experimental}")

print("Theoratical Values")
print(
    f"Critcal Theta for Silicon: {theta_critical_silicon_theory * 180 / np.pi}")
print(f"Critcal Theta for Poly: {theta_critical_poly_theory * 180 / np.pi}")

print(
    f"Abweichung der Dispersion Silicon: {(delta_silicon - delta_silicon_experimental) / delta_silicon}"
)
print(
    f"Abweichung des Kritischen Winkels Silicon: {(theta_critical_silicon - theta_critical_silicon_theory) / theta_critical_silicon_theory}"
)

###################     End Task e) and f)     ###################


########################     Task g)     ########################
print()  # make a new line in output
# Theorie aus https://www.physik.uni-osnabrueck.de/fileadmin/documents/AG-Woll/Bachelor_Arbeiten/BachelorarbeitFlorianBertram.pdf als Verständnis Hilfe genutzt

# constants     von oben stehen die korregierten Werte "theta_reflection" und "I_corrected" zur verfügung
wavelength = lam  # von ganz oben im script
k_0 = 2 * np.pi / wavelength
kz_0 = k_0 * np.sin(theta_reflection)  # array: pro Winkel den kz Anteil


# fresnel Reflektivitaet mit rauigkeit abhaengig von den Wellenkomponente in z richtung
def fresnel(kz1, kz2, sigma):
    r = (kz1 - kz2) / (kz1 + kz2)
    return r * np.exp(-2 * kz1**2 * sigma**2)


# Parratt-Algorithmus mit Rauigkeit
def parratt(angles, d, delta, beta, sigma):
    """
    angles:   Array winkeln unter denen gemessen worden ist (in Grad)
    d:        Schichtdicken, z.B. [d1, d2] (für 2 Schichten)
    delta:    Liste von delta-Werten [Luft, Schicht1, Schicht2] (Luft als 0 wählen)
    beta:     Liste von beta-Werten (Absorption)
    sigma:    Liste von Rauigkeiten an Grenzflächen
    """

    # k: Array von k_z = 2*pi / wavelength * sin(alpha)
    k = 2 * np.pi / wavelength
    N = len(delta)
    n = 1 - np.array(delta) - 1j * np.array(beta)

    # transmittierter Teil pro Fläche
    # Matrix: Erster Index für Ebene, zweiter index für das kz welches zum j-ten Winkel gehört
    kz = k * \
        np.sqrt(np.array([n[j] ** 2 - np.cos(angles) ** 2 for j in range(N)]))

    # Fresnel-Koeffizienten mit Nevot-Croce-Rauigkeitskorrektur
    r = np.zeros((N - 1, len(kz[0])), dtype=complex)
    for j in range(N - 1):
        r[j] = fresnel(kz[j], kz[j + 1], sigma[j])

    # Rekursion von unten nach oben
    R = 0
    for j in range(N - 2, -1, -1):  # bis -1 damit 0 eingeschlossen ist
        phase1 = np.exp(-2j * kz[j] * d[j])
        phase2 = np.exp(-2j * kz[j + 1] * d[j])
        R = phase1 * (r[j] + R * phase2) / (1 + r[j] * R * phase2)
    return np.abs(R) ** 2


# Definiere model mit 3 Schichten    Luft, Polysterol und Silizium


def model(angles, d1, sigma1, sigma2, delta1, delta2, beta1, beta2):
    d = [0, d1]  # Luft, Polystyrol
    delta = [0, delta1, delta2]  # Luft, PS, Si
    beta = [0, beta1, beta2]
    sigma = [sigma1, sigma2]
    return parratt(np.deg2rad(angles), d, delta, beta, sigma)


# Anfangsschätzung
p0 = [8.52e-8, 5.72e-10, 7.07e-10, 1.49e-6, 8.3e-6, 5.92e-9, 3.08e-7]

normedIntensity = I_corrected / I_corrected[20]

# Leere Maske mit False initialisieren um nur gewisse Punkte zu fitten  ----> Hat nur schlechtere Fits geliefert
fittingMask = np.zeros_like(theta_reflection, dtype=bool)

fittingMask[:] = True  # Alles auf True weil das nichts verbessert
# fittingMask[peaks] = True
# fittingMask[::3] = True

# fittingMask = (theta_reflection > 0.05) & (
# theta_reflection < 1.15)

# Curve Fit
popt, pcov = curve_fit(
    model, theta_reflection[fittingMask], normedIntensity[fittingMask], p0=p0, bounds=(
        0, np.inf)
)

# Speichern
fig.savefig(f"build/reflektivitaet_curvefit.pdf")


# Beispielwerte und Bereichsdefinitionen initial_guess = np.array(
# [8.625656e-8, 4.89e-10, 3.86158e-10, 1.559e-6, 9.213e-6, 6.57e-9, 2.6795e-7]) # [8.63e-8, 5.379e-10, 5.548e-10, 1.59e-6, 1.087e-5, 6.57e-9, 2.6795e-7]
initial_guess = np.array(
    [8.658e-8, 5.379e-10, 6.869e-10, 1.686e-6, 8.014e-6, 3.942e-9, 1.607e-7])
names = np.array(["Dicke", "sigma1", "sigma2",
                 "delta1", "delta2", "beta1", "beta2"])
vary_index = 4  # Index des Wertes, der variiert werden soll (z.B. 3. Wert)
vary_range = 0.05
# nicht zu viele, nicht zu wenige
variation_range = np.linspace(
    initial_guess[vary_index] *
    (1 - vary_range), initial_guess[vary_index] * (1 + vary_range), 16
)

plots_per_fig = 2
fig_count = 0
plot_count = 0

for i, val in enumerate(variation_range):
    if plot_count % plots_per_fig == 0:
        if plot_count > 0:
            fig.savefig(f"build/reflektivitaet_testFit{fig_count}.pdf")
        fig_count += 1
        fig, axs = plt.subplots(2, 1, figsize=(20, 20), layout="constrained")
        axs = axs.flatten()
        if plots_per_fig == 1:
            axs = [axs]

    # Parameter anpassen
    guess = initial_guess.copy()
    guess[vary_index] = val

    ax = axs[plot_count % plots_per_fig]
    ax.semilogy(theta_reflection, normedIntensity, "b.", label="Messung")
    ax.semilogy(theta_reflection, model(
        theta_reflection, *guess), "r-", label="Fit")
    ax.set_xlabel("Theta")
    ax.set_ylabel("Reflektivität")
    ax.set_title(
        f"{names[vary_index]} was tried with {guess[vary_index]}", transform=ax.transAxes)
    ax.legend()
    plot_count += 1

# initial_guess wurde jedes mal mithilfe der viele verschiedenen Plots variiert. Printe und plote das Endergebnis
print("Gefittete Parameter:")
for name, val in zip(names, initial_guess):
    print(f"{name} = {val}")

print(f"Kritische Winkel Poly= {np.rad2deg(np.sqrt(2*initial_guess[3]))}")
print(f"Kritische Winkel Si= {np.rad2deg(np.sqrt(2*initial_guess[4]))}")

fig, ax = plt.subplots(layout="constrained")
ax.semilogy(theta_reflection, normedIntensity, "b.", label="Messung")
ax.semilogy(theta_reflection, model(
    theta_reflection, *initial_guess), "r-", label="Fit")
ax.legend()
ax.set(
    xlabel=r"$\theta \mathbin{/} \unit{\degree}$",
    ylabel=r"$\ln R / max(R)$",
)
ax.set_yscale("log")

# Speichern
fig.savefig(f"build/reflektivitaet_fit.pdf")
######################     End Task g)     ######################
