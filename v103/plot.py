import matplotlib.pyplot as plt
import numpy as np
from uncertainties import ufloat
import uncertainties.unumpy as unp
import matplotlib.pyplot as plt
import scipy.constants as const
from ucurve_fit import ucurve_fit  # Self defined curvefit that works with ufloats

someValue = 0.005
# Get Parameters of quad rod used and change them to SI units
q_laenge, q_breite, q_hoehe, q_masse = np.genfromtxt(
    "data/quader_specs.txt", unpack=True
)
q_laenge = ufloat(q_laenge[0], q_laenge[1]) * 1e-2  # convert cm in meter
q_breite = ufloat(q_breite[0], q_breite[1]) * 1e-2  # convert cm in meter
q_hoehe = ufloat(q_hoehe[0], q_hoehe[1]) * 1e-2  # convert cm in meter
q_masse = ufloat(q_masse[0], q_masse[1]) * 1e-3  # convert gram in kg
print(f"q_masse = {q_masse}")
print(f"q_laenge = {q_laenge}")

# Get Parameters of Zylidner rod used and change them to SI units
z_laenge, z_durchmesser, z_masse = np.genfromtxt("data/zylinder_specs.txt", unpack=True)
z_laenge = ufloat(z_laenge[0], z_laenge[1]) * 1e-2  # convert cm in meter
z_durchmesser = ufloat(z_durchmesser[0], z_durchmesser[1]) * 1e-2  # convert cm in meter
z_masse = ufloat(z_masse[0], z_masse[1]) * 1e-3  # convert gram in kg
print(f"z_masse = {z_masse}")
print(f"z_laenge = {z_laenge}")
print(f"z_durchmesser = {z_durchmesser}")

# Get the experiment paramters for quad rod and zylinder rod and change them to SI units
# einspannung_links, einspannung_rechts_einseitig, einspannung_rechts_zweiseitig, Gewicht_einseitig, Gewicht_zweiseitig
l, r1, r2, m1, m2 = np.genfromtxt("data/groessen.txt", unpack=True)
# Quader Versuchsgroessen mit Messunsicherheiten
q_l = ufloat(l[0], l[2]) * 1e-2  # convert cm in meter
q_r1 = ufloat(r1[0], r1[2]) * 1e-2  # convert cm in meter
q_r2 = ufloat(r2[0], r2[2]) * 1e-2  # convert cm in meter
q_m1 = ufloat(m1[0], m1[2]) * 1e-3  # convert gram in kg
q_m2 = ufloat(m2[0], m2[2]) * 1e-3  # convert gram in kg
print(f"Einspannung einseitig quad = {q_l + q_r1}")
print(f"l_quad = {q_laenge - q_l - q_r1}")
print(f"Einspannung zweiseitig quad = {q_l + q_r2}")
print(f"l_quad = {q_laenge - q_l - q_r2}")

# Zylinder Versuchsgroessen mit Messunsicherheiten
z_l = ufloat(l[1], l[2]) * 1e-2  # convert cm in meter
z_r1 = ufloat(r1[1], r1[2]) * 1e-2  # convert cm in meter
z_r2 = ufloat(r2[1], r2[2]) * 1e-2  # convert cm in meter
z_m1 = ufloat(m1[1], m1[2]) * 1e-3  # convert gram in kg
z_m2 = ufloat(m2[1], m2[2]) * 1e-3  # convert gram in kg
print(f"Einspannung einseitig zylinder = {z_l + z_r1}")
print(f"l_zylinder = {z_laenge - z_l - z_r1}")
print(f"Einspannung zweiseitig zylinder = {z_l + z_r2}")
print(f"l_zylinder = {z_laenge - z_l - z_r2}")

# Flächenträgheitsmomente
a = np.mean([q_breite, q_hoehe])
I_q = a**4 / 12
I_z = (np.pi * z_durchmesser**4) / 64
print(f"a = {a}")
print(f"I_q = {I_q}")
print(f"I_z = {I_z}")

# Kräfte
Fq_1 = const.g * q_m1
Fq_2 = const.g * q_m2
Fz_1 = const.g * z_m1
Fz_2 = const.g * z_m2

# Volumina
# a is mean of q_breite, q_hoehe
q_Volume = a * a * q_laenge
q_dichte = q_masse / q_Volume
print(f"q_dichte = {q_dichte}")

z_Volume = z_laenge * const.pi * (z_durchmesser / 2)**2 
z_dichte = z_masse / z_Volume
print(f"z_dichte = {z_dichte}")


#####         Define Theory functions         #####
# The function is for 0 <= x <= L
def D_einseitig(x, F, E, I, L):
    return (F) / (2 * E * I) * (L * x * x - (x**3 / 3))


# The function is for 0 <= x <= L/2
def D_zweiseitig_links(x, F, E, I, L):
    return (F) / (48 * E * I) * (3 * L * L * x - 4 * (x**3))


# The function is for L/2 <= x <= L
def D_zweiseitig_rechts(x, F, E, I, L):
    return (F) / (48 * E * I) * (4 * (x**3) - 12 * L * x * x + 9 * L * L * x - L**3)


#
def x_trafo_einseitig(x, L):
    return L * x * x - (x**3 / 3)


#
def x_trafo_zweiseitigl(x, L):
    return 3 * L * L * x - 4 * (x**3)


def x_trafo_zweiseitigr(x, L):
    return 4 * (x**3) - 12 * L * x * x + 9 * L * L * x - L**3


def linearReg(x, m, b):
    return m * x + b

#####       End Define Theory functions       #####


#####         Onesided quad rod measurements         #####
# dh0 is displacment without the mass. dh1 is displacement with the mass.
# The mass is q_m1 which stands for "quad mass onesided"
x, dh0, dh1 = np.genfromtxt("data/q_einseitig.txt", unpack=True)
dh0 = unp.uarray(dh0, 1)
dh1 = unp.uarray(dh1, 1)
x *= 1e-2  # convert cm to m
dh0 *= 1e-5  # convert 10micrometers to m
dh1 *= 1e-5  # convert 10micrometers to m
dh = (dh1 - dh0)
data = np.array([x, unp.nominal_values(dh) * 1e3])
np.savetxt("data/q_zwischenwerte.txt", np.column_stack(data), fmt="%.4f")
# Stab Laenge - quad einspannung links - quad einspannung rechts einseitig
L = q_laenge - q_l - q_r1
x_with_trafo = x_trafo_einseitig(x, L)
x_with_trafo_nominal = unp.nominal_values(x_with_trafo)
x_plot = np.linspace(x_with_trafo_nominal[0] - someValue, x_with_trafo_nominal[-1] + someValue, 150)

m, b = ucurve_fit(linearReg, x_with_trafo_nominal, dh1 - dh0)

E = (Fq_1) / (2 * m * I_q)
print(f"E_einseitig_q = {E}")
print(f"m = {m}")
print(f"b = {b}") 

fig, ax = plt.subplots(layout="constrained")
ax.errorbar(
    x_with_trafo_nominal,  
    unp.nominal_values(dh1 - dh0) * 1e3, #convert m to millimeter
    yerr=unp.std_devs(dh0) * 1e3,
    fmt="x",
    label="Messwerte",
) 

ax.plot(x_plot , unp.nominal_values(linearReg(x_plot, m, b)) * 1e3, label="Fit")

ax.set(
    xlabel=r"$Lx^2 - \frac{x^3}{3} \mathbin{/} \unit{\meter}^3$",
    ylabel=r"$D\left(x\right)\mathbin{/} \unit{\milli\meter}$",
    xlim = (x_plot[0],x_plot[-1])
)
ax.legend()
ax.grid()
fig.savefig("build/q_einseitig.pdf")

x_theorie = unp.nominal_values(np.linspace(x[0] - someValue, x[-1] + someValue))
x_theorie_trafo = unp.nominal_values(x_trafo_einseitig(x_theorie, L))
ax.errorbar(
    x_theorie_trafo,  
    unp.nominal_values(D_einseitig(x_theorie, Fq_1, E, I_q, L)) * 1e3, #convert m to millimeter
    yerr=unp.std_devs(D_einseitig(x_theorie, Fq_1, E, I_q, L)) * 1e3,
    label="Theoriekurve",
) 
ax.legend()
ax.grid()
fig.savefig("build/theorie_q_einseitig.pdf")

#####       End Onesided quad rod measurements       #####


#####         Onesided zylinder rod measurements         #####
# dh0 is displacment without the mass. dh1 is displacement with the mass.
# The mass is z_m1 which stands for "zylinder mass onesided"
x, dh0, dh1 = np.genfromtxt("data/z_einseitig.txt", unpack=True)
dh0 = unp.uarray(dh0, 1)
dh1 = unp.uarray(dh1, 1)
x *= 1e-2  # convert cm to m
dh0 *= 1e-5  # convert 10micrometers to m
dh1 *= 1e-5  # convert 10micrometers to m
dh = (dh1 - dh0) 
data = np.array([x, unp.nominal_values(dh) * 1e3])
np.savetxt("data/z_zwischenwerte.txt", np.column_stack(data), fmt="%.4f")
# Stab Laenge - zylinder einspannung links - zylinder einspannung rechts einseitig
L = z_laenge - z_l - z_r1
x_with_trafo = x_trafo_einseitig(x, L)
x_with_trafo_nominal = unp.nominal_values(x_with_trafo)
x_plot = np.linspace(x_with_trafo_nominal[0] - someValue, x_with_trafo_nominal[-1] + someValue, 150)


m, b = ucurve_fit(linearReg, x_with_trafo_nominal, dh1 - dh0)

E = (Fz_1) / (2 * m * I_z)
print(f"E_einseitig_z = {E}")
print(f"m = {m}")
print(f"b = {b}")

fig, ax = plt.subplots(layout="constrained")
ax.errorbar(
    x_with_trafo_nominal, 
    unp.nominal_values(dh1 - dh0) * 1e3, #convert m to milli meter
    yerr=unp.std_devs(dh0) * 1e3,
    fmt="x",
    label="Messwerte",
)

ax.plot(x_plot, unp.nominal_values(linearReg(x_plot, m, b)) * 1e3, label="Fit")


ax.set(
    xlabel=r"$Lx^2 - \frac{x^3}{3} \mathbin{/} \unit{\meter}^3$",
    ylabel=r"$D\left(x\right) \mathbin{/} \unit{\milli\meter}$",
    xlim = (x_plot[0],x_plot[-1])
)
ax.legend()
ax.grid()
fig.savefig("build/z_einseitig.pdf")

x_theorie = unp.nominal_values(np.linspace(x[0], x[-1], 150))
x_theorie_trafo = unp.nominal_values(x_trafo_einseitig(x_theorie, L))
ax.errorbar(
    x_theorie_trafo,  
    unp.nominal_values(D_einseitig(x_theorie, Fz_1, E, I_z, L)) * 1e3, #convert m to millimeter
    yerr=unp.std_devs(D_einseitig(x_theorie, Fz_1, E, I_z, L)) * 1e3,
    label="Theoriekurve",
) 
ax.legend()
ax.grid()
fig.savefig("build/theorie_z_einseitig.pdf")


#####       End Onesided zylinder rod measurements       #####


#####         Twosided quad rod measurements         #####
# get data
x_rechts, dh0r, dh1r, x_links, dh0l, dh1l = np.genfromtxt(
    "data/q_zweiseitig.txt", unpack=True
)

# uarrays for error quantities
dh0l = unp.uarray(dh0l, 1)
dh1l = unp.uarray(dh1l, 1)
dh0r = unp.uarray(dh0r, 1)
dh1r = unp.uarray(dh1r, 1)
dl = (dh1l - dh0l) * 10
dr = (dh1r - dh0r) * 10
data = np.array([x_links, unp.nominal_values(dl), x_rechts, unp.nominal_values(dr)])
np.savetxt("data/q_zw.txt", np.column_stack(data), fmt="%.2f")

# scale data
x_links *= 1e-2
x_rechts *= 1e-2
dh0l *= 1e-5
dh1l *= 1e-5
dh0r *= 1e-5
dh1r *= 1e-5

# calculate quantities
L = q_laenge - q_r2 - q_l
x_ltransformed = x_trafo_zweiseitigl(x_links, L)
x_rtransformed = x_trafo_zweiseitigr(x_rechts, L)
x_lplot = np.linspace(
    unp.nominal_values(x_ltransformed)[0] - someValue, unp.nominal_values(x_ltransformed)[-1] + someValue
)
x_rplot = np.linspace(
    unp.nominal_values(x_rtransformed)[0] - someValue, unp.nominal_values(x_rtransformed)[-1] + someValue
)

# plot linReg left
print("\nzweiseitig quad links")
m_l, b_l = ucurve_fit(linearReg, unp.nominal_values(x_ltransformed), dh1l - dh0l)
El = (Fq_2) / (48 * m_l * I_q)
print(f"E = {El}")
print(f"m_l = {m_l}")
print(f"b_l = {b_l}")
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(
    unp.nominal_values(x_ltransformed),
    unp.nominal_values(dh1l - dh0l) * 1e6,
    yerr=10,
    fmt=".",
    label="Messwerte",
)
ax.plot(x_lplot, unp.nominal_values(linearReg(x_lplot, m_l, b_l)) * 1e6, label="Fit")
ax.set(
    xlabel=r"$\left(3\,L^2\,x-4\,x^3\right) \mathbin{/} \unit{\meter}^3$",
    ylabel=r"$D(x) \mathbin{/} \unit{\micro\meter}$",
    xlim = (x_lplot[0],x_lplot[-1])
)
ax.legend()
ax.grid()
fig.savefig("build/qzweiseitig_l.pdf")

x_theorie = unp.nominal_values(np.linspace(x_links[0], x_links[-1], 150))
x_theorie_trafo = unp.nominal_values(x_trafo_zweiseitigl(x_theorie, L))
ax.errorbar(
    x_theorie_trafo,  
    unp.nominal_values(D_zweiseitig_links(x_theorie, Fq_2, El, I_q, L)) * 1e6, #convert m to micrometer
    yerr=unp.std_devs(D_zweiseitig_links(x_theorie, Fq_2, El, I_q, L)) * 1e6,
    label="Theoriekurve",
) 
ax.legend()
ax.grid()
fig.savefig("build/theorie_ql_zweiseitig.pdf")


ax.clear()

# plot linReg rigth
print("\nzweiseitig quad rechts")
m_r, b_r = ucurve_fit(linearReg, unp.nominal_values(x_rtransformed), dh1r - dh0r)
Er = (Fq_2) / (48 * m_r * I_q)
print(f"E = {Er}")
print(f"m_r = {m_r}")
print(f"b_r = {b_r}")
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(
    unp.nominal_values(x_rtransformed),
    unp.nominal_values(dh1r - dh0r) * 1e6,
    yerr=10,
    fmt=".",
    label="Messwerte",
)
ax.plot(x_rplot, unp.nominal_values(linearReg(x_rplot, m_r, b_r)) * 1e6, label="Fit")
ax.set(
    xlabel=r"$\left(4\,x^3-12\,L\,x^2+9\,L^2\,x-L^3\right) \mathbin{/} \unit{\meter}^3$",
    ylabel=r"$D(x) \mathbin{/} \unit{\micro\meter}$",
    xlim = (x_rplot[0],x_rplot[-1])
)
ax.legend()
ax.grid()
fig.savefig("build/qzweiseitig_r.pdf")
print(f"\nE_qz = {np.mean([El,Er])}")

#####       End Twosided quad rod measurements       #####

#####         Twosided zylinder rod measurements         #####
# get data
x_rechts, dh0r, dh1r, x_links, dh0l, dh1l = np.genfromtxt(
    "data/z_zweiseitig.txt", unpack=True
)

# uarrays for error quantities
dh0l = unp.uarray(dh0l, 1)
dh1l = unp.uarray(dh1l, 1)
dh0r = unp.uarray(dh0r, 1)
dh1r = unp.uarray(dh1r, 1)
dl = (dh1l - dh0l) * 10
dr = (dh1r - dh0r) * 10
data = np.array([x_links, unp.nominal_values(dl), x_rechts, unp.nominal_values(dr)])
np.savetxt("data/z_zw.txt", np.column_stack(data), fmt="%.2f")

# scale data
x_links *= 1e-2
x_rechts *= 1e-2
dh0l *= 1e-5
dh1l *= 1e-5
dh0r *= 1e-5
dh1r *= 1e-5

# calculate quantities
L = z_laenge - z_r2 - z_l
x_ltransformed = x_trafo_zweiseitigl(x_links, L)
x_rtransformed = x_trafo_zweiseitigr(x_rechts, L)
x_lplot = np.linspace(
    unp.nominal_values(x_ltransformed)[0] - someValue, unp.nominal_values(x_ltransformed)[-1] + someValue
)
x_rplot = np.linspace(
    unp.nominal_values(x_rtransformed)[0] - someValue, unp.nominal_values(x_rtransformed)[-1] + someValue
)

# plot linReg left
print("\nzweiseitig zylinder links")
m_l, b_l = ucurve_fit(linearReg, unp.nominal_values(x_ltransformed), dh1l - dh0l)
El = (Fz_2) / (48 * m_l * I_z)
print(f"E = {El}")
print(f"m_l = {m_l}")
print(f"b_l = {b_l}")
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(
    unp.nominal_values(x_ltransformed),
    unp.nominal_values(dh1l - dh0l) * 1e6,
    yerr=10,
    fmt=".",
    label="Messwerte",
)
ax.plot(x_lplot, unp.nominal_values(linearReg(x_lplot, m_l, b_l)) * 1e6, label="Fit")
ax.set(
    xlabel=r"$\left(3\,L^2\,x-4\,x^3\right) \mathbin{/} \unit{\meter}^3$",
    ylabel=r"$D(x) \mathbin{/} \unit{\micro\meter}$",
    xlim = (x_lplot[0],x_lplot[-1])
)
ax.legend()
ax.grid()
fig.savefig("build/zzweiseitig_l.pdf")
ax.clear()

# plot linReg rigth
print("\nzweiseitig zylinder rechts")
m_r, b_r = ucurve_fit(linearReg, unp.nominal_values(x_rtransformed), dh1r - dh0r)
Er = (Fz_2) / (48 * m_r * I_z)
print(f"E = {Er}")
print(f"m_r = {m_r}")
print(f"b_r = {b_r}")
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(
    unp.nominal_values(x_rtransformed),
    unp.nominal_values(dh1r - dh0r) * 1e6,
    yerr=10,
    fmt=".",
    label="Messwerte",
)
ax.plot(x_rplot, unp.nominal_values(linearReg(x_rplot, m_r, b_r)) * 1e6, label="Fit")
ax.set(
    xlabel=r"$\left(4\,x^3-12\,L\,x^2+9\,L^2\,x-L^3\right) $",
    ylabel=r"$D(x) \mathbin{/} \unit{\micro\meter}$",
    xlim = (x_rplot[0],x_rplot[-1])
)
ax.legend()
ax.grid()
fig.savefig("build/zzweiseitig_r.pdf")
print(f"\nE_zz = {np.mean([El,Er])}")

#####       End Twosided zylinder rod measurements       #####


#####       Densitiy       #####
print("\nDichten")
q_Volume = q_laenge * q_breite * q_hoehe * 1e6
q_dichte = q_masse * 1e3 / q_Volume
print(f"q_dichte = {q_dichte}")

z_Volume = z_laenge * np.pi * (z_durchmesser / 2) ** 2 * 1e6
z_dichte = z_masse * 1e3 / z_Volume
print(f"z_dichte = {z_dichte}")


def relativError(xtheo, xexp):
    return ((xexp - xtheo)/xexp) * 100

dichte_messing = 8.4 
E_messing_1 = 78
E_messing_2 = 123
E_q_einseitig = ufloat(85.4, 1.2)
E_q_zweiseitig = ufloat(217, 15)
E_z_einseitig = ufloat(108.1, 3.1)
E_z_zweiseitig = ufloat(241, 12)


print(f"delta_q_dichte = {relativError(dichte_messing, q_dichte)}")
print(f"delta_z_dichte = {relativError(dichte_messing, z_dichte)}")

print(f"von delta_q_E_einseitg = {relativError(E_messing_1, E_q_einseitig)}")
print(f"bis delta_q_E_einseitg = {relativError(E_messing_2, E_q_einseitig)}")

print(f"von delta_q_E_zweiseitig = {relativError(E_messing_1, E_q_zweiseitig)}")
print(f"bis delta_q_E_zweiseitig = {relativError(E_messing_2, E_q_zweiseitig)}")

print(f"von delta_z_E_einseitg = {relativError(E_messing_1, E_z_einseitig)}")
print(f"bis delta_z_E_einseitg = {relativError(E_messing_2, E_z_einseitig)}")

print(f"von delta_z_E_zweiseitig = {relativError(E_messing_1, E_z_zweiseitig)}")
print(f"bis delta_z_E_zweiseitig = {relativError(E_messing_2, E_z_zweiseitig)}")
