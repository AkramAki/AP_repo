import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as const
import uncertainties as unp

spuleKurz = "content/Messdaten/SpuleKurz.txt"
spuleLang = "content/Messdaten/SpuleLang.txt"
Hysterese = "content/Messdaten/Hysterese.txt"
spulenWerte = "content/Messdaten/SpulenWerte.txt"

# Known values from our coils
d, n, l, I_ = np.genfromtxt(spulenWerte, unpack=True)
d1 = d[0] * 1e-3  # Umrechnung in Meter
n1 = n[0]
l1 = l[0] * 1e-3
d2 = d[1] * 1e-3
n2 = n[1]
l2 = l[1] * 1e-3
I = I_[0]  # I ist fuer beide Messungen das gleiche


# Define usefull function
def B_feld(I, l, n):
    return const.mu_0 * (n / l) * I


B_lang = (
    B_feld(I, l1, n1) * 1e3
)  # B1 is expected Value for coil1 1e3 is to convert mT not T
B_kurz = B_feld(I, l2, n2) * 1e3  # B2 is for coil2


#######             Plot Spule Lang             ######

# Get Measurement data for spuleLang
x, B = np.genfromtxt(spuleLang, unpack=True)

# Get the highest point in our data
point = B[0]
index = 0
for i in range(1, len(B) - 1):
    if point < B[i]:
        point = B[i]
        index = i

fig, ax = plt.subplots(layout="constrained")
ax.plot(x, B, ".", label="Messwerte")
ax.plot(x[index], B_lang, "*", label="Erwarteter Wert Mitte Spule")
ax.set(
    xlabel=r"$x \mathbin{/} \unit{\milli\meter}$",
    ylabel=r"$B \mathbin{/} \unit{\milli\tesla}$",
)
# Add Koordinate Systeme
ax.grid()
ax.axhline(0, color="black", linewidth=0.5)
ax.axvline(0, color="black", linewidth=0.5)

ax.legend()
fig.savefig("build/spuleLang.pdf")
#######             Ende Plot Spule Lang             ######


#######             Plot Spule Kurz             ######

# Get Measurement data for spuleKurz
x, B = np.genfromtxt(spuleKurz, unpack=True)

# Get the highest point in our data
point = B[0]
index = 0
for i in range(1, len(B) - 1):
    if point < B[i]:
        point = B[i]
        index = i

fig, ax = plt.subplots(layout="constrained")
ax.plot(x, B, ".", label="Messwerte")
ax.plot(x[index], B_kurz, "*", label="Erwarteter Wert Mitte Spule")
ax.set(
    xlabel=r"$x \mathbin{/} \unit{\milli\meter}$",
    ylabel=r"$B \mathbin{/} \unit{\milli\tesla}$",
)
# Add Koordinate Systeme
ax.grid()
ax.axhline(0, color="black", linewidth=0.5)
ax.axvline(0, color="black", linewidth=0.5)

ax.legend()
fig.savefig("build/spuleKurz.pdf")
#######             Ende Plot Spule kurz             ######


#######             Hysterese Kurve              ######


# Define Bfeld for Toroidcoil with air
def B_Toroid(I, n, r):
    return B_feld(I, 2 * const.pi * r, n)


# Get Measurement data
_I, B = np.genfromtxt(Hysterese, unpack=True)

# Calculate H for toroid in air   In a toroid coil is H = B / mu_0   where B is the expected B for our
# measured I not our measured B
H = ( #H is A/m
    B_Toroid(_I, 595, 13.5 * 1e-2) / const.mu_0
)  ###The parameters are know from our experiment n = 595 , r = 13.5cm and _I was measured

# We known that mu_0 * M = B_measured - mu_0 * H_toroid     and define M_mu0 as mu_0 * M
#       B was mT now T
M_mu0 = B * 1e-3 - const.mu_0 * H

# Split our measurements in 3 different arrays (up,down,up)
index = (0, 0)  # index of sättigung
index2 = (0, 0)  # index of our Remanenz (I = 0)
index3 = 0  # index of our right koerzitig thing (B = 0)
vz = 1
for i in range(0, len(_I) - 1):
    if vz * _I[i] > vz * _I[i + 1]:
        if index[0] == 0:
            index = i, 0
        else:
            index = index[0], i
        vz = -vz
    if _I[i] == 0:
        if index2[0] == 0:
            index2 = i, 0
        else:
            index2 = index2[0], i
    if B[i] == 0:
        index3 = i

#Change H to A/m  1e3  and convert back later
H *= 1e-3

H1 = H[0 : index[0]]
H2 = H[index[0] + 1 : index[1]]
H3 = H[index[1] + 1 :]

M1 = M_mu0[0 : index[0]]
M2 = M_mu0[index[0] + 1 : index[1]]
M3 = M_mu0[index[1] + 1 :]

# _B1 = B[1 : index[0] - 1]
# _B2 = B[index[0] + 1 : index[1] - 1]
# _B3 = B[index[1] + 1 :]


####         plot H against M * mu_0 for Hysterese curve  ####
fig, ax = plt.subplots(layout="constrained")

#  plot H against M * mu_0 while outer field decreases
ax.plot(H2, M2, ".", label="Hysteresekurve")

# plot H against M * mu_0 while outer field increases
ax.plot(H3, M3, ".", label="Hysteresekurve")

# plot neukurve
ax.plot(H1, M1, ".", label="Neukurve")

###plot special points ###
# highest and lowest value (Sättigung)
ax.plot(
    [H[index[0]], H[index[1]]],
    [M_mu0[index[0]], M_mu0[index[1]]],
    "*",
    label="Sättigung",
)
# plot remanenz (I = 0)
ax.plot(
    [H[index2[0]], H[index2[1]]],
    [M_mu0[index2[0]], M_mu0[index2[1]]],
    "*",
    label="Remanenz",
)
# plot koerzitif force (B = 0)
ax.plot(
    [H[index3], -H[index3]],
    [M_mu0[index3], M_mu0[index3]],
    "*",
    label="Koerzitivfeldstärke", 
)

# Add Koordinate Systeme
ax.grid()
ax.axhline(0, color="black", linewidth=0.5)
ax.axvline(0, color="black", linewidth=0.5)

ax.set(
    xlabel=r"$H \mathbin{/} \unit{\ampere\per\meter} * 1e3$",
    ylabel=r"$M \cdot \mu_0 \mathbin{/} \unit{\tesla}$",
)

# get handles and labels
handles, labels = plt.gca().get_legend_handles_labels()
# specify order of items in legend       [0,1,2] "einmal nach rechts schieben|
order = [2, 0, 1]

ax.legend()
fig.savefig("build/Hysterese.pdf")
#Convert H back to A/m as mentioned before 
H *= 1e3
#######             Ende Hysterese Kurve              ######

l_1 = unp.ufloat(l1, 0.01)
I_1 = unp.ufloat(I, 0.1)

l_2 = unp.ufloat(l2, 0.01)
I_2 = unp.ufloat(I, 0.1)

print(B_feld(I_1, l_1, n1))
print(B_feld(I_2, l_2, n2))

# n = 595 , r = 13.5 cm
I_saettigung1 = unp.ufloat(_I[index[0]], 0.1)
I_saettigung2 = unp.ufloat(_I[index[1]], 0.1)
I_koerzitif = unp.ufloat(_I[index3], 0.1)
I_remanenz1 = unp.ufloat(_I[index2[0]], 0.1)
I_remanenz2 = unp.ufloat(_I[index2[1]], 0.1)

print("Saettigung1 = ", B[index[0]] - B_Toroid(I_saettigung1, 595, 13.5 * 1e-2) * 1e3)
print("Saettigung2 = ", B[index[1]] - B_Toroid(I_saettigung2, 595, 13.5 * 1e-2) * 1e3)
print("Koerzitif1 = ", B_Toroid(I_koerzitif, 595, 13.5 * 1e-2) / const.mu_0)
print("Remanenz1 = ", B[index2[0]] - B_Toroid(I_remanenz1, 595, 13.5 * 1e-2) * 1e3)
print("Remanenz2 = ", B[index2[1]] - B_Toroid(I_remanenz2, 595, 13.5 * 1e-2) * 1e3)


##Polyfit for differential permeability
#M1 is Magnetisierung for Neukurve and H1 is the correct H for Neukurve
H1 = H[0 : index[0]+1]
M1 = M_mu0[0 : index[0]+1]
c = np.polyfit(H1,M1, deg=5)
print("Highest power Coefficieant first: ", c)
x = np.linspace(H[0],H[-1], 100)
ax.plot(x * 1e-3, np.polyval(c,x), label="FitFkt")
ax.legend()
fig.savefig("build/Hysterese_With_Polynom.pdf")

def poly_prime(_c):
    n = len(_c)
    c = _c[0:n-1]  #n-1 cause the last c is 0 after a derivitive
    for i in range(0,n-1):
        c[i] *= (n-1-i)
    return c
print("Highest power Coefficieant first: ", poly_prime(c)) 

#p is in T and an approximation for B so 1e3 changes to mT
print("DiffPermea für H = 0: " , 1/const.mu_0 * np.polyval(poly_prime(c),0)) 
print("DiffPermea für H = 6.59: " , 1/const.mu_0 * np.polyval(poly_prime(c),6.59)) 
print(69.35 * 6.59 * const.mu_0)