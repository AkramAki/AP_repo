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
ax.plot(x, B, ".", label="Messdaten")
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
ax.plot(x, B, ".", label="Messdaten")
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
H = (
    B_Toroid(_I, 595, 13.5 * 1e2) / const.mu_0 * 1e3
)  ###The parameters are know from our experiment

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

H1 = H[1 : index[0] - 1]
H2 = H[index[0] + 1 : index[1] - 1]
H3 = H[index[1] + 1 :]
_B1 = B[1 : index[0] - 1]
_B2 = B[index[0] + 1 : index[1] - 1]
_B3 = B[index[1] + 1 :]


# plot H against B for Hysterese curve
fig, ax = plt.subplots(layout="constrained")
# plot the graph itself
ax.plot(
    H2, _B2, ".", label="Hysteresekurve"
)  # plot H against B while outer field decreases
ax.plot(
    H3, _B3, ".", label="Hysteresekurve"
)  # plot H against B while outer field increases
ax.plot(H1, _B1, ".", label="Neukurve")  # plot neukurve

###plot special points ###
# highest and lowest value (Sättigung)
ax.plot([H[index[0]], H[index[1]]], [B[index[0]], B[index[1]]], "*", label="Sättigung")
# plot remanenz (I = 0)
ax.plot(
    [H[index2[0]], H[index2[1]]], [B[index2[0]], B[index2[1]]], "*", label="Remanenz"
)
# plot koerzitif force (B = 0)
ax.plot([H[index3], -H[index3]], [B[index3], B[index3]], "*", label="Koerzitivkraft")

# Add Koordinate Systeme
ax.grid()
ax.axhline(0, color="black", linewidth=0.5)
ax.axvline(0, color="black", linewidth=0.5)

ax.set(
    xlabel=r"$H \mathbin{/} \unit{\ampere\per\meter}$",
    ylabel=r"$B \mathbin{/} \unit{\milli\tesla}$",
)

# get handles and labels
handles, labels = plt.gca().get_legend_handles_labels()
# specify order of items in legend       [0,1,2] "einmal nach rechts schieben|
order = [2, 0, 1]

ax.legend()
fig.savefig("build/Hysterese.pdf")
#######             Ende Hysterese Kurve              ######

l_1 = unp.ufloat(l1, 0.05)
I_ = unp.ufloat(I, 0.1)

print(B_feld(I_, l_1, n1))
