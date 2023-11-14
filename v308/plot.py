import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as const

spuleKurz = "content/Messdaten/SpuleKurz.txt"
spuleLang = "content/Messdaten/SpuleLang.txt"
Hysterese = "content/Messdaten/Hysterese.txt"
spulenWerte = "content/Messdaten/SpulenWerte.txt"

#Known values from our coils
d, n, l, I_= np.genfromtxt(spulenWerte, unpack=True)
d1 = d[0] * 1e-3 #Umrechnung in Meter
n1 = n[0]
l1 = l[0] * 1e-3
d2 = d[1] * 1e-3
n2 = n[1]
l2 = l[1] * 1e-3
I = I_[0]  #I ist fuer beide Messungen das gleiche

#Define usefull function 
def B_feld(I,l,n):
    return const.mu_0 * (n / l) * I
B1 = B_feld(I,l1,n1) * 1e3  #B1 is expected Value for coil1 1e3 is to convert mT not T
B2 = B_feld(I,l2,n2) * 1e3  #B2 is for coil2

#Get Measurement data for spuleLang
x, B = np.genfromtxt(spuleLang, unpack=True)

z1, z2 = x[0], x[-1]

#Plot Spule Lang
fig, ax = plt.subplots(layout="constrained")
ax.plot(x, B, ".", label="Messdaten")
ax.plot([z1, z2], [B1, B1], label="Erwarteter Wert in der Mitte")
ax.set(xlabel = "x[mm]",ylabel= "B[mT]")
ax.legend()
fig.savefig("build/spuleLang.pdf")

#Get Measurement data for spuleKurz
x, B = np.genfromtxt(spuleKurz, unpack=True)

z1, z2 = x[0], x[-1]

#Plot Spule Lang
fig, ax = plt.subplots(layout="constrained")
ax.plot(x, B, ".", label="Messdaten")
ax.plot([z1, z2], [B2, B2], label="Erwarteter Wert in der Mitte")
ax.set(xlabel = "x[mm]",ylabel= "B[mT]")
ax.legend()
fig.savefig("build/spuleKurz.pdf")


#Hysterese Kurve 

#Define Bfeld for Toroidcoil with air
def B_Toroid(I, n, r):
    return B_feld(I,2 * const.pi * r, n )

#Get Measurement data
_I, B = np.genfromtxt(Hysterese, unpack=True)
B = B * 1e-3 #Konvert to T from mT

#Calculate H for toroid in air   In a toroid coil is H = B / mu_0   where B is the expected B for our 
# measured I not our measured B 
H = B_Toroid(_I, 595, 13.5 * 1e2) / const.mu_0

#Split our measurements in 3 different arrays
index = (0,0)
vz = 1
for i in range(0,len(_I) - 1):
    if(vz * _I[i] > vz * _I[i+1]):
        if(index[0] == 0):
            index = i,0
        else:
            index = index[0],i
        vz = -vz

H1 = H[1 : index[0]]
H2 = H[index[0]+1 : index[1]]
H3 = H[index[1]+1 : ]
_B1 = B[1 : index[0]]
_B2 = B[index[0]+1 : index[1]]
_B3 = B[index[1]+1 : ]

#plot H against B for Hysterese curve
fig, ax = plt.subplots(layout="constrained")
ax.plot(H2, _B2, ".", label=".")
ax.plot(H3, _B3, ".", label=".")
ax.plot(H1, _B1, ".", label=".")
ax.set(xlabel = "H",ylabel= "B")
ax.legend()
fig.savefig("build/Hystere.pdf")