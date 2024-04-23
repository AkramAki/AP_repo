import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat

#get data
f, U, dU = np.genfromtxt("data/data1.txt", unpack=True)
materials = ["Dy230", "Gd230", "Nd230"]
R_ohne, R_mit, U_ohne, U_mit, U_minimiert, gewicht = np.genfromtxt("data/data2.txt", unpack=True)
l_gesamt = ufloat(5.6, 0.1) #Länge der Probe gesamt #nach Pascal Gedächnis
l = ufloat(5.3, 0.1) #Länge der Probe in Spule in cm
d = ufloat(0.7, 0.1) #Durchmesser der Probe in cm

#scale data

#calculate delta R for every Material
gewicht = gewicht[::3]
R_ohne = R_ohne.reshape(3, 3)
R_mit = R_mit.reshape(3, 3)
U_ohne = U_ohne.reshape(3, 3)
U_mit = U_mit.reshape(3, 3)
U_minimiert = U_minimiert.reshape(3, 3)

R_ohne = np.mean(R_ohne, axis=1)
R_mit = np.mean(R_mit, axis=1)
U_ohne = np.mean(U_ohne, axis=1)
U_mit = np.mean(U_mit, axis=1)
U_minimiert = np.mean(U_minimiert, axis=1)

delta_R = R_ohne - R_mit
print(delta_R)

fig, ax = plt.subplots(layout="constrained")
ax.plot(f, U, "x")
fig.savefig("build/test.pdf")