from re import X
import matplotlib.pyplot as plt
import numpy as np
import uncertainties as unp


# theory functions
def U(w, U_0, L, C, R):
    return (U_0)/(  ( (1-L*C*w*w)**2 + (w*R*C)**2 )**(1/2)   )

# data
f, U_c, V_div = np.genfromtxt("data/c.txt", unpack=True)
U_c = U_c * V_div 
U_0 = np.genfromtxt("data/u0.txt", unpack=True)
R1, R2, L, C = np.genfromtxt("data/werteGeraet1.txt", unpack=True)

L *= 1e-3  # change from mH to H
C *= 1e-9  # change from nF to F
f *= 1e3   # change from kHz to Hz

R1 = unp.ufloat(R1[0],R1[1])
R2 = unp.ufloat(R2[0],R2[1])
L = unp.ufloat(L[0],L[1])
C = unp.ufloat(C[0],C[1])

# errors
dU = 0.2 * V_div

# plots
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(f * 1e-3, U_c, yerr=dU, fmt="x", label="Messwerte")

f_plot = np.linspace(f[0], f[-1], 150)
U_plot = U(2* np.pi * f_plot, U_0, L, C, R2)
U_plot = [i.nominal_value for i in U_plot]
#U_resonanz = U(w_resonanz, U_0, L, C, R2)
#U_resonanz = [U_resonanz.nominal_value]
#yticks = list(plt.yticks()[0]) + [17]  #16 V is U_res that was measured
#plt.yticks(np.array(yticks),minor=True)
#xticks = list(plt.xticks()[0]) + [26]  #26 kHz is f_res that was measured
#plt.xticks(np.array(xticks),minor=True)
ax.plot(f_plot * 1e-3, U_plot, label="Theoriekurve")

ax.set(
    xlabel=r"$f \mathbin{/} \unit{\kilo\hertz}$",
    ylabel=r"$U \mathbin{/} \unit{\volt}$",
    xlim=(f[0] * 1e-3, f[-1] * 1e-3)
)
ax.legend()
ax.grid()
fig.savefig("build/c.pdf")

w_resonanz = ((1)/(L * C) - (R2 * R2)/(2* L * L)) ** (1/2)
print("w_resonanz: ",w_resonanz)
print("also f_resonanz: ", w_resonanz / (2* np.pi))
q_theo = 1/R2 * (L/C)**(1/2)
q_exp = 3.4 * 5 / U_0
print("Theoretische Güte: ", q_theo)
print("experimentelle Güte: ", q_exp)
freq = unp.ufloat(2.661,0.004)
print("Relativ error 1-(f_theo-f_exp)", 1-(freq/2.6))
print("Relativ error 1-(q_theo-q_exp)", 1-(q_theo/q_exp))
print((R2*R2)/(2 * L * L))
print((1)/(L * C))
print(U_c) 