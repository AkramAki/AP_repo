import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
import scipy
from ucurve_fit import ucurve_fit


# theory
def lin(x, m, b):
    return m * x + b


# get wavelenghts
violett, green, yellow, red, blue = np.genfromtxt("data/lambda.txt")
wavelenghts_bgyrv = [blue, green, yellow, red, violett] #for calculation h

######### a #########

# data
U, I, dI = np.genfromtxt("data/a.txt", unpack=True)
U_linreg = np.array(U[0:21])
I_linreg = unp.uarray(np.sqrt(I[0:21]), np.sqrt(dI[0:21]))
a = [(u, i) for u, i in zip(U, I)]

# linreg
params = ucurve_fit(lin, U_linreg, I_linreg)
U_plot = np.linspace(-1.2, 0)
print("Parameters for Blue Light")
print(f"m = {params[0]}")
print(f"b = {params[1]}")
U_0_blue = -params[1]/ params[0]  # 0 = mx + b  <=>  -b/m = x
U_grenz = [] #array for plotting all U_grenz at the end
U_grenz.append(U_0_blue)
print(f"Grenzspannung U = {U_0_blue} \n")

# plot data
fig, ax = plt.subplots(layout="constrained")
ax.errorbar(U, I, yerr=dI, fmt=".", label="Messwerte")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$I \mathbin{/} \unit{\nano\ampere}$",
)
ax.legend()
fig.savefig("build/a1.pdf")

ax.clear()
ax.errorbar(
    U_linreg,
    unp.nominal_values(I_linreg),
    yerr=unp.std_devs(I_linreg),
    fmt="x",
    label="Messwerte",
)
ax.plot(U_plot, lin(U_plot, *unp.nominal_values(params)), label="Fit")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$\sqrt{I} \mathbin{/} \sqrt{\unit{\nano\ampere}}$",
)
ax.legend()
fig.savefig("build/a2.pdf")

######### b #########

# data
U2, dU2, I2, dI2 = np.genfromtxt("data/b.txt", unpack=True)
b = [(u, i) for u, i in zip(U2, I2)]

# plot data
ax.clear()
ax.errorbar(U, I, yerr=dI, fmt=".", label="100% Intensität")
ax.errorbar(U2, I2, yerr=dI2, fmt=".", label="50% Intensität")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$I \mathbin{/} \unit{\nano\ampere}$",
)
ax.legend()
fig.savefig("build/b.pdf")

ratio = []
u = []
for A in a:
    for B in b:
        if A[0] == B[0]:
            ratio.append(A[1] / B[1])
            u.append(A[0])
data = np.array([u, ratio])
np.savetxt("data/ratio.txt", np.column_stack(data), fmt="%2.2f")


######### c #########

# data green
U, dU, I, dI = np.genfromtxt("data/c_green.txt", unpack=True)
U_linreg = np.array(U)
I_linreg = unp.uarray(np.sqrt(I), np.sqrt(dI))
# linreg
params = ucurve_fit(lin, U_linreg, I_linreg)
U_plot = np.linspace(U[0] - 0.1, U[-1] + 0.1)
print("Parameters for Green Light")
print(f"m = {params[0]}")
print(f"b = {params[1]}")
U_0_green = -params[1]/ params[0]  # 0 = mx + b  <=>  -b/m = x
U_grenz.append(U_0_green)
print(f"Grenzspannung U = {U_0_green} \n")

ax.clear()
ax.errorbar(
    U_linreg,
    unp.nominal_values(I_linreg),
    yerr=unp.std_devs(I_linreg),
    fmt="x",
    label="Messwerte",
)
ax.plot(U_plot, lin(U_plot, *unp.nominal_values(params)), label="Fit")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$\sqrt{I} \mathbin{/} \sqrt{\unit{\nano\ampere}}$",
)
ax.legend()
fig.savefig("build/c_green.pdf")


# data yellow
U, dU, I, dI = np.genfromtxt("data/c_yellow.txt", unpack=True)
U_linreg = np.array(U)
I_linreg = unp.uarray(np.sqrt(I), np.sqrt(dI))
# linreg
params = ucurve_fit(lin, U_linreg, I_linreg)
U_plot = np.linspace(U[0] - 0.1, U[-1] + 0.1)
print("Parameters for Yellow Light")
print(f"m = {params[0]}")
print(f"b = {params[1]}")
U_0_yellow = -params[1]/ params[0]  # 0 = mx + b  <=>  -b/m = x
U_grenz.append(U_0_yellow)
print(f"Grenzspannung U = {U_0_yellow} \n")

ax.clear()
ax.errorbar(
    U_linreg,
    unp.nominal_values(I_linreg),
    yerr=unp.std_devs(I_linreg),
    fmt="x",
    label="Messwerte",
)
ax.plot(U_plot, lin(U_plot, *unp.nominal_values(params)), label="Fit")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$\sqrt{I} \mathbin{/} \sqrt{\unit{\nano\ampere}}$",
)
ax.legend()
fig.savefig("build/c_yellow.pdf")


# data red
U, dU, I, dI = np.genfromtxt("data/c_red.txt", unpack=True)
U_linreg = np.array(U)
I_linreg = unp.uarray(np.sqrt(I), np.sqrt(dI))
# linreg
params = ucurve_fit(lin, U_linreg, I_linreg)
U_plot = np.linspace(U[0] - 0.1, U[-1] + 0.1)
print("Parameters for Red Light")
print(f"m = {params[0]}")
print(f"b = {params[1]}")
U_0_red = -params[1]/ params[0]  # 0 = mx + b  <=>  -b/m = x
U_grenz.append(U_0_red)
print(f"Grenzspannung U = {U_0_red} \n")

ax.clear()
ax.errorbar(
    U_linreg,
    unp.nominal_values(I_linreg),
    yerr=unp.std_devs(I_linreg),
    fmt="x",
    label="Messwerte",
)
ax.plot(U_plot, lin(U_plot, *unp.nominal_values(params)), label="Fit")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$\sqrt{I} \mathbin{/} \sqrt{\unit{\nano\ampere}}$",
)
ax.legend()
fig.savefig("build/c_Red.pdf")


# data violett
U, dU, I, dI = np.genfromtxt("data/c_violett.txt", unpack=True)
U_linreg = np.array(U)
I_linreg = unp.uarray(np.sqrt(I), np.sqrt(dI))
# linreg
params = ucurve_fit(lin, U_linreg, I_linreg)
U_plot = np.linspace(U[0] - 0.1, U[-1] + 0.1)
print("Parameters for violett Light")
print(f"m = {params[0]}")
print(f"b = {params[1]}")
U_0_violett = -params[1]/ params[0]  # 0 = mx + b  <=>  -b/m = x
U_grenz.append(U_0_violett)
print(f"Grenzspannung U = {U_0_violett} \n")

ax.clear()
ax.errorbar(
    U_linreg,
    unp.nominal_values(I_linreg),
    yerr=unp.std_devs(I_linreg),
    fmt="x",
    label="Messwerte",
)
ax.plot(U_plot, lin(U_plot, *unp.nominal_values(params)), label="Fit")
ax.set(
    xlabel=r"$U \mathbin{/} \unit{\volt}$",
    ylabel=r"$\sqrt{I} \mathbin{/} \sqrt{\unit{\nano\ampere}}$",
)
ax.legend()
fig.savefig("build/c_violett.pdf")


frequence = [scipy.constants.c / w for w in wavelenghts_bgyrv] #blue, green, yellow, red, violett
frequence = [f / 1e5 for f in frequence]  #for nm to 10^14
params = ucurve_fit(lin, frequence, U_grenz)
print("Parameters for calculating h with Red")
print(f"m = {params[0]}")
print(f"b = {params[1]}")
h = params[0] * scipy.constants.e
print(f"h = {h}")
print(f"h_lit = {scipy.constants.h}")
f_plot = np.linspace(np.min(frequence), np.max(frequence)) 
ax.clear()
ax.errorbar(frequence[0], unp.nominal_values(U_grenz[0]), fmt=".", color='blue', label="Blau", )
ax.errorbar(frequence[1], unp.nominal_values(U_grenz[1]), fmt=".", color= 'green', label="Grün")
ax.errorbar(frequence[2], unp.nominal_values(U_grenz[2]), fmt=".", color= 'yellow', label="Gelb")
ax.errorbar(frequence[3], unp.nominal_values(U_grenz[3]), fmt=".", color= 'red', label="Rot")
ax.errorbar(frequence[4], unp.nominal_values(U_grenz[4]), fmt=".", color= 'violet', label="Violett")
ax.plot(f_plot, lin(f_plot, *unp.nominal_values(params)), label="Fit mit Rot")

#frequence = np.concatenate((frequence[:3], [frequence[-1]])) #blue, green, yellow, violett
#U_grenz = np.concatenate((U_grenz[:3], [U_grenz[-1]]))
#params = ucurve_fit(lin, frequence, U_grenz)
#
#ax.plot(f_plot, lin(f_plot, *unp.nominal_values(params)), label="Fit ohne Rot")
#print("Parameters for calculating h without Red")
#print(f"m = {params[0]}")
#print(f"b = {params[1]}")
#print(f"h = {params[0] * scipy.constants.e}")
#print(f"h_lit = {scipy.constants.h}")

ax.set(
    xlabel=r"$f \mathbin{/} \unit{\Hz} \cdot {10}^{14}$",
    ylabel=r"$U_{\text{Grenz}} \mathbin{/} \unit{\volt}$",
)
ax.legend() 
fig.savefig("build/c_h.pdf")

print(f"Relative Error of h = {np.abs(np.abs(h * 1e-14) - scipy.constants.h) / scipy.constants.h}")