import numpy as np
import matplotlib.pyplot as plt
import scipy.constants as const

# data
x1, B1 = np.genfromtxt("content/Messdaten/helmholtz1.txt", unpack=True)
x2, B2 = np.genfromtxt("content/Messdaten/helmholtz2.txt", unpack=True)
x3, B3 = np.genfromtxt("content/Messdaten/helmholtz3.txt", unpack=True)
d1, d2, d3, I, n = np.genfromtxt("content/Messdaten/helmholtz_d.txt", unpack=True)
R = d1 / 2 * 1e-3


# theory function
def B(x, d):
    return (
        n
        * ((const.mu_0 * I * R**2) / 2)
        * (
            1 / np.sqrt((R**2 + (x - d / 2) ** 2)) ** 3
            + 1 / np.sqrt((R**2 + (x + d / 2) ** 2)) ** 3
        )
    )


# transform x so that 0 is the middle of the coil
y1 = x1 - (d1 / 2)
y2 = x2 - (d2 / 2)
y3 = x3 - (d3 / 2)


# plot 1

fig1, ax1 = plt.subplots(layout="constrained")
x1_plot = np.linspace(-50, 200)

ax1.plot(y1, B1, ".", label="Messwerte")
ax1.grid()
ax1.plot(x1_plot, B(x1_plot * 1e-3, d1 * 1e-3) * 1e3, label="Theoriekurve")
ax1.set(
    xlabel=r"$y \mathbin{/} \unit{\milli\meter}$",
    ylabel=r"$B \mathbin{/} \unit{\milli\tesla}$",
)
ax1.set_xticks(range(-50, 201, 25))
ax1.set_yticks(np.arange(0, 2.5, 0.25))
ax1.legend()

fig1.savefig("build/helmholtz1.pdf")

# plot 2
fig2, ax2 = plt.subplots(layout="constrained")
ax2.grid()
x2_plot = np.linspace(-25, 200)

ax2.plot(y2, B2, ".", label="Messwerte")
ax2.plot(x2_plot, B(x2_plot * 1e-3, d2 * 1e-3) * 1e3, label="Theoriekurve")
ax2.set(
    xlabel=r"$y \mathbin{/} \unit{\milli\meter}$",
    ylabel=r"$B \mathbin{/} \unit{\milli\tesla}$",
)
ax2.set_xticks(range(-25, 201, 25))
ax2.set_yticks(np.arange(0, 2.75, 0.25))
ax2.legend()

fig2.savefig("build/helmholtz2.pdf")

# plot 3
fig3, ax3 = plt.subplots(layout="constrained")
ax3.grid()
x3_plot = np.linspace(-75, 200)

ax3.plot(y3, B3, ".", label="Messwerte")
ax3.plot(x3_plot, B(x3_plot * 1e-3, d3 * 1e-3) * 1e3, label="Theoriekurve")
ax3.set(
    xlabel=r"$y \mathbin{/} \unit{\milli\meter}$",
    ylabel=r"$B \mathbin{/} \unit{\milli\tesla}$",
)
ax3.set_xticks(range(-75, 201, 25))
ax3.set_yticks(np.arange(0, 2.5, 0.25))
ax3.legend()

fig3.savefig("build/helmholtz3.pdf")
