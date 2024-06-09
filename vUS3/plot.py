import matplotlib.pyplot as plt
import numpy as np

# Technical data
rho = 1.15  # density in grams per ccm
c_L = 1800  # speed of sound in dopplerphantom liquid in meters per second
viscosity = 12  # in mPa s
c_P = 2700  # speed of sound in prisma in meters per second
l = 30.7  # lenght inside prisma in mm
f_0 = 2e6


# theory functions
def v(x):
    return x * (c_L / (2 * f_0))


def alpha(theta):
    theta = np.deg2rad(theta)
    return np.pi / 2 - np.arcsin(np.sin(theta) * (c_L / c_P))


alphas = alpha(np.array([15, 30, 60]))
angles = np.genfromtxt("data/prismenWinkel.txt", unpack=True)  # 15 30 60
pipe_diameters = np.genfromtxt("data/pipe_diameters.txt", unpack=True)  # 7 10 16


#####       Auswertung flow velocity as a function of doppler angle       #####
###       for pipe diameter 16mm       ###
flow_velocitys, f_mean_30, f_mean_15, f_mean_60 = np.genfromtxt(
    "data/flow_velocity1.txt", unpack=True
)
df = np.array([f_mean_15, f_mean_30, f_mean_60])
v_16 = []

for a, f in zip(alphas, df):
    v_16.append(v(f / np.cos(a)))

data = np.array([f_mean_15, f_mean_30, f_mean_60, v_16[1], v_16[0], v_16[2]])
np.savetxt("data/vel_16.txt", np.column_stack(data), fmt="%.2f")

fig, ax = plt.subplots(layout="constrained")

for vel, a, f in zip(v_16, alphas, df):
    ax.plot(
        vel,
        f / np.cos(a),
        "x",
        label=r"Messwerte $\alpha =$" + f" {np.round(np.rad2deg(a),0)}",
    )
    data = np.column_stack([vel, f / np.cos(a)])
    np.savetxt(f"data/delta_cos{np.rad2deg(a)}.txt", data, fmt="%.2f")
ax.set(
    xlabel=r"$v \mathbin{/} \unit{\meter\per\second}$",
    ylabel=r"$\frac{\increment \nu}{\cos\alpha} \mathbin{/} \unit{\hertz} $",
)
ax.legend()
fig.savefig("build/vel_16.pdf")


###       for pipe diameter 7mm        ###
flow_velocitys, f_mean_30, f_mean_15, f_mean_60 = np.genfromtxt(
    "data/flow_velocity2.txt", unpack=True
)
df = np.array([f_mean_15, f_mean_30, f_mean_60])
v_7 = []

for a, f in zip(alphas, df):
    v_7.append(v(f / np.cos(a)))

data = np.array([f_mean_15, f_mean_30, f_mean_60, v_7[1], v_7[0], v_7[2]])
np.savetxt("data/vel_7.txt", np.column_stack(data), fmt="%.2f")

fig, ax = plt.subplots(layout="constrained")

for vel, a, f in zip(v_7, alphas, df):
    ax.plot(
        vel,
        f / np.cos(a),
        "x",
        label=r"Messwerte $\alpha =$" + f" {np.round(np.rad2deg(a),0)}",
    )
    data = np.column_stack([vel, f / np.cos(a)])
    np.savetxt(f"data/delta7_cos{np.rad2deg(a)}.txt", data, fmt="%.2f")
ax.set(
    xlabel=r"$v \mathbin{/} \unit{\meter\per\second}$",
    ylabel=r"$\frac{\increment \nu}{\cos\alpha} \mathbin{/} \unit{\hertz} $",
)
ax.legend()
fig.savefig("build/vel_7.pdf")


#####           Auswertung flow profile of doppler liquid           #####
meassure_depths = []
f_means = []
figs, axs = [], []
labels = []
for i in range(4):
    fig, ax = plt.subplots(layout="constrained")
    figs.append(fig)
    axs.append(ax)

###       for pipe diameter 10mm and flow velocity 3 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile1.txt", unpack=True)
meassure_depths.append(meassure_depth)
f_means.append(f_mean)
labels.append("d = 10mm, Flussgeschwindigkeit 3l/min")

###       for pipe diameter 10mm and flow velocity 6 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile2.txt", unpack=True)
meassure_depths.append(meassure_depth)
f_means.append(f_mean)
labels.append("d = 10mm, Flussgeschwindigkeit 6l/min")

###       for pipe diameter 16mm and flow velocity 3 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile3.txt", unpack=True)
meassure_depths.append(meassure_depth)
f_means.append(f_mean)
labels.append("d = 16mm, Flussgeschwindigkeit 3l/min")

###       for pipe diameter 16mm and flow velocity 6 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile4.txt", unpack=True)
meassure_depths.append(meassure_depth)
f_means.append(f_mean)
labels.append("d = 16mm, Flussgeschwindigkeit 6l/min")

a = angles[0]
velocitys = [v(np.asarray(f) / np.cos(a)) for f in f_means]
for i, fig, ax, v, depth in zip(range(4), figs, axs, velocitys, meassure_depths):
    ax.plot(
        depth,
        np.abs(np.asarray(v) * 100),
        "x",
        label=labels[i],
    )
    ax.set(
        xlabel=r"Messtiefe $x \mathbin{/} \unit{\micro\second}$",
        ylabel=r"Strömungsgeschwindikeit $v \mathbin{/} \unit{\centi\meter\second}^{-1} $",
    )
    ax.legend()
    fig.savefig("build/flow_profile" + str(i + 1) + ".pdf")
    np.savetxt(f"data/flow" + str(i + 1) + ".txt", np.column_stack([v, f_means[i], depth]), fmt="%.2f")
