import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
from ucurve_fit import ucurve_fit


def e(x, a, b):
    return b * unp.exp(a * x)


def lin(x, a, b):
    return a * x + b


def half_time(l):
    return -np.log(2) / l


A_0 = ufloat(243, np.sqrt(243)) / 900
####            Vanadium Auswertung             ####
# data
N = np.genfromtxt("data/vanadium.txt", unpack=True)
dN = np.sqrt(N)
N = unp.uarray(N, dN)
dT, measurment_Count = 30, 30  # 30 meassurements with time Intervall 30s
time_stamps = np.arange(dT, (dT * measurment_Count + 1), dT)
A = N / dT - A_0
ln_A = unp.log(A)
data = [
    unp.nominal_values(N),
    unp.std_devs(N),
    unp.nominal_values(ln_A),
    unp.std_devs(ln_A),
]
np.savetxt("data/vanadium_aktivität.txt", np.column_stack(data), fmt="%.2f")

params = ucurve_fit(lin, time_stamps, ln_A)
print(
    f"lambda = {params[0]}",
    f"ln_A_0 = {params[1]}",
    f"A_0 = {unp.exp(params[1])}",
    f"t_1/2 = {half_time(params[0])}",
)

fig, ax = plt.subplots(1, 1, layout="constrained")
t_plot = np.linspace(time_stamps[0], time_stamps[-1])

ax.plot(t_plot, lin(t_plot, *unp.nominal_values(params)), label="Fit")
ax.errorbar(
    time_stamps,
    unp.nominal_values(ln_A),
    yerr=unp.std_devs(ln_A),
    fmt=".",
    label="Messwerte",
)
ax.set(xlabel=r"$t \mathbin{/} \unit{\second} $", ylabel=r"$\ln(A)$")
ax.legend()
fig.savefig("build/vanadium.pdf")
print(f"Vanadium error = {(half_time(params[0])-ufloat(224.58,0.0))/ufloat(224.58,0.0)}")


####            Rhodium Auswertung             ####
# data
N = np.genfromtxt("data/rhodium.txt", unpack=True)
dN = np.sqrt(N)
N = unp.uarray(N, dN)
dT, measurment_Count = 20, 37  # 37 meassurements with time Intervall 20s
time_stamps = np.arange(dT, (dT * measurment_Count + 1), dT)
A = N / dT - A_0
ln_A = unp.log(A)
data = [
    unp.nominal_values(N),
    unp.std_devs(N),
    unp.nominal_values(ln_A),
    unp.std_devs(ln_A),
]
np.savetxt("data/rhodium_aktivität.txt", np.column_stack(data), fmt="%.2f")

# plot
fig_all, ax_all = plt.subplots(1, 1, layout="constrained")
fig, ax = plt.subplots(1, 1, layout="constrained")
ax.axvline(x=280, label=r"$t^*_2 $", ls=":", color="#ff7f0e")
ax.axvline(x=200, label=r"$t^*_1 $", ls=":", color="g")
ax_all.axvline(x=280, label=r"$t^*_2 $", ls=":", color="#ff7f0e")
ax_all.axvline(x=200, label=r"$t^*_1 $", ls=":", color="g")
ax.errorbar(
    time_stamps,
    unp.nominal_values(ln_A),
    yerr=unp.std_devs(ln_A),
    fmt=".",
    label="Messwerte",
)
ax_all.errorbar(
    time_stamps,
    unp.nominal_values(ln_A),
    yerr=unp.std_devs(ln_A),
    fmt=".",
    label="Messwerte",
)
ax.set(xlabel=r"$t \mathbin{/} \unit{\second} $", ylabel=r"$\ln(A)$")
ax_all.set(xlabel=r"$t \mathbin{/} \unit{\second} $", ylabel=r"$\ln(A)$")
ax.legend()
fig.savefig("build/rhodium.pdf")

# long plot
time_stamps_long = time_stamps[time_stamps > 280]
ln_A_long = ln_A[(len(ln_A) - len(time_stamps_long)) :]
# time_stamps_long = np.concatenate(
#    (time_stamps_long[time_stamps_long < 630], time_stamps_long[time_stamps_long > 680])
# )
# ln_A_long = ln_A_long[ln_A_long > -0.5]
params = ucurve_fit(lin, time_stamps_long, ln_A_long)
print(
    f"lambda_long = {params[0]}",
    f"ln_A_long = {params[1]}",
    f"A_long = {unp.exp(params[1])}",
    f"t_long = {half_time(params[0])}",
)
t_plot = np.linspace(time_stamps_long[0], time_stamps_long[-1])

fig, ax = plt.subplots(1, 1, layout="constrained")
ax.errorbar(
    time_stamps_long,
    unp.nominal_values(ln_A_long),
    yerr=unp.std_devs(ln_A_long),
    fmt=".",
    label="Messwerte",
)
ax.plot(t_plot, lin(t_plot, *unp.nominal_values(params)), label="Fit")
t_plot = np.linspace(20, time_stamps_long[-1])
ax_all.plot(
    t_plot, lin(t_plot, *unp.nominal_values(params)), label="Fit langlebiger Zerfall"
)
ax.set(xlabel=r"$t \mathbin{/} \unit{\second} $", ylabel=r"$\ln(A)$")
ax.legend()
fig.savefig("build/rhodium_long.pdf")

# short plot
time_stamps_short = time_stamps[time_stamps < 200]
A_correction = unp.uarray(
    [unp.nominal_values(e(t, *params)) for t in time_stamps_short],
    [unp.std_devs(e(t, *params)) for t in time_stamps_short],
)
ln_A_short = unp.log(A[: len(time_stamps_short)] - A_correction)
params = ucurve_fit(lin, time_stamps_short, ln_A_short)
print(
    f"lambda_short = {params[0]}",
    f"ln_A_short = {params[1]}",
    f"A_short = {unp.exp(params[1])}",
    f"t_short = {half_time(params[0])}",
)
t_plot = np.linspace(time_stamps_short[0], time_stamps_short[-1])

fig, ax = plt.subplots(1, 1, layout="constrained")
ax.errorbar(
    time_stamps_short,
    unp.nominal_values(ln_A_short),
    yerr=unp.std_devs(ln_A_short),
    fmt=".",
    label="Messwerte",
)
ax_all.errorbar(
    time_stamps_short,
    unp.nominal_values(ln_A_short),
    yerr=unp.std_devs(ln_A_short),
    fmt=".",
    label="kurzlebiger Zerfall",
)
ax.plot(t_plot, lin(t_plot, *unp.nominal_values(params)), label="Fit")
t_plot = np.linspace(time_stamps_short[0], 350)
ax_all.plot(
    t_plot, lin(t_plot, *unp.nominal_values(params)), label="Fit  kurzlebiger Zerfall"
)
ax.set(xlabel=r"$t \mathbin{/} \unit{\second} $", ylabel=r"$\ln(A)$")
ax.legend()
ax_all.legend()
fig.savefig("build/rhodium_short.pdf")
fig_all.savefig("build/rhodium_all")
print(f"error = {(half_time(params[0])-ufloat(42.3,0.4))/ufloat(42.3,0.4)}")
