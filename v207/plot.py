import matplotlib.pyplot as plt
import numpy as np
import uncertainties as unp

t_runter, t_hoch = np.genfromtxt("data/kugelKlein.txt", unpack=True)
t = np.concatenate((t_runter, t_hoch))
reactionTime = 0  # milliseconds

# mittelwert
mean_t_kl = np.mean(t)

# standard deviation
std_t_kl = np.std(t)

error_t_kl = std_t_kl + reactionTime

print("Mean of t_klein and error", mean_t_kl, error_t_kl)

t_runter, t_hoch = np.genfromtxt("data/kugelGross.txt", unpack=True)
t = np.concatenate((t_runter, t_hoch))

# mittelwert
mean_t_gr = np.mean(t)

# standard deviation
std_t_gr = np.std(t)

error_t_gr = std_t_gr + reactionTime

print("Mean of t_groß and error", mean_t_gr, error_t_gr)


def volume(r):
    return 4 / 3 * np.pi * r * r * r


r_klein = unp.ufloat(
    15.595 / 2 / 10, 0.005
)  # /10 for converting to centimeter from millimeter
r_gross = unp.ufloat(15.77 / 2 / 10, 0.005)  # /2 for changing diameter to radius
print("V_klein und V_groß", volume(r_klein), volume(r_gross))
m_klein = unp.ufloat(4.4531, 0)
m_gross = unp.ufloat(4.9528, 0)
rho_kl = m_klein / volume(r_klein)
rho_gr = m_gross / volume(r_gross)
print("Rho klein: ", rho_kl, "   Rho groß: ", rho_gr)

T_kl = unp.ufloat(mean_t_kl, error_t_kl)
rho_Fl = unp.ufloat(0.998, 0)  # density water
K_kl = unp.ufloat(0.07640, 0)
viscosity = K_kl * (rho_kl - rho_Fl) * T_kl
print("Viskosität: ", viscosity)

T_gr = unp.ufloat(mean_t_gr, error_t_gr)
print("Apparaturkonstante von Kugel groß", viscosity / ((rho_gr - rho_Fl) * T_gr))

# d is diameter of fall pipe      s is falldistance
# viscosity was calculatet for room Temperature    viscosity_max is for our highest temperatur from temp.py
d = unp.ufloat(15.9417, 0)  # in mm
s = unp.ufloat(50, 0)  # in mm
viscosity_max = unp.ufloat(0.65, 0.04)

print(
    "Reynoldszahl für die kleine Kugel bei Raumtemperatur: ",
    (d * rho_Fl * s) / (viscosity * T_kl),
)
print(
    "Reynoldszahl für die große Kugel bei T = 52.9 grad Celsius: ",
    (d * rho_Fl * s * 2) / (viscosity_max * T_gr),
)
