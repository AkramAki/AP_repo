import matplotlib.pyplot as plt
import numpy as np
from uncertainties import ufloat
import uncertainties.unumpy as unp
import matplotlib.pyplot as plt
import scipy.constants as const


def relativError(x_exp, x_theo):
    return (np.abs(x_exp) - np.abs(x_theo)) / np.abs(x_exp) * 100


# theory
def K(x, y):
    return (x**2 - y**2) / (x**2 + y**2)


# data for l1
T1, T2 = np.genfromtxt("data/l1_a.txt", unpack=True)
T_plus, T_minus = np.genfromtxt("data/l1_b.txt", unpack=True)
T_sb, T_sg = np.genfromtxt("data/l1_c.txt", unpack=True)
l1, l2, dl = np.genfromtxt("data/l.txt", unpack=True)
q = 1 / np.sqrt(10)
g = const.g  # gravity constans on earth

# scale data
l1 *= 1e-2
l2 *= 1e-2
dl *= 1e-2
T1 /= 5
T2 /= 5
T_minus /= 5
T_plus /= 5
T_sb /= 5
T_sg /= 5

# create ufloats
T1 = unp.uarray(np.mean(T1), q * np.std(T1))
T2 = unp.uarray(np.mean(T2), q * np.std(T2))
T_plus = unp.uarray(np.mean(T_plus), q * np.std(T_plus))
T_minus = unp.uarray(np.mean(T_minus), q * np.std(T_minus))
T_sb = unp.uarray(np.mean(T_sb), q * np.std(T_sb))
T_sg = unp.uarray(np.mean(T_sg), q * np.std(T_sg))
l1 = ufloat(l1, dl)

# calculate the frequencies and T
k = (T_plus**2 - T_minus**2) / (T_plus**2 + T_minus**2)
w_plus = 2 * np.pi / T_plus
w_minus = 2 * np.pi / T_minus
w_ptheo = unp.sqrt(g / l1)
w_ntheo = unp.sqrt((g * (1 + k)) / (l1 * (1 - k)))
T_ptheo = 2 * np.pi * unp.sqrt(l1 / g)
T_ntheo = 2 * np.pi * unp.sqrt((l1 * (1 - k)) / (g * (1 + k)))
w_sb = 2 * np.pi / T_sb
w_sbtheo = w_ntheo - w_ptheo
T_sbtheo = 2 * np.pi / w_sbtheo
w_sg = 2 * np.pi / T_sg

# print data
print("L1")
print(f"T1 = {T1}")
print(f"T2 = {T2}")
print(f"T_plus = {T_plus}")
print(f"T_minus = {T_minus}")
print(f"T_sb = {T_sb}")
print(f"T_sg = {T_sg}")
print(f"w_sg = {w_sg}")
print(f"w+ = {w_plus}")
print(f"w- = {w_minus}")
print(f"k = {K(T_plus, T_minus)}")
print(f"T_ptheo = {T_ptheo}")
print(f"T_ntheo = {T_ntheo}")
print(f"w_ptheo = {w_ptheo}")
print(f"w_ntheo = {w_ntheo}")
print(f"w_sb = {w_sb}")
print(f"T_sb = {T_sb}")
print(f"w_sbtheo = {w_sbtheo}")
print(f"T_sbtheo = {T_sbtheo}")
print(f"Relative Error T_plus  = {relativError(T_plus, T_ptheo)}")
print(f"Relative Error T_minus  = {relativError(T_minus, T_ntheo)}")
print(f"Relative Error w_plus  = {relativError(w_plus, w_ptheo)}")
print(f"Relative Error w_minus  = {relativError(w_minus, w_ntheo)}")
print(f"Relative Error T_s  = {relativError(T_sb, T_sbtheo)}")
print(f"Relative Error w_s  = {relativError(w_sb, w_sbtheo)}")


# data for l2
T1, T2 = np.genfromtxt("data/l2_a.txt", unpack=True)
T_plus, T_minus = np.genfromtxt("data/l2_b.txt", unpack=True)
T_sb, T_sg = np.genfromtxt("data/l2_c.txt", unpack=True)
l1, l2, dl = np.genfromtxt("data/l.txt", unpack=True)
q = 1 / np.sqrt(10)
g = const.g  # gravity constans on earth

# scale data
l1 *= 1e-2
l2 *= 1e-2
dl *= 1e-2
T1 /= 5
T2 /= 5
T_minus /= 5
T_plus /= 5
T_sb /= 5
T_sg /= 5

# create ufloats
T1 = unp.uarray(np.mean(T1), q * np.std(T1))
T2 = unp.uarray(np.mean(T2), q * np.std(T2))
T_plus = unp.uarray(np.mean(T_plus), q * np.std(T_plus))
T_minus = unp.uarray(np.mean(T_minus), q * np.std(T_minus))
T_sb = unp.uarray(np.mean(T_sb), q * np.std(T_sb))
T_sg = unp.uarray(np.mean(T_sg), q * np.std(T_sg))
l2 = ufloat(l2, dl)

# calculate the frequencies and T
k = (T_plus**2 - T_minus**2) / (T_plus**2 + T_minus**2)
w_plus = 2 * np.pi / T_plus
w_minus = 2 * np.pi / T_minus
w_ptheo = unp.sqrt(g / l2)
w_ntheo = unp.sqrt((g * (1 + k)) / (l2 * (1 - k)))
T_ptheo = 2 * np.pi * unp.sqrt(l2 / g)
T_ntheo = 2 * np.pi * unp.sqrt((l2 * (1 - k)) / (g * (1 + k)))
w_sb = 2 * np.pi / T_sb
w_sbtheo = w_ptheo - w_ntheo
T_sbtheo = 2 * np.pi / w_sbtheo
w_sg = 2 * np.pi / T_sg

# print data
print("\nL2")
print(f"T1 = {T1}")
print(f"T2 = {T2}")
print(f"T_plus = {T_plus}")
print(f"T_minus = {T_minus}")
print(f"T_sb = {T_sb}")
print(f"T_sg = {T_sg}")
print(f"w_sg = {w_sg}")
print(f"w+ = {w_plus}")
print(f"w- = {w_minus}")
print(f"k = {k}")
print(f"T_ptheo = {T_ptheo}")
print(f"T_ntheo = {T_ntheo}")
print(f"w_ptheo = {w_ptheo}")
print(f"w_ntheo = {w_ntheo}")
print(f"w_sb = {w_sb}")
print(f"T_sb = {T_sb}")
print(f"w_sbtheo = {w_sbtheo}")
print(f"T_sbtheo = {T_sbtheo}")
print(f"Relative Error T_plus  = {relativError(T_plus, T_ptheo)}")
print(f"Relative Error T_minus  = {relativError(T_minus, T_ntheo)}")
print(f"Relative Error w_plus  = {relativError(w_plus, w_ptheo)}")
print(f"Relative Error w_minus  = {relativError(w_minus, w_ntheo)}")
print(f"Relative Error T_s  = {relativError(T_sb, T_sbtheo)}")
print(f"Relative Error w_s  = {relativError(w_sb, w_sbtheo)}")
