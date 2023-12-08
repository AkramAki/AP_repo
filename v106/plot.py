import matplotlib.pyplot as plt
import numpy as np
from uncertainties import ufloat
import uncertainties.unumpy as unp
import matplotlib.pyplot as plt


# theory
def K(x, y):
    return (x**2 - y**2) / (x**2 + y**2)


# data for l1
T1, T2 = np.genfromtxt("data/l1_a.txt", unpack=True)
T_plus, T_minus = np.genfromtxt("data/l1_b.txt", unpack=True)
T_sb, T_sg = np.genfromtxt("data/l1_c.txt", unpack=True)
l1, l2, dl = np.genfromtxt("data/l.txt", unpack=True)
q = 1 / np.sqrt(10)
g = 9.81  # gravity constans on earth
k = ufloat(0.188, 0.004)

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

# calculate the frequencies
w_plus = 2 * np.pi / T_plus
w_minus = 2 * np.pi / T_minus
w_ptheo = unp.sqrt(g / l1)
w_ntheo = unp.sqrt((g * (1 + k)) / (l1 * (1 - k)))

# print data
print("L1")
print(f"T1 = {T1}")
print(f"T2 = {T2}")
print(f"T_plus = {T_plus}")
print(f"T_minus = {T_minus}")
print(f"T_sb = {T_sb}")
print(f"T_sg = {T_sg}")
print(f"w+ = {w_plus}")
print(f"w- = {w_minus}")
print(f"k = {K(T_plus, T_minus)}")
print(f"w_ptheo = {w_ptheo}")
print(f"w_ntheo = {w_ntheo}")


# data for l2
T1, T2 = np.genfromtxt("data/l2_a.txt", unpack=True)
T_plus, T_minus = np.genfromtxt("data/l2_b.txt", unpack=True)
T_sb, T_sg = np.genfromtxt("data/l2_c.txt", unpack=True)
l1, l2, dl = np.genfromtxt("data/l.txt", unpack=True)
q = 1 / np.sqrt(10)
g = 9.81  # gravity constans on earth
k = ufloat(0.188, 0.004)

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

# calculate the frequencies
w_plus = 2 * np.pi / T_plus
w_minus = 2 * np.pi / T_minus
w_ptheo = unp.sqrt(g / l1)
w_ntheo = unp.sqrt((g * (1 + k)) / (l1 * (1 - k)))
k = (T_plus - T_minus) / (T_plus + T_minus)

# print data
print("\n L2")
print(f"T1 = {T1}")
print(f"T2 = {T2}")
print(f"T_plus = {T_plus}")
print(f"T_minus = {T_minus}")
print(f"T_sb = {T_sb}")
print(f"T_sg = {T_sg}")
print(f"w+ = {w_plus}")
print(f"w- = {w_minus}")
print(f"k = {K(T_plus, T_minus)}")
print(f"w_ptheo = {w_ptheo}")
print(f"w_ntheo = {w_ntheo}")
