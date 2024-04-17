import matplotlib.pyplot as plt
import numpy as np
from ucurve_fit import ucurve_fit
import uncertainties.unumpy as unp
import scipy.optimize

####  get data  ####
#get wavelenghts
violett, green, yellow, red, blue = np.genfromtxt("data/lambda.txt")
t, U = np.genfromtxt("data/a.txt", unpack=True)
f, U_C, dU_C = np.genfromtxt("data/b.txt", unpack=True)
U_0 = 3.8 

# scale data
t *= 0.5 * 1e-3

# create ufloats
U = unp.uarray(U, 0.2)
U = unp.log(U)
A = unp.uarray(U_C / U_0, dU_C / U_0)