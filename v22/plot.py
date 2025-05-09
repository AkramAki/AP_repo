import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from uncertainties import ufloat

# HBT with photon pair source

measurements = np.array(
    [1.043, 0.975, 1.002, 0.987, 1.019, 0.920, 1.004, 1.032, 1.011, 1.003])
print(
    f"Korrelationfunction Value HBT photon pair one arm source mean: {np.mean(measurements):.3f} ± {np.std(measurements):.3f}")

R_AB = ufloat(40.4, 0.5) * 1e3
R_A = ufloat(272, 3) * 1e3
R_B = ufloat(187, 1.5) * 1e3
T = 5e-9
print(f"Korrelationfunction Value photonsource: {R_AB / (R_A * R_B * T)}")


measurements_onesec = np.array(
    [0.0197, 0.0170, 0.0172, 0.0208, 0.0189, 0.0193, 0.0170, 0.0184, 0.0182, 0.0182])
measurements_tensec = np.array(
    [0.0192, 0.0240, 0.0171, 0.0191, 0.0183, 0.0190, 0.0185, 0.0186, 0.0179, 0.0187])
measurements_both = np.concatenate((measurements_onesec, measurements_tensec))

print(
    f"Korrelationfunction Value GRA one sec mean: {np.mean(measurements_onesec):.3f} ± {np.std(measurements_onesec):.3f}")
print(
    f"Korrelationfunction Value GRA ten sec mean: {np.mean(measurements_tensec):.3f} ± {np.std(measurements_tensec):.3f}")
print(
    f"Korrelationfunction Value GRA both mean: {np.mean(measurements_both):.3f} ± {np.std(measurements_both):.3f}")


measurements_flur = np.array(
    [1.0687, 1.0944, 0.8307, 1.0220, 1.0009, 1.1747, 1.1099, 0.9903, 1.1051, 0.9720])
print(
    f"Korrelationfunction Value GRA with normal light source mean: {np.mean(measurements_flur):.3f} ± {np.std(measurements_flur):.3f}")
