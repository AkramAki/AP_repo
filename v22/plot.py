import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# HBT with photon pair source

measurements = np.array([1.043, 0.975, 1.002, 0.987, 1.019, 0.920, 1.004, 1.032, 1.011, 1.003])
print(f"HBT photon pair source mean: {np.mean(measurements):.3f} ± {np.std(measurements):.3f}")
