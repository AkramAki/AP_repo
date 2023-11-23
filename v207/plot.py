import matplotlib.pyplot as plt
import numpy as np

t_runter, t_hoch = np.genfromtxt("data/kugelGross.txt", unpack=True)
t = np.concatenate((t_runter,t_hoch))
reactionTime = 170 * 1e-3  #milliseconds

#mittelwert
mean_t = np.mean(t)

#standard deviation 
std_t = np.std(t)

error_t = std_t + reactionTime

print(mean_t, error_t)