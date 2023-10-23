import matplotlib.pyplot as plt
import numpy as np

# Get data from the task pdf
d = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 5.0])
N = np.array([7565, 6907, 6214, 5531, 4942, 2652, 2166, 1466, 970, 333, 127, 48])

# Create the first plot with a linear scale
fig, ax = plt.subplots(1, 1, constrained_layout=True)
ax.plot(d, N, label="lin lin")

# Plot styling
ax.set_xlabel("d [cm]")
ax.set_ylabel("N [1/60s]")
ax.legend(loc="best")

fig.savefig("build/plotlinlin.pdf")

# Clear the figure to create a new plot
fig.clf()

# Create a second plot with a linear scale on the x-axis and a logarithmic scale on the y-axis
fig, ax = plt.subplots(1, 1, constrained_layout=True)
ax.plot(d, N, label="lin log")

# Plot styling
ax.set_xlabel("d [cm]")
ax.set_ylabel("N [1/60s]")
ax.set_yscale('log')  # Set the y-axis to logarithmic scale
ax.legend(loc="best")

fig.savefig("build/plotlinlog.pdf")
