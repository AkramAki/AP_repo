import matplotlib.pyplot as plt
import numpy as np

#Technical data
rho = 1.15     #density in grams per ccm
c_L = 1800     #speed of sound in dopplerphantom liquid in meters per second
viscosity = 12 #in mPa s 
c_P = 2700     #speed of sound in prisma in meters per second
l = 30.7       #lenght inside prisma in mm

angles = np.genfromtxt("data/prismenWinkel.txt", unpack=True) #30 15 60
pipe_diameters = np.genfromtxt("data/pipe_diameters.txt", unpack=True) #7 10 16


#####       Auswertung flow velocity as a function of doppler angle       #####
###       for pipe diameter 16mm       ###
flow_velocitys, f_mean_30, f_mean_15, f_mean_60 = np.genfromtxt("data/flow_velocity1.txt", unpack=True)



###       for pipe diameter 7mm        ###
flow_velocitys, f_mean_30, f_mean_15, f_mean_60 = np.genfromtxt("data/flow_velocity2.txt", unpack=True)



#####           Auswertung flow profile of doppler liquid           #####
###       for pipe diameter 10mm and flow velocity 3 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile1.txt", unpack=True)


###       for pipe diameter 10mm and flow velocity 6 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile2.txt", unpack=True)


###       for pipe diameter 16mm and flow velocity 3 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile3.txt", unpack=True)


###       for pipe diameter 16mm and flow velocity 6 l/min      ###
meassure_depth, f_mean = np.genfromtxt("data/flow_profile4.txt", unpack=True)
