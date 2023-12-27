import matplotlib.pyplot as plt
import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat

######                               define Functions                               ######
####Inertia functions are for homogen density####
#let a "normal" rotation be the same as the rotation vector w pointing in normal direction of floor area. 
#strange rotation is a rotation vector pointing perpendicular to normal rotation vector
def ZylinderNormal(mass, radius):
    return mass*radius*radius/2

def ZylinderStrange(mass, radius, height):
    return mass*( (radius*radius)/4+(height*height)/12 )

def SatzSteiner(inertia_s, mass, distance):
    return inertia_s + mass * distance * distance

def ZylinderVolume(radius, height):
    return np.pi * radius * radius * height


######     Calculate Volumes in centi meter cubed by approximating as Zylinders  ######
error = 0.005  #everything was measured and has error of 0.005cm

#Head Volume
head_width_1 = ufloat(1.975, error)
head_width_2 = ufloat(3.2, error)
head_height = ufloat(5.965, error)

head_radius = np.mean([head_width_1, head_width_2]) / 2

head_volume = ZylinderVolume(head_radius, head_height)


#Torsor Volume
torsor_width_x_1 = ufloat(6.09, error)
torsor_width_y_1 = ufloat(4.85, error)
torsor_width_1 = np.mean([torsor_width_x_1, torsor_width_y_1])
torsor_width_2 = ufloat(4.31, error)
torsor_height = ufloat(7.145, error)

torsor_radius = np.mean([torsor_width_1, torsor_width_2]) / 2

torsor_volume = ZylinderVolume(torsor_radius, torsor_height)


#belly Volume
belly_radius = ufloat(3.27, error) / 2
belly_height = ufloat(1.665, error)

belly_volume = ZylinderVolume(belly_radius, belly_height)


#hip Volume
hip_width_1 = ufloat(3.845, error)
hip_width_2 = ufloat(4.795, error)
hip_height = ufloat(4.25, error)

hip_radius = np.mean([hip_width_1, hip_width_2]) / 2

hip_volume = ZylinderVolume(hip_radius, hip_height)


#leg Volume
leg_width_1 = ufloat(2.17, error)
leg_width_2 = ufloat(1.56, error)
leg_width_3 = ufloat(2.085, error)
leg_width_4 = ufloat(2.555, error)
leg_height = ufloat(19.22, error)

leg_radius = np.mean([leg_width_1, leg_width_2, leg_width_3, leg_width_4]) / 2

leg_volume = ZylinderVolume(leg_radius, leg_height)


#arm Volume
arm_width_1 = ufloat(1.97, error)
arm_width_2 = ufloat(2.1, error)
arm_width_3 = ufloat(1.415, error)
arm_width_4 = ufloat(1.78, error)
arm_width_5 = ufloat(0.904, error)
arm_height = ufloat(18.5, error)

arm_radius = np.mean([arm_width_1, arm_width_2, arm_width_3, arm_width_4, arm_width_5]) / 2

arm_volume = ZylinderVolume(arm_radius, arm_height)


#foot Volume
foot_width_1 = ufloat(1.845, error)
foot_width_2 = ufloat(1.805, error)
foot_width_3 = ufloat(2.38, error)
foot_height = ufloat(5.315, error)

foot_radius = np.mean([foot_width_1, foot_width_2, foot_width_3]) / 2

foot_volume = ZylinderVolume(foot_radius, foot_height) / 2  #note that one foot is only half a zylinder


#### Get Mass for every body Part by knowing that the total mass is 329.8 +- 0.1 g ####
#foot is only added once due to a foot being only half a Zylinder
total_volume = arm_volume + arm_volume + leg_volume + leg_volume + hip_volume + belly_volume + torsor_volume + head_volume + foot_volume + foot_volume
total_mass = ufloat(329.8, 0.1) #in gram
density = total_mass / total_volume #in gram per cubic centimeter

#devide by 1e3 to get kilogram    and devide by 1e2 to get meter
head_mass = head_volume * density / 1e3
head_S_inertia = ZylinderNormal(head_mass, head_radius / 1e2)

torsor_mass = torsor_volume * density / 1e3
torsor_S_inertia = ZylinderNormal(torsor_mass, torsor_radius / 1e2)

belly_mass = belly_volume * density / 1e3
belly_S_inertia = ZylinderNormal(belly_mass, belly_radius / 1e2)

hip_mass = hip_volume * density / 1e3
hip_S_inertia = ZylinderNormal(hip_mass, hip_radius / 1e2)

leg_mass = leg_volume * density / 1e3
leg_S_inertia = ZylinderNormal(leg_mass, leg_radius / 1e2)

arm_mass = arm_volume * density / 1e3
arm_S_inertia_down = ZylinderNormal(arm_mass, arm_radius / 1e2)
arm_S_inertia_up = ZylinderStrange(arm_mass, arm_radius / 1e2, arm_height / 1e2)

#to calculate the foot inertia we are going to pretend the we have a zylinder foot and then half the inertia (symetrie allows)
foot_mass = foot_volume * density / 1e3
foot_S_inertia = ZylinderStrange(2 * foot_mass, foot_radius / 1e2, foot_height / 1e2) / 2


#Now get all distances to rotation axis to use Steiner to get the theorie interia of the experiment
#distances are in centi meter
distance_body_axis_to_rotation_axis = ufloat(1.5, error)

head_distance = torsor_distance = belly_distance = hip_distance = distance_body_axis_to_rotation_axis

leg_distance_to_body_axis = ufloat(1.5, error)
leg_distance = unp.sqrt(distance_body_axis_to_rotation_axis**2 + leg_distance_to_body_axis**2)

arm_shoulder_distance_to_body_axis = ufloat(3.81, error)
arm_down_distance = unp.sqrt(distance_body_axis_to_rotation_axis**2 + arm_shoulder_distance_to_body_axis**2)
arm_up_distance = unp.sqrt(distance_body_axis_to_rotation_axis**2 + (arm_shoulder_distance_to_body_axis + arm_height / 2)**2)

foot_distance_to_leg_axis = ufloat(1.5, error)
foot_distance = unp.sqrt((distance_body_axis_to_rotation_axis + foot_distance_to_leg_axis)**2 + leg_distance_to_body_axis**2)

#divide by 1e2 to get meter
head_inertia = SatzSteiner(head_S_inertia, head_mass, head_distance / 1e2)
torsor_inertia = SatzSteiner(torsor_S_inertia, torsor_mass, torsor_distance / 1e2)
belly_inertia = SatzSteiner(belly_S_inertia, belly_mass, belly_distance / 1e2)
hip_inertia = SatzSteiner(hip_S_inertia, hip_mass, hip_distance / 1e2)
leg_inertia = SatzSteiner(leg_S_inertia, leg_mass, leg_distance / 1e2) 
arm_down_inertia = SatzSteiner(arm_S_inertia_down, arm_mass, arm_down_distance / 1e2)
arm_up_inertia = SatzSteiner(arm_S_inertia_up, arm_mass, arm_up_distance / 1e2)
foot_inertia = SatzSteiner(foot_S_inertia, foot_mass, foot_distance / 1e2)

total_inertia_no_arms = leg_inertia + leg_inertia + hip_inertia + belly_inertia + torsor_inertia + head_inertia + foot_inertia + foot_inertia
total_inertia_up = arm_up_inertia + arm_up_inertia + total_inertia_no_arms
total_inertia_down = arm_down_inertia + arm_down_inertia + total_inertia_no_arms
print("puppe_theorie_up ",total_inertia_up)
print("puppe_theorie_down ",total_inertia_down)

print("###########   Volumen Puppe   ###########")
print("head: ", head_volume)
print("torsor: ", torsor_volume)
print("belly: ", belly_volume)
print("hip: ", hip_volume)
print("leg: ", leg_volume)
print("arm: ", arm_volume)
print("foot: ", foot_volume)
print("Gesammt: ", total_volume)
print("")
print("Dichte = ", density)
print("###########   Masse Puppe   ###########")
print("head: ", head_mass * 1e3)
print("torsor: ", torsor_mass * 1e3)
print("belly: ", belly_mass * 1e3)
print("hip: ", hip_mass * 1e3)
print("leg: ", leg_mass * 1e3)
print("arm: ", arm_mass * 1e3)
print("foot: ", foot_mass * 1e3)
print("Gesammt: ", (head_mass + torsor_mass + belly_mass + hip_mass + 2*leg_mass + 2* arm_mass + 2*foot_mass) * 1e3)
print("###########   Hauptträgheitsmomente Puppe   ###########")
print("head: ", head_S_inertia)
print("torsor: ", torsor_S_inertia)
print("belly: ", belly_S_inertia)
print("hip: ", hip_S_inertia)
print("leg: ", leg_S_inertia)
print("arm_up: ", arm_S_inertia_up)
print("arm_down: ", arm_S_inertia_down)
print("foot: ", foot_S_inertia)
print("###########   Trägheitsmomente Puppe   ###########")
print("head: ", head_inertia)
print("torsor: ", torsor_inertia)
print("belly: ", belly_inertia)
print("hip: ", hip_inertia)
print("leg: ", leg_inertia)
print("arm_up: ", arm_up_inertia)
print("arm_down: ", arm_down_inertia)
print("foot: ", foot_inertia)
print("Gesamt_down: ", total_inertia_down)
print("Gesamt_up: ", total_inertia_up)