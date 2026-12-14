import numpy as np
import matplotlib.pyplot as plt
import csv
# 1 - problem description

# 2 D rectangular channel

W = 1 # channel width

L = 5*W # channel length

# incomplressible fluid flow
# fully developed laminar flow conditions

# implicit - backward method

# y changes - it is in the middle

y = ? # position along the channel

wall_top = y + W/2
wall_bottom = y - W/2

# cloud of solute - transported by fluid motion, advection, and spreads due to molecular diffusion, D - coefficient

# D is constant and isotropic, so the same in all directions
# no chemical reactions are considered

# governing equation for solute transport:

# dc/dt + u(y)*dc/dx = D * ((dc/dx)^2+(dc/dy)^2)

# C - solute concentration

# t, r and the x and y coordinates are dimensionless

dc_dy_wall = 0

x_initial = 0
x_final = L # 5

t_initial = 0 # s 
c_initial = 0 # initial solute conc

solute_circle_r = 0.2
x_y_solute_circle = [0.9, 0]

# 2 - nondimensionalisation

D = ?

diffusion_time = W^2/D # diffusion time

velocity_scale = D/W # velocity scale

C_ref = ? # reference concentration

# all dimensionless variables should be denoted with *

# peclet number
Pee_number = ? # vary this number by changign the average fluid velocity - the chennel dimensions and molecular diffusion coefficients should be kept constant

u_transverse = 0 # no liquid is going in between the planes
u_bar = Pee_number * D/W  # average fluid velocity across channel width

# poiseuille velocity profile - (1)
long_velocity_u_y = 3/2*u_bar*(1-4(y/W)^2)

# 3.1 - initial conditions

r_star = sqrt(())

# 3.2 - boundary conditions