#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Dec 1 19:49:51 2023

@author: aaydin
"""

import numpy as np
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
import os


def your_function(x):
    return (x**2) - x


def relative_norm_difference(approx, exact):
    return np.linalg.norm(exact - approx) / np.linalg.norm(exact)


k = 1

grid_size2 = 16
grid_size3 = 32
grid_size4 = 64
grid_size5 = 128
grid_size6 = 256
grid_size7 = 512


x2 = np.linspace(0,1,grid_size2)
x3 = np.linspace(0,1,grid_size3)
x4 = np.linspace(0,1,grid_size4)
x5 = np.linspace(0,1,grid_size5)
x6 = np.linspace(0,1,grid_size6)
x7 = np.linspace(0,1,grid_size7)

#C2 = 1/k * your_function(0) + 1
#C1 = 1 + 1/k*your_function(1) - C2

anal2 = (-1/(2*k)) * your_function(x2) + 1
anal3 = (-1/(2*k)) * your_function(x3) + 1
anal4 = (-1/(2*k)) * your_function(x4) + 1
anal5 = (-1/(2*k)) * your_function(x5) + 1
anal6 = (-1/(2*k)) * your_function(x6) + 1
anal7 = (-1/(2*k)) * your_function(x7) + 1







# T1 = np.fromstring(data1, sep=' ')
T2 = np.load('np_files/data16_2.npy')
T3 = np.load('np_files/data32_1.npy')
T4 = np.load('np_files/data64_2.npy')
T5 = np.load('np_files/data128_2.npy')
# T6 = np.fromstring(data6_4, sep=' ')
# T7 = np.fromstring(data7_4, sep=' ')
# T8 = np.fromstring(data8, sep=' ')


# x1 = np.linspace(0,1,grid_size1)
# x2 = np.linspace(0,1,grid_size2)
# x3 = np.linspace(0,1,grid_size3)
# x4 = np.linspace(0,1,grid_size4)
# x5 = np.linspace(0,1,grid_size5)
# x6 = np.linspace(0,1,grid_size6)
# x7 = np.linspace(0,1,grid_size7)
# x8 = np.linspace(0,1,grid_size8)


# interp_T7_1 = interp1d(x7, T7, kind='linear')(x1)
# interp_T7_2 = interp1d(x7, T7, kind='linear')(x2)
# interp_T7_3 = interp1d(x7, T7, kind='linear')(x3)
# interp_T7_4 = interp1d(x7, T7, kind='linear')(x4)
# interp_T7_5 = interp1d(x7, T7, kind='linear')(x5)
# interp_T7_6 = interp1d(x7, T7, kind='linear')(x6)

# k =1; Tb = 1

# anal1 = -(.1/(2*k))*x1**2  + (.1/(2*k))*x1 + 1
# anal2 = -(.1/(2*k))*x2**2  + (.1/(2*k))*x2 + 1

# anal3 = -(.1/(2*k))*x3**2  + (.1/(2*k))*x3 + 1
# anal4 = -(.1/(2*k))*x4**2  + (.1/(2*k))*x4 + 1

# anal5 = -(.1/(2*k))*x5**2  + (.1/(2*k))*x5 + 1
# anal6 = -(.1/(2*k))*x6**2  + (.1/(2*k))*x6 + 1

# anal7 = -(.1/(2*k))*x7**2  + (.1/(2*k))*x7 + 1
# anal8 = -(.1/(2*k))*x8**2  + (.1/(2*k))*x8 + 1


# errors2 = [
#     relative_mean_difference(T1, interp_T7_1),
#     relative_norm_difference(T2, interp_T7_2),
#     relative_norm_difference(T3, interp_T7_3),
#     relative_norm_difference(T4, interp_T7_4),
#     relative_norm_difference(T5, interp_T7_5),
#     relative_norm_difference(T6, interp_T7_6),
# ]

# errors = [
#     relative_mean_difference(T1, T7),
#     relative_mean_difference(T2, T7),
#     relative_mean_difference(T3, T7),
#     relative_mean_difference(T4, T7),
#     relative_mean_difference(T5, T7),
#     relative_mean_difference(T6, T7),
#     relative_mean_difference(T7, T7),
# ]

# errors = [
#     relative_norm_difference(T2, anal2),
#     relative_norm_difference(T3, anal3),
#     relative_norm_difference(T4, anal4),
#     relative_norm_difference(T5, anal5),
#     relative_norm_difference(T6, anal6),
#     relative_norm_difference(T7, anal7),
# ]


# folder_name = "1D_Fourth_Order_plotss"
# os.makedirs(folder_name, exist_ok=True)


# grid_sizes = [grid_size2, grid_size3, grid_size4, grid_size5, grid_size6, grid_size7]

# plt.loglog(grid_sizes, errors, marker='o')
# plt.xlabel('Grid Size')
# plt.ylabel('Relative Norm Difference')
# plt.title('Grid Convergence')
# plt.grid()
# plt.savefig(os.path.join(folder_name, '1D_Fourth_Order_Convergence'))
# plt.close()


# plt.show()



# plt.plot(x1,anal1,'r', linewidth = 2, label='Analytical')
# plt.plot(x1,T1,'--', linewidth = 2,label = 'Numerical')
# plt.title(f'Grid Size = {grid_size1}')
# plt.xlabel('x')
# plt.ylabel('y')
# plt.legend()
# plt.savefig(os.path.join(folder_name, '1Dplot1.png'))
# plt.show()
# plt.close()

plt.plot(x2,anal2,'r', linewidth = 2, label='Analytical')
plt.plot(x2,T2,'--', linewidth = 2,label = 'Numerical')
plt.title(f'Grid Size = {grid_size2}')
plt.xlabel('x')
plt.ylabel('y')
plt.legend()
plt.grid()
# plt.savefig(os.path.join(folder_name, '1Dplot2.png'))
plt.show()
plt.close()

plt.plot(x3,anal3,'r', linewidth = 2, label='Analytical')
plt.plot(x3,T3,'--', linewidth = 2,label = 'Numerical')
plt.title(f'Grid Size = {grid_size3}')
plt.xlabel('x')
plt.ylabel('y')
plt.legend()
plt.grid()
plt.show()

# plt.savefig(os.path.join(folder_name, '1Dplot3.png'))
# plt.close()

plt.plot(x4,anal4,'r', linewidth = 2, label='Analytical')
plt.plot(x4,T4,'--', linewidth = 2,label = 'Numerical')
plt.title(f'Grid Size = {grid_size4}')
plt.xlabel('x')
plt.ylabel('y')
plt.legend()
plt.grid()
plt.show()
# plt.savefig(os.path.join(folder_name, '1Dplot4.png'))
plt.close()

plt.plot(x5,anal5,'r', linewidth = 2, label='Analytical')
plt.plot(x5,T5,'--', linewidth = 2,label = 'Numerical')
plt.title(f'Grid Size = {grid_size5}')
plt.xlabel('x')
plt.ylabel('y')
plt.legend()
# plt.show()
plt.grid()
# plt.savefig(os.path.join(folder_name, '1Dplot5.png'))
plt.show()

# plt.plot(x6,anal6,'r', linewidth = 2, label='Analytical')
# plt.plot(x6,T6,'--', linewidth = 2,label = 'Numerical')
# plt.title(f'Grid Size = {grid_size6}')
# plt.xlabel('x')
# plt.ylabel('y')
# plt.legend()
# # plt.show()
# plt.grid()

# plt.savefig(os.path.join(folder_name, '1Dplot6.png'))
# plt.close()

# plt.plot(x7,anal7,'r', linewidth = 2, label='Analytical')
# plt.plot(x7,T7,'--', linewidth = 2,label = 'Numerical')
# plt.title(f'Grid Size = {grid_size7}')
# plt.xlabel('x')
# plt.ylabel('y')
# plt.legend()
# plt.grid()
# # plt.show()
# plt.savefig(os.path.join(folder_name, '1Dplot7.png'))
# plt.close()




# print(T1)
#buranin ustu

# at = ""
# nlist = [512]
# counter = 0
# for n in nlist: 
#     x = np.linspace(0,1,n); 
#     arr =np.exp(-(x - 0.5)**2 / (2 * 0.1**2)); 
#     for i in range(len(arr)):
#         at += str(arr[i])
#         at += ","
#     print(n , 'is done')
#     print(at[:-1])
    
