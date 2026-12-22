# -*- coding: utf-8 -*-
"""
Created on Sun Nov  8 00:26:17 2026

@author: vasquezpinzondavid
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from cat_grin import gradient5_radial
from ray_src import RaySource

X,Y,Z = 0.2,0.2,0
#CosL,CosM,CosN = 0,+np.cos(10),np.sin(10)

CosL,CosM,CosN = RaySource.calc_direcCos([0,1,1])
print(CosL,CosM,CosN)
'''
Radial-Gradient-Index Media

n(r)=n0(1-((A*(r**2))/2))

n0 = B + C/(lam**2)

A = (K0 + K1/(lam**2) + K2/(lam**4))**2

'''

#n_m1  = 1.0

#lam = 0.560 #[µm]
#K0, K1, K2 = 0.11098, 0.0, -0.06172

# def n_grin (r):
#     #return np.dot([0.11098, 0.0, -0.06172],[1,r,np.power(r,2)])
#     return np.sqrt(np.power(1.5215,2)-(np.power(0.1046,2)*np.power(r,2)))

# def n_grin_dr (r):
#     #return np.dot([0.11098, 0.0, -0.06172],[1,r,np.power(r,2)])
#     return -2*np.power(0.1046,2)*r/n_grin (r)

n_grin, n_grin_dr = gradient5_radial (1.52392, -1.53691E-2, 1.2562E-4, 0.67, dispModel="GTLINEU")


r_plot    = np.linspace(0,10) 

n_plot    = [n_grin(q)    for q in r_plot]
n_dr_plot = [n_grin_dr(q) for q in r_plot]


plt.figure()
plt.plot(r_plot,n_plot,'r--')
#plt.plot(r,n1)
plt.show()

plt.figure()
plt.plot(r_plot,n_dr_plot,'go')
#plt.plot(r,n1)
plt.show()

# list_r = np.linspace(0,10,100)

# list_n = [n_grin(q) for q in list_r]

# plt.plot(list_r ,list_n)

r    = np.sqrt(np.power(X,2)+np.power(Y,2))
teta = np.atan2(Y,X)
n_0  = n_grin (r) 

p = (n_0)*CosL
q = (n_0)*CosM
l = (n_0)*CosN

c = (X*q) - (Y*p)

print('c:',c)

# #m     = lambda r: np.sqrt( np.power(n_grin(r),2) - (np.power(c,2)/np.power(r,2)))
# def m(r):
#     # if abs(r) > 1e-10:
#     #     if np.power(n_grin(r),2) - (np.power(c,2)/np.power(r,2)) > 0:
#     #         return np.sqrt( np.power(n_grin(r),2) - (np.power(c,2)/np.power(r,2)))
#     #     else:
#     #         return 0
#     # else:
#     #     return n_grin(r)
#     #print(c,r)
#     return np.sqrt( np.power(n_grin(r),2) - (np.power(c,2)/np.power(r,2)))

    

# #dm_dr = lambda r: np.power(c,2)/(np.power(r,3)*m(r))
# def dm_dr(r):
#     # if abs(r) > 1e-10:
#     #     return (  (n_grin (r)*n_grin_dr (r)) + (np.power(c,2)/np.power(r,3)) ) / m(r)
#     # else:
#     #     return 0
#     return (  (n_grin (r)*n_grin_dr (r)) + (np.power(c,2)/np.power(r,3)) ) / m(r)

def diff_eq(z,y):
    r, v, teta = y
    #print(r)
    if abs(c) > 1e-10:
        # if abs(r) > 1e-10:
        #     return [v, m(r)*dm_dr(r)/np.power(l,2), c / (l*np.power(r,2))]
        # else:
        #     return [v, 0, 0]
        #return [v, m(r)*dm_dr(r)/np.power(l,2), c / (l*np.power(r,2))]

        return [v, (n_grin(r)*n_grin_dr(r) + ((np.power(c,2))/(np.power(r,3))))/np.power(l,2), c / (l*np.power(r,2))]
   
    else:
        return [v, n_grin(r)*n_grin_dr(r)/np.power(l,2), 0]
        # if r > 0:
        #     return [v, n_grin(r)*n_grin_dr(r)/np.power(l,2), 0]
        # else:
        #     return [-v, n_grin(r)*n_grin_dr(r)/np.power(l,2), 0]

t0, t_end = 0, 1.063080711679E+1       # t0 > 0 because of 1/t**2
y0 = [r, np.dot([np.cos(teta),np.sin(teta)],[CosL,CosM]), teta]          # r(t0), v(t0) check dimensions!!!, q(t0)
#y0 = [r, np.dot([np.cos(teta),np.sin(teta)],[p,q]), teta]          # r(t0), v(t0) check dimensions!!!, q(t0)
print(y0)
sol = solve_ivp(
    diff_eq, (t0, t_end), y0,
    method="RK45",            # 3rd-order solution with 2nd-order error estimate
    rtol=1e-8, atol=1e-10,
    max_step=5.0E-2
    #dense_output=True,        # lets you evaluate the solution at any t
)


r, v, q = sol.y
xlist = sol.t

plt.figure()
plt.plot(xlist,r)
plt.plot(xlist,v)
plt.plot(xlist,q)
plt.show()

x2 = r*np.cos(q)
y2 = r*np.sin(q)

plt.figure()
plt.plot(xlist,x2)
plt.plot(xlist,y2)
plt.show()

print(c, abs(c) > 1e-15)