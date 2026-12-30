# -*- coding: utf-8 -*-

from JenTrace.core.cat_grin import gradient5_radial
import numpy as np
import matplotlib.pyplot as plt
#coef= sellmeierDispForm (OPT_GLASS['N-SF5'],1060.0)
print('0')
n_grin0, n_grin_dr0 = gradient5_radial (1.52392, -1.53691E-2, 1.2562E-4, 0.67, dispModel="GTLINEU")
 
print(n_grin0(0),n_grin_dr0(0))
print(n_grin0(0.5),n_grin_dr0(0.5))

n_grin1, n_grin_dr1 = gradient5_radial (1.52392, -1.53691E-2, 1.2562E-4, 0.30, dispModel="GTLINEU")
print(n_grin1(0),n_grin_dr1(0))
print(n_grin1(0.5),n_grin_dr1(0.5))

r    = np.linspace(0,10) 

n0    = [n_grin0(q)    for q in r]
n_dr0 = [n_grin_dr0(q) for q in r]

n1    = [n_grin1(q)    for q in r]
n_dr1 = [n_grin_dr1(q) for q in r]

plt.figure()
plt.plot(r,n0)
plt.plot(r,n1)
plt.show()

plt.figure()
plt.plot(r,n_dr0,'b')
plt.plot(r,n_dr1,'r')
plt.show()

