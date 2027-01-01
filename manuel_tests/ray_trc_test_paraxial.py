# -*- coding: utf-8 -*-
from JenTrace.core.ray_trc import trace, print_report
from JenTrace.core.ray_src import PointSource,RaySource
from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.plt_fnc import plot_rayTrace, plot_system
import JenTrace.core.opt_sfc as optElement
import matplotlib.pyplot as plt

# pto1  = PointSource([1,2,0],1040)
# Ltemp,Mtemp,Ntemp = PointSource.calc_direcCos([0,0.1,1])
# pto1.HauptRay['marginal_nx']['LMN']=[Ltemp,Mtemp,Ntemp]

# Point Source
#pto1 = PointSource([1, 2, 0], 635)
pto1 = PointSource([0, 2, 0], 635)
# Change cosine director
LMN = [0.48666426339228763, 0.3244428422615251, 0.8111071056538127]
pto1.change_LMN(LMN, 'chief')

#RaySource.ray_pattern(pto1,5, 5, 635,'hexapolar', noRings=4, show=True)
RaySource.ray_pattern(pto1,5, 5, 300,'tangential', noRings=5, show=True)

syst1 = OpSysData()
syst1.change_surface(optElement.standard(thickness= 5, curvature=0,material=1),surfIndex=0)
#syst1.add_surface(10,5,1.42)
#syst1.add_surface(10,0.005,'N-K5')

syst1.add_surface(optElement.grin(thickness=15, curvature=-0.05, clearSemDia=10 , n0=1.52392, n2=-1.53691E-2, n4=1.2562E-4, maxStep=5.0E-2, dispersionModel="GTLINEU"))

syst1.add_surface(optElement.standard(thickness= 10, curvature= 0.05,material='N-BK7', clearSemDia=10))
syst1.add_surface(optElement.standard(thickness= 20, curvature=-0.02,material=1.42, clearSemDia=10))
syst1.add_surface(optElement.paraxial(focalLength=10,material='N-K5', clearSemDia=10))
syst1.add_surface(optElement.standard(thickness= 20, curvature=0, material=1, clearSemDia=10))

syst1.plot()

import time
start = time.perf_counter()

trace1 = trace(pto1.RayList,syst1.surfaceData)
#trace1 = trace(pto1.HauptRay,syst1.surfaceData)

ende = time.perf_counter()
dauer = ende - start


fig, ax = plt.subplots()
fig, ax = plot_system(syst1,fig=fig,ax=ax)
fig, ax = plot_rayTrace(trace1,syst1,fig=fig,ax=ax,color='b')
fig.show()

print_report(trace1, 'prop',index=8)
print_report(trace1, 'prop',index=9)
print_report(trace1, 'prop',index=13)

print_report(trace1)
print_report(trace1, 'ray',index=4)
print_report(trace1, 'ray',index=7)

print(f"Dauer: {dauer:.6f} Sekunden")
