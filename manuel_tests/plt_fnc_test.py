# -*- coding: utf-8 -*-

from JenTrace.core.ray_src import PointSource
from JenTrace.core.opt_sys import OpSysData
import JenTrace.core.opt_sfc as optElement
import matplotlib.pyplot as plt
from JenTrace.core.plt_fnc import plot_system
from JenTrace.core.opt_dsg import OpDesign
#Optical system
syst1 = OpSysData()
syst1.add_surface(optElement.standard(thickness= 2, 
                                      curvature=0,
                                      material=1.0,
                                      clearSemDia=2))
#syst1.add_surface(2,0,1)

syst1.add_surface(optElement.standard(thickness= 2, 
                                      curvature=0.2,
                                      material=1.5,
                                      clearSemDia=2))
#syst1.add_surface(2,+0.2,1.5)

syst1.add_surface(optElement.standard(thickness= 1, 
                                      curvature=-0.2,
                                      material=1,
                                      clearSemDia=3))
#syst1.add_surface(1,-0.2,1)

syst1.add_surface(optElement.standard(thickness= 4, 
                                      curvature=-0.2,
                                      material=1.1,
                                      clearSemDia=2))
#syst1.add_surface(4,-0.2,1.1)

syst1.add_surface(optElement.standard(thickness= 3,
                                      curvature=-0.3,
                                      material=1,
                                      clearSemDia=2))
#syst1.add_surface(3,-0.3,1)

syst1.add_surface(optElement.standard(thickness= 4, 
                                      curvature=+0.4,
                                      material=1.8,
                                      clearSemDia=1.5))
#syst1.add_surface(4,+0.4,1.8)

print(syst1)
#clearSemDia=[2,1,3,2,2,1.5,1.5,1]
syst1.plot()
#Ray source
pto1  = PointSource([0,0.5,0],635)
#Plot Optical system
#syst1.invert_surface_order(0,5)#;clearSemDia=[1,1,1,1,2,1]
fig, ax = plt.subplots()
plot_system(syst1,fig=fig,ax=ax)
plt.show()
#Plot Optical design
design1  = OpDesign(pto1,syst1,aprRad=1.5,aprInd=2)
#fig, ax = plt.subplots()
#fig, ax = plot_system(design1,clearSemDia=clearSemDia,fig=fig,ax=ax,show=True)
#fig, ax = plot_rayTrace(design1.raySrcTrace,fig=fig,ax=ax,color='b')
#fig, ax = plot_rayTrace(design1.dsgPtoTrace,fig=fig,ax=ax,color='g')
#fig, ax = plot_rayTrace(design1.dsgInfTrace,fig=fig,ax=ax,color='r')
from JenTrace.core.plt_fnc_3d import plot_system_3d, plot_rayTrace_3d, show_3d
from JenTrace.core.ray_trc import trace
renderer = plot_system_3d(design1)
trace1 = trace(design1.usrSrc.HauptRay   ,design1.optSys.surfaceData)
trace2 = trace(design1.dsgPtoSrc.HauptRay,design1.optSys.surfaceData)
plot_rayTrace_3d(trace1, renderer, color='blue')
plot_rayTrace_3d(trace2, renderer, color='green')
show_3d(renderer)

