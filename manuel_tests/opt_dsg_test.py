# -*- coding: utf-8 -*-

from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.ray_src import RaySource,PointSource,InfinitySource
from JenTrace.core.opt_dsg import OpDesign
import JenTrace.core.opt_sfc as optElement
import time

start_time = time.time()
# Instantiate optical system
syst1 = OpSysData()
syst1.change_surface(optElement.standard(thickness= 20, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=1)
                     ,surfIndex=0)
#syst1.change_surface(20 ,0 ,1 ,surfIndex=0)

syst1.add_surface(optElement.standard(thickness= 1, 
                                      curvature=0.20,
                                      material=1.42, 
                                      clearSemDia=2))
#syst1.add_surface(    1 ,+0.20,1.42)

syst1.add_surface(optElement.standard(thickness= 2, 
                                      curvature=-0.1,
                                      material=1.5, 
                                      clearSemDia=1.8))
#syst1.add_surface(    2 ,-0.1 ,1.5 )

syst1.add_surface(optElement.standard(thickness= 5, 
                                      curvature=-0.2,
                                      material=1.0, 
                                      clearSemDia=1.8))
#syst1.add_surface(    5 ,-0.2 ,1.0 )

#clearSemDia=[1,2,1.8,1.8,1.0]
#syst1.change_clearSemDia(clearSemDia)
syst1.plot()

# Point source test
pto1  = PointSource([0,3,0],635)

design1  = OpDesign(pto1,syst1,aprRad=1.0,aprInd=3)
print(design1.dsgError)
print("--- %s seconds ---" % (time.time() - start_time))
design1.plot()
design1.autofocus() 
fig, ax = design1.plot()
fig.show()
print(design1.dsgError)
print("--- %s seconds ---" % (time.time() - start_time))

#design1.calculate_ray_source()
'''
pto2  = InfinitySource(RaySource.calc_direcCos([+0.0,-0.4,1.0]), 635)

#design2  = OpDesign(pto2,syst1,aprRad=1.6,aprInd=2)


#RayTrace = design2.raySrcTrace
#Pto      = design2.usrSrc

#Plot design
#clearSemDia=[1,2,1.8,1.8]
design1.plot()
pto1.print_report()
#design2.plot_design(clearSemDia)
pto2.print_report()

#Documentacion
spot_diagram(design1,show=True)
'''