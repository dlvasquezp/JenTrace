# -*- coding: utf-8 -*-

import time
from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.opt_dsg import OpDesign
import JenTrace.core.opt_sfc as optElement
from JenTrace.core.ray_trc import trace,print_report
from JenTrace.core.ray_src import RaySource,PointSource,InfinitySource
from JenTrace.core.spt_dgm import spot_diagram,ray_pattern

start = time.time()
# Instantiate optical system
syst1 = OpSysData()
# syst1.change_surface(30     ,0         ,1      ,surfIndex=0) 
# syst1.add_surface   (3.50   ,1/12.37   ,'N-BK7')
# syst1.add_surface   (1.50   ,1/-11.10  ,'N-SF5')
# syst1.add_surface   (5     ,1/-25.47  ,1.4     )
# syst1.add_surface   (5     ,0         ,1      )
# #syst1.changeAperture(1,surfIndex=2)
# clearSemDia=[1,5.0,5.0,5.0,5.0,1]
# syst1.plot(clearSemDia)

syst1.change_surface(optElement.standard(thickness= 30, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=1)
                     ,surfIndex=0)

syst1.add_surface(optElement.standard(thickness= 3.50, 
                                      curvature=1/12.37,
                                      material='N-BK7', 
                                      clearSemDia=5.0))


syst1.add_surface(optElement.standard(thickness= 1.50, 
                                      curvature=1/-11.10,
                                      material='N-SF5', 
                                      clearSemDia=5.0))


syst1.add_surface(optElement.standard(thickness= 5, 
                                      curvature=1/-25.47,
                                      material=1.4, 
                                      clearSemDia=5.0))

syst1.add_surface(optElement.standard(thickness= 5, 
                                      curvature= 0,
                                      material=1.0, 
                                      clearSemDia=5.0))

# syst1.change_surface(optElement.standard(thickness=0, 
#                                          curvature=0,
#                                          material=1,
#                                          clearSemDia=1)
#                      ,surfIndex=-1)

# Instantiate point source
pto1  = PointSource([4,4,0],635)

# Instantiate optical design
design1  = OpDesign(pto1,syst1,aprRad=2,aprInd=4)

# autofocus
design1.autofocus()

# plot design
design1.plot()
samSrc1,samTrace1 = spot_diagram(design1,show=True)

# Instantiate infinity source
pto2    = InfinitySource(RaySource.calc_direcCos([+0.0,-0.4,1.0]), 635)
design2 = OpDesign(pto2, syst1, aprInd=4)
design2.autofocus()
design2.plot()
samSrc2,samTrace2 = spot_diagram(design2,show=True)

print_report(samTrace2)

#print_report(samTrace2, 'prop',index=8)
#print_report(samTrace2, 'prop',index=9)
t1=ray_pattern(design1,'hexapolar', noRings=9)
t2=ray_pattern(design1,'sagital', noRings=9)
t3=ray_pattern(design2,'tangential', noRings=9)
end = time.time()
print('-------------------->>>>>>>>>>>>>',end - start)
