# -*- coding: utf-8 -*-

from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.ray_src import PointSource
from JenTrace.core.opt_dsg import OpDesign
import JenTrace.core.opt_sfc as optElement
from JenTrace.core.abr_fnc import seidel_coef, plot_seidel

# Instantiate optical system
syst1 = OpSysData()

syst1 = OpSysData()
syst1.change_surface(optElement.standard(thickness= 10, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=1)
                     ,surfIndex=0)

syst1.add_surface(optElement.standard(thickness= 3.50, 
                                      curvature=1/15.37,
                                      material='N-BK7', 
                                      clearSemDia=5))

syst1.add_surface(optElement.standard(thickness= 1.50, 
                                      curvature=1/-11.10,
                                      material='N-SF5', 
                                      clearSemDia=5))

syst1.add_surface(optElement.standard(thickness= 5, 
                                      curvature=1/-31.47,
                                      material=1.0, 
                                      clearSemDia=5))

# syst1.add_surface(optElement.standard(thickness= 5, 
#                                       curvature=1/-3.47,
#                                       material='N-SF5', 
#                                       clearSemDia=4))

# syst1.add_surface(optElement.standard(thickness= 5, 
#                                       curvature=0,
#                                       material=1.0, 
#                                       clearSemDia=4))

# Instantiate point source
pto1  = PointSource([0,1.0,0],635)

# Instantiate optical design
design1  = OpDesign(pto1,syst1,aprInd=3)

SCoef =  seidel_coef(design1)
print(SCoef)

# plot design
design1.plot()
plot_seidel(SCoef)

