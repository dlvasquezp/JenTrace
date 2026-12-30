# -*- coding: utf-8 -*-
from JenTrace.core.opt_sys import OpSysData
#import matplotlib.pyplot as plt
#from JenTrace.core.plt_fnc import plot_system
#from JenTrace.core.catalog import OPT_GLASS
import JenTrace.core.opt_sfc as optElement

#Create system
syst1 = OpSysData()
print('\nDefault Optical system')
#syst1.print_report()
print(syst1)

syst1.change_surface(optElement.standard(thickness= 2, curvature=0,material=1.1),surfIndex=0)

#optElement.standard(thickness= 2, curvature=1,material=2),surfIndex=0
syst1.add_surface(optElement.standard(thickness= 2, curvature=1,material=2, clearSemDia=4))

#optElement.paraxial(thickness=10, focalLength=5, clearSemDia=12)
syst1.add_surface(optElement.paraxial(thickness=10, focalLength=5, clearSemDia=12))
syst1.mark_variable('focalLength')

#syst1.add_surface(10,1/2.0,2,varProp='010')
syst1.add_surface(optElement.standard(thickness= 10, curvature=1/2,material=1.45))
syst1.mark_variable(surfIndex=3,varName='curvature')

#syst1.add_surface(3,1/3.0,'N-BK7',varProp='010')
syst1.add_surface(optElement.standard(thickness= 13, curvature=1/3,material='N-BK7'))
syst1.mark_variable(varName='curvature')

#syst1.add_surface(4,1/4.0,1,varProp='110')
syst1.add_surface(optElement.standard(thickness= 8, curvature=1/4,material=1,clearSemDia=5))
syst1.mark_variable('thickness',surfIndex=5)
syst1.mark_variable(surfIndex=5,varName='curvature')

syst1.add_surface(optElement.grin(clearSemDia=7))


#syst1.add_surface(4,1/4.0,1.5,surfPara=['test'],varProp='100')
syst1.add_surface(optElement.standard(thickness= 10, curvature=1/100,material=1.1,clearSemDia=4))
syst1.mark_variable('thickness')

syst1.change_surface(optElement.standard(thickness= 3.14, curvature=1/100,material=1.1,clearSemDia=5),surfIndex=0)


syst1.add_surface(optElement.aspheric(thickness= 10, curvature=1/100,material=1.1,clearSemDia=4))
syst1.add_surface(optElement.aspheric(thickness= 10, curvature=-1/100,material=1.1,clearSemDia=4))
syst1.mark_variable('thickness')


print('\nOptical system data')
#syst1.print_report()
print(syst1)

#Test changeSurface
#syst1.change_surface(9,1/9,4,surfIndex=3)
syst1.change_surface(optElement.standard(thickness= 9, curvature=1/9,material=4),surfIndex=3)
print('\nSurface 3 changed')
print(syst1)

#Test deleteSurface
syst1.delete_surface(surfIndex=3)
print('\nSurface 3 deleted')
print(syst1)
#Plot system
#syst1.change_clearSemDia(clearSemDia_usr=[4])
syst1.plot()

#Test invert surface
print('---Invalid data type---')
try:
    syst1.invert_surface_order(1,5)
except Exception as e: print(e)
syst1.invert_surface_order(1,4)
print('\nSurfaces 1 to 4 inverted')
print(syst1)
#Plot system
syst1.plot()
syst1.mark_variable('material')


syst1.change_clearSemDia([3])
syst1.plot()
# syst1.plot(clearSemDia_usr=[3,3,2,1.5,2,2,3])

# #Test invalid clearSemDia
# print('---Invalid data type---')
# try:
#     syst1.plot(clearSemDia_usr=[3,'3',2,1.5,2,2,3])
# except Exception as e: print(e)

# print('---Negative value---')
# try:
#     syst1.plot(clearSemDia_usr=[3,3,2,-1.5,2,2,3])
# except Exception as e: print(e)
    
# print('---Unmatch dimensions---')
# try:
#     syst1.plot(clearSemDia_usr=[3,5,3,2,4,1.5,2,2,3])
# except Exception as e: print(e)

#Test get values for optimization
print(syst1)
x0 = syst1.get_varValues()
print(x0)
syst1.set_varValues([1.111,2.222,3.333,4.444,7.777,1.999,8.88])
print(syst1)
syst1.plot()