# -*- coding: utf-8 -*-
import numpy as np
from JenTrace.core.ray_src import RaySource, PointSource, InfinitySource

# Ray Source
Pto1 = RaySource()
# Add rays
for Y in np.linspace(0, 11, 10):
    Pto1.new_ray([0, Y, 0], [0, 1, 0], 365)
# Change wavelength
Pto1.change_wnlg(300, 3)
print(Pto1)

# Point Source
Pto2 = PointSource([0, 4, 0], 635)
# Change cosine director
LMN = [0.48666426339228763, 0.3244428422615251, 0.8111071056538127]
Pto2.change_LMN(LMN, 'chief')
print(Pto2)

# InfinitySource
Pto3 = InfinitySource([0, 0, 1], 430)
# Change position
XYZ = [0, 1, 0]
Pto3.change_XYZ(XYZ, 'marginal_py')
print(Pto3)

# Static function to calculate direction cosines from a vector
LMN = RaySource.calc_direcCos([3, 2, 5])
print(LMN)

#Raypattern
t1=RaySource.ray_pattern(Pto2,10, 10, 300,'hexapolar', noRings=10, show=True)
print(Pto2)
t1=RaySource.ray_pattern(Pto2,10, 10, 300,'sagittal', noRings=5, show=True)
print(Pto2)
t1=RaySource.ray_pattern(Pto2,5, 10, 300,'tangential', noRings=5, show=True)
print(Pto2)
t1=RaySource.ray_pattern(Pto3,5, 13, 300,'hexapolar', noRings=5, show=True)
print(Pto3)