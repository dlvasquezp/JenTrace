# -*- coding: utf-8 -*-
from JenTrace.core.opt_sfc import standard, paraxial, grin, aspheric

q = standard(3,1/3.0,'N-BK7')
try:
    q.mark_variable('material')
except Exception as excep: 
    print(excep)

w = standard(4,1/4.0,1)
e = standard(4,1/4.0,1.5,15)
e.mark_variable('thickness')
e.mark_variable('curvature')
e.unmark_variable('thickness')
print(e.varProp)

q = paraxial(10,1)
print(q.surfType)

r = grin()
print(r)

t = aspheric()
print(t)
