# -*- coding: utf-8 -*-


import time
from scipy.optimize import minimize
from JenTrace.core.ray_src import PointSource
from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.opt_dsg import OpDesign
import JenTrace.core.opt_sfc as optElement

from scipy.optimize import approx_fprime

from JenTrace.core.plt_fnc import plot_system,plot_rayTrace 
from JenTrace.core.ray_trc import print_report
from scipy.differentiate import jacobian
#from scipy.optimize import lsq_linear
from scipy.sparse.linalg import lsqr
import numpy as np
from JenTrace.core.mrt_fnc import LMN_apertureStop,dfdx,gradient_descent,LMN_apertureStop_2,spot_sqrt,score_function
from JenTrace.core.spt_dgm import ray_pattern, spot_diagram

#%%
print('######### Dsg 0 ##########')
pto1  = PointSource([0,2,0],635)
syst1 = OpSysData()
#syst1.change_surface(2,0,1,surfIndex=0)
#syst1.add_surface(12.28,0.05,1.7,varProp='100')
#syst1.add_surface(5,-0.05,1.4)
#syst1.add_surface(9.910, -0.386,1,varProp='110')
#syst1.plot([3])

syst1.change_surface(optElement.standard(thickness= 2, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=10)
                     ,surfIndex=0)

syst1.add_surface(optElement.standard(thickness= 12.28, 
                                      curvature=0.05,
                                      material=1.7, 
                                      clearSemDia=10))

syst1.add_surface(optElement.standard(thickness= 5, 
                                      curvature=-0.05,
                                      material=1.4, 
                                      clearSemDia=10))

syst1.add_surface(optElement.standard(thickness= 9.910, 
                                      curvature=-0.0386,
                                      material=1, 
                                      clearSemDia=10))

#print(syst1)
syst1.plot()

syst1.mark_variable('thickness',surfIndex=1)
syst1.mark_variable('thickness',surfIndex=3)
syst1.mark_variable('curvature',surfIndex=3)

#print(syst1)

design1  = OpDesign(pto1,syst1,aprRad=4,aprInd=2)
design1.plot()

#%%
qwe = np.copy(design1.usrSrc)
arg=(design1,design1.usrSrc,'marginal_px')
x0=[0,0]
LMN_apertureStop(x0,*arg)
dfdx(LMN_apertureStop,x0,[1e-6,1e-6], *arg)

start_time = time.time()
res=gradient_descent (LMN_apertureStop,x0,5e-3,1e-5,2e-3,*arg)
print("--- %s seconds ---" % (time.time() - start_time))

print(qwe)
print(res)


f_wrapped = lambda x: LMN_apertureStop_2(x,*arg)

x0=np.array([0.1,0.2])
print(x0.shape,'>>>>',f_wrapped(x0))

#x0=np.array([[0,0]])
#print(x0.shape,'>>>>',f_wrapped(np.array(x0)))

#x0=np.array([[0,0],[0.1,0.1],[0,0]])
#print(x0.shape,'>>>>',f_wrapped(np.array(x0)))

start_time = time.time()
#print(x0)
for _ in range(10):
    res = jacobian(f_wrapped, x0)
    #print(res.df,res.df.shape)    
    J = res.df
    A = np.matmul(J.T,J)
    b = np.matmul(-J.T,f_wrapped(x0))
    #b = np.array([ 0, 0])
    res2 = lsqr(A,b)
    x0 += res2[0]
    print(x0,res2)
    if f_wrapped(x0) < 0.005:
        break
print("--- %s seconds ---" % (time.time() - start_time))

#x0=np.array([[0,0],[0.1,0.1],[0,0]])

#%%
#import matplotlib.pyplot as plt
print('######### Dsg 1 ##########')
pto1  = PointSource([0,1,0],635)
syst1 = OpSysData()
# syst1.change_surface(2,0,1,surfIndex=0)
# syst1.add_surface(12.28,0.05,1.7,varProp='100')
# syst1.add_surface(5,-0.05,1.4)
# syst1.add_surface(9.910, -0.386,1,varProp='110')
# syst1.plot([3])

syst1.change_surface(optElement.standard(thickness= 2, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=10)
                     ,surfIndex=0)

syst1.add_surface(optElement.standard(thickness= 12.28, 
                                      curvature=0.05,
                                      material=1.7, 
                                      clearSemDia=10))

syst1.add_surface(optElement.standard(thickness= 5, 
                                      curvature=-0.05,
                                      material=1.4, 
                                      clearSemDia=10))

syst1.add_surface(optElement.standard(thickness= 9.910, 
                                      curvature=-0.386,
                                      material=1, 
                                      clearSemDia=10))

#print(syst1)
syst1.plot()

syst1.mark_variable('thickness',surfIndex=1)
syst1.mark_variable('thickness',surfIndex=3)
syst1.mark_variable('curvature',surfIndex=3)

design1  = OpDesign(pto1,syst1,aprRad=1,aprInd=2)
design1.plot()
design1.autofocus()
print(design1.optSys)
#design1.plot()
#spot_diagram(design1,noRings=9,show=True)


#fig, ax = plt.subplots()
#fig, ax = plot_system(design1, fig=fig, ax=ax)
#fig, ax = plot_rayTrace(design1.raySrcTrace,fig=fig,ax=ax)
#fig, ax = plot_rayTrace(design1.dsgPtoTrace,fig=fig,ax=ax)
#fig, ax = plot_rayTrace(design1.dsgInfTrace,fig=fig,ax=ax)
#%%   
import matplotlib.pyplot as plt 

print('######### Dsg 2 ##########')
pto2  = PointSource([0,1,0],635)
syst2 = OpSysData()
# syst2.change_surface(2,0,1,surfIndex=0)
# syst2.add_surface(47,0.05,1.7,varProp='100')
# syst2.add_surface(5,-0.05,1.4)
# syst2.add_surface(20.586,-0.162,1,varProp='110')
# syst2.plot([3])

syst2.change_surface(optElement.standard(thickness= 40, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=8)
                     ,surfIndex=0)

syst2.add_surface(optElement.standard(thickness= 10, 
                                      curvature=0.05,
                                      material=1.7, 
                                      clearSemDia=8))

syst2.add_surface(optElement.standard(thickness= 5, 
                                      curvature=-0.05,
                                      material=1.4, 
                                      clearSemDia=8))

syst2.add_surface(optElement.standard(thickness= 20.586, 
                                      curvature=-0.162,
                                      material=1, 
                                      clearSemDia=8))

#print(syst2)
syst2.plot()

syst2.mark_variable('thickness',surfIndex=1)
syst2.mark_variable('thickness',surfIndex=3)
syst2.mark_variable('curvature',surfIndex=3)


design2  = OpDesign(pto2,syst2,aprRad=1,aprInd=2)
design2.plot()
spot_diagram(design2,noRings=9,show=True)
#print_report(design2.initRayTrace, index=0)
#print(design2.usrSrc)
#print(design2.dsgPtoSrc)
#print(design2.dsgInfSrc)

fig, ax = plt.subplots()
fig, ax = plot_system(design2,fig,ax)
fig, ax = plot_rayTrace(design2.initRayTrace,fig=fig,ax=ax, color='r')

print_report(design2.initRayTrace)

#%%   
print('######### Dsg 3 ##########')
pto3  = PointSource([0,1,0],635)
syst3 = OpSysData()
# syst3.change_surface(2,0,1,surfIndex=0)
# syst3.add_surface(40,0.05,1.7,varProp='100')
# syst3.add_surface(5,-0.05,1.4)
# syst3.add_surface(19.950,-0.2,1,varProp='110')
# syst3.plot([3])
#syst1.changeAperture(1,surfIndex = 1)

syst3.change_surface(optElement.standard(thickness= 40, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=8)
                     ,surfIndex=0)

syst3.add_surface(optElement.standard(thickness= 15, 
                                      curvature=0.05,
                                      material=1.7, 
                                      clearSemDia=8))

syst3.add_surface(optElement.standard(thickness= 5, 
                                      curvature=-0.05,
                                      material=1.4, 
                                      clearSemDia=8))

syst3.add_surface(optElement.standard(thickness= 19.950, 
                                      curvature=-0.02,
                                      material=1, 
                                      clearSemDia=8))

#print(syst3)
syst3.plot()

syst3.mark_variable('thickness',surfIndex=1)
syst3.mark_variable('thickness',surfIndex=3)
syst3.mark_variable('curvature',surfIndex=3)


#Merit function
#opticalDesign  = arg[0]
#raysParam      = arg[1]
#errorFun       = arg[2]
#funParam       = arg[3]
#weights        = arg[4]
print('-------------------->>>>>>>>>>>>>')
start = time.time()
design3  = OpDesign(pto3,syst3,aprRad=1,aprInd=2)
#design3.autofocus()
design3.plot()
args = (design3,
       [['hexapolar',9]],
       [spot_sqrt],
       [[-1]],
       [1])
x0 = design3.optSys.get_varValues()

#eps = np.sqrt(np.finfo(float).eps)
#fprime = approx_fprime(x0, lambda u:score_function(u, *args), eps)

def gradient(x, *args):
    eps = np.sqrt(np.finfo(float).eps)
    # wrapper so approx_fprime sees a function f(x)
    return approx_fprime(x, lambda u:score_function(u, *args), eps)

bounds=[(0,100),(0,100),(-0.3,0.3)]
res = minimize(score_function, x0, args=args, method='Nelder-Mead',bounds=bounds)
#res = minimize(score_function, x0, jac=gradient, args=args, method='Newton-CG',bounds=bounds)
#res = minimize(score_function, x0, args=args, method='L-BFGS-B',bounds=bounds)
#res = minimize(score_function, x0, args=args, method='Powell',bounds=bounds)

design3.solve_dsg()
print(res)  
design3.plot()
spot_diagram(design3,noRings=9,show=True)
end = time.time()
print('-------------------->>>>>>>>>>>>>',end - start)

#%%
print('######### Dsg 4 ##########')
pto4  = PointSource([0,1,0],635)
syst4 = OpSysData()
# syst3.change_surface(2,0,1,surfIndex=0)
# syst3.add_surface(40,0.05,1.7,varProp='100')
# syst3.add_surface(5,-0.05,1.4)
# syst3.add_surface(19.950,-0.2,1,varProp='110')
# syst3.plot([3])
#syst1.changeAperture(1,surfIndex = 1)

syst4.change_surface(optElement.standard(thickness= 40, 
                                         curvature=0,
                                         material=1,
                                         clearSemDia=8)
                     ,surfIndex=0)

syst4.add_surface(optElement.standard(thickness= 15, 
                                      curvature=0.05,
                                      material=1.7, 
                                      clearSemDia=8))

syst4.add_surface(optElement.standard(thickness= 5, 
                                      curvature=-0.05,
                                      material=1.4, 
                                      clearSemDia=8))

syst4.add_surface(optElement.standard(thickness= 19.950, 
                                      curvature=-0.02,
                                      material=1, 
                                      clearSemDia=8))

#print(syst4)
syst4.plot()

syst4.mark_variable('thickness',surfIndex=1)
syst4.mark_variable('thickness',surfIndex=3)
syst4.mark_variable('curvature',surfIndex=3)


#Merit function
#opticalDesign  = arg[0]
#raysParam      = arg[1]
#errorFun       = arg[2]
#funParam       = arg[3]
#weights        = arg[4]

design4  = OpDesign(pto4,syst4,aprRad=3,aprInd=2)
#design3.autofocus()
design4.plot()
args = (design4,
       [['hexapolar',9]],
       [spot_sqrt],
       [[-1]],
       [1])

f_wrapped = lambda x: score_function(x,*args)

# def f_wrapped(x):
#    return np.apply_along_axis(
#        lambda xi: score_function(xi, *args),
#        axis=0,
#        arr=x
#        )

x0 = np.array(design4.optSys.get_varValues())
print(x0.shape,'>>>>',f_wrapped(x0))

# x0=np.array([[0,0]])
# print(x0.shape,'>>>>',f_wrapped(np.array(x0)))

# x0=np.array([[0,0,0],[0.1,0.1,0.1],[0,0,0]])
# print(x0.shape,'>>>>',f_wrapped(np.array(x0)))

diff_options = {
"initial_step": np.array([1e-1, 1e-3, 1e-1]),
"tolerances": {
    "atol": 1e-6,
    "rtol": 1e-5
},
"maxiter": 1
}

start_time = time.time()
#print(x0)
f_m1=10000
for _ in range(100):
    res = jacobian(f_wrapped, x0, **diff_options)#, tolerances={"atol": 1e-5, "rtol": 1e-4})
    print(res.df,res.df.shape)    
    J = res.df
    A = np.matmul(J.T,J)
    b = np.matmul(-J.T,f_wrapped(x0))
    #b = np.array([ 0, 0])
    res2 = lsqr(A,b)
    print('step',res2[0]) 
    #x0 += res2[0]
    x0 += np.matmul(res2[0],[10,1,10]) #steps adaptation
    print('newVal',x0) 
    #print('???????????????',_,x0,res2)
    iterDiff= abs(f_wrapped(x0)-f_m1)
    if iterDiff < 0.005:
        break
    else:
        print(_,iterDiff)
        f_m1=f_wrapped(x0)
    
print("--- %s seconds ---" % (time.time() - start_time))
design4.plot()
print( f_wrapped(x0),res)

