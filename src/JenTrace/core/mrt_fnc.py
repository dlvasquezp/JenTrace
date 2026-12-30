# -*- coding: utf-8 -*-
"""
Created on Sat Mar 21 06:47:46 2020
@author: David Vasquez
functions:  -LMN_apertureStop
            -XYZ_apertureStop
            -ap_error_calc
            -XYZ_image
"""
    
from JenTrace.core.ray_trc import trace
from JenTrace.core.spt_dgm import ray_pattern, spot_diagram
from JenTrace.core.ray_src import RaySource#calc_direcCos
from JenTrace.core.ray_trc import Prop
import numpy as np
import copy

def LMN_apertureStop (x0,*arg):
    '''
    Merit function to calculate the error produced by the rays propaged in the 
    direction [x0[0],x0[1],1] and the aperture stop
    
    x0:   (list) [vector_compX, vector_comp_y] 
    arg: (list) [object Optical desing, object ray source, int indexRay]
    
    arg[0] must be Optical design
    arg[1] must be point source (pointSource)
    arg[2] must be int [0,1,2,3,4]
    '''   
    assert arg[0].__class__.__name__=='OpDesign' ,'arg[0] must be an OpDesign object, instead of {} '.format(type(arg[0])) 
    assert arg[1].__class__.__name__=='PointSource' ,'arg[1] must be a PointSource object' 
    #assert arg[2] >=0 and arg[2] <=4, 'Invalid ray index (indexRay)'
    #reference the values
    vector        = x0 
    surfaceData   = arg[0].optSys.surfaceData
    ApertureRadio = arg[0].aprRad
    ApertureIndex = arg[0].aprInd
    RayList       = arg[1].HauptRay
    indexRay      = arg[2]
    
    #Calculate direction cosines
    #print(vector)
    LMN = RaySource.calc_direcCos([vector[0],vector[1],1])  
    #replace cosine director    
    arg[1].change_LMN(LMN,indexRay)
    #Make Raytrace
    #print(RayList,surfaceData)
    RayTrace  = trace(RayList,surfaceData)
    #Calculate error
    error = ap_error_calc(RayTrace,ApertureRadio,indexRay,ApertureIndex)
    
    return error

def XYZ_apertureStop (x0,*arg):
    '''
    Merit function to calculate the error produced by the rays propaged in the 
    position [x0[0],x0[1],0] and the aperture stop
    
    x0:   (list) [position X, position y] 
    arg: (list) [object Optical desing, object ray source, int indexRay]
    
    arg[0] must be Optical design
    arg[1] must be source at infinity (infinitySource)
    arg[2] must be int [0,1,2,3,4]
    '''
    assert arg[0].__class__.__name__=='OpDesign' ,'arg[0] must be an OpDesign object, instead of {} '.format(type(arg[0]))  
    assert arg[1].__class__.__name__=='InfinitySource' ,'arg[1] must be an InfinitySource object' 
    #assert arg[2] >=0 and arg[2] <=4, 'Invalid ray index (indexRay)'
    
    #reference the values
    vector        = x0 
    surfaceData   = arg[0].optSys.surfaceData
    ApertureRadio = arg[0].aprRad
    ApertureIndex = arg[0].aprInd
    RayList       = arg[1].HauptRay
    indexRay      = arg[2]    
    
    #Rewrite position vector
    XYZ = [vector[0],vector[1],0]   
    #replace cosine director    
    arg[1].change_XYZ(XYZ,indexRay)
    #Make Raytrace
    RayTrace  = trace(RayList,surfaceData)
    #Calculate error
    error = ap_error_calc(RayTrace,ApertureRadio,indexRay,ApertureIndex)
    
    return error

def ap_error_calc(RayTrace,ApertureRadio,indexRay,ApertureIndex):
    
    if indexRay == 'chief':
        error    = (abs(RayTrace[0, Prop.Y0 ,ApertureIndex])
                   +abs(RayTrace[0, Prop.X0 ,ApertureIndex]))
        
    if indexRay == 'marginal_py':
        error    = (abs(+ApertureRadio - RayTrace[1, Prop.Y0 ,ApertureIndex])
                   +abs(RayTrace[1, Prop.X0 ,ApertureIndex]))
                    
    if indexRay == 'marginal_ny':
        error    = (abs(-ApertureRadio - RayTrace[2, Prop.Y0 ,ApertureIndex])
                   +abs(RayTrace[2, Prop.X0 ,ApertureIndex]))
                   
    if indexRay == 'marginal_px':
        error    = (abs(+ApertureRadio - RayTrace[3, Prop.X0 ,ApertureIndex])
                   +abs(RayTrace[3, Prop.Y0 ,ApertureIndex]))
        
    if indexRay == 'marginal_nx':
        error    = (abs(-ApertureRadio - RayTrace[4, Prop.X0 ,ApertureIndex])
                   +abs(RayTrace[4, Prop.Y0 ,ApertureIndex]))
    
    return error
    

def XYZ_image (x0:float,*arg):
    '''
    Merit function to calculate the distance from a ray and the last 
    surface (image) origin [0,0,0]. If the point source is in the optical axis, 
    the rays with index from 1 to 4 describe the focus error distance.
    
    x0:   (list[float]) distance
    *arg: (list) [object optical design, object point source]
    
    # x0 must be float
    # arg[0] must be Optical design
    # arg[1] must be point source
    
    '''
    #rename values
    dist        = x0[0] 
    #RayList     = arg[0].dsgPtoSrc.RayList
    #RayList     = arg[0].usrSrc.RayList
    surfaceData = arg[0].optSys.surfaceData
    #indexRay    = arg[1]
    sptSrc      = arg[1]
    
    #replace surface distance
    surf_len = len(surfaceData)
    surf_idx = (surf_len-2) 
    #arg[0].optSys.change_surface(dist,surfaceData[surf_idx][1],surfaceData[surf_idx][2],surfIndex=surf_idx)
    arg[0].optSys.surfaceData[surf_idx].thickness=dist
    
    #Make Raytrace
    #RayTrace  = trace(RayList,surfaceData)
    RayTrace  = trace(sptSrc.RayList,surfaceData)
    
    #Fist moment of inertia
    xCoor     = RayTrace[:,Prop.X,-1]
    yCoor     = RayTrace[:,Prop.Y,-1]
    N         = len(xCoor)
    centroidX = sum(xCoor) / N 
    centroidY = sum(yCoor) / N
    
    #Root mean square radius
    ms =np.sum(np.power(xCoor-centroidX,2)+np.power(yCoor-centroidY,2))
    mrs=np.sqrt(ms)
    
    error = mrs
    
    return error



def score_function (x0:list,*arg) -> float:
    '''
    Merit wizard to generalize the construction of merit functions
    x0:   (list[floats]) variable values
    *arg: (list) [0] optical design object,
                 [1] list of ray parameters,
                 [2] list of error functions,
                 [3] list of function parameters,
                 [4] List of weights
    
    '''
    #Rename arguments
    opticalDesign  = arg[0]
    raysParam      = arg[1]
    errorFun       = arg[2]
    funParam       = arg[3]
    weights        = arg[4]
    
    # For compatibility with the function Jacobian, 
    # x0 accepts different shapes 
    m, batch = x0.shape[0], x0.shape[1:]
    x = np.reshape(x0, (m, -1))
    
    totalErrorList=[]
    for x00 in zip(*x):
        
        opticalDesign.optSys.set_varValues(x00)
        #Generate RaySources
        raySourceList=[]
        for param in raysParam:
            raySourceList.append(ray_pattern(opticalDesign,*param))    
        #Make Raytrace
        rayTraceList = []
        for source in raySourceList:
            rayTraceList.append(trace(source.RayList,opticalDesign.optSys.surfaceData))
        
        #Evaluate error functions
        errorList = []
        for fun, rayTrace, param , w in zip(errorFun, rayTraceList, funParam,weights):
            #print(rayTrace)
            errorList.append(fun(rayTrace,*funParam)*w)
    
        error = np.sum(errorList)
        totalErrorList.append(error)
        
    opticalDesign.solve_dsg(caller = 'minimization')
    totalErrorList = np.array(totalErrorList)
    totalErrorList = np.reshape(totalErrorList,(1,) + batch) 
    return totalErrorList

def spot_sqrt (RayTrace,*arg)->[float]:
    '''
    Merit function to calculate the mean sqrt of the Raytrace in the specified surface.
    
    RayTrace:   (list[float]) distance
    *arg: (list) [surf_idx]
    
    # surf_idx:[int] -> Surface index where the mean sqrt value of the spot is calculated
    
    '''
    #rename values
    surf_idx      = arg[0]
    
    #Fist moment of inertia
    xCoor     = RayTrace[:,Prop.X,surf_idx]
    yCoor     = RayTrace[:,Prop.Y,surf_idx]
    N         = len(xCoor)
    centroidX = sum(xCoor) / N 
    centroidY = sum(yCoor) / N
    
    #Root mean square radius
    ms =np.sum(np.power(xCoor-centroidX,2)+np.power(yCoor-centroidY,2))
    mrs=np.sqrt(ms)
    
    error = mrs
    
    return error

def dfdx(fun,x0,dx=[1e-6], *arg):
    '''
    Finite difference differentiation
    Parameters
    ----------
    fun : TYPE
        DESCRIPTION.
    x0 : TYPE
        DESCRIPTION.
    dx : list(floats)
        Initial step. (broadcasteable)
    *arg : TYPE
        DESCRIPTION.

    Returns
    -------
    int
        DESCRIPTION.

    '''
    assert len(x0)==len(dx), 'Missmatch in x0 and dx'
    assert any(dx), 'dx equal 0'
    
    dim= len(x0)
    yp = []
    y0 = fun(x0,*arg)
    
    for i, dx_i in enumerate(dx):
        h = np.zeros(dim)
        h[i] = dx_i
        
        y1 = fun(x0+h,*arg)
        
        
        if np.isnan(y1) or np.isnan(y0):
            return False
        else:
            yp_i = (y1 - y0) / np.sum(h)
            yp.append(yp_i)
            
    return yp, y0

def gradient_descent (fun,x0,fvalue=5e-3,eps=1e-5, eta=2e-3,*arg):
    
    # dx will be the change in the solution -- we'll iterate until this
    # is small
    dx = [1e-6,1e-6]
    xp_old = x0.copy()

    #y = fun(xp_old,*arg)
    grad, y = dfdx(fun,xp_old,dx,*arg)

    dx_norm=1
    while (dx_norm > eps and y >fvalue):
        print(xp_old,eta,grad)
        xp = xp_old - np.multiply(eta,grad)
        
        #y = fun(xp,*arg)
        grad, y = dfdx(fun,xp,dx, *arg)
        
        dx_norm = np.linalg.norm(xp - xp_old)
        xp_old = xp.copy()
    
    return xp

def calc_direcCos_2(vector):
    assert (all([isinstance(q,(int,float)) for q in vector]) 
            and len(vector) == 3),'Invalid vector'
    #Calculate direction cosines
    norm     = np.sqrt(np.sum(np.power(vector,2))) 
    cosDirX  = vector[0]/norm
    cosDirY  = vector[1]/norm
    cosDirZ  = vector[2]/norm 
    
    return [cosDirX,cosDirY,cosDirZ]
    

def LMN_apertureStop_2 (x0,*arg):
    '''
    Merit function to calculate the error produced by the rays propaged in the 
    direction [x0[0],x0[1],1] and the aperture stop
    
    x0:   (list) [vector_compX, vector_comp_y] 
    arg: (list) [object Optical desing, object ray source, int indexRay]
    
    arg[0] must be Optical design
    arg[1] must be point source (pointSource)
    arg[2] must be ['chief', 'marginal_py', 'marginal_ny', 'marginal_px', 'marginal_nx']
    '''   
    assert arg[0].__class__.__name__=='OpDesign' ,'arg[0] must be an OpDesign object, instead of {} '.format(type(arg[0])) 
    assert arg[1].__class__.__name__=='PointSource' ,'arg[1] must be a PointSource object' 
    assert arg[2] in ['chief', 'marginal_py', 'marginal_ny', 'marginal_px', 'marginal_nx'], 'Invalid ray index (indexRay)'
    #reference the values

    m, batch = x0.shape[0], x0.shape[1:]
    x = np.reshape(x0, (m, -1)) 
    
    
    surfaceData   = arg[0].optSys.surfaceData
    ApertureRadio = arg[0].aprRad
    ApertureIndex = arg[0].aprInd
    ptoSrc        = copy.deepcopy(arg[1])
    #RayList       = (arg[1].RayList).copy
    indexRay      = arg[2]
    
    #print(x[0],x[1])
    errorList=[]
    for vecX, vecY in zip(x[0],x[1]):
        #print(vecX,vecY)
        #Calculate direction cosines
        #print(vectorList)
        LMN = ptoSrc.calc_direcCos([vecX,vecY,1])  
        #replace cosine director    
        ptoSrc.change_LMN(LMN,indexRay)
        #Make Raytrace
        RayTrace  = trace(ptoSrc.HauptRay,surfaceData)
        #Calculate error
        error = ap_error_calc(RayTrace,ApertureRadio,indexRay,ApertureIndex)
        errorList.append([error])
            
    res = np.array(errorList)
    res2 = np.reshape(res, (1,) + batch) # return shape (2, ...)
    return res2


    
    
    
    
    