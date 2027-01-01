# -*- coding: utf-8 -*-
"""
Created on Sat Mar 21 05:44:55 2020
@author: David Vasquez
functions:  -trace
            -fill_first
            -makeTrace           
            -print_report
            -makeTrace_paraxial *
            -makeTrace_grin *
* implemented in future versions
"""

from JenTrace.core.catalog import OPT_GLASS, sellmeierDispForm
from JenTrace.core.cat_grin import gradient5_radial
import math
import numpy
from enum import IntEnum
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
    
class Prop(IntEnum):
    d,c,n = 0,1,2               #distance,curvature,refraction index (grin: local index at X,Y)
    wvln  = 3                   #Wavelength in nm
    X0,Y0 = 4,5                 #position of the arriving ray at the vertex plane (z=0)
    X,Y,Z = 6,7,8               #position on the surface, relative to its vertex
    check1   = 9                #-> see Status
    L,M,N    = 10,11,12         #direction cosines after the surface
    check2   = 13               #-> L**2+M**2+N**2
    surfType = 14               #-> 1:Standard, 2:Paraxial, 3:Grin, 4:Aspheric
    OPL      = 15               #Optical Path Length, accumulated from the start of the ray
    PFL      = 16               #Paraxial Focal Length (nan in other surfaces)

class Status(IntEnum):
    '''
    State of a ray at a surface. A failed ray keeps its code in all the following 
    surfaces, and its calculated values are nan.
    '''
    INVALID   = 0               #not a finite number
    OK        = 1
    MISSED    = 2               #the ray does not meet the surface
    TIR       = 3               #total internal reflection
    VIGNETTED = 4               #outside of clearSemDia, only if vignetting=True

SURF_TYPES = {'Standard':1, 'Paraxial':2, 'Grin':3, 'Aspheric':4}
STANDARD, PARAXIAL, GRIN, ASPHERIC = 1,2,3,4

INVALID_RAY_PROP = [Prop.X, Prop.Y, Prop.Z, Prop.L, Prop.M, Prop.N]

# Values which are calculated by the ray trace
CALCULATED = [Prop.X0, Prop.Y0, Prop.X, Prop.Y, Prop.Z, Prop.L, Prop.M, Prop.N, Prop.OPL]
# Read at the start of each surface. Plain integers, they are faster than the enumeration
STATE      = numpy.array([Prop.X, Prop.Y, Prop.Z, Prop.L, Prop.M, Prop.N, Prop.n, Prop.OPL], dtype=int)
CALC_INDEX = numpy.array(CALCULATED, dtype=int)
OK         = int(Status.OK)
ASPH_COEF  = ('A4','A6','A8','A10','A12','A14')

def trace(RayList,SurfaceData):
    '''
    RayList    : list (or dictionary) of rays. Each ray is a dictionary:
                 'XYZ' : position [x,y,z] in mm, relative to the object vertex
                 'LMN' : direction cosines. They must be normalized, with N > 0
                 'wvln': wavelength in nm
    SurfaceData: list of surfaces (see opt_sfc)
    
    The position is represented by the index.
    In the array, i represent the ray, j the data and k the surface
    
    return     : numpy.ndarray [ray, property, surface], see Prop. 
    '''
    i = len(RayList)                          # Ray i
    j = len(Prop)                             
    k = len(SurfaceData)                      # Surface k
    
    RayTrace = numpy.zeros([i,j,k]) 
    RayTrace = fill_first(RayList,SurfaceData,RayTrace,i,k)
    RayTrace = make_trace(RayList,SurfaceData,RayTrace,i,k)
    
    return RayTrace

def fill_first(RayList,SurfaceData,RayTrace,i,k):
    
    for q, key in enumerate(RayList):                          # q -> ray indice                                    
        if isinstance(RayList, dict):
            ray = key
        else:
            ray = q
    
        RayTrace[q,Prop.X ,0] = RayList[ray]['XYZ'][0]         # X coordinate from object
        RayTrace[q,Prop.Y ,0] = RayList[ray]['XYZ'][1]         # Y coordinate from object
        RayTrace[q,Prop.Z ,0] = RayList[ray]['XYZ'][2]         # Z coordinate from object
        
        RayTrace[q,Prop.check1,0] = 1                          # Chech 1 -> true
        RayTrace[q,Prop.wvln  ,:] = RayList[ray]['wvln']       # Wavelength in nm
        
        RayTrace[q,Prop.L,0] = RayList[ray]['LMN'][0]          # X cosine director
        RayTrace[q,Prop.M,0] = RayList[ray]['LMN'][1]          # Y cosine director
        RayTrace[q,Prop.N,0] = RayList[ray]['LMN'][2]          # Z cosine director 
        
        RayTrace[q,Prop.check2  ,0] = 1                        # Chech 2 -> true
        RayTrace[q,Prop.surfType,0] = 1                        # Surftype -> 1: Standard
        
        for w in range (0,k):                                  # k -> surface indice
            RayTrace[q,Prop.d,w] = SurfaceData[w].thickness    # distance in mm
            RayTrace[q,Prop.c,w] = SurfaceData[w].curvature    # curvature in 1/mm
            # refraction indice 
            if isinstance(SurfaceData[w].material,str):
                try:
                    RayTrace[q,Prop.n,w] = sellmeierDispForm (OPT_GLASS[SurfaceData[w].material]
                                                              ,RayList[ray]['wvln'])
                except KeyError:
                    raise ValueError('%s, non existent glass material' % SurfaceData[w].material)
            else:
                RayTrace[q,Prop.n,w] = SurfaceData[w].material
            # Surface type 
            if SurfaceData[w].surfType=="Standard":               
                RayTrace[q,Prop.surfType,w] = STANDARD
            elif SurfaceData[w].surfType=="Paraxial":
                RayTrace[q,Prop.surfType,w] = PARAXIAL
                RayTrace[q,Prop.PFL,w] = SurfaceData[w].focalLength
            elif SurfaceData[w].surfType=="Grin":
                RayTrace[q,Prop.surfType,w] = GRIN 
            elif SurfaceData[w].surfType=="Aspheric":
                RayTrace[q,Prop.surfType,w] = ASPHERIC
            
    return RayTrace

def standard_ray_transfer(RayTrace,q,w):
    
    #Transfer part1
    dmin1 = RayTrace[q,Prop.d ,w-1]
    
    Xmin1 = RayTrace[q,Prop.X ,w-1]
    Ymin1 = RayTrace[q,Prop.Y ,w-1]
    Zmin1 = RayTrace[q,Prop.Z ,w-1]
    
    Lmin1 = RayTrace[q,Prop.L,w-1]
    Mmin1 = RayTrace[q,Prop.M,w-1]
    Nmin1 = RayTrace[q,Prop.N,w-1]
    
    X0 = Xmin1 + (Lmin1/Nmin1)*(dmin1-Zmin1)
    Y0 = Ymin1 + (Mmin1/Nmin1)*(dmin1-Zmin1)  

    #Transfer part2
    c = RayTrace[q,Prop.c,w]
    
    F = c*(X0**2+Y0**2)
    G = Nmin1 - c*(Lmin1*X0+Mmin1*Y0)

    try:
        Delta = F / (G + math.sqrt(G**2-c*F) )
    except ValueError:
        raise Exception('Error: Surface missed')
    
    X = X0 + Lmin1*Delta
    Y = Y0 + Mmin1*Delta
    Z = Nmin1*Delta

    # The ray i meet the surface k
    check1 = Status.OK    
    
    return X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1

def standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1):
    #Preparation
    c = RayTrace[q,Prop.c,w]
    F = c*(X0**2+Y0**2)
    G = Nmin1 - c*(Lmin1*X0+Mmin1*Y0)
    
    #Refraction
    CosI  = math.sqrt(G**2 - c*F)
    
    try:
        CosIp = (1/np)*math.sqrt(np**2 - (n**2)*(1-CosI**2))
    except ValueError:
        raise Exception('Error: Ray reflected')
        
    K = c*(np*CosIp - n*CosI) 
    
    L = (1/np)*(n*Lmin1 - K*X )
    M = (1/np)*(n*Mmin1 - K*Y )
    N = (1/np)*(n*Nmin1 - K*Z + np*CosIp - n*CosI)
    
    #Check for direction cosines
    check2 = L**2+M**2+N**2 #numpy.isclose((L**2+M**2+N**2),1)
        
    return L,M,N,check2

def paraxial_ray_transfer(RayTrace,q,w):
    
    #Transfer part1
    dmin1 = RayTrace[q,Prop.d ,w-1]
    
    Xmin1 = RayTrace[q,Prop.X ,w-1]
    Ymin1 = RayTrace[q,Prop.Y ,w-1]
    Zmin1 = RayTrace[q,Prop.Z ,w-1]
    
    Lmin1 = RayTrace[q,Prop.L,w-1]
    Mmin1 = RayTrace[q,Prop.M,w-1]
    Nmin1 = RayTrace[q,Prop.N,w-1]
    
    X0 = Xmin1 + (Lmin1/Nmin1)*(dmin1-Zmin1)
    Y0 = Ymin1 + (Mmin1/Nmin1)*(dmin1-Zmin1)
    
    X,Y,Z = [X0,Y0,0]

    # The ray i meet the surface k
    check1 = Status.OK    
    
    return X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1

def paraxial_refraction(RayTrace,q,w,X,Y,Lmin1,Mmin1,Nmin1,n,np):
    '''
    Ideal thin lens: np*u' = n*u - x/f, 
    f is the focal length in air. 
    '''
    focalLength = RayTrace[q,Prop.PFL,w]
    print(focalLength,q,w,X,Y,Lmin1,Mmin1,Nmin1,n,np)
    try:
        L = (n*Lmin1/Nmin1 - X/focalLength)/np
        M = (n*Mmin1/Nmin1 - Y/focalLength)/np
        N = 1/numpy.sqrt(1 + L**2 + M**2)
    except ValueError:
        raise Exception('Error: Paraxial Ray')
    
    #Check for direction cosines
    check2 = L**2+M**2+N**2
    
    return L,M,N,check2

def make_stop_event(c, surface="sphere", k=0.0, coeffs=None,
                    terminal=True, direction=0):
    """
    surface : "sphere" or "asphere"
    c       : vertex curvature (1/R)
    k       : conic constant (asphere only)
    coeffs  : dict {power: coefficient}, e.g. {4: A4, 6: A6} (asphere only)
    """
    coeffs = coeffs or {}

    def sphere(z, r):
        return 0.5 * c * (r**2 + z**2) - z

    def asphere(z, r):
        # clip to avoid sqrt of a negative number outside the conic's domain
        root = numpy.sqrt(max(0.0, 1.0 - (1.0 + k) * c**2 * r**2))
        sag = c * r**2 / (1.0 + root)
        sag += sum(A * r**p for p, A in coeffs.items())
        return sag - z

    surfaces = {"sphere": sphere, "asphere": asphere}
    if surface not in surfaces:
        raise ValueError(f"surface must be one of {list(surfaces)}")
    equation = surfaces[surface]

    def stop_event(z, y, *args):
        r, _, _ = y
        return equation(z, r)

    stop_event.terminal = terminal   # True: stop the integration when it triggers
    stop_event.direction = direction # 0: any crossing, +1: only rising, -1: only falling
    return stop_event

def diff_eq(z,y,skewInv,n_grin,n_grin_dr,npCosN):
    r, v, teta = y
    if abs(skewInv) > 1e-10:
        return [v, 
                (n_grin(r)*n_grin_dr(r) + ((numpy.power(skewInv,2))/(numpy.power(r,3))))/numpy.power(npCosN,2), 
                skewInv / (npCosN*numpy.power(r,2))]
    else:
        return [v,
                n_grin(r)*n_grin_dr(r)/numpy.power(npCosN,2), 
                0]

def grin_ray_transfer(SurfaceData,RayTrace,q,w,n_grin,n_grin_dr,stop_event,return_trace=False):
    
    #Transfer part1
    dmin1 = RayTrace[q,Prop.d ,w-1]
    
    Xmin1 = RayTrace[q,Prop.X ,w-1]
    Ymin1 = RayTrace[q,Prop.Y ,w-1]
    Zmin1 = RayTrace[q,Prop.Z ,w-1]
    
    Lmin1 = RayTrace[q,Prop.L,w-1]
    Mmin1 = RayTrace[q,Prop.M,w-1]
    Nmin1 = RayTrace[q,Prop.N,w-1]
    
    r    = numpy.sqrt(numpy.power(Xmin1,2)+numpy.power(Ymin1,2))
    teta = numpy.atan2(Ymin1,Xmin1)
    np   = n_grin (r) 
    
    npCosL = (np)*Lmin1 #p
    npCosM = (np)*Mmin1 #q
    npCosN = (np)*Nmin1 #l

    skewInv = (Xmin1*npCosM) - (Ymin1*npCosL)
    
    c = RayTrace[q,Prop.c,w]
    tInit, tEnd = -dmin1+Zmin1, abs(1/c) 
    yInit = [r, numpy.dot([numpy.cos(teta),numpy.sin(teta)],[Lmin1,Mmin1]), teta]          # r(t0), v(t0), q(t0)
    
    sol = solve_ivp(
        diff_eq, (tInit, tEnd), yInit,
        args=(skewInv,n_grin,n_grin_dr,npCosN),
        method="RK45",
        rtol=1e-8, atol=1e-10,
        max_step = SurfaceData[w-1].maxStep,
        events=stop_event,
        dense_output=True
        )
    
    rGrin, vGrin, qGrin = sol.y
    
    xGrin = rGrin*numpy.cos(qGrin)
    yGrin = rGrin*numpy.sin(qGrin)
    zGrin = sol.t
    
    if return_trace:
        return xGrin,yGrin,zGrin
    
    X = xGrin[-1]
    Y = yGrin[-1]
    Z = zGrin[-1]
    
    r  = rGrin[-1]
    g  = vGrin[-1]*npCosN
    teta = qGrin[-1]
    np = n_grin (r) 
    
    # if (skewInv != 0) and (r != 0):
    #     Lmin1 = (1/np)*((g*numpy.cos(teta))-((skewInv/r)*numpy.sin(teta)))
    #     Mmin1 = (1/np)*((g*numpy.sin(teta))+((skewInv/r)*numpy.cos(teta)))
    #     Nmin1 = (1/np)*npCosN
    # else:
    #     Lmin1 = (1/np)*(g*numpy.cos(teta))
    #     Mmin1 = (1/np)*(g*numpy.sin(teta))
    #     Nmin1 = (1/np)*npCosN
    
    if (skewInv != 0) and (r != 0):
        Lmin1 = ((g*numpy.cos(teta))-((skewInv/r)*numpy.sin(teta)))
        Mmin1 = ((g*numpy.sin(teta))+((skewInv/r)*numpy.cos(teta)))
        Nmin1 = npCosN
    else:
        Lmin1 = g*numpy.cos(teta)
        Mmin1 = g*numpy.sin(teta)
        Nmin1 = npCosN
    
    vnorm = numpy.sqrt(Lmin1**2+Mmin1**2+Nmin1**2)
    Lmin1, Mmin1, Nmin1 = [Lmin1, Mmin1, Nmin1]/vnorm
    
    # The ray i meet the surface k
    check1 = Status.OK
    
    # #Calculate X0,Y0
    # if Z < 0:
    #     X0 = X + (Lmin1/Nmin1)*(Z)
    #     Y0 = Y + (Mmin1/Nmin1)*(Z)
    # else:
    #     X0 = interp1d(zGrin, xGrin)(0)
    #     Y0 = interp1d(zGrin, yGrin)(0)
        
    X0 = X - (Lmin1/Nmin1)*(Z)
    Y0 = Y - (Mmin1/Nmin1)*(Z)
    
    return X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1


def make_trace(RayList,SurfaceData,RayTrace,i,k):
    for q in range (0,i):                                             #i -> ray indice
        for w in range (1,k):                                         #k -> surface indice, start in 1
            
            previous, surface = SurfaceData[w-1], SurfaceData[w]
            prevType, surfType = SURF_TYPES[previous.surfType], SURF_TYPES[surface.surfType]
            
            if prevType == STANDARD and surfType == STANDARD:
                
                #Transfer 
                try:
                    X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = standard_ray_transfer(RayTrace,q,w)
                except Exception:
                    #ray missed the surface
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.MISSED
                    RayTrace[q, Prop.X0, w] = X0
                    RayTrace[q, Prop.Y0, w] = Y0
                    break    
                #Refractive indices
                n   = RayTrace[q,Prop.n,w-1]
                np  = RayTrace[q,Prop.n,w]
                #Refraction
                try:
                    L,M,N,check2 = standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.TIR
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z 
                    break
                
            elif prevType == GRIN and surfType == STANDARD:
                
                #Transfer
                ### radial gradient profile #######
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w-1].n0,
                                              SurfaceData[w-1].n2, 
                                              SurfaceData[w-1].n4, 
                                              RayTrace[q,Prop.wvln,w-1],
                                              dispModel=SurfaceData[w-1].dispersionModel)
                c = RayTrace[q,Prop.c,w]
                stop_event = make_stop_event(c)
                X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = grin_ray_transfer(SurfaceData,RayTrace,q,w,n_grin,n_grin_dr,stop_event)
                
                #Refractive indeces
                r   = numpy.sqrt(numpy.power(X,2)+numpy.power(Y,2))
                n   = n_grin (r) 
                np  = RayTrace[q,Prop.n,w]
                
                #Refraction
                try:
                    L,M,N,check2 = standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.TIR
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z
                    break
            
            elif prevType == STANDARD and surfType == GRIN:
                
                #Transfer 
                try:
                    X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = standard_ray_transfer(RayTrace,q,w)
                except Exception:
                    #ray missed the surface
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.MISSED
                    RayTrace[q, Prop.X0, w] = X0
                    RayTrace[q, Prop.Y0, w] = Y0
                    break    
                
                #Refractive indices
                n   = RayTrace[q,Prop.n,w-1]
                
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w].n0,
                                              SurfaceData[w].n2, 
                                              SurfaceData[w].n4, 
                                              RayTrace[q,Prop.wvln,w],
                                              dispModel=SurfaceData[w].dispersionModel)
                r    = numpy.sqrt(numpy.power(X,2)+numpy.power(Y,2))
                np = n_grin (r)

                #Refraction
                try:
                    L,M,N,check2 = standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.TIR
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z 
                    break
                
            elif prevType == GRIN and surfType == GRIN:
                
                #Transfer
                ### radial gradient profile #######
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w-1].n0,
                                                      SurfaceData[w-1].n2, 
                                                      SurfaceData[w-1].n4, 
                                                      RayTrace[q,Prop.wvln,w-1],
                                                      dispModel=SurfaceData[w-1].dispersionModel)
                c = RayTrace[q,Prop.c,w]
                stop_event = make_stop_event(c)
                X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = grin_ray_transfer(SurfaceData,RayTrace,q,w,n_grin,n_grin_dr,stop_event)
                
                #Refractive index
                r    = numpy.sqrt(numpy.power(X,2)+numpy.power(Y,2))
                n   = n_grin (r) 

                n_grinp, _ = gradient5_radial (SurfaceData[w].n0,
                                               SurfaceData[w].n2, 
                                               SurfaceData[w].n4, 
                                               RayTrace[q,Prop.wvln,w],
                                               dispModel=SurfaceData[w].dispersionModel)
                np = n_grinp (r)
                
                #Refraction
                try:
                    L,M,N,check2 = standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.TIR
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z 
                    break
                    
            elif (prevType == STANDARD and surfType == PARAXIAL) or ( (prevType == PARAXIAL and surfType == PARAXIAL)):
                
                #Transfer 
                X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = paraxial_ray_transfer(RayTrace,q,w)  
                #Refractive indices
                n   = RayTrace[q,Prop.n,w-1]
                np  = RayTrace[q,Prop.n,w]    
                #Refraction
                
                try:
                    print('ops',X,Y)
                    L,M,N,check2 = paraxial_refraction(RayTrace,q,w,X,Y,Lmin1,Mmin1,Nmin1,n,np)
                    print(L,M,N)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.INVALID
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z 
                    
                    break
                
            elif prevType == GRIN and surfType == PARAXIAL:
                
                #Transfer
                ### radial gradient profile #######
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w-1].n0,
                                                      SurfaceData[w-1].n2, 
                                                      SurfaceData[w-1].n4, 
                                                      RayTrace[q,Prop.wvln,w-1],
                                                      dispModel=SurfaceData[w-1].dispersionModel)
                c = RayTrace[q,Prop.c,w]
                stop_event = make_stop_event(c)
                X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = grin_ray_transfer(SurfaceData,RayTrace,q,w,n_grin,n_grin_dr,stop_event)
                
                #Refractive index
                r    = numpy.sqrt(numpy.power(X,2)+numpy.power(Y,2))
                n   = n_grin (r) 
                
                np  = RayTrace[q,Prop.n,w]    
                #Refraction
                try:
                    L,M,N,check2 = paraxial_refraction(RayTrace,q,w,X,Y,Lmin1,Mmin1,Nmin1,n,np)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.INVALID
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z 
                    break
                
            elif prevType == PARAXIAL and surfType == STANDARD:
                
                #Transfer
                X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = paraxial_ray_transfer(RayTrace,q,w)
                
                #Refractive index
                n   = RayTrace[q,Prop.n,w-1]
                np  = RayTrace[q,Prop.n,w]
                
                #Refraction
                try:
                    L,M,N,check2 = standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.TIR
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z
                    break
                
            elif prevType == PARAXIAL and surfType == GRIN: 
                
                #Transfer
                X0,Y0,X,Y,Z,check1,Lmin1,Mmin1,Nmin1 = paraxial_ray_transfer(RayTrace,q,w)
                
                #Refractive index
                n   = RayTrace[q,Prop.n,w-1]
                
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w].n0,
                                              SurfaceData[w].n2, 
                                              SurfaceData[w].n4, 
                                              RayTrace[q,Prop.wvln,w],
                                              dispModel=SurfaceData[w].dispersionModel)
                r    = numpy.sqrt(numpy.power(X,2)+numpy.power(Y,2))
                np = n_grin (r)

                #Refraction
                try:
                    L,M,N,check2 = standard_refraction(RayTrace,q,w,X0,Y0,X,Y,Z,n,np,Lmin1,Mmin1,Nmin1)
                except Exception:
                    #ray reflected instead of refracted
                    RayTrace[q, INVALID_RAY_PROP, w:] = numpy.nan
                    RayTrace[q, Prop.check1, w] = Status.TIR
                    RayTrace[q, Prop.X, w] = X
                    RayTrace[q, Prop.Y, w] = Y
                    RayTrace[q, Prop.Z, w] = Z 
                    break
            
            # Fill matrix
            RayTrace[q,Prop.X0 ,w] = X0
            RayTrace[q,Prop.Y0 ,w] = Y0
            RayTrace[q,Prop.X ,w] = X
            RayTrace[q,Prop.Y ,w] = Y
            RayTrace[q,Prop.Z ,w] = Z
            RayTrace[q,Prop.check1,w] = check1
            RayTrace[q,Prop.L,w] = L
            RayTrace[q,Prop.M,w] = M
            RayTrace[q,Prop.N,w] = N
            RayTrace[q,Prop.check2,w] = check2
            
    return RayTrace

def grinTrace (SurfaceData,RayTrace,q,w):

    #Transfer
    ### radial gradient profile #######
    n_grin, n_grin_dr = gradient5_radial (SurfaceData[w-1].n0,
                                          SurfaceData[w-1].n2, 
                                          SurfaceData[w-1].n4, 
                                          RayTrace[q,Prop.wvln,w-1],
                                          dispModel=SurfaceData[w-1].dispersionModel)
    c = RayTrace[q,Prop.c,w]
    stop_event = make_stop_event(c)
    
    xGrin,yGrin,zGrin = grin_ray_transfer(SurfaceData,RayTrace,q,w,n_grin,n_grin_dr,stop_event,return_trace=True)
        
    return xGrin,yGrin,zGrin

def print_report(RayTrace,info='ray',index=0):
    (i,j,k) = RayTrace.shape
    if j==len(Prop):
        headers = [p.name for p in Prop]
        if info == 'surf':
            surfInfo= RayTrace[:,:,index].T
            print("\nRAYTRACE REPORT - SURFACE #{:}\n".format(index))
            str_row = "{: >12} ".format(r"Prop\Ray#")
            for rayNo in range(i):
                str_row += "{: >12} ".format(rayNo)
            print(str_row)
            for prop in range(j):
                str_val = "{: >12} ".format(headers[prop])
                row = surfInfo[prop,:]
                for data in row:
                    str_val +=  "{:12f} ".format(data)   
                print(str_val)
                
        if info == 'ray':
            surfInfo= RayTrace[index,:,:]
            print("\nRAYTRACE REPORT - RAY #{:}\n".format(index))
            str_row = "{: >12} ".format(r"Prop\Surf#")
            str_row += "{: >12} ".format("Object")
            for surfNo in range(1,k-1):
                str_row += "{: >12} ".format(surfNo)
            str_row += "{: >12} ".format("Image")
            print(str_row)
            for prop in range(j):
                str_val = "{: >12} ".format(headers[prop])
                row = surfInfo[prop,:]
                for data in row:
                    str_val +=  "{:12f} ".format(data)   
                print(str_val)
                
        if info == 'prop':
            if index < len(Prop):
                surfInfo= RayTrace[:,index,:]
                print("\nRAYTRACE REPORT - PROPERTY #{:}\n".format(headers[index]))
                str_row  = "{: >12} ".format(r"Ray#\Surf#")
                str_row += "{: >12} ".format("Object")
                for surfNo in range(1,k-1):
                    str_row += "{: >12} ".format(surfNo)
                str_row += "{: >12} ".format("Image")
                print(str_row)
                for ray in range(i):
                    str_val = "{: >12} ".format(ray)
                    row = surfInfo[ray,:]
                    for data in row:
                        str_val +=  "{:12f} ".format(data)   
                    print(str_val)
            else:
                raise Warning('Incorrect property index (0-23).')
    else:
        raise Warning('The RayTrace has an incorrect shape.')
        
   