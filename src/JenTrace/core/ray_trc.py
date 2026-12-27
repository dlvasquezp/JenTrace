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
try: import JenTrace
except ModuleNotFoundError: 
    import os, sys
    sys.path.insert(0,os.path.dirname(os.getcwd()))

from core.catalog import OPT_GLASS, sellmeierDispForm
from cat_grin import gradient5_radial
import math
import numpy
from enum import IntEnum
from scipy.integrate import solve_ivp

class Prop(IntEnum):
    d,c,n = 0,1,2               #distance,curvature,refraction index
    wvln  = 3                  #Wavelength
    X0,Y0 = 4,5                 #last position X,Y
    X,Y,Z     = 6,7,8          #new position X,Y,Z
    check1    = 9              #-> Boolean
    L,M,N     = 10,11,12        #new direction cosines
    check2    = 13              #-> Boolean
    surfType  = 14              #-> 1:Standard, 2:Paraxial, 3:Grin, 4:Aspheric
    OPL       = 15              #Optical Path Length
    PFL       = 16              #Paraxial Focal Length
    #F,G,Delta = 5,6,7           #-
    #alfa,beta,gamma = 12,13,14  #last direction cosines 
    #cosI,CosIp= 16,17           #-
    #K         = 18              #-

def trace(RayList,SurfaceData):
    '''
    RayList    : list of lists, ([x,y,z],[cosX,cosY,cosZ], lambda)
    SurfaceData: list of lists, (d,C,n,surfType)
    RayTrace: numpy.ndarray  [d,c,n]            distance,curvature,refraction index
                             [X0,Y0]            last position X,Y
                             [F,G,Delta]        -
                             [X,Y,Z]            new position X,Y,Z
                             [check1]           -> Boolean
                             [alfa,beta,gamma]  last direction cosines 
                             [lambda]           Wavelength
                             [cosI,CosIp]       -
                             [K]                -
                             [L,M,N]            new direction cosines
                             [Check2]           -> Boolean
                             [surfType]         -> 1:Standard, 2:Paraxial
                         
              The position is represented by the index.
              In the array, i represent the ray, j the data and k the surface
            
    '''
    i = len(RayList)                          # Ray i
    j = len(Prop)                             # [d,c,n][X0,Y0][F,G,Delta][X,Y,Z][check1][alfa,beta,gamma][lambda][cosI,CosIp][K][L,M,N][Check2][surfType]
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
    
        #print(q,key,ray)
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
                RayTrace[q,Prop.surfType,w]=1
            elif SurfaceData[w].surfType=="Paraxial":
                RayTrace[q,Prop.surfType,w]=2
            elif SurfaceData[w].surfType=="Grin":
                RayTrace[q,Prop.surfType,w]=3
            elif SurfaceData[w].surfType=="Aspheric":
                RayTrace[q,Prop.surfType,w]=4
            
    return RayTrace

def make_trace(RayList,SurfaceData,RayTrace,i,k):
    for q in range (0,i):                                             #i -> ray indice
        for w in range (1,k):                                         #k -> surface indice, start in 1
                
            # if RayTrace[q,Prop.surfType,w] == 1: #Standard
            #     X0, Y0, F, G, Delta, X, Y, Z, check1, alfa, beta, gamma, CosI, CosIp, K, L, M, N, check2 = standardTrace (RayTrace,q,w)
            
            # if RayTrace[q,Prop.surfType,w] == 3: #Grin
            #     X0, Y0, F, G, Delta, X, Y, Z, check1, alfa, beta, gamma, CosI, CosIp, K, L, M, N, check2 = grinTrace (SurfaceData,RayTrace,q,w)
            
            if RayTrace[q,Prop.surfType,w-1] == 1: #If anterios surface Standard
            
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
                print(q,F,G,G**2-c*F)
                try:
                    Delta = F / (G + math.sqrt(G**2-c*F) )
                except ValueError:
                    #Surface not found
                    # RayTrace[q,3:11,w:]  = numpy.nan
                    # RayTrace[q,12:15,w:] = numpy.nan
                    # RayTrace[q,16:22,w:] = numpy.nan
                    RayTrace[q,Prop.X,w:] = numpy.nan
                    RayTrace[q,Prop.Y,w:] = numpy.nan
                    RayTrace[q,Prop.Z,w:] = numpy.nan
                    RayTrace[q,Prop.L,w:] = numpy.nan
                    RayTrace[q,Prop.M,w:] = numpy.nan
                    RayTrace[q,Prop.N,w:] = numpy.nan
                    break 
                
            
                X = X0 + Lmin1*Delta
                Y = Y0 + Mmin1*Delta
                Z = Nmin1*Delta
            
                # The ray i meet the surface k
                check1 = 1
                
            elif RayTrace[q,Prop.surfType,w-1] == 3: #If anterios surface Grin
                
                #Transfer part1
                dmin1 = RayTrace[q,Prop.d ,w-1]
                
                Xmin1 = RayTrace[q,Prop.X ,w-1]
                Ymin1 = RayTrace[q,Prop.Y ,w-1]
                Zmin1 = RayTrace[q,Prop.Z ,w-1]
                
                Lmin1 = RayTrace[q,Prop.L,w-1]
                Mmin1 = RayTrace[q,Prop.M,w-1]
                Nmin1 = RayTrace[q,Prop.N,w-1]
                
                ### radial gradient profile #######
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w-1].n0,
                                              SurfaceData[w-1].n2, 
                                              SurfaceData[w-1].n4, 
                                              RayTrace[q,Prop.wvln,w-1],
                                              dispModel=SurfaceData[w-1].dispersionModel)
                
                r    = numpy.sqrt(numpy.power(Xmin1,2)+numpy.power(Ymin1,2))
                teta = numpy.atan2(Ymin1,Xmin1)
                np   = n_grin (r) 
                
                npCosL = (np)*Lmin1 #p
                npCosM = (np)*Mmin1 #q
                npCosN = (np)*Nmin1 #l

                skewInv = (Xmin1*npCosM) - (Ymin1*npCosL)
                #print('skewInv:',skewInv)
                
                def diff_eq(z,y):
                    r, v, teta = y
                    if abs(skewInv) > 1e-10:
                        return [v, 
                                (n_grin(r)*n_grin_dr(r) + ((numpy.power(skewInv,2))/(numpy.power(r,3))))/numpy.power(npCosN,2), 
                                skewInv / (npCosN*numpy.power(r,2))]
                    else:
                        return [v,
                                n_grin(r)*n_grin_dr(r)/numpy.power(npCosN,2), 
                                0]

                #tInit, tEnd = 0, RayTrace[q,Prop.d,w-1]
                c = RayTrace[q,Prop.c,w]
                tInit, tEnd = -dmin1+Zmin1, abs(1/c) 
                yInit = [r, numpy.dot([numpy.cos(teta),numpy.sin(teta)],[Lmin1,Mmin1]), teta]          # r(t0), v(t0), q(t0)
                
                def stop_event(z, y):
                    r, _ , _ = y
                    return ((1/2)*c*((r**2)+(z**2)))-z

                stop_event.terminal = True        # stop the integration when it triggers
                stop_event.direction = 0          # 0: any crossing, +1: only rising, -1: only falling
                
                sol = solve_ivp(
                    diff_eq, (tInit, tEnd), yInit,
                    method="RK45",            # 3rd-order solution with 2nd-order error estimate
                    rtol=1e-8, atol=1e-10,
                    max_step = SurfaceData[w-1].maxStep,
                    events=stop_event,
                    dense_output=True
                    )
                
                # if sol.status == 1: 
                #     print('succsee')
                #     t_stop = sol.t_events[0][0]
                #     y_stop = sol.y_events[0][0]
                #     print(f"Stopped at t={t_stop:.8f}")
                #     print(f"r={y_stop[0]:.8f}, v={y_stop[1]:.8f}, q={y_stop[2]:.8f}")
                
                rGrin, vGrin, qGrin = sol.y
                
                xGrin = rGrin*numpy.cos(qGrin)
                yGrin = rGrin*numpy.sin(qGrin)
                zGrin = sol.t
                
                # plt.figure()
                # plt.plot(zGrin,yGrin,'--')
                # plt.show()
                
                # plt.figure()
                # plt.plot(xGrin)
                # plt.plot(yGrin)
                # plt.plot(qGrin,'g--')
                # plt.show()
                
                # #Find surface inntersection
                # c = RayTrace[q,Prop.c,w]
                
                # errFun = ((1/2)*c*((rGrin**2)+(zGrin**2)))-zGrin
                # plt.figure()
                # plt.plot(errFun)
                # plt.plot(zGrin)
                # plt.plot(rGrin)
                # plt.show()
                
                
                # resutl = interpolate_at_z0(rGrin, zGrin, errFun, method="linear")
                # print('&&&&&&&&&&&&&&&&',resutl)
                # print('!!!!!!!!!!!1',len(errFun))
                
                # X0 = xGrin[-1]
                # Y0 = yGrin[-1]
                
                # deltaTeta = qGrin[-1]-qGrin[0]
                # print('§§§§§',deltaTeta)
                # print('§§§§§',qGrin)
                
                
                # Lmin1 = RayTrace[q,Prop.L,w-1]
                # Mmin1 = RayTrace[q,Prop.M,w-1]
                # Nmin1 = RayTrace[q,Prop.N,w-1]
                
                # #Transfer part2
                # c = RayTrace[q,Prop.c,w]
                
                # F = c*(X0**2+Y0**2)
                # G = Nmin1 - c*(Lmin1*X0+Mmin1*Y0)
                
                # try:
                #     Delta = F / (G + math.sqrt(G**2-c*F) )
                # except ValueError:
                #     #Surface not found
                #     RayTrace[q,3:11,w:]  = numpy.nan
                #     RayTrace[q,12:15,w:] = numpy.nan
                #     RayTrace[q,16:22,w:] = numpy.nan
                #     break 
                
                X = xGrin[-1]
                Y = yGrin[-1]
                Z = zGrin[-1]
                
                r  = rGrin[-1]
                g  = vGrin[-1]*npCosN
                teta = qGrin[-1]
                np = n_grin (r) 
                
                #RayTrace[q,Prop.n,w] =  np
                
                Lmin1 = (1/np)*((g*numpy.cos(teta))-((skewInv/r)*numpy.sin(teta)))
                Mmin1 = (1/np)*((g*numpy.sin(teta))+((skewInv/r)*numpy.cos(teta)))
                Nmin1 = (1/np)*npCosN
            
                # The ray i meet the surface k
                check1 = 1
            
            #Refraction
            # n   = RayTrace[q,Prop.n,w-1]
            if RayTrace[q,Prop.surfType,w-1] == 1: #If anterios surface Standard
                n = RayTrace[q,Prop.n,w-1]
            elif RayTrace[q,Prop.surfType,w-1] == 3: #If anterios surface Grin
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w-1].n0,
                                              SurfaceData[w-1].n2, 
                                              SurfaceData[w-1].n4, 
                                              RayTrace[q,Prop.wvln,w-1],
                                              dispModel=SurfaceData[w-1].dispersionModel)
                
                r    = numpy.sqrt(numpy.power(Xmin1,2)+numpy.power(Ymin1,2))
                n   = n_grin (r) 
            else:
                n = RayTrace[q,Prop.n,w-1]
            
            
            if RayTrace[q,Prop.surfType,w] == 1: #If surface Standard
                np  = RayTrace[q,Prop.n,w]
            elif RayTrace[q,Prop.surfType,w] == 3: #If surface Grin
                n_grin, n_grin_dr = gradient5_radial (SurfaceData[w].n0,
                                              SurfaceData[w].n2, 
                                              SurfaceData[w].n4, 
                                              RayTrace[q,Prop.wvln,w],
                                              dispModel=SurfaceData[w].dispersionModel)
                r    = numpy.sqrt(numpy.power(X,2)+numpy.power(Y,2))
                #RayTrace[q,Prop.n,w] = n_grin (r) 
                np = n_grin (r) 
            else:
               np  = RayTrace[q,Prop.n,w]
                
                
            #n   = RayTrace[q,Prop.n,w-1]
            #np  = RayTrace[q,Prop.n,w]
            
            alfa = -c*X
            beta = -c*Y
            gamma= 1 - c*Z
            
            CosI  = math.sqrt(G**2 - c*F)
            
            try:
                CosIp = (1/np)*math.sqrt(np**2 - (n**2)*(1-CosI**2))
            except ValueError:
                #ray reflected instead of refracted
                # RayTrace[q,3:11,w:]  = numpy.nan
                # RayTrace[q,12:15,w:] = numpy.nan
                # RayTrace[q,16:22,w:] = numpy.nan
                RayTrace[q,Prop.X,w:] = numpy.nan
                RayTrace[q,Prop.Y,w:] = numpy.nan
                RayTrace[q,Prop.Z,w:] = numpy.nan
                RayTrace[q,Prop.L,w:] = numpy.nan
                RayTrace[q,Prop.M,w:] = numpy.nan
                RayTrace[q,Prop.N,w:] = numpy.nan
                break
                
            
            K = c*(np*CosIp - n*CosI) 
            
            L = (1/np)*(n*Lmin1 - K*X )
            M = (1/np)*(n*Mmin1 - K*Y )
            N = (1/np)*(n*Nmin1 - K*Z + np*CosIp - n*CosI)
            
            #Check1 and Check for direction cosines
            check2 = int(check1 and numpy.isclose((L**2+M**2+N**2),1))
            # Replace
            
            #RayTrace[q,Prop.d ,w] = d                        # From SysData in function "fill_first"
            #RayTrace[q,Prop.c ,w] = c                        # From SysData in function "fill_first"
            #RayTrace[q,Prop.n ,w] = np                       # From SysData in function "fill_first"
            RayTrace[q,Prop.X0 ,w] = X0
            RayTrace[q,Prop.Y0 ,w] = Y0
            #RayTrace[q,Prop.F ,w] = F
            #RayTrace[q,Prop.G ,w] = G
            #RayTrace[q,Prop.Delta ,w] = Delta
            RayTrace[q,Prop.X ,w] = X
            RayTrace[q,Prop.Y ,w] = Y
            RayTrace[q,Prop.Z ,w] = Z
            RayTrace[q,Prop.check1,w] = check1
            #RayTrace[q,Prop.alfa,w] = alfa
            #RayTrace[q,Prop.beta,w] = beta
            #RayTrace[q,Prop.gamma,w] = gamma
            #RayTrace[q,Prop.wvln,w] = Lambda                   # From sysData in function "fill_first"
            #RayTrace[q,Prop.cosI,w] = CosI
            #RayTrace[q,Prop.CosIp,w] = CosIp
            #RayTrace[q,Prop.K,w] = K
            RayTrace[q,Prop.L,w] = L
            RayTrace[q,Prop.M,w] = M
            RayTrace[q,Prop.N,w] = N
            RayTrace[q,Prop.check2,w] = check2
            #RayTrace[q,Prop.surfType,w] = SurfType                # From SysData in function "fill_first"    
    
    return RayTrace

def grinTrace (RayTrace,q,w):
    #Transfer part1
    dmin1 = RayTrace[q,Prop.d ,w-1]
    
    Xmin1 = RayTrace[q,Prop.X ,w-1]
    Ymin1 = RayTrace[q,Prop.Y ,w-1]
    Zmin1 = RayTrace[q,Prop.Z ,w-1]
    
    Lmin1 = RayTrace[q,Prop.L,w-1]
    Mmin1 = RayTrace[q,Prop.M,w-1]
    Nmin1 = RayTrace[q,Prop.N,w-1]
    
    ### radial gradient profile #######
    n0=1.52392
    n2=-1.53691E-2
    n4=1.2562E-4
    maxStep=5.0E-2
    dispersionModel="GTLINEU"
    
    n_grin, n_grin_dr = gradient5_radial (n0,
                                  n2, 
                                  n4, 
                                  RayTrace[q,Prop.wvln,w-1],
                                  dispModel=dispersionModel)
    
    r    = numpy.sqrt(numpy.power(Xmin1,2)+numpy.power(Ymin1,2))
    teta = numpy.atan2(Ymin1,Xmin1)
    np   = n_grin (r) 
    
    npCosL = (np)*Lmin1 #p
    npCosM = (np)*Mmin1 #q
    npCosN = (np)*Nmin1 #l

    skewInv = (Xmin1*npCosM) - (Ymin1*npCosL)
    
    def diff_eq(z,y):
        r, v, teta = y
        if abs(skewInv) > 1e-10:
            return [v, 
                    (n_grin(r)*n_grin_dr(r) + ((numpy.power(skewInv,2))/(numpy.power(r,3))))/numpy.power(npCosN,2), 
                    skewInv / (npCosN*numpy.power(r,2))]
        else:
            return [v,
                    n_grin(r)*n_grin_dr(r)/numpy.power(npCosN,2), 
                    0]

    #tInit, tEnd = 0, RayTrace[q,Prop.d,w-1]
    c = RayTrace[q,Prop.c,w]
    tInit, tEnd = -dmin1+Zmin1, abs(1/c) 
    yInit = [r, numpy.dot([numpy.cos(teta),numpy.sin(teta)],[Lmin1,Mmin1]), teta]          # r(t0), v(t0), q(t0)
    
    def stop_event(z, y):
        r, _ , _ = y
        return ((1/2)*c*((r**2)+(z**2)))-z

    stop_event.terminal = True        # stop the integration when it triggers
    stop_event.direction = 0          # 0: any crossing, +1: only rising, -1: only falling
    
    sol = solve_ivp(
        diff_eq, (tInit, tEnd), yInit,
        method="RK45",            # 3rd-order solution with 2nd-order error estimate
        rtol=1e-8, atol=1e-10,
        max_step = maxStep,
        events=stop_event,
        dense_output=True
        )
    
    # if sol.status == 1: 
    #     print('succsee')
    #     t_stop = sol.t_events[0][0]
    #     y_stop = sol.y_events[0][0]
    #     print(f"Stopped at t={t_stop:.8f}")
    #     print(f"r={y_stop[0]:.8f}, v={y_stop[1]:.8f}, q={y_stop[2]:.8f}")
    
    rGrin, vGrin, qGrin = sol.y
    
    xGrin = rGrin*numpy.cos(qGrin)
    yGrin = rGrin*numpy.sin(qGrin)
    zGrin = sol.t
    
    return xGrin,yGrin,zGrin

def interpolate_at_z0(r, z, errFun, method="linear"):
    """
    Return (x, y) values where Az == 0, for a curve sampled as
    points (x[i], y[i], z[i]).
    method: "linear" (between neighbouring samples) or "cubic" (spline).
    """
    r , z, errFun = map(numpy.asarray, (r, z, errFun))
    results = []

    if method == "linear":
        for i in range(len(errFun) - 1):
            errFun0, errFun1 = errFun[i], errFun[i + 1]

            if errFun0 == 0:                      # sample lands exactly on z=0
                results.append([i,r[i],z[i]])
            elif errFun0 * errFun1 < 0:                # sign change -> crossing in this segment
                t = -errFun0 / (errFun1 - errFun0)          # fraction along the segment
                results.append([i,
                                r[i] + t * (r[i + 1] - r[i]),
                                z[i] + t * (z[i + 1] - z[i])
                                ])
        if errFun[-1] == 0:
            results.append(len(errFun),r[-1],z[-1])

    else:
        raise ValueError("method must be 'linear'")

    return results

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
        
 
if __name__ == '__main__':
    from ray_src import PointSource,RaySource
    from opt_sys import OpSysData
    from plt_fnc import plot_rayTrace, plot_system
    import core.opt_sfc as optElement
    import matplotlib.pyplot as plt
    
    # pto1  = PointSource([1,2,0],1040)
    # Ltemp,Mtemp,Ntemp = PointSource.calc_direcCos([0,0.1,1])
    # pto1.HauptRay['marginal_nx']['LMN']=[Ltemp,Mtemp,Ntemp]
    
    # Point Source
    #pto1 = PointSource([1, 2, 0], 635)
    pto1 = PointSource([0, 2, 0], 635)
    # Change cosine director
    LMN = [0.48666426339228763, 0.3244428422615251, 0.8111071056538127]
    pto1.change_LMN(LMN, 'chief')
    
    #RaySource.ray_pattern(pto1,5, 5, 635,'hexapolar', noRings=4, show=True)
    RaySource.ray_pattern(pto1,5, 5, 300,'tangential', noRings=5, show=True)
    
    syst1 = OpSysData()
    syst1.change_surface(optElement.standard(thickness= 5, curvature=0,material=1),surfIndex=0)
    #syst1.add_surface(10,5,1.42)
    #syst1.add_surface(10,0.005,'N-K5')
    
    syst1.add_surface(optElement.grin(thickness=15, curvature=-0.05, clearSemDia=10 , n0=1.52392, n2=-1.53691E-2, n4=1.2562E-4, maxStep=5.0E-2, dispersionModel="GTLINEU"))

    syst1.add_surface(optElement.standard(thickness= 10, curvature= 0.05,material='N-BK7', clearSemDia=10))
    syst1.add_surface(optElement.standard(thickness= 20, curvature=-0.02,material=1.42, clearSemDia=10))
    syst1.add_surface(optElement.standard(thickness= 10, curvature= 0.05,material='N-K5', clearSemDia=10))
    syst1.plot()
    
    import time
    start = time.perf_counter()
    
    trace1 = trace(pto1.RayList,syst1.surfaceData)
    #trace1 = trace(pto1.HauptRay,syst1.surfaceData)
    
    ende = time.perf_counter()
    dauer = ende - start
    
    
    fig, ax = plt.subplots()
    fig, ax = plot_system(syst1,fig=fig,ax=ax)
    fig, ax = plot_rayTrace(trace1,fig=fig,ax=ax,color='b')
    fig.show()

    print_report(trace1, 'prop',index=8)
    print_report(trace1, 'prop',index=9)
    
    print_report(trace1)
    print_report(trace1, 'ray',index=4)
    
    print(f"Dauer: {dauer:.6f} Sekunden")
    