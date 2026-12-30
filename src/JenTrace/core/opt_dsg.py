# -*- coding: utf-8 -*-
"""
Created on Sat Mar 21 21:21:14 2020
@author: David Vasquez
Class OpDesign
"""

from JenTrace.core.plt_fnc import plot_system, plot_rayTrace
#from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.ray_src import RaySource,PointSource,InfinitySource
from JenTrace.core.ray_trc import trace,print_report
from JenTrace.core.ray_trc import Prop
from JenTrace.core.mrt_fnc import LMN_apertureStop,XYZ_apertureStop,XYZ_image
from JenTrace.core.spt_dgm import spot_diagram
#import JenTrace.core.opt_sfc as optElement

from scipy.optimize import minimize, brute, fmin
import matplotlib.pyplot as plt
import numpy as np
#import random
from scipy.differentiate import jacobian
from scipy.sparse.linalg import lsqr
from types import SimpleNamespace

class OpDesign:
    '''
    dsn_src: point source / infinity source 
    opt_sys: optical system
    
    Falta: Documentacion
    '''
    def __init__(self,usrSrc,optSys,aprRad=1.0,aprInd=1,systemType='default'):
        #Attributes
        assert isinstance(usrSrc,(PointSource,InfinitySource)), 'Ray source should be either PointSource or InfinitSource'
        self.usrSrc  = usrSrc
        self.optSys  = optSys
        self.aprRad  = 1.0 
        self.aprInd  = int(1)
        self.pupRad  = 1.0
        self.pupPos  = 1.0
        self.designType = systemType
        #Assign aperture attributes
        self.change_aperture_radius(aprRad)
        self.change_aperture_index(aprInd)
        #design attributes
        self.dsgPtoSrc = PointSource([0,0,0],self.usrSrc.Wavelength) 
        self.dsgInfSrc = InfinitySource([0,0,1],self.usrSrc.Wavelength)
        #solve attributes
        self.dsgSolved = False
        self.dsgError  = []
        self.tolError  = 0.005
        
        #Initial Ray estimation
        self.initRayTrace = self.initial_ray_estimation()
        #solve design
        self.solve_dsg()
        
    def change_aperture_radius(self,aprRad):
        assert isinstance(aprRad,(int,float)), 'Invalid aperture radius (aperRad) data type'
        assert aprRad > 0, 'Invalid aperture (aperRad) radius value' 
        self.aprRad=aprRad
        
    def change_aperture_index(self,aprInd):
        surf_len = len(self.optSys.surfaceData)
        assert isinstance(aprInd,int),'Invalid aperture index (aprInd) data type'
        assert aprInd > 0 and aprInd < (surf_len-1), 'Invalid aperture index (aprInd) value'
        self.aprInd=aprInd
    
    def initial_ray_estimation(self):
        samSrcWvln= self.usrSrc.Wavelength
        
        #Define directions from the point source to the first surface rand
        surf1Position = self.optSys.surfaceData[0].thickness
        surf1SemiDia  = self.optSys.surfaceData[0].clearSemDia
        
        noRings=9
        centers=[]
        spacing= 1/(noRings+2)
        for q in range(-noRings, noRings + 1):
            r1 = max(-noRings, -q - noRings)
            r2 = min(noRings, -q + noRings)
            for r in range(r1, r2 + 1):
                # axial to cartesian (pointy-top orientation)
                x = spacing * (np.sqrt(3) * q + np.sqrt(3)/2 * r)
                y = spacing * (3/2 * r)
                centers.append([x, y])  
        centers=np.array(centers)
        
        mask = np.sqrt(centers[:, 0]**2 + centers[:, 1]**2) <= 1
        pts=centers[mask]
        pts = np.multiply(pts,surf1SemiDia)
        
        raysPupXYZ = []
        for px, py in pts:
            raysPupXYZ.append(np.array([px,py,surf1Position]))
        
        if isinstance(self.usrSrc,PointSource):
            XYZ= self.usrSrc.Position 

            raysImg2Pup = []
            for ray in raysPupXYZ:
                raysImg2Pup.append(ray-XYZ)
            
            LMN     = RaySource.calc_direcCos(raysImg2Pup[0])
            samSrc  = RaySource (XYZ,LMN,samSrcWvln)
            
            for ray in raysImg2Pup [1:]:
                LMN     = RaySource.calc_direcCos(ray)
                samSrc.new_ray(XYZ,LMN,samSrcWvln)
            
        if isinstance(self.usrSrc,InfinitySource): 
            LMN= self.usrSrc.DirecCos 

            raysImg2Pup = []
            for ray in raysPupXYZ:
                raysImg2Pup.append(list(ray-(np.multiply(LMN,surf1Position/LMN[2]))))
            
            samSrc  = RaySource (raysImg2Pup[0],LMN,samSrcWvln)
            
            for XYZ in raysImg2Pup [1:]:
                samSrc.new_ray(XYZ,LMN,samSrcWvln)
            
        # Make ray trace
        initRayTrace = trace(samSrc.RayList, self.optSys.surfaceData)

        return initRayTrace 

        
    def solve_dsg(self, caller=None):
        self.dsgSolved = False
        #self.initRayTrace = self.initial_ray_estimation()
        self.propagate_essential_rays(caller)
        self.trace_optical_design()
        if max(self.dsgError)< self.tolError:
            self.dsgSolved = True
            self.calculate_entrance_pupil()
        else:
            print(self.dsgError)
            raise Warning('numerical error out of bounds, check aperture index or radius')

    def trace_optical_design(self):
        self.raySrcTrace = trace(self.usrSrc.HauptRay   ,self.optSys.surfaceData)
        self.dsgPtoTrace = trace(self.dsgPtoSrc.HauptRay,self.optSys.surfaceData)
        #self.dsgInfTrace = trace(self.dsgInfSrc.RayList,self.optSys.surfaceData)
        
    def propagate_essential_rays(self, caller=None):
        self.dsgError  = []
        usrSrcError=[]
        dsgPtoSrcError=[]
        #dsgInfSrcError=[]
        for rayIndex in self.usrSrc.HauptRay:
            #User ray source
            if isinstance(self.usrSrc,PointSource):
                # Calculate initial optimization direction
                if caller == 'minimization':
                    #cosDirZ = self.dsgPtoTrace[rayIndex,21,0]
                    #x0  = [self.dsgPtoTrace[rayIndex,19,0]/cosDirZ,self.dsgPtoTrace[rayIndex,20,0]/cosDirZ]
                    #x0  = self.usrSrc.RayList[rayIndex][1][0:2]
                    x0  = self.usrSrc.HauptRay[rayIndex]['LMN'][0:2]
                else:
                    nearIdx = self.nearest_aperture_ray(rayIndex)
                    cosDirZ = self.initRayTrace[nearIdx,Prop.N,0]
                    x0  = [self.initRayTrace[nearIdx,Prop.L,0]/cosDirZ,self.initRayTrace[nearIdx,Prop.M,0]/cosDirZ]
                LMN, rayError = self.propagate_ray (self.usrSrc   , rayIndex, x0)
                self.usrSrc.change_LMN(LMN,rayIndex)
                usrSrcError.append(rayError)
            if isinstance(self.usrSrc,InfinitySource):
                # Calculate intial optimization position
                d   = self.optSys.surfaceData[0].thickness
                m   = self.usrSrc.DirecCos
                x0  = [-d*m[0],-d*m[1]]
                XYZ, rayError = self.propagate_ray (self.usrSrc   , rayIndex, x0)
                self.usrSrc.change_XYZ(XYZ,rayIndex)
                usrSrcError.append(rayError)
            #Design point source
            LMN, rayError = self.propagate_ray (self.dsgPtoSrc, rayIndex, [0,0])
            self.dsgPtoSrc.change_LMN(LMN,rayIndex)
            dsgPtoSrcError.append(rayError)
            #Design source at infinity
            #XYZ,rayError = self.propagate_ray (self.dsgInfSrc, rayIndex, [0,0])
            #self.dsgInfSrc.change_XYZ(XYZ,rayIndex)
            #dsgInfSrcError.append(rayError)
        
        self.dsgError.append(sum(usrSrcError))
        self.dsgError.append(sum(dsgPtoSrcError))
        #self.dsgError.append(sum(dsgInfSrcError))
        
    def nearest_aperture_ray(self,rayIndex)->int:
        xPosList = self.initRayTrace[:,Prop.X,self.aprInd]
        yPosList = self.initRayTrace[:,Prop.Y,self.aprInd]
        
        if rayIndex == 'chief':
            nearIdx = np.nanargmin((np.power(xPosList,2)+np.power(yPosList,2)))
        
        if rayIndex == 'marginal_py':
            distDif = np.array(yPosList)-self.aprRad
            nearIdx = np.nanargmin((np.power(xPosList,2)+np.power(distDif,2)))

        if rayIndex == 'marginal_ny':
            distDif = np.array(yPosList)+self.aprRad
            nearIdx = np.nanargmin((np.power(xPosList,2)+np.power(distDif,2)))
            
        if rayIndex == 'marginal_px':
            distDif = np.array(xPosList)-self.aprRad
            nearIdx = np.nanargmin((np.power(distDif,2)+np.power(yPosList,2)))
            
        if rayIndex == 'marginal_nx':
            distDif = np.array(xPosList)+self.aprRad
            nearIdx = np.nanargmin((np.power(distDif,2)+np.power(yPosList,2)))
        
        return nearIdx
            
    
    def propagate_ray (self,ptoSrc,rayIndex,x0):
        
        if isinstance(ptoSrc,PointSource):
            # Optimize ray
            #res = minimize(LMN_apertureStop, x0, args=(self,ptoSrc,rayIndex), method='Nelder-Mead')
            arg=(ptoSrc,rayIndex)
            f_wrapped = lambda x: self.LMN_essential_ray(x,*arg)
            res = self.damped_lst (x0,f_wrapped)
            # Get result
            rayError = res.fun
            x1  = res.x
            # If error is out of boundary, try method='Newton-CG' x1
            if (rayError > self.tolError/3):
                print('Powell PS')
                res = minimize(LMN_apertureStop, x0, args=(self,ptoSrc,rayIndex), method='Powell')
                # Get result
                rayError = res.fun
                x1  = res.x
            # If error is out of boundary, try brute algorithm near x1
            if (rayError > self.tolError/3):
                print('brute PS, prev. error {}'.format(rayError))
                rranges = (slice(x1[0]-0.05, x1[0]+0.05, 0.01), slice(x1[1]-0.05, x1[1]+0.05, 0.01))
                resbrute = brute(LMN_apertureStop, rranges,args=(self,ptoSrc,rayIndex), full_output=True,finish=fmin)
                rayError = resbrute[1]
                x1  = resbrute[0]
                # Get result
                #rayError = res.fun
                #x1  = res.x
                #print(rayError)
            LMN = RaySource.calc_direcCos([x1[0],x1[1],1])
            return LMN, rayError
        
        if isinstance(ptoSrc,InfinitySource):
            res = minimize(XYZ_apertureStop, x0, args=(self,ptoSrc,rayIndex), method='Nelder-Mead')
            # Get result
            rayError = res.fun
            x1  = res.x
            # If error is out of boundary, try brute algorithm near x1
            if (rayError > self.tolError/3):
                print('brute IS, prev. error {}'.format(rayError))
                rranges = (slice(x1[0]-0.05, x1[0]+0.05, 0.01), slice(x1[1]-0.05, x1[1]+0.05, 0.01))
                resbrute = brute(XYZ_apertureStop, rranges,args=(self,ptoSrc,rayIndex), full_output=True,finish=fmin)
                rayError = resbrute[1]
                x1  = resbrute[0]
                # Get result 
                #rayError = res.fun
                #print(rayError)
            XYZ = [x1[0],x1[1],0]
            return XYZ, rayError
        
    def aperture_ray_error(self,RayTrace, indexRay)->float:
        
        if indexRay == 'chief':
            error    = (abs(RayTrace[0, Prop.Y0 ,self.aprInd])
                       +abs(RayTrace[0, Prop.X0 ,self.aprInd]))
            
        if indexRay == 'marginal_py':
            error    = (abs(+self.aprRad - RayTrace[1, Prop.Y0 ,self.aprInd])
                       +abs(RayTrace[1, Prop.X0 ,self.aprInd]))
                        
        if indexRay == 'marginal_ny':
            error    = (abs(-self.aprRad - RayTrace[2, Prop.Y0 ,self.aprInd])
                       +abs(RayTrace[2, Prop.X0 ,self.aprInd]))
                       
        if indexRay == 'marginal_px':
            error    = (abs(+self.aprRad - RayTrace[3, Prop.X0 ,self.aprInd])
                       +abs(RayTrace[3, Prop.Y0 ,self.aprInd]))
            
        if indexRay == 'marginal_nx':
            error    = (abs(-self.aprRad - RayTrace[4, Prop.X0 ,self.aprInd])
                       +abs(RayTrace[4, Prop.Y0 ,self.aprInd]))
        
        return error
    
    def LMN_essential_ray(self, x0,*arg):
        # For compatibility with the function Jacobian, 
        # x0 accepts different shapes 
        m, batch = x0.shape[0], x0.shape[1:]
        x = np.reshape(x0, (m, -1)) 
        
        ptoSrc   = arg[0]
        indexRay = arg[1]
        errorList=[]
        for vecX, vecY in zip(x[0],x[1]):
            LMN = ptoSrc.calc_direcCos([vecX,vecY,1])  
            #replace cosine director    
            ptoSrc.change_LMN(LMN,indexRay)
            #Make Raytrace
            RayTrace  = trace(ptoSrc.HauptRay,self.optSys.surfaceData)
            #Calculate error
            error = self.aperture_ray_error(RayTrace,indexRay)
            errorList.append([error])
         
        # return shape 
        errorList = np.array(errorList)
        errorList = np.reshape(errorList,(1,) + batch) 
        return errorList
    
    def damped_lst (self, x0, f_wrapped):
        x0=np.array(x0)
        
        for _ in range(100):
            resTemp = jacobian(f_wrapped, x0, initial_step=0.001)   
            J = resTemp.df
            A = np.matmul(J.T,J)
            b = np.matmul(-J.T,f_wrapped(x0))

            resTemp = lsqr(A,b)
            x0 = np.sum([x0, resTemp[0]],axis=0)
            
            fval= f_wrapped(x0)
            if fval < (self.tolError/5):
                break
        
        res = SimpleNamespace()
        res.fun =  fval
        res.x = x0
        
        return res
    
            
    def autofocus(self):
        #Perform optimization
        x0 = self.optSys.surfaceData[-2].thickness
        sptSrc,sptTrace = spot_diagram(self,noRays=100)
        res= minimize(XYZ_image, x0,args=(self,sptSrc),method='Nelder-Mead')
        #Replace value
        x1 = res.x
        self.optSys.surfaceData[-2].thickness = x1[0]
        #Actualize trace
        self.solve_dsg()
        
    def plot(self):
        #print(self.optSys)
        fig, ax = plt.subplots()
        fig, ax = plot_system(self,fig,ax)
        fig, ax = plot_rayTrace(self.raySrcTrace,fig=fig,ax=ax, color='b')
        fig, ax = plot_rayTrace(self.dsgPtoTrace,fig=fig,ax=ax, color='g')
        #fig, ax = plot_rayTrace(self.dsgInfTrace,fig=fig,ax=ax, color='r')
        ax.set_xlabel('z[mm]')
        ax.set_ylabel('y[mm]')
        ax.axis('equal')
        return fig, ax
        
    def calculate_entrance_pupil(self):
        if self.dsgSolved:
            #Find pupil Z position
            chiefRay = self.usrSrc.HauptRay['chief']
            chiefRayXYZ = np.array(chiefRay['XYZ'])
            chiefRayLMN = np.array(chiefRay['LMN'])
            #Find chiefRay optical axis intersection
            fun = lambda z: np.sum(np.power(chiefRayXYZ+np.multiply(chiefRayLMN, z/chiefRayLMN[2]),2)[0:2])
            x0 = [self.optSys.surfaceData[0].thickness]
            res = minimize(fun, x0, method='Nelder-Mead')
            pupilZ = res.x
            self.pupPos = pupilZ[0]
            
            #Find mean pupil radius
            pupilSize=[]
            for q in ['marginal_py', 'marginal_ny', 'marginal_px', 'marginal_nx']:
                marginalRay= self.usrSrc.HauptRay[q]
                marginalRayXYZ = np.array(marginalRay['XYZ'])
                marginalRayLMN = np.array(marginalRay['LMN'])
                #Propagate marginal rays to the entrance pupil
                pupilRand = marginalRayXYZ + np.multiply(marginalRayLMN,pupilZ/marginalRayLMN[2])
                pupilSize.append(pupilRand[0:2])
            pupilRadius = np.mean([pupilSize[0][1],-pupilSize[1][1],pupilSize[2][0],-pupilSize[3][0]])
            self.pupRad = pupilRadius
                                