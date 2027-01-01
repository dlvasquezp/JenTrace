# -*- coding: utf-8 -*-
"""
Created on Tue Mar 31 20:33:47 2020
@author: David Vasquez
function:   -conic_profile
            -mechanical_SemDia
            -plot_system
            -plot_rayTrace
"""
import math
import matplotlib.lines
import matplotlib.patches
import numpy
from numpy import pi
from JenTrace.core.ray_trc import Prop, grinTrace

def conic_profile(surface, noPoints=201):
    '''
    Meridional profile (sag, y) of a conic surface, relative to its vertex.
    
    sag = c*y**2 / (1 + sqrt(1-(1+K)*(c*y)**2))
    
    The profile goes from y=-h to y=+h, where h is the clearSemDia. If K > -1 the 
    conic is closed and h is limited to its largest height, 1/(|c|*sqrt(1+K)).
    The higher order coefficients (A4...A14) are not considered.
    '''
    c = surface.curvature
    k = 1 + surface.K
    h = surface.clearSemDia
    if k > 0 and c != 0:
        h = min(h, 1/(abs(c)*math.sqrt(k)))
    # Sine spacing: more points at the edge, where the slope is higher
    y = h*numpy.sin(numpy.linspace(-pi/2, pi/2, noPoints))
    # Rounding errors could lead to a small negative value at the largest height
    root = numpy.sqrt(numpy.maximum(1 - k*(c*y)**2, 0))
    return c*y**2/(1 + root), y

def mechanical_SemDia(z,surface):
    if surface.__class__.__name__=="aspheric":
        sag, y = conic_profile(surface)
        return [z+sag[-1], y[-1]]
    elif surface.__class__.__name__ in ["standard","grin"]:   
        if surface.curvature==0:
            return [z,surface.clearSemDia]            
        else:
            radius = 1.0/surface.curvature 
            if abs(+surface.clearSemDia/radius) > 1:    #Check size
                return [z+radius, +abs(radius)]
            else:
                #r**2=apRadius**2+b**2, zSag = (-)r+b or [+]r-b
                b = math.sqrt(radius**2-surface.clearSemDia**2)
                if radius < 0:                             #Decide sag direction
                    return [z+radius+b,+surface.clearSemDia]
                else:
                    return [z+radius-b,+surface.clearSemDia]
    else:
        return [z,surface.clearSemDia]   

def plot_system(optObj, fig=[], ax=[]):
    '''
    plot_system accets either OpSysData or OpDesign
    '''   
    # Check optObj type
    if optObj.__class__.__name__=='OpSysData':
        optSystem = optObj
        apRadius  = 1.0
        apIndex   = -1
    else:
        if optObj.__class__.__name__=='OpDesign':
            optSystem = optObj.optSys
            apRadius  = optObj.aprRad
            apIndex   = optObj.aprInd
        else:
            raise TypeError ('plot_system accets either OpSysData or OpDesign')
    
    #Check figure and axis instance
    assert fig.__class__.__name__=='Figure','Invalid figure [fig] instance'
    assert ax.__class__.__name__ =='Axes','Invalid axes [ax] instance'
    
    
    #fig, ax = plt.subplots()  
    
    #number of surfaces
    surf_len = len(optSystem.surfaceData)
    
    #list the Z coordinates
    z0=[]
    z0.append(0)
    for idx, surface in enumerate(optSystem.surfaceData):
        if idx<(surf_len-1):
            z0.append(z0[-1] + surface.thickness)
            
    # create arc patches and lines 
    surfPatch = []
    lines2D   = []
    arrowPatch= []
    
    # Optical axis line
    lines2D.append(matplotlib.lines.Line2D((z0[0],z0[-1]),(0,0)
                                           ,c='black',lw=1.0,ls='--'))
    
    for idx, surface in enumerate(optSystem.surfaceData):
        if idx == 0 or idx == (surf_len-1):
            lines2D.append(matplotlib.lines.Line2D((z0[idx],z0[idx])
                                                  ,(+surface.clearSemDia,-surface.clearSemDia)
                                                  ,c='black',lw=1.0,ls='-'))
            
        elif surface.__class__.__name__=="aspheric":
            sag, y = conic_profile(surface)
            lines2D.append(matplotlib.lines.Line2D(z0[idx]+sag, y
                                                  ,c='black',lw=1.0,ls='-'))
            
        elif surface.__class__.__name__ in ["standard","grin"]:
            if surface.curvature==0:
                lines2D.append(matplotlib.lines.Line2D((z0[idx],z0[idx])
                                                      ,(+surface.clearSemDia,-surface.clearSemDia)
                                                      ,c='black',lw=1.0,ls='-'))
            else:    
                radius = (1.0/surface.curvature) 
                zR = z0[idx] + radius 
                #radius = 1.0/optSystem.surfaceData[q][1] 
                diam = abs(2*radius)
                if abs(+surface.clearSemDia/radius) > 1:
                    theta = 90.0
                else:
                    theta = math.asin(abs(+surface.clearSemDia/radius))*(180/pi)
            
                if radius < 0:
                    angleRot = 0
                else:
                    angleRot = 180
                    
                surfPatch.append(matplotlib.patches.Arc((zR,0)
                                                        ,diam
                                                        ,diam
                                                        ,angle=angleRot
                                                        ,theta1=-theta
                                                        ,theta2=+theta
                                                        ,color='black',lw=1.0,ls='-'))
    
        elif surface.__class__.__name__=="paraxial":
            arrowPatch.append(matplotlib.patches.FancyArrowPatch((z0[idx], +surface.clearSemDia) 
                                                                 ,(z0[idx], -surface.clearSemDia) 
                                                                 ,arrowstyle='<->' 
                                                                 ,mutation_scale=20 
                                                                 ,color='black',lw=1.0,ls='-'))    
        
        if surface.material!=1.0 and idx < (surf_len-1):
            [x0,y0]=mechanical_SemDia(z0[idx],surface) 
            [x1,y1]=mechanical_SemDia(z0[idx+1],optSystem.surfaceData[idx+1]) 
            #print(surface.material!=1.0,surface.material,[x0,y0],[x1,y1])
            if y0>y1:
                lines2D.append(matplotlib.lines.Line2D((+x0,+x1,+x1)
                                                      ,(+y0,+y0,+y1)
                                                      ,c='black',lw=1.0,ls='-'))
                
                lines2D.append(matplotlib.lines.Line2D((+x0,+x1,+x1)
                                                      ,(-y0,-y0,-y1)
                                                      ,c='black',lw=1.0,ls='-')) 
            else:
                lines2D.append(matplotlib.lines.Line2D((+x0,+x0,+x1)
                                                      ,(+y0,+y1,+y1)
                                                      ,c='black',lw=1.0,ls='-'))
                
                lines2D.append(matplotlib.lines.Line2D((+x0,+x0,+x1)
                                                      ,(-y0,-y1,-y1)
                                                      ,c='black',lw=1.0,ls='-'))    
            
            
    
    # Plot aperture stop
    HIGH=1.5
    if apIndex != -1:
        # The aperture is draw on the curvature of the surface and not simply on the reference plane
        lines2D.append(matplotlib.lines.Line2D((z0[apIndex],z0[apIndex]),(apRadius,apRadius*HIGH)
                                               ,c='black',lw=2.0,ls='-'))
        lines2D.append(matplotlib.lines.Line2D((z0[apIndex],z0[apIndex]),(-apRadius,-apRadius*HIGH)
                                               ,c='black',lw=2.0,ls='-'))
        """
        apX=[]
        if optSystem.surfaceData[apIndex].curvature == 0:     #Check curvature different from 0
                apX.append(z0[apIndex])
        else:
            radius = 1/optSystem.surfaceData[apIndex].curvature
            #r**2=apRadius**2+b**2, zSag = (-)r+b or [+]r-b
            b = math.sqrt(radius**2-apRadius**2)
            if radius < 0:                             #Decide sag direction
                apX.append(z0[apIndex]+radius+b)
            else:
                apX.append(z0[apIndex]+radius-b)
        
        
        lines2D.append(matplotlib.lines.Line2D((apX[0],apX[0]),(+apRadius,+apRadius*HIGH)
                                               ,c='black',lw=2.0,ls='-'))
        lines2D.append(matplotlib.lines.Line2D((apX[0],apX[0]),(-apRadius,-apRadius*HIGH)
                                               ,c='black',lw=2.0,ls='-'))
        """ 
    
    #Append arcs and lines to the figigure (fig) and axes (ax)
    for q in surfPatch:
        ax.add_patch(q)
    #fig, ax = plt.subplots()    
    for w in lines2D:
        ax.add_line(w)
    for e in arrowPatch:
         ax.add_patch(e)
    #plt.show()
    
    #Plot limits
    xlim =[z0[0]-1,z0[-1]+1]
    #yPoints=[q[1] for q in yP]
    yPoints=[q.clearSemDia for q in optSystem.surfaceData]
    maxY = max(yPoints)+1
    ylim =[-maxY,+maxY]
    
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    
    return fig,ax

def plot_rayTrace(rayTrace, optObj=None, fig=[], ax=[], color='b'):
    #Check instances
    assert rayTrace.__class__.__name__=='ndarray','Invalid rayTrace' 
    assert fig.__class__.__name__=='Figure'      ,'Invalid figure [fig] instance'
    assert ax.__class__.__name__ =='Axes' ,'Invalid axes [ax] instance'
    #number of surfaces
    dim = rayTrace.shape
    lines2D  = []
    
    for q in range(dim[0]):
        #list the Z coordinates
        z0=[]
        for w in range(dim[2]):
            if w == 0:
                z0.append(0)
            else:
                z0.append(z0[w-1] + rayTrace[q][Prop.d][w-1])
    
        for w in range(1,dim[2]):
            if rayTrace[q][Prop.surfType][w-1]==3:

                # Check optObj type
                if optObj.__class__.__name__=='OpSysData':
                    optSystem = optObj
                else:
                    if optObj.__class__.__name__=='OpDesign':
                        optSystem = optObj.optSys
                    else:
                        raise TypeError ('Grin trace requires either OpSysData or OpDesign data')
                
                surfaceData = optSystem.surfaceData    
                xGrin,yGrin,zGrin = grinTrace (surfaceData,rayTrace,q,w)
                
                lines2D.append(matplotlib.lines.Line2D(zGrin - min(zGrin) + z0[w-1]+ rayTrace[q][Prop.Z][w-1],
                                                       yGrin
                                                       ,color='r'))
            else:
                lines2D.append(matplotlib.lines.Line2D((z0[w-1]+ rayTrace[q][Prop.Z][w-1]
                                                        ,z0[w]  + rayTrace[q][Prop.Z][w])
                                                       ,(rayTrace[q][Prop.Y][w-1],rayTrace[q][Prop.Y][w])
                                                       ,color=color))    
    
    for w in lines2D:
        ax.add_line(w)
    
    #Check Plot limits
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    newXlim = [min(z0),max(z0)]
    newYlim = [rayTrace[:,Prop.Y,:].min(),rayTrace[:,Prop.Y,:].max()]
    
    if newXlim[0] < xlim[0]: xlim = [newXlim[0]-1,   xlim[1]  ]
    if newXlim[1] > xlim[1]: xlim = [   xlim[0]  ,newXlim[1]+1]
    if newYlim[0] < ylim[0]: ylim = [newYlim[0]-1,   ylim[1]  ]
    if newYlim[1] > ylim[1]: ylim = [   ylim[0]  ,newYlim[1]+1]

    ax.set_xlim(xlim)
    ax.set_ylim(ylim)    
    
    return fig,ax
   