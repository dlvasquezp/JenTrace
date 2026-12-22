# -*- coding: utf-8 -*-
"""
Created on Sun Nov 22 2026
@author: David Vasquez
Function: 
Optical Glass information took from:
    SCHOTT: Optical Glass - Datasheets - May 2019
    OHARA:  Glaskatalog_komplett - Version_19_Okt_2018
"""
try: import JenTrace
except ModuleNotFoundError: 
    import os, sys
    sys.path.insert(0,os.path.dirname(os.getcwd()))

import math
#import numpy
#Dictionary with Sellmeier Constants for Dispersion Formula

DISP_MODELS = {
    "GTLINEU": {
        "minWvln": 0.30,
        "maxWvln": 2.20,
        "refWvln": 0.67,
        "K": [
            [0.7989765, -1.6362388, 1.1367279, -0.2761276],   # K1x
            [0, 0, 0, 0],   # K2x
            [0, 0, 0, 0],   # K3x
        ],
        "L": [
            [0.0471047, 0.2227973, -0.1407245, -0.0168879],        # L1x
            [0, 0, 0, 0],        # L2x
            [0, 0, 0, 0],        # L3x
        ],
    },
    "GSF": {
        "minWvln": 0.38,
        "maxWvln": 2.20,
        "refWvln": 0.58756,
        "K": [
            [-0.0683636, -0.0323639, -0.0286748, -0.0169163, 0.00256909, 0.0174719],   # K1x
            [-0.00109783, 0.0334663, 0.0388098, 0.0370413, 0.017429, -0.0405421],   # K2x
            [0.931075, -0.0306245, -0.0392756, -0.0423487, -0.0256629, 0.0437821],   # K3x
        ],
        "L": [
            [0.00498103, 0.000410271, 2.44E-05],        # L1x
            [0.082168, 0.0343531, -0.0337717],        # L2x
            [110, 0.000285988, 0.000362547],        # L3x
        ],
    },
}


def gradient5_radial (n0, n2, n4, wvln, dispModel="GTLINEU"):
    
    dispMat = DISP_MODELS[dispModel]
    refWvln = dispMat['refWvln']
    if refWvln == wvln:
        def n_grin(r):
            nRef = n0 + (n2*(r**2)) + (n4*(r**4))
            return nRef
        
        def n_grin_dr(r):
            nRef_dr = (2*n2*r) + (4*n4*(r**3))
            return nRef_dr
    else:
        def n_grin(r):
            nRef = n0 + (n2*(r**2)) + (n4*(r**4))
            
            Ki = []
            for q in range(3):
                Ktemp=0
                for w in range(len(dispMat["K"][q])):
                    Ktemp += (dispMat["K"][q][w]*(nRef**q))    
                Ki.append(Ktemp)
                
            Li = []
            for q in range(3):
                Ltemp=0
                for w in range(len(dispMat["L"][q])):
                    Ltemp += (dispMat["L"][q][w]*(nRef**q))    
                Li.append(Ltemp)
                
            nRef_cor = math.sqrt( nRef**2 
                                 + (Ki[0]*(wvln**2 - refWvln**2)/(wvln**2 - Li[0])) 
                                 + (Ki[1]*(wvln**2 - refWvln**2)/(wvln**2 - Li[1]))
                                 + (Ki[2]*(wvln**2 - refWvln**2)/(wvln**2 - Li[2]))
                                  )
            
            return nRef_cor
        
        def n_grin_dr(r):
            nRef    = n0 + (n2*(r**2)) + (n4*(r**4))
            nRef_dr = (2*n2*r) + (4*n4*(r**3))
            
            Ki = []
            for q in range(3):
                Ktemp=0
                for w in range(len(dispMat["K"][q])):
                    Ktemp += (dispMat["K"][q][w]*(nRef**q))    
                Ki.append(Ktemp)
                
            Li = []
            for q in range(3):
                Ltemp=0
                for w in range(len(dispMat["L"][q])):
                    Ltemp += (dispMat["L"][q][w]*(nRef**q))    
                Li.append(Ltemp)
                
            Ki_dr = []
            for q in range(3):
                Ktemp=0
                for w in range(1,len(dispMat["K"][q])):
                    Ktemp += (dispMat["K"][q][w]*(q*(nRef**(q-1))*nRef_dr))    
                Ki_dr.append(Ktemp)
                
            Li_dr = []
            for q in range(3):
                Ltemp=0
                for w in range(1,len(dispMat["L"][q])):
                    Ltemp += (dispMat["L"][q][w]*(q*(nRef**(q-1))*nRef_dr))    
                Li_dr.append(Ltemp)
                
            nRef_cor_dr = ( (1/(2*n_grin(r)))*
                            ( (2*nRef*nRef_dr)
                                  + ((wvln**2 - refWvln**2)*
                                     (
                                         + ((Ki_dr[0]*(wvln**2 - Li[0]) - Ki[0]*Li_dr[0])/((wvln**2 - Li[0])**2))
                                         + ((Ki_dr[1]*(wvln**2 - Li[1]) - Ki[1]*Li_dr[1])/((wvln**2 - Li[1])**2))
                                         + ((Ki_dr[2]*(wvln**2 - Li[2]) - Ki[2]*Li_dr[2])/((wvln**2 - Li[2])**2))
                                     )
                                    )
                             )
                
                          )
            
            return nRef_cor_dr
        
    return n_grin, n_grin_dr

if __name__ == '__main__':
    import numpy as np
    import matplotlib.pyplot as plt
    #coef= sellmeierDispForm (OPT_GLASS['N-SF5'],1060.0)
    print('0')
    n_grin0, n_grin_dr0 = gradient5_radial (1.52392, -1.53691E-2, 1.2562E-4, 0.67, dispModel="GTLINEU")
     
    print(n_grin0(0),n_grin_dr0(0))
    print(n_grin0(0.5),n_grin_dr0(0.5))
    
    n_grin1, n_grin_dr1 = gradient5_radial (1.52392, -1.53691E-2, 1.2562E-4, 0.30, dispModel="GTLINEU")
    print(n_grin1(0),n_grin_dr1(0))
    print(n_grin1(0.5),n_grin_dr1(0.5))
    
    r    = np.linspace(0,1) 
    
    n0    = [n_grin0(q)    for q in r]
    n_dr0 = [n_grin_dr0(q) for q in r]
    
    n1    = [n_grin1(q)    for q in r]
    n_dr1 = [n_grin_dr1(q) for q in r]
    
    plt.figure()
    plt.plot(r,n0)
    plt.plot(r,n1)
    plt.show()
    
    plt.figure()
    plt.plot(r,n_dr0,'b')
    plt.plot(r,n_dr1,'r')
    plt.show()
    
    