#!/usr/bin/env python
# -*- coding: utf-8 -*-
import numpy as np
from pytomo import config
import time
from  scipy.interpolate import griddata as sc_interpolate
from scipy.ndimage import binary_dilation, binary_closing,binary_opening
import traceback

def get_bd_mat(tokamak, nx=None, ny=None, boundary=None,time=None, bbox=None):
    """
    Find pixels of the main grid inside and outside of boundary. 
    :param array boundary:  array of coordinates point on boundary.
    :param class tokamak: ``Class`` of  tokamak with all important data.
    :param double time: time when the boundary should be calculated
    :param int nx: horizontal pixel resolutin of the grid 
    :param int ny: vertical pixel resolutin of the grid 

     This submodule is used to identify area with no emissivity
     Boundary do not have to be convex 

    """

    if nx is None or ny is None:
        nx = tokamak.nx
        ny = tokamak.ny


    
    if boundary is None:
        bd_len = int(2*np.pi*np.sqrt(nx*nx))
        bd = tokamak.get_boundary( bd_len,time=time)
    else:
        bd = boundary
        bd_len = boundary.shape[0]
        
    if not bbox is None:
        xmin,xmax,ymin,ymax = bbox
    else:
        xmin = tokamak.xmin
        xmax = tokamak.xmax
        ymin = tokamak.ymin
        ymax = tokamak.ymax



 
    if not np.all(bd[0,:]==bd[-1,:]):   
        bd = np.r_[bd[(-1,),:],bd]

    BdMat = np.zeros((ny,nx),dtype=int)
    dx = (xmax-xmin)/float(nx)
    dy = (ymax-ymin)/float(ny)
    ygridc = np.linspace(ymin,ymax,ny)#+dy/2 


    # algorithm based on Jordan curve theorem 
    bd_left  = np.minimum(bd[:-1,0],bd[1:,0])
    bd_right = np.maximum(bd[:-1,0],bd[1:,0])
    bd_down  = np.minimum(bd[:-1,1],bd[1:,1])
    bd_up    = np.maximum(bd[:-1,1],bd[1:,1])
    x0, x1 = bd[:-1,0], bd[1:,0]
    y0s, y1s = bd[:-1,1], bd[1:,1]
    for iy in range(ny):
        y0 = ygridc[iy]
        # Half-open vertical intervals count each vertex once and exclude
        # horizontal segments. This also handles vertical edges without slopes.
        ind = (y0s > y0) != (y1s > y0)
        # Filter degenerate/non-finite edges before dividing. For a valid
        # crossing the endpoint heights must differ.
        ind &= np.isfinite(y0s) & np.isfinite(y1s) & np.isfinite(x0) & np.isfinite(x1)
        ind &= y1s != y0s
        denom = y1s[ind] - y0s[ind]
        x_cross = x0[ind] + (y0-y0s[ind]) * (x1[ind]-x0[ind]) / denom

        n_cross = np.maximum(0,np.around((x_cross-xmin)/dx))
        n_cross = n_cross[n_cross<nx]
        #main idea of Jordan curve theorem 
        n_cross,count = np.unique(np.int_(n_cross), return_counts=True) #if a single pixel is crossed more times
        BdMat[iy,n_cross]+= count

    #main idea of Jordan curve theorem 
    np.cumsum(BdMat, out=BdMat,axis=1)
    
    BdMat = BdMat%2==0

    #import matplotlib.pylab as plt
    #plt.title('anulus')
    #plt.imshow(BdMat, interpolation='nearest',aspect='equal',origin='lower',
           #extent=(xmin,xmax, ymin,ymax))
    #plt.plot(bd[:,0], bd[:,1],'w')
    #plt.xlim(xmin, xmax)
    #plt.ylim(ymin, ymax)
    #plt.show()
 

    return BdMat.ravel(order='F') 




def get_rho_pol_field_mat(tokamak, tvec, nx=None, ny=None):
    """sqrt of the normalized poloidal flux on the pixel centres, (ny, nx).

    Unlike `get_rho_field_mat` this is always rho_pol, never `tokamak.radial_coordinate`, and
    the private flux region keeps psin < 1 (it is not mirrored to psin > 1). Methods written in
    the poloidal flux itself need that: the imgesson regularization squares this field back to
    psin and finds the private flux region as the pixels with rho < 1 outside the separatrix.
    Legacy machines without a flux matrix fall back to the interpolated flux surfaces.
    """
    if not hasattr(tokamak, 'load_equilibrium'):
        return get_rho_field_mat(tokamak, tvec, nx, ny, extrapolate=np.inf)
    psin = tokamak.psin_grid(np.atleast_1d(tvec), nx, ny, return_mean=True, mirror_pfr=False)
    rho = np.sqrt(np.maximum(psin, 0)).astype(np.float32)
    rho[np.isnan(rho)] = np.nanmax(rho) if np.isfinite(rho).any() else 1.05
    return rho


def get_rho_field_mat(tokamak, tvec, nx=None, ny=None, extrapolate=0, boundary=None):
    """Radial coordinate (tokamak.radial_coordinate) on the pixel centres, (ny, nx) for a
    single time or (len(tvec), ny, nx).

    Computed directly from the poloidal flux; outside the separatrix rho > 1 (the private flux
    region is mirrored to rho > 1). With extrapolate == 0 values outside are capped at 1.05
    (the region outside the plasma is flat), otherwise rho continues outside. Unsupported legacy
    machines without a flux matrix use the old interpolation of flux surfaces.
    """
    if nx is None: nx = tokamak.nx
    if ny is None: ny = tokamak.ny

    #centers of the pixels
    xgridc = np.linspace(tokamak.xmin,tokamak.xmax,nx+1)
    xgridc = (xgridc[1:]+xgridc[:-1])/2
    ygridc = np.linspace(tokamak.ymin,tokamak.ymax,ny+1)
    ygridc = (ygridc[1:]+ygridc[:-1])/2

         
    if hasattr(tokamak, 'load_equilibrium'):
        from pytomo.core.equilibrium import from_rho_pol
        tvec = np.atleast_1d(tvec)
        psin = tokamak.psin_grid(tvec, nx, ny)
        rho_pol = np.sqrt(np.maximum(psin, 0))
        mapping = tokamak.equilibrium.mapping(tokamak.radial_coordinate, tvec.min(), tvec.max())
        rho = from_rho_pol(rho_pol, mapping).astype(np.float32)
        rho[np.isnan(rho)] = np.nanmax(rho) if np.isfinite(rho).any() else 1.05
        if not extrapolate:
            np.minimum(rho, 1.05, out=rho)
        return rho

    mag_rhop,fieldx, fieldy = tokamak.mag_equilibrium(tvec, return_mean = False)

    n_theta, n_fields,n_tvec = np.shape(fieldx)
    
        

    if extrapolate:
        #C = [0.99, 1, 1.01,1.02] if getboundary else extrapolate
        bdx,bdy = tokamak.get_boundary(n_theta, boundary,time=tvec.mean()).T  
        if extrapolate == np.inf:  #make sure that it will circumscribe whole grid
            min_dist = np.amin(np.hypot(bdx-np.mean(bdx),bdy-np.mean(bdy)))
            max_dist_x = max(abs(tokamak.xmax-np.mean(bdx)),abs(tokamak.xmin-np.mean(bdx)))
            max_dist_y = max(abs(tokamak.ymax-np.mean(bdy)),abs(tokamak.ymin-np.mean(bdy)))
            extrapolate = max(1,np.hypot(max_dist_x, max_dist_y)/min_dist)

         
        #used to extrapolated boundary for smoothing with boundary
        xch0 = np.single(np.outer(bdx-np.mean(bdx),extrapolate)+np.mean(bdx)) 
        ych0 = np.single(np.outer(bdy-np.mean(bdy),extrapolate)+np.mean(bdy))

        n_bor = len(xch0)

        fieldx = np.append(fieldx, np.tile(xch0[:,None], n_tvec),axis=1)
        fieldy = np.append(fieldy, np.tile(ych0[:,None], n_tvec),axis=1)
        mag_rhop = np.append(mag_rhop,extrapolate)
        n_fields+= np.size(extrapolate)

    num_mag = np.ones_like(fieldx,dtype=int)
    num_mag *= np.arange(n_fields)[:,None]
    mag_rhop = np.tile(mag_rhop,(n_theta,1))

    M = np.empty((n_tvec, ny, nx),dtype='single')
    Xgrid, Ygrid = np.meshgrid(xgridc, ygridc)
    NUM = np.hstack((mag_rhop[1:,1:].ravel(),mag_rhop[0,0]))
 
    for i in range(n_tvec):

        #remove central mag. surface because it is degenerated and 0 = 2*pi value
        X = np.hstack((fieldx[1:,1:,i].ravel(),fieldx[0,0,i]))
        Y = np.hstack((fieldy[1:,1:,i].ravel(),fieldy[0,0,i]))
   
        try:
            #it is working only for very carefuly prepared equilibrium, but it is much faster
            assert config.safe_interpolation, 'safe_interpolation'
            #this grid data is fast but often failures
            import delaunay  #originaly library from matplolib, but they have depricated it

            tri = delaunay.Triangulation(X,Y) #6.5ms 
            interp = tri.linear_interpolator(NUM)
            M[i] =  interp[ygridc[0]:ygridc[-1]:complex(0,ny),xgridc[0]:xgridc[-1]:complex(0,nx)]#5ms 
            
        except:
            M[i]= sc_interpolate(np.c_[X,Y],NUM,np.c_[Xgrid.ravel(),Ygrid.ravel()],fill_value=1.05).reshape(ny,nx)

    M[np.isnan(M)] = 1.0+extrapolate
 
    return np.squeeze( M)




