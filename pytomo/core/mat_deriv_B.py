#!/usr/bin/env python
# -*- coding: utf-8 -*-
import numpy as np
#from matplotlib.pyplot import *
from pytomo.utils.logger import debug
from pytomo.utils.math import sigmoid
from pytomo.utils.signal import blur_image
from scipy.sparse import spdiags, eye
import time
from pytomo.core.annulus import get_rho_field_mat, get_rho_pol_field_mat, get_bd_mat

class coord():
    pass



def mat_deriv_B(Tok, tvec, regularization,reg_params, nx=None, ny=None):
    """Build derivative matrices for the selected regularization.

    Use the magnetic field over tvec to determine smoothing directions. Grid
    sizes default to the tokamak settings.
    """


    if nx is None or ny is  None:
        nx = Tok.nx
        ny = Tok.ny

    coord = get_coord(Tok, nx, ny)
    
    
    
    time.time()
    


    npix = coord.npix
    
    diam = eye(npix,npix,    format='csc')     # diagonal
    diar = eye(npix,npix, ny,format='csc')# to reference right nearest neighbors
    dial = eye(npix,npix,-ny,format='csc')# reference left nearest neighbors
    diao = eye(npix,npix,  1,format='csc')# reference upper nearest neighbors
    diau = eye(npix,npix, -1,format='csc') # reference lower nearest neighbors

   
    diag_mat = diam, diar, dial, diao, diau
    
    Bmat = None
    reg_params.get('danis',4)
    

    if regularization in ('mfi_aniso', 'mdiff_aniso', 'mngr_aniso'):
        try:
    
            time.time()
            debug('This is MFR Anisotropic. Set smoothing along the flux surfaces...')

            rhop,magx, magy = Tok.mag_equilibrium(tvec, return_mean = True)
      

            magx = np.squeeze(magx)   #take mean field during tvec and omitted the center of field [:,0]
            magy = np.squeeze(magy)
  
            atan2 = calculate_theta_angle(Tok, np.mean(tvec), magx, magy, coord,extrapolate=1.2)
            rho = get_rho_field_mat(Tok, np.mean(tvec),extrapolate = 1.2)

            
            # pedestal-aware: weaker radial (perpendicular) smoothing across the pedestal
            w_per = pedestal_weight(rho, reg_params.get('pedestal', 0), reg_params.get('pedestal_factor', 0.03))
            Bper1, Bpar1 = generate_aniso_matrix(coord, atan2,rho, w_per, 1, weight_par=1)
            Bper2, Bpar2 = generate_aniso_matrix(coord, atan2,rho, w_per, 2, weight_par=1)
            Bmat = [Bper1,Bpar1,Bper2,Bpar2]
          
            # correction of boundary conditions => zero derivation on borders !! + ensure positive definitness
            for i in range(4):
                Bmat[i] = Bmat[i] - spdiags(Bmat[i].sum(axis=1).T, 0, npix, npix)
                ind = np.array(abs(Bmat[i]).sum(axis=1).T == 0)
                corr = spdiags(ind,0,npix, npix)
                Bmat[i] = Bmat[i] + corr
                
      
        except Exception as e:
            print('Anisotropic smoothing unavailable - Error: ' + str(e))
            raise

    if regularization in ('mfi_iso', 'mdiff_iso', 'mngr_iso'):
        # find B for the rectangular mesh (normal smoothing)
        W = 1
        debug('This is MFR Classics (rectangular smoothing).')
        Bmat = rect_smoothing(Tok, coord, diam,diar, diao ,W)

    if regularization == 'max_entropy':
        debug('This is tikhonov Classics  (no smoothing)')
        Bmat = [eye(npix, npix)]
        
    if regularization == 'imgesson':

        rhop,magx, magy = Tok.mag_equilibrium(tvec, return_mean = True,surf_slice=slice(-1,None),rho=1)

        # the method is formulated in the normalized poloidal flux Psi = rho**2, and locates
        # the private flux region as rho < 1 outside the separatrix: it needs rho_pol with the
        # private flux region left below 1, not the radial coordinate of the reconstruction
        rho = get_rho_pol_field_mat(Tok, np.mean(tvec))
        BdMat = get_bd_mat(Tok, boundary=np.squeeze(np.c_[magx, magy]))

        BdMat = blur_image(BdMat.reshape(Tok.ny, Tok.nx,order='F'),Tok.nx/50.)
        BdMat = BdMat.flatten('F')

        Bmat = generate_aniso_imgesson(coord, rho, BdMat, **reg_params)
        

    
    return Bmat, diag_mat



def rect_smoothing(Tok, coord, diam,diar, diao,W ):
    Bx =-diam+diar
    By =-diam+diao
    By /= coord.dx/coord.dy                      #to get the same size for different resolutions

    By = By*W
    Bx = Bx*W
    Bx = Bx - spdiags(Bx.sum(axis=1).T, 0, coord.npix, coord.npix)

    #correction of boundary conditions => zero derivation on borders !!
    return [Bx, By]






def get_coord(Tok, nx = None, ny = None):
    if nx is None: nx = Tok.nx
    if ny is None: ny = Tok.ny

    coord.nx = nx
    coord.ny = ny
    coord.npix =  nx*ny
    coord.dx = (Tok.xmax-Tok.xmin)/np.double(nx)
    coord.dy = (Tok.ymax-Tok.ymin)/np.double(ny)

    xgridc = np.linspace(Tok.xmin,Tok.xmax,nx+1)
    coord.xgrid = (xgridc[1:]+xgridc[:-1])/2
    ygridc = np.linspace(Tok.ymin,Tok.ymax,ny+1)
    coord.ygrid = (ygridc[1:]+ygridc[:-1])/2
    
    
    return coord



def calculate_theta_angle(Tok,time, magx, magy, coord, extrapolate = 10):
    """
    Intepolate/extrapolate data on x,y grid. The result is arctan in all points of the grid.
    Last magnetic line is used for extrapolation => smoothing with boundary.
    """

    
    bdx,bdy = Tok.get_boundary(np.size(magy,0),time=time).T

     #used to extrapolated boundary for smoothing with boundary
    magx_out = (bdx[::-1]-np.mean(bdx))*extrapolate+np.mean(bdx)
    magy_out = (bdy[::-1]-np.mean(bdy))*extrapolate+np.mean(bdy)
    
    magy = np.c_[magy, magy_out]
    magx = np.c_[magx, magx_out]

    xt   = np.zeros_like(magx)
    yt   = np.zeros_like(magx)
    cos1 = np.zeros_like(magx)
    sin1 = np.zeros_like(magx)

    dx =  np.diff(magx,axis=0)   #last point in boundary must be the same as the first
    dy =  np.diff(magy,axis=0)
    
     #positions at the place of the derivative: 
    xt[1:]= magx[:-1]+dx/2+coord.dx*.2 #BUG artificial correction of the observed subpixel error
    yt[1:]= magy[:-1]+dy/2-coord.dy*.2

    cos1[1:] = dx/(np.hypot(dx,dy)+1e-10)
    sin1[1:] = dy/(np.hypot(dx,dy)+1e-10)

    from scipy.interpolate import LinearNDInterpolator

    X = np.r_[xt[1:,1:].ravel(),xt[1,0]]
    Y = np.r_[yt[1:,1:].ravel(),yt[1,0]]
    Z = np.r_[cos1[1:,1:].ravel(),cos1[1,0]]

    # A faster path over matplotlib's `delaunay` used to sit here; that module was removed
    # from matplotlib in 1.3, so only this branch has ever run.
    xi,yi = np.meshgrid(coord.xgrid,coord.ygrid)  #centers of pixels
    Linterp = LinearNDInterpolator(np.c_[X.ravel(),Y.ravel()], Z.ravel())
    cos_grid = Linterp(np.c_[xi.ravel(),yi.ravel()]).reshape(coord.ny,coord.nx)
    Z = np.r_[sin1[1:,1:].ravel(),sin1[1,0]]
    Linterp.values[:,0] = Z.ravel()  #trick saves some computing time
    sin_grid = Linterp(np.c_[xi.ravel(),yi.ravel()]).reshape(coord.ny,coord.nx)

    atan2 = np.array(np.arctan2(coord.dx*sin_grid,coord.dy*cos_grid))
    return atan2




def pedestal_weight(rho, pedestal, factor=0.03, width=0.02, separatrix=1.02):
    """Factor for the radial smoothing: 1 in the core, `factor` between the pedestal
    top `pedestal` and the separatrix (smooth tanh steps), 1 again in the SOL.
    Lets the reconstruction follow a steep edge gradient. `pedestal` <= 0: no change."""
    if not pedestal or pedestal <= 0:
        return np.ones_like(rho)
    inside = 0.5 * (1 + np.tanh((rho - pedestal) / width)) * 0.5 * (1 - np.tanh((rho - separatrix) / 0.01))
    return 1 - (1 - factor) * inside


def generate_aniso_matrix(coord, atan2,rho,weight, derivation, weight_par=None):
    """Build anisotropic derivative matrices from local magnetic-field angles.

    weight scales smoothing and weight_par can override it in the parallel direction.
    """

    ny = coord.ny
    npix = coord.npix

    atan2 = atan2.ravel(order='F')
    rho = rho.ravel(order='F')/np.amax(rho)

    n_diag = 9
    Bper_tmp = np.zeros((n_diag,npix))
    Bpar_tmp = np.zeros((n_diag,npix))

    
    ind = np.isfinite(atan2)
    atan2 = atan2[ind]
    N_ind = len(atan2)



    
    for k in [0,1] :
        #decomposition of direction parallel and oblique
        direction =  np.int_(np.mod(np.floor(atan2 / (np.pi/4)+ k) , 8 ))
        dir = np.array((-1,2,3,4,1,-2,-3,-4),dtype=int)  #=> (-1,2,3,4,1,-2,-3,-4) is equal (-1, ny-1, ny, ny+1, 1, -ny+1, -ny, -ny-1) is compressed form
        next = np.squeeze(dir[direction])

        Arelativ = abs(np.pi/4 - np.mod(atan2+np.pi/4,np.pi/2))       #saw function, MAIN MAGIC

        if derivation in (1,2): #for second derivation use /2 instead of /sqrt(2)
            norm = np.sqrt(2)
        elif derivation == 3:
            norm  = 2
        else:
            print("bad regularization number, choose 2 or 4")
            exit()
            
            
        k1 = np.sin(2*Arelativ)/norm# obligue direction 
        k2 = np.cos(2*Arelativ)        # direction paralel with axes

        a = np.zeros(N_ind)

        ind_mod2 = np.bool_(np.mod(direction,2))
        a[ind_mod2] = k1[ind_mod2]
        a[~ind_mod2] = k2[~ind_mod2]

        if derivation == 1:
            Bper_tmp[n_diag//2+next,ind] = a
        if derivation == 2:
            Bper_tmp[n_diag//2-next,ind] = a             #allow second derivation
        if derivation == 3:
            Bper_tmp[n_diag//2+next,ind] = a
            Bper_tmp[n_diag//2-next,ind] = a             #allow second derivation



    ind = np.arange(8)
    pt1 = dir[ind%8]; pt2 = dir[(ind+2)%8]
    Bpar_tmp[n_diag//2+ pt2[ind]] = Bper_tmp[n_diag//2+ pt1[ind]]     #rotate directions by 90°

    #reduce paraell smoothing proportionaly to the circumference of the fluxsurface
    # by applying artificial weighting (for example for the divertor)

    Bpar_tmp/= np.sum((Bpar_tmp), 0)+1e-6
    Bper_tmp/= np.sum((Bper_tmp), 0)+1e-6

    min_smooth = .2
    weight = np.ravel(weight, order='F') if np.ndim(weight) else weight
    weight_par = weight if weight_par is None else (np.ravel(weight_par, order='F') if np.ndim(weight_par) else weight_par)
    Bper_tmp*= ((rho+min_smooth)*weight)
    Bpar_tmp*= ((rho+min_smooth)*weight_par)
    
    
    Bper_tmp[n_diag//2] = -Bper_tmp.sum(0) 
    Bpar_tmp[n_diag//2] = -Bpar_tmp.sum(0) 

    Bpar = spdiags(Bpar_tmp, (ny+1, ny, ny-1, 1,0,-1, -ny+1, -ny, -ny-1), npix, npix,format='csc').T
    Bper = spdiags(Bper_tmp, (ny+1, ny, ny-1, 1,0,-1, -ny+1, -ny, -ny-1), npix, npix,format='csc').T



    return Bper, Bpar





def generate_aniso_imgesson(coord, rho, BdMat,  danis, in_out_frac = 1, pfx_weight = 4, sol_weight = 2, far_sol_psin = 1.05,
                            pedestal=0, pedestal_factor=0.03):
    
    #use matrix from Imgesson's mathematic paper

    Psi = rho**2
    Dparin  = np.sqrt(danis)*sigmoid( in_out_frac)*10
    Dparout = np.sqrt(danis)*sigmoid(-in_out_frac)*2
    Dperpin = 1/np.sqrt(danis)*sigmoid( in_out_frac)*10
    Dperpout= 1/np.sqrt(danis)*sigmoid(-in_out_frac)

    nx = coord.nx       # number of horisontal pixels
    ny = coord.ny       # number of vertical pixels
    npix  = coord.npix
    deltax= coord.dx
    deltay= coord.dy
    xmesh = coord.xgrid
    ymesh = coord.ygrid

    #---finding the inidces of edges, corners, borders---

    # indices of edges
    i_top=slice(ny-1,npix,ny)                #or equivalently: i_top=[i_al,i_ba,i_ar]
    i_right=slice((nx-1)*ny,npix)        #or equivalently: i_right=[i_ur,i_br,i_ar]
    i_bottom=slice(0,(nx-1)*ny+1,ny)
    i_left=slice(0,ny)

    i_left_in=slice(ny, 2*ny)
    i_right_in=slice((nx-2)*ny,(nx-1)*ny)
    i_top_in=slice(ny-2,nx*ny-1,ny)                #or equivalently: i_top=[i_al,i_ba,i_ar]
    i_bottom_in=slice( 1,(nx-1)*ny+2,ny)

    #---finding the inidces of edges, corners, borders---
    

    #---diagonal and side diagonal matrices to construct differential operators---

    
    #weight pushing emissivity in far sol (Psi > 1.3) to zero

    #---creating differential operators---
    eye(npix,format='csr')
    

    
    
    Dx = np.zeros((3,npix))
    Dx[0] =-1/2.
    Dx[2] = 1/2.  #central derivative => /2 factor
    #calculating the gradients at the edges
    Dx[1,i_right] = -1
    Dx[0,i_right_in] = 1
    Dx[1,i_left]  = -1
    Dx[2,i_left_in]  = 1
    Dx/= deltax
    Dx = spdiags( Dx, (-ny,  0, ny), npix, npix,format='csr')



    #calculating the gradients inside the area (in this step the gradients at the edges are bad)
    Dy = np.zeros((3,npix))
    Dy[0] =  -1/2.
    Dy[2] = 1/2.  #central derivative => /2 factor
    #calculating the gradients at the edges
    Dy[1,i_top] = 1
    Dy[0,i_top_in] = -1
    Dy[1,i_bottom]  = -1
    Dy[2,i_bottom_in]  = 1
    Dy[0,i_top]  = 0
    Dy[2,i_bottom]  = 0
    Dy/= deltay
    Dy = spdiags( Dy, (-1,  0, 1), npix, npix,format='csr')
   
    Dxx = np.zeros((3,npix))
    Dxx[0] =  1
    Dxx[1] = -2
    Dxx[2] =  1  #central derivative => /2 factor
    #calculating the gradients at the edges
    Dxx[1,i_left] = -1
    Dxx[1,i_right] = -1
    Dxx/=  deltax**2
    Dxx = spdiags( Dxx, (-ny,0, ny), npix, npix,format='csr')


    ##inside
    Dyy = np.zeros((3,npix))
    Dyy[0] =  1
    Dyy[1] = -2
    Dyy[2] =  1  #central derivative => /2 factor
    #calculating the gradients at the edges
    Dyy[1,i_top] = -1
    Dyy[1,i_bottom] = -1
    Dyy[0,i_top] = 0
    Dyy[2,i_bottom] = 0
    Dyy/=  deltay**2
    Dyy = spdiags( Dyy, (-1,0, 1), npix, npix,format='csr')
   
    
    Dxy = Dy*Dx

    


    #---producing the diffusion matrix---
    xmeshgrid,ymeshgrid = np.meshgrid(xmesh,ymesh)
    
    # we can define diffusion coefficient different for different parts of the plasma 
    # the original method caused to strong smoothing in the core 
    Dpar  = (Psi.flatten('F')**2+1e-1)*Dparin*(1-BdMat)  +Dparout *(BdMat)
    Dperp = (Psi.flatten('F')**2+1e-1)*Dperpin*(1-BdMat) +Dperpout*(BdMat)
    Dperp *= pedestal_weight(rho.flatten('F'), pedestal, pedestal_factor)   # pedestal-aware

    #---producing the diffusion matrix---



    #---creating c coeffitients---

  
    DyM, DxM = np.gradient(Psi, deltay,deltax)
    

    #NOTE it is faster then applying these derivation operators 
    DyyM = np.diff(Psi,2,0)/deltay**2
    DyyM = np.vstack((DyyM[0]/2, DyyM, DyyM[-1]))
    DxxM = np.diff(Psi,2,1)/deltax**2
    DxxM = np.hstack((DxxM[:,(0,)], DxxM, DxxM[:,(-1,)]))
    DxyM = np.gradient(DyM,deltay,deltax)[1]
    
    #WARNING due to linear interpolation can be the second order differences quite noisy!

    DxxM = DxxM.flatten(order='F')
    DyyM = DyyM.flatten(order='F')
    DxyM = DxyM.flatten(order='F')
    DyM  = DyM.flatten(order='F')
    DxM  = DxM.flatten(order='F')
    

    
    gradRho=DxM**2+DyM**2
    
    gradRho[gradRho == 0] = 1e-6

    cxx=(Dperp*DxM**2+Dpar*DyM**2)/gradRho
    cyy=(Dperp*DyM**2+Dpar*DxM**2)/gradRho
    cxy=(Dperp-Dpar)*(DxM*DyM)/gradRho
    
    #NOTE it is faster then applying these derivation operators 
    dyDperp,dxDperp = np.gradient(Dperp.reshape(ny,nx,order='F'),deltay,deltax)
    dyDpar,  dxDpar = np.gradient( Dpar.reshape(ny,nx,order='F'),deltay,deltax)
    dyDperp = dyDperp.flatten(order='F')
    dxDperp = dxDperp.flatten(order='F')
    dyDpar  =  dyDpar.flatten(order='F')
    dxDpar  =  dxDpar.flatten(order='F')


    dDtermcx=DxM**2*dxDperp+DyM**2*dxDpar+DxM*DyM*(dyDperp-dyDpar)
    dDtermcy=DyM**2*dyDperp+DxM**2*dyDpar+DxM*DyM*(dxDperp-dxDpar)
    
    dlongtermcx=-2*((Dperp*DxM**2+Dpar*DyM**2)*(DxM*DxxM+DyM*DxyM)+
            (Dperp-Dpar)*(DxM*DyM)*(DxM*DxyM+DyM*DyyM))/gradRho

    dlongtermcy=-2*((Dperp*DyM**2+Dpar*DxM**2)*(DxM*DxyM+DyM*DyyM)+
            (Dperp-Dpar)*(DxM*DyM)*(DxM*DxxM+DyM*DxyM))/gradRho


    toroidaltermcx=cxx*gradRho/xmeshgrid.flatten(order='F')
    toroidaltermcy=cxy*gradRho/xmeshgrid.flatten(order='F')

    cx= ( 2*Dperp*DxxM*DxM+2*Dpar*DxyM*DyM+(Dperp-Dpar)*(DxyM*DyM+DyyM*DxM)+
            dDtermcx+dlongtermcx+toroidaltermcx)/gradRho
    
    cy= ( 2*Dperp*DyyM*DyM+2*Dpar*DxyM*DxM+(Dperp-Dpar)*(DxyM*DxM+DxxM*DyM)+
            dDtermcy+dlongtermcy+toroidaltermcy)/gradRho
    
    cx = spdiags(cx*deltax*deltay ,0,npix, npix)
    cy = spdiags(cy*deltax*deltay ,0,npix, npix)
    cxx= spdiags(cxx*deltax*deltay,0,npix, npix)
    cyy= spdiags(cyy*deltax*deltay,0,npix, npix)
    cxy= spdiags(cxy*deltax*deltay,0,npix, npix)
    
    #regularisation matrix
    B = cx*Dx+cy*Dy+cxx*Dxx+cyy*Dyy+2*cxy*Dxy 




    #supress radiation in in far SOL
    Wout = spdiags( 10**sol_weight *np.maximum(0, Psi.flatten('F')-1.05)**2, 0, npix, npix,format='csr')
    
    
    
    #supress emission from private flux area
    
    #first estimate PFX regions
    rho_lcfs = 0.999 #a bit less than one
    
    try:
        import matplotlib._contour as _contour
        gen = _contour.QuadContourGenerator(xmeshgrid,ymeshgrid, rho,np.bool_(rho*0), False, 0)
    except:
        from contourpy import contour_generator
        gen = contour_generator(xmeshgrid,ymeshgrid, rho)

    nlist = gen.create_contour(rho_lcfs)
    #output differes for variosu matplotlib versions
    if len(nlist) > 0 and isinstance(nlist[0], list):
        nlist = nlist[0]
        
    #find longest - it will be separatrix
    sep = []
    for c in nlist:
        if len(c) > len(sep):
            sep = c
    
    #find upper an lower Z limit for core plasma
    Z_up = sep[:,1].max()
    Z_low = sep[:,1].min()
    
    pfx_region = (rho < 1) &((ymesh > Z_up) | (ymesh < Z_low))[:,None]
    pfx = (1-rho.copy())**3
    pfx[~pfx_region] = 0
   
    Wpfx = spdiags( 10**pfx_weight*pfx.flatten('F'), 0, npix, npix,format='csr')

    return B,Wout+ Wpfx





def create_derivation_matrix(g, Bmat,BdMat, regularization, danis, Tok, compute_2nd_deriv = True ):
    """Build the regularization matrix from the current emissivity estimate.

    Weight derivative operators by the profile and selected regularization.
    Transform the matrix to the solver basis when required.
    """
 

    # prefere stability , robusness        
    g_tmp = np.mean(np.asarray(g),1)
    g_tmp = g_tmp if Tok.transform_index == 'none' else Tok.Transform * g_tmp
    
    npix = len(g_tmp)
    max_g = np.nanmax(abs(g_tmp))

    g_tmp /= max_g
    

    g_tmp[g_tmp < Tok.rgmin] = Tok.rgmin
    

    if Tok.boundary and Tok.transform_index == 'none':
        g_tmp[BdMat] = 1e-2



    g_tmp_inv = 1/g_tmp #**Tok.weight_power

    W=spdiags(g_tmp_inv,0, npix,npix,format='csr')

    if regularization in ('mfi_iso', 'mngr_iso'):
        H = Bmat[0].T*(W*Bmat[0]) +  Bmat[1].T*(W*Bmat[1])
        
    elif regularization in ('mfi_aniso', 'mngr_aniso'):
        H = sigmoid(-danis)*( Bmat[0].T*(W*Bmat[0]) + Bmat[2].T*(W*Bmat[2]))\
            +sigmoid(danis) *(Bmat[1].T*(W*Bmat[1]) +Bmat[3].T*(W*Bmat[3]))
        

    elif regularization == 'mdiff_iso':
        if compute_2nd_deriv:
            Bmat = [b.T*b for b in Bmat]
        H = Bmat[0].T*(W*Bmat[0]) +  Bmat[1].T*(W*Bmat[1])

    elif regularization == 'mdiff_aniso':
        if compute_2nd_deriv:
            Bmat = [b.T*b for b in Bmat]
        H = sigmoid(-danis)*( Bmat[0].T*(W*Bmat[0]) + Bmat[2].T*(W*Bmat[2]))\
            +sigmoid(danis) *(Bmat[1].T*(W*Bmat[1]) + Bmat[3].T*(W*Bmat[3]))

    elif regularization == 'max_entropy':
        H = Bmat[0]
        
    elif regularization == 'imgesson':  # anisotropic, Ingesson
        H = Bmat[0].T*(W*Bmat[0])+Bmat[1]
        
    else:
        raise ValueError('unknown regularization %r' % (regularization,))
    
    if regularization in ('mngr_iso', 'mngr_aniso'):  # squared
        H = H.T*H

    if Tok.beta!= 0 :  # press reconstruction to zero 
        H = H + Tok.beta* spdiags(np.ones(npix),0, npix,npix)* W.data.min()
        

    if Tok.transform_index == 'none':
        return H
    else:
        #slow!!
        return (Tok.Transform.T*(Tok.Transform.T * H).T).T
