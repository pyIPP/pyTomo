    #!/usr/bin/env python
# -*- coding: utf-8 -*-
#from geom_mat_setting import loadgeometry

import numpy as np
from scipy import sparse
#from  matplotlib.pyplot import *
import gc, re,sys
import multiprocessing
from numpy import linalg
import time
from scipy.sparse import spdiags, eye
from scipy.sparse.linalg import spsolve
import os.path
from scipy.io import loadmat, savemat
from pytomo import config
from copy import deepcopy
from scipy.signal import convolve, fftconvolve, medfilt2d, convolve2d,fftconvolve
from scipy.optimize import minimize
from pytomo.core.annulus import get_bd_mat
from scipy.linalg import solve_triangular, sqrtm

from scipy.interpolate import RectBivariateSpline

def prepare_inputs(Tok, data, error_all, dets, tvec, Tmat, normData, G0, reg_params,boundary,regularization):
    
    """
     This algorithm identify boundaries and create virtual sensors on boundary,
     prepare matrices of derivation, rescale and renormalize all its (Tmat, data, error)


    :param class Tok: ``Class`` of  tokamak with all important data.
    :var double boundary:    If non-zero allow smoothing with boundary => The reconstruction 
            will be zero on the boundary,  Set the pressure forcing reconstruction to be zero on boundary. Precision of the virtual senzors (boundary) is min(sigma)/X.
    :param int regularization: Apriory smoothing used for minimalization
    :var int noemiss:  Array nonzero outside of tokamak
    :var dict reg_params:  dictionary with regularisation parameters
    :param object progress: link to QObject that move with the progressbar, do not work with multiprocessing
    :var spmatrix diam,diar,dial,diao,diau: Sparse matrices of derivation (elementar directions)


    :var spmatrix Err:  Square root of variation matrix
    :var spmatrix fs:   Normalised data
    :var spmatrix Ts:   Normalised geometry matrix

    :var spmatrix H:    Final version of derivation matrix
    :var list Bmat:     List of smoothing matrices



    """


    tsteps = len(tvec)

    nx = Tok.nx
    ny = Tok.ny
    #SCALING !!! :
    normTmat = Tok.normTmat

    Tmat = deepcopy(Tmat)
    Tmat.data/=normTmat
    
 
    #remove elements of the projection matrix out of the boundary
    from pytomo.core.geom_mat_setting import prune_geo_matrix
    
    bd_len = int(2*np.pi*np.sqrt(nx*nx))
    bnd = Tok.get_boundary( bd_len,time=tvec.mean())
    BdMat = get_bd_mat(Tok,nx, ny,boundary=bnd)
    

 
    Tmat = prune_geo_matrix(Tmat,BdMat)

    normData = np.single(normData)
    data = (data/normData[:,None]).T
  
    error = np.ones(np.size(error_all,1))*np.inf
     #BUG all or  any???? !!!
    ind = np.all(np.isfinite(error_all)&(error_all!= 0),0)

    error[ind]= np.mean(normData)/np.mean(normData[:,None]/error_all[:,ind],0)  #in rapid version use mean error

    mag_axis = None
    #compute averadge position of the magnetic axis
    if hasattr(Tok, 'mag_axis') and Tok.mag_axis != None:
        T = np.linspace(tvec.min(), tvec.max(),100)
        rc = np.ones_like(tvec)*np.mean(np.interp(T,Tok.mag_axis['tvec'],Tok.mag_axis['Rmag']))
        zc = np.ones_like(tvec)*np.mean(np.interp(T,Tok.mag_axis['tvec'],Tok.mag_axis['Zmag']))
        mag_axis = np.c_[rc,zc].T
        

    error /= np.mean(normData)
 
    Tok.Transform  = Tok.generate_transform(tvec)
 
    try:
        BdMat = abs((Tok.Transform.T*BdMat.T)) > .5   #Tok.Transform can have problems with __rmul__
    except:
        print('BdMat = (Tok.Transform.T*BdMat.T).T > .1', np.shape(Tok.Transform),Tok.npix,Tok.nx*Tok.ny)
        
        raise

    Tmat = (Tok.Transform.T*Tmat.T).T  #Tok.Transform can have problems with __rmul__ 

    #inverse transformation of F
    G0 = Tok.Transform.T*G0


    G0 = np.reshape((G0*normTmat*np.mean(1/normData)), (Tok.npix, 1), order='F')                     #initial guess of G

    

    from pytomo.core.mat_deriv_B import mat_deriv_B
    Bmat, diag_mat = mat_deriv_B(Tok, tvec,regularization, reg_params)
    error = np.single(error)

    
    #add virtual measurements pushing solution to zero
    if boundary>0 and Tok.transform_index==0:  #if boundary is nonzero, uses the value as precision, recommended value is 50-100

        BdMat_ = BdMat.reshape(Tok.ny, Tok.nx, order="F")
        from scipy.ndimage import binary_dilation
        
        border = binary_dilation(~BdMat_)&BdMat_

        ind_border = np.where(border.flatten(order='F'))[0]
        n_bord = len(ind_border)
        Tadd = sparse.coo_matrix((np.ones(n_bord), ( ind_border ,np.arange(n_bord))), (nx*ny, n_bord))

        Tadd = Tok.Transform.T*Tadd

        Tmat = sparse.vstack((Tmat,Tadd.T))                # add artificial (virtual) sensors at the tokamak boundary
        data = np.vstack((data,np.zeros((n_bord,tsteps),dtype=data.dtype)))
        error = np.hstack((error,np.amin(error)*np.ones(n_bord,dtype=data.dtype)/np.sinh(boundary))) 
        error = np.single(error)

    nl,npix = np.shape(Tmat)
     

    iErr = spdiags(1/error, 0, nl, nl)
    Err = spdiags(error, 0, nl, nl)

    data /= error[:,None]
    fs = data
    Ts = iErr*Tmat
    
    return Bmat,BdMat,bnd, Ts, fs,Err, tvec,G0






def create_derivation_matrix(g, Bmat,BdMat, regularization, danis, Tok, compute_2nd_deriv = True ):
    """
    Prepare matrix of derivation according to choosed regularization method
    """
 

    # prefere stability , robusness        
    g_tmp = np.mean(np.asarray(g),1)
    g_tmp = g_tmp if Tok.transform_index==0 else Tok.Transform * g_tmp
    
    npix = len(g_tmp)
    max_g = np.nanmax(abs(g_tmp))

    g_tmp /= max_g
    

    g_tmp[g_tmp < Tok.rgmin] = Tok.rgmin
    

    if Tok.boundary and Tok.transform_index==0:
        g_tmp[BdMat] = 1e-2



    g_tmp_inv = 1/g_tmp #**Tok.weight_power

    if Tok.camera and Tok.allow_reflections:
        g_tmp_inv *= Tok.correction_matrix  # only in case of camera try to remove artifacts near to the camera automatically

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
        

    if Tok.transform_index==0:
        return H
    else:
        #slow!!
        return (Tok.Transform.T*(Tok.Transform.T * H).T).T



def make_postprocessing(output,Tok, G,data, error,retro, tvec, dets,SigmaGsample,input_parameters):
    """
    Perform postprocessing of reconstructed emissivity 

    """
    debug('postprocessing started')
    T = time.time()
    


    resid = retro-data
    resid/= error  #BUG do not correcr when covariance matrix is used
    
    
    xcpix=np.linspace(Tok.xmin+Tok.dx/2,Tok.xmax+Tok.dx/2, Tok.nx)/Tok.norm
    ycpix=np.linspace(Tok.ymin+Tok.dy/2,Tok.ymax+Tok.dy/2, Tok.ny)/Tok.norm 
    
    
    tsteps = len(tvec)
    
    
    G = G.reshape(Tok.ny, Tok.nx, tsteps, order='F')
    chi2_real = np.mean(resid**2,1)
    
    output['chi2_real'] = chi2_real
    
    dV = 2*np.pi*xcpix*Tok.dx*Tok.dy  #volume of the single pixel
    output['power'] = np.einsum('ijk,j ->k',G, dV)
    
    rho,magr,magz=Tok.mag_equilibrium(tvec.mean(0),surf_slice=[-1,],rho=1)
    sep_coords = np.hstack((magr,magz))[:,:,0]
 
    BdMat = get_bd_mat(Tok,Tok.nx, Tok.ny,boundary=sep_coords)
    BdMat = BdMat.reshape(Tok.ny, Tok.nx, order='F')
    
    if Tok.name == 'DIIID':
        #detect the main radiation X-point     
        bottom_rad = G[:Tok.ny//4][BdMat[:Tok.ny//4]].sum()
        top_rad = G[-Tok.ny//4:][BdMat[-Tok.ny//4:]].sum()
     
        X_point_size = 0.2 #20cm, like the value from GAPROFILES tomography
        if  bottom_rad > top_rad:
            z_lim = magz.min()+X_point_size
            BdMat |= Tok.ygrid[:,None] < z_lim

    output['power_div'] = np.einsum('ijk,j ->k', G * BdMat[:,:,None], dV)
 

    position = np.zeros((tsteps,2))


    
    if 'magx' in output:
        magx = output['magx'].T
        magy = output['magy'].T
    else:
        rho,magx, magy = Tok.mag_equilibrium(tvec, return_mean=False) #SLOW!
        output['magx'] = magx.T
        output['magy'] = magy.T
        output['mag_rho'] =  rho[None]
    
    if hasattr(Tok,'mag_axis'):
        position[:,0] = np.interp(tvec,Tok.mag_axis['tvec'],Tok.mag_axis['Rmag'])+Tok.magfield_shift_core[0]
        position[:,1] = np.interp(tvec,Tok.mag_axis['tvec'],Tok.mag_axis['Zmag'])+Tok.magfield_shift_core[1]
        
    else:        
        position[:,0] = np.mean(magx[:,0,:],0)/Tok.norm
        position[:,1] = np.mean(magy[:,0,:],0)/Tok.norm
        Tok.mag_axis = {'tvec':tvec,'Rmag':position[:,0],'Zmag':position[:,1]}
        
    output['position'] = position 

    #compute emisivity "moments" from magnetic
    dS = np.zeros_like(magx)  #volume of every elementary cell in 
    for it in range(tsteps): 
        #usage of for loop will save a lot of memory
        #it should be correct with subpixel precision
        #BUG is it OK? was toroidal expansion included?? 
        diag_r_x   = magx[:,2:,it]-magx[:,:-2,it]
        diag_r_y   = magy[:,2:,it]-magy[:,:-2,it]

        diag_phi_x = np.r_[-magx[(0,),1:-1,it]+magx[(2,),1:-1,it],magx[2:,1:-1,it]-magx[:-2,1:-1,it],magx[(1,),1:-1,it]-magx[(-2,),1:-1,it]]
        diag_phi_y = np.r_[-magy[(0,),1:-1,it]+magy[(2,),1:-1,it],magy[2:,1:-1,it]-magy[:-2,1:-1,it],magy[(1,),1:-1,it]-magy[(-2,),1:-1,it]]

        norm_r_phi = np.hypot(diag_r_y,diag_r_x)*np.hypot(diag_phi_x,diag_phi_y)
        #a degenerate cell (radial or poloidal neighbours coincide) has zero area;
        #cos_phi is left at 0 there instead of 0/0, since it is multiplied by
        #norm_r_phi == 0 below anyway
        safe = norm_r_phi > 0
        cos_phi = np.zeros_like(norm_r_phi)
        cos_phi[safe] = (diag_r_x[safe]*diag_phi_x[safe]+diag_r_y[safe]*diag_phi_y[safe])/norm_r_phi[safe]

        dS[:,1:-1,it]  = .5*np.sqrt(np.fabs(1-cos_phi**2))*norm_r_phi/2
        
        
    dS[:,0,:]  = dS[:,1,:]/10 #aproximate the core 
    dS[:,-1,:]  = 2*dS[:,-2,:]-dS[:,-3,:] #aproximate the edge 
    dV = 2*np.pi*dS*magx*dS

    # EMISSIVITY PROFILE 
    n_mag = np.size(magx,1)
    fsa_emiss = np.zeros((n_mag, tsteps),dtype=np.single)
    
    scaling = np.array([Tok.dx,Tok.dy])
    offset = np.array([Tok.xmin,Tok.ymin]) + scaling/2   # pixel centres
    
    from scipy.ndimage import map_coordinates    
    
    for i in range(tsteps): 
        coords = np.c_[magx[...,i].ravel(),magy[...,i].ravel()].T
        idx = (coords-offset[:,None])/ scaling[:,None]
        map_prof = map_coordinates(G[...,i].T,idx,order=1)
        map_prof = map_prof.reshape(magy[...,i].shape)
        fsa_emiss[:,i]   = np.average(map_prof,0,dV[...,i])

    if SigmaGsample is not None:
        n_sample =  SigmaGsample.shape[-1]
        SigmaGsample = SigmaGsample.reshape(Tok.ny, Tok.nx,n_sample, order='F')
        fsa_emiss_err = np.zeros((n_mag, n_sample),dtype=np.single)
        coords = np.c_[magx.mean(-1).ravel(),magy.mean(-1).ravel()].T
        idx = (coords-offset[:,None])/ scaling[:,None]
        dS_m = dV.mean(-1)
        for i in range(n_sample): 
            map_prof = map_coordinates(SigmaGsample[...,i].T,idx,order=1)
            map_prof = map_prof.reshape(magy[...,0].shape)
            fsa_emiss_err[:,i] = np.average(map_prof,0,dS_m)

        output['fsa_emiss_covar'] = np.cov(fsa_emiss_err)[None]

        fsa_emiss_err = np.std(fsa_emiss_err,1)
        output['fsa_emiss_err'] = np.tile(fsa_emiss_err,(tsteps,1))

    
    profmax = fsa_emiss.max(0)[None,:]

    profile_0_3 = np.copy(fsa_emiss)
    profile_0_3/= profmax

    #devide the profile in the the 3 parts accrding teh radiated power with smooth transition
    f0 = lambda x: np.interp(x, (0,.2,.4),(1,1,0)) 
    f1 = lambda x: np.interp(x, (.2,.4,.6,.8),(0,1,1,0)) 
    f2 = lambda x: np.interp(x, (.6,.8,1),(0,1,1))
    
    profile_2_3 = f2(profile_0_3)
    profile_1_3 = f1(profile_0_3)
    profile_0_3 = f0(profile_0_3)


    eps = 1e-10
    norm_0_3 = np.einsum('ijk,jk->k',dV,profile_0_3)+eps
    Rmag_0_3 = np.einsum('ijk,ijk,jk,k->k',dV,magx, profile_0_3,1/norm_0_3)
    Zmag_0_3 = np.einsum('ijk,ijk,jk,k->k',dV,magy, profile_0_3,1/norm_0_3)

    norm_1_3 = np.einsum('ijk,jk->k',dV,profile_1_3)+eps
    Rmag_1_3 = np.einsum('ijk,ijk,jk,k->k',dV,magx, profile_1_3,1/norm_1_3)
    Zmag_1_3 = np.einsum('ijk,ijk,jk,k->k',dV,magy, profile_1_3,1/norm_1_3)

    norm_2_3 = np.einsum('ijk,jk->k',dV,profile_2_3)+eps
    Rmag_2_3 = np.einsum('ijk,ijk,jk,k->k',dV,magx, profile_2_3,1/norm_2_3)
    Zmag_2_3 = np.einsum('ijk,ijk,jk,k->k',dV,magy, profile_2_3,1/norm_2_3)

    output['fsa_emiss'] = fsa_emiss.T
    output['xmass_eq'] = np.vstack((Rmag_0_3,Rmag_1_3,Rmag_2_3)).T
    output['ymass_eq'] = np.vstack((Zmag_0_3,Zmag_1_3,Zmag_2_3)).T
    

    Gmax = np.amax(np.amax(G,0),0)[None,None,:]

    xmass = np.empty((3,tsteps),dtype=np.single) 
    ymass = np.empty((3,tsteps),dtype=np.single) 

    n_chunk = 100
    for i,fun in enumerate([f0,f1,f2]):
        for it in range(tsteps//n_chunk+1):
            ind = slice(it*n_chunk, (it+1)*n_chunk)
            G_ = fun(G[:,:,ind]/(Gmax[:,:,ind]+eps))
            g_sum = np.einsum('ijk->k',G_)+eps
            #BUG!!!correction factors dx/2 was found after detail comparism with phantom, 
            #but cause of this subpixel error is unknown
            xmass[i,ind] = np.einsum('ijk,j,k->k',G_,xcpix-Tok.dx/2,1/g_sum) 
            ymass[i,ind] = np.einsum('ijk,i,k->k',G_,ycpix-Tok.dy/2,1/g_sum)

    output['xmass'] = xmass.T
    output['ymass'] = ymass.T



    debug('postprocessing done at %.2fs'%(time.time()-T))

    return output
    
    
def parse_index_list(text):
    """Parse a list of indices in numpy slice notation, e.g. '1:4, 7, 10:12' -> [1, 2, 3, 7, 10, 11].

    Replaces eval('r_[' + text + ']') for user input."""
    out = []
    for part in str(text).replace(';', ',').split(','):
        part = part.strip()
        if not part:
            continue
        if ':' in part:
            out.extend(range(*[int(x) for x in part.split(':')]))
        else:
            out.append(int(part))
    return np.array(out, dtype=int)


def in1d(ar1, ar2, assume_unique=False):
    """
    Test whether each element of a 1D array is also present in a second array.
    """
    if not assume_unique:
        ar1, rev_idx = unique(ar1, return_inverse=True)
        ar2 = unique(ar2)

    ar = np.concatenate( (ar1, ar2) )
    # We need this to be a stable sort, so always use 'mergesort'
    # here. The values from the first array should always come before
    # the values from the second array.
    order = ar.argsort(kind='mergesort')
    sar = ar[order]
    equal_adj = (sar[1:] == sar[:-1])
    flag = np.concatenate( (equal_adj, [False] ) )
    indx = order.argsort(kind='mergesort')[:len( ar1 )]

    if assume_unique:
        return flag[indx]
    else:
        return flag[indx][rev_idx]


def unique(ar, return_index=False, return_inverse=False):
    """
    Find the unique elements of an array.

    Returns the sorted unique elements of an array. There are two optional
    outputs in addition to the unique elements: the indices of the input array
    that give the unique values, and the indices of the unique array that
    reconstruct the input array.
    """
    try:
        ar = ar.flatten()
    except AttributeError:
        if not return_inverse and not return_index:
            items = sorted(set(ar))
            return np.asarray(items)
        else:
            ar = np.asanyarray(ar).flatten()

    if ar.size == 0:
        if return_inverse and return_index:
            return ar, np.empty(0, bool), np.empty(0, bool)
        elif return_inverse or return_index:
            return ar, np.empty(0, bool)
        else:
            return ar

    if return_inverse or return_index:
        perm = ar.argsort()
        aux = ar[perm]
        flag = np.concatenate(([True], aux[1:] != aux[:-1]))
        if return_inverse:
            iflag = np.cumsum(flag) - 1
            iperm = perm.argsort()
            if return_index:
                return aux[flag], perm[flag], iflag[iperm]
            else:
                return aux[flag], iflag[iperm]
        else:
            return aux[flag], perm[flag]

    else:
        ar.sort()
        flag = np.concatenate(([True], ar[1:] != ar[:-1]))
        return ar[flag]

def debug(*string):
    string = [str(s) for s in string]
    if config.DEBUG:
        
        print(''.join(string))
        
        
def warning(*warning ):
    sys.stderr.write('\x1b[1;33m' + ''.join(warning)  + '\x1b[0m\n')
        
 

def sigmoid(x):    return 1 / (1 + np.exp(-x))

from scipy import signal

def gauss_kern(size, sizey=None):
    """ Returns a normalized 2D gauss kernel array for convolutions """
    ker = max(int(size),1)
    if not sizey:
        sizey = size
        kery = ker
    else:
        kery =  int(sizey)
        sizey = float(sizey)
    x, y = np.mgrid[-ker:ker+1, -kery:kery+1]
    g = np.exp(-(x**2/float(size) + y**2/float(sizey)))
    return g / g.sum()

def blur_image(im, n, ny=None) :
    """ blurs the image by convolving with a gaussian kernel of typical
        size n. The optional keyword argument ny allows for a different
        size in the y direction.
    """
    g = gauss_kern(n, sizey=ny)
    #improc = fftconvolve(im, g, mode='same') 

    improc = convolve2d(im, g, mode='same', boundary="symm") 
    return improc



def delete_sparse(A, ind, axis = 0):

    if np.dtype(ind[0]) == "bool":
        ind = np.where(ind)[0]

    [indx, indy] = A.nonzero()

    for i in np.where(in1d(A.nonzero()[axis], ind))[0]:
        A[indx[i],indy[i]] = 0

    return A

def MAD(x):
    return np.mean(abs(x-np.mean(x)))
    
 
def nandot(X,Y):       

    a,b = np.shape(X)
    c,d = np.shape(Y)
    if b != c:
        print('wrong size',X.shape,Y.shape)
        exit()
    
    Z = np.empty((a,d))
    
    for i in range(a):
        Z[i,:] = np.nanmean(Y*X[i,:][:, np.newaxis],axis=0)*b
    return Z

    
def fsvd(A, k=10, i=3, usePowerMethod=False):
    #BUG!! sometimes are not working!!!
## FSVD Fast Singular Value Decomposition 
# 
#   [U,S,V] = FSVD(A,k,i,usePowerMethod) computes the truncated singular
#   value decomposition of the input matrix A upto rank k using i levels of
#   Krylov method as given in [1], p. 3.
# 
#   If usePowerMethod is given as true, then only exponent i is used (i.e.
#   as power method). See [2] p.9, Randomized PCA algorithm for details.
#   can be slighly faster and lower memory consumption, but quality will be worse
#   
#  WARNING higher i can lead to problems with singledouble precison
# 
#   [1] Halko, N., Martinsson, P. G., Shkolnisky, Y., & Tygert, M. (2010).
#   An algorithm for the principal component analysis of large data sets.
#   Arxiv preprint arXiv:1007.5510, 0526. Retrieved April 1, 2011, from
#   http://arxiv.org/abs/1007.5510. 
#   
#   [2] Halko, N., Martinsson, P. G., & Tropp, J. A. (2009). Finding
#   structure with randomness: Probabilis algorithms for constructing
#   approximate matrix decompositions. Arxiv preprint arXiv:0909.4061.
#   Retrieved April 1, 2011, from http://arxiv.org/abs/0909.4061.
# 
#   See also SVD.
# 
#   Copyright 2011 Ismail Ari, http://ismailari.com.

    from scipy.sparse import issparse
    import numpy as np
    from  scipy.linalg import qr,svd

    isSparse =  issparse(A) 
    if not isSparse:  
        A = np.asmatrix(A)


    # Take (conjugate) transpose if necessary. It makes H smaller thus
    # leading the computations to be faster
    if A.shape[0] > A.shape[1]:
        A = A.T 
        isTransposed = True 
    else:
        isTransposed = False 


    m,n = A.shape
    l = k + 5 
    maxA = A.max()
    A = A/maxA

    # Form a real n×l matrix G whose entries are iid Gaussian r.v.s of zero
    # mean and unit variance
    G = np.random.randn(n,l).astype(A.dtype,copy=False)


    if usePowerMethod:
        # Use only the given exponent
        H = A*G 
        for j in range(i):
            H = A * (A.T*H) 

    else:
        # Compute the m×l matrices H^{(0)}, ..., H^{(i)}
        # Note that this is done implicitly in each iteration below.
        
        #if isSparse:
            #H = csc_matrix((m,l * (i+1)))
        #else:
        H = np.zeros((m, l * (i+1)), dtype=A.dtype) 
        
        H[:,:l] = A*G

        for j in range(2,i+2):
            H[:,(j-1)*l: j*l] = A *(A.T*H[: , (j-2)*l:(j-1)*l])

        #if  isSparse and H.size  > 0.3*np.prod(H.shape):  # sparsity
            #H = H.todense()


        # Form the m×((i+1)l) matrix H
       

    # Using the pivoted QR-decomposiion, form a real m×((i+1)l) matrix Q
    # whose columns are orthonormal, s.t. there exists a real
    # ((i+1)l)×((i+1)l) matrix R for which H = QR.  
    # XXX: Buradaki column pivoting ile yapılmayan hali.

    Q,_ = qr(H,mode='economic', overwrite_a=True, check_finite=False)

    del H
    

    # Compute the n×((i+1)l) product matrix T = A^T Q
    T = A.T*Q
    
    # Form an SVD of T
    Vt, St, W = svd(T,full_matrices=False,overwrite_a=True,check_finite=False)

    # Compute the m×((i+1)l) product matrix
    Ut = np.dot(Q,W) 
    

    # Retrieve the leftmost m×k block U of Ut, the leftmost n×k block V of
    # Vt, and the leftmost uppermost k×k block S of St. The product U S V^T
    # then approxiamtes A. 

    if isTransposed:
        V = Ut[:,:k]
        U = Vt[:,:k]    
    else:
        U = Ut[:,:k] 
        V = Vt[:,:k] 
        

    return U,St[:k]*maxA,V

    
    
    
def fast_svd(M, k):  # random projection SVD 
    import numpy.linalg as linalg
    from  scipy.linalg import qr,svd


    transpose = False
    if 3*M.shape[1]<M.shape[0]:  #Choose a optimal side in order to make it faster
        transpose = True
        M = M.T
 
    p = k+5
    R = np.random.normal(size=(p,M.shape[1])).astype(M.dtype)

    
    from scipy.sparse  import issparse
    
    if issparse(M): 
        Y = M.dot(R.T)
    else:
        M = np.ascontiguousarray(M)
        Y = np.dot(R ,M.T).T
    
    

    Q,r = qr(Y,mode='economic', overwrite_a=True, check_finite=False)
    
    if issparse(M): 
        B = M.T.dot(Q).T
    else:
        M = np.asfortranarray(M)
        B  = np.dot(Q.T,M)
        
    Uhat, s, v = svd(B,full_matrices=False,overwrite_a=True,check_finite=False)
    U = np.dot(Q, Uhat)
    
    if  transpose:
        U,s,v = v[:k,...].T, s[:k], U[...,:k].T
    else:
        U,s,v = U[...,:k], s[:k], v[:k,...] 
        
    return U,s,v



def svd_qr(A, tol = 1e-8, N = None): #rank revealing SVD
    #TODO test the effect of C vs F order of A on the speed
    from  scipy.linalg import svd,qr

    swap = lambda x:x
    if np.size(A,0) < np.size(A,1):
        swap = np.transpose
        
    A = swap(A)
    #if size(A,0) < size(A,1):
        #transpose = True
        #A = A.T
    #else:
        #transpose = False

    q,r = qr(A,overwrite_a=False, mode='economic', pivoting=False)  # could be done without computing Q
    u, s, vt = svd(r,full_matrices = False, overwrite_a = True )

    #r, = qr(A, overwrite_a=False,mode='r',  check_finite=False)
    #r = r[:,:k]
    #u,s,v = svd(r, full_matrices=False, overwrite_a=True, check_finite=False)
    #invR = dot(v.T, u.T/s[:,None] )
    #vt = dot(invR,A )
    
    

    index = slice(0, N)
    if N is None:
        index = s/s[0] > tol



    #if transpose:
        #V = (dot(q, u)[:,index]).T
        #U = vt[index,:].T
    #else:
    U = swap(np.dot(q, u)[:,index])
    V = swap(vt[index,:])
        
    S = s[index]


    return U,S,V


def MovingAveradge(sig, n,axis=-1):
    #Fast algorithm for calculation of the moving averadge
    #can failure due to rounding errors!!
    #print axis
    if n <= 1: return sig
    sig = sig.swapaxes(axis, -1)
    n = int(n)


    sig.cumsum(axis=-1,out=sig)
    right_pad  = np.ones(n//2, dtype=sig.dtype)*sig[...,-1][...,None]
    left_pad = np.zeros(np.shape(sig[...,0])+((n+1)//2,), dtype=sig.dtype)
    

    cs = np.concatenate((sig[...,n//2:],right_pad), axis=-1)
    cs-= np.concatenate((left_pad,sig[...,:-n//2]), axis=-1)
    cs *=1./n
    edge = 1-np.arange(n//2+1.)/n
    cs[...,:(n+1)//2] /= edge[-2+n%2::-1]
    cs[...,-(n+1)//2:]/= edge
    cs.swapaxes( -1,axis)
    

    return cs

def noise_std(data, segment=1000):
    """Std of the white noise of every sample of `data` (nt, nch), following its slow changes in time.

    From the median absolute second difference, |d2| ~ N(0, 6 sigma^2), in segments of `segment`
    samples, interpolated between their centres. A smooth signal hardly contributes to the second
    difference, and the median ignores sparse jumps (sawtooth crashes, ELMs), so this measures the
    noise rather than the scatter of the signal: its constant part and the part that grows with the
    signal alike. Channels or segments without any variation get inf.
    """
    data = np.asarray(data)
    if not np.issubdtype(data.dtype, np.floating):  # raw digitizer counts
        data = data.astype(np.single)
    nt, nch = data.shape
    if nt < 5:
        return np.full((nt, nch), np.inf, dtype=np.single)
    d2 = np.abs(np.diff(data, 2, axis=0))
    nseg = max(1, len(d2) // segment)
    seg = len(d2) // nseg
    d2 = d2[:nseg * seg].reshape(nseg, seg, nch)
    med = np.median(d2, axis=1)
    # digitizer steps: most second differences of a quiet signal can be exactly zero
    sigma = np.where(med > 0, med / 0.6745, d2.mean(1) * np.sqrt(np.pi / 2)) / np.sqrt(6)
    sigma[~(sigma > 0)] = np.inf  # also NaN
    t = np.arange(nt)
    centres = (np.arange(nseg) + 0.5) * seg + 1
    nearest = np.clip((t - 1) // seg, 0, nseg - 1)
    out = np.empty((nt, nch), dtype=np.single)
    for j in range(nch):
        if np.all(np.isfinite(sigma[:, j])):
            out[:, j] = np.interp(t, centres, sigma[:, j])
        else:  # interpolating to an inf segment would give NaN
            out[:, j] = sigma[nearest, j]
    return out


def mean_noise_factor(data, n, block, segment=1000):
    """Noise std of the mean of `n` consecutive samples of `data` (nt, nch), relative to the white
    noise of one sample (noise_std), for every sample.

    The white noise falls as 1/sqrt(n). Low-frequency pickup (50-200 Hz in the DIII-D SXR) does not
    average out over less than `block` samples (choose ~5 ms); noise_std of the means of `block`
    samples sees it above their white noise, sigma^2/block. Both follow slow changes in time.
    A single 60 Hz line is read ~2x too low (second differences suppress it), a 50-150 Hz band
    within 10%. Shots differ: 199099 has no pickup
    before 1.1 s, 175860 has it at ~0.5x the white noise of a 10 kHz sample throughout.
    """
    nt, nch = data.shape
    white = noise_std(data, segment)
    n_blocks = nt // block
    pickup2 = np.zeros((nt, nch), dtype=np.single)  # (pickup / white)^2
    if block >= 2 and n_blocks >= 5:
        means = data[:n_blocks * block].reshape(n_blocks, block, nch).mean(1)
        sigma_block = np.repeat(noise_std(means, max(40, segment // block)), block, axis=0)
        sigma_block = np.r_[sigma_block, np.repeat(sigma_block[-1:], nt - len(sigma_block), axis=0)]
        with np.errstate(invalid='ignore', divide='ignore'):
            pickup2 = np.maximum(0, (sigma_block / white) ** 2 - 1. / block)
    # means longer than `block` start to average the pickup out too
    factor = np.sqrt(1. / n + pickup2 * min(1., block / n))
    factor[~np.isfinite(factor)] = 1  # no noise estimate: the error is inf anyway
    return factor


def MovingAveradgeFast(sig, n,axis=-1):
    #Fast inplace algorithm for calculation of the moving averadge
    #return only data from n/2 to end-n/2!!!
    #can failure due to rounding errors!!

    sig = sig.swapaxes(axis, -1)

    sig.cumsum(axis=-1,out=sig)

    sig[...,:-n]-= sig[...,n:]
    sig = sig[...,:-n]

    sig *=-1./n

    sig =  sig.swapaxes( -1,axis)
            
    
    return sig


def denoise(img, sigma, distr= 'gauss2', boundary = False, boundary_mask= None):

    N = 3*sigma

    if boundary_mask is None:
        boundary_mask = np.ones(np.shape(img))

    if 'lorenz' ==  distr:
        N= np.ceil(6*sigma)
    

    x = np.arange(-N,N)/sigma
    [X,Y] = np.meshgrid(x,x)

    if 'gauss' == distr:
        a = np.exp(x)
    elif 'gauss2' == distr:
        a = np.exp( -x**2 )
    elif 'lorenz'== distr:
        mask = 1/np.pi / (1 + X**2 + Y**2 )
    elif 'laplace'== distr:
        a = np.exp( -x**2 )
        L =  -np.ones((3,3))
        L[1,1] = 8
    elif 'sobel'== distr:
        a = np.exp( -x**2 )
        L1 = np.array([-1,0,1-2,0,2-1,0,1]) /8.
        L2 = L1.T
        mask = L1
    else:
        print('unknown smoothing')



    if not 'mask' in locals():
        [X,Y] = np.meshgrid(a,a)
        mask = X*Y

    mask = mask/np.sum(mask[:])

    I_size = np.array(np.shape(img))
    M_size = np.array(np.shape(mask))
    outsize = M_size + I_size - 1

    # figure out when to use spatial domain vs. freq domain
    conv_time = time_conv2(I_size,M_size) # 1 conv2
    fft_time = 3*time_fft2(outsize) # 2 fft2 + 1 ifft2


    if (conv_time < fft_time):
         conv = convolve
    else:
         conv = fftconvolve
    

    if not 'sobel' ==  distr:
        img_new = conv(img, mask, 'same')
    

    if boundary:
        b = conv(boundary_mask, mask, 'same')
        img_new = img_new / b
        img_new[boundary_mask == 0] = 0


    if 'laplace' ==  distr:
        img_new = conv(img_new,L, 'same')
        b = conv(np.ones(np.shape(img)), L, 'same')
        img_new[ abs(b) > 1e3*np.median(b[:])]  = 0


    if 'sobel' == distr:
        a = conv(img,L1, 'same')
        b = conv(img,L2, 'same')
        img_new = np.sqrt(a**2 + b**2)

    return img_new


#####x other ==================================
#def nanmean(x, axis=None):
    #return nansum(x, axis = axis) / sum(~isnan(x), axis = axis)

#def nanstd(x, axis=None):
    #return std(x[~isnan(x)])


#def nanmedian(x, axis=None):
    #return median(x[~isnan(x)], axis = axis)
 
 
def read_config(path, file = ""):
    """Read data configuration from the fileobject and return it as a dictionary"""
    import configparser

    config = configparser.RawConfigParser()
    config_dict = dict()
    # Use read_file() - modern replacement for deprecated readfp()
    with open(path+file, 'r') as f:
        config.read_file(f)
    for data_type in config.sections():
        config_dict.update(dict(config.items(data_type)))
        
    for key,item in config_dict.items():
        config_dict[key] = parse_value(item)
    return config_dict


def parse_value(item):
    """Value of a configuration file entry: bool, [], None, a number, a string, or a list
    of them for comma separated values."""
    if 'True' in item: return True
    if 'False' in item: return False
    if '[]' in item: return []
    if 'None' in item: return None
    item = re.sub(r"[\[\]]", "", item).split(",")
    for t in (int, float, str):
        try:
            item = [t(i) for i in item]
        except ValueError:
            continue
        break
    return item[0] if len(item) == 1 else item




#TODO bolometry of the plasma centre
def smooth(x,window_len=11,window='hanning',axis=-1):
    
    from scipy import signal 

    if not x.ndim in (1,2):
        raise ValueError("smooth only accepts 1 or 2 dimension arrays.")
    if x.shape[axis] < window_len:
        raise ValueError("Input vector needs to be bigger than window size.")
    if window_len < 3:
        return x
        
    x = np.atleast_2d(x)
    x = np.swapaxes(x, -1, axis)
    y = np.empty_like(x)
    
    
    if isinstance(window, str) or type(window) is tuple:
        w = signal.get_window(window, window_len)
    else:
        w = np.asarray(window)
        if len(w.shape) != 1:
            raise ValueError('window must be 1-D')
        if  w.shape[0] > x.shape[-1]:
            raise ValueError('window is longer than x.')
        window_len = w.shape[0]
    
    if window_len>20:
        conv = signal.fftconvolve
    else:
        conv = signal.convolve
    for i in range(x.shape[0]):
        s=np.r_[2*x[i,0]-x[i,window_len-1::-1],x[i,:],2*x[i,-1]-x[i,-1:-window_len:-1]]
        
        y[i,:]=conv(s,w/w.sum(),mode='same')[window_len:-window_len+1]     
    
    y = np.swapaxes(y, -1, axis)

    return np.squeeze(y)








def find_crossection(lineA,lineB,extrapolate=0):
    #find crosssection of two lines
    #extrapolate extend the second line 
    if extrapolate > 0:
        lineB = np.concatenate((((lineB[0]-lineB[1])*extrapolate+lineB[0])[None,:], 
                lineB, ((lineB[-1]-lineB[-2])*extrapolate+lineB[-1])[None,:]))

    lineA_ = lineA[None,:,:]
    lineB_ = lineB[:,None,:]
    DA = np.diff(lineA_,axis=1)
    DB = np.diff(lineB_,axis=0)
    B = (lineB_-lineA_)[:-1,:-1]
    q  = DA[:,:,0]*DB[:,:,1]-DA[:,:,1]*DB[:,:,0]
    x1 = (DA[:,:,1]*B[:,:,0]-DA[:,:,0]*B[:,:,1])/q
    x2 = (DB[:,:,1]*B[:,:,0]-DB[:,:,0]*B[:,:,1])/q
    ind = np.array(np.where(((x1>=0)&(x1<=1)&(x2>=0)&(x2<=1)))).T[:,::-1]
    crosssection = [x2[iB,iA]*DA[0,iA]+lineA[iA] for iA,iB in ind]
    positionA = [x2[iB,iA]+iA for iA,iB in ind]
    positionB = [x1[iB,iA]+iB for iA,iB in ind]

    return crosssection,positionA,positionB
    


def inside_convex_hull(boundary,x):
    """x.shape = (...,2), boundary.shape = (:,2), boundary must have the clock wise direction
    it is !!not!! working for nonconvex boundaries"""
    def cross(o, a, b): 
        return (a[:,0] - o[:,0]) * (b[...,1,None] - o[:,1]) - (a[:,1] - o[:,1]) * (b[...,0,None] - o[:,0])
    inlayers = np.all(cross(boundary[:-1,:], boundary[1:,:],x) > 0,axis=-1)
    return inlayers



 
#http://nicky.vanforeest.com/misc/fitEllipse/fitEllipse.html

class fitEllipse:
    def __init__(self,x,y):
        x = x[:,np.newaxis]
        y = y[:,np.newaxis]
        D =  np.hstack((x*x, x*y, y*y, x, y, np.ones_like(x)))
        S = np.dot(D.T,D)
        C = np.zeros([6,6])
        C[0,2] = C[2,0] = 2; C[1,1] = -1

        E, V =  linalg.eig(linalg.solve(S,C))
        self.a = np.real(V[:,3])


    def ellipse_center(self):
        a = self.a
        b,c,d,f,g,a = a[1]/2, a[2], a[3]/2, a[4]/2, a[5], a[0]
        num = b*b-a*c
        x0=(c*d-b*f)/num
        y0=(a*f-b*d)/num
        return np.array([x0,y0])

    def ellipse_angle_of_rotation(self ):
        a = self.a
        b,c,d,f,g,a = a[1]/2, a[2], a[3]/2, a[4]/2, a[5], a[0]
        return 0.5*np.arctan(2*b/(a-c))

    def ellipse_axis_length( self ):
        a = self.a
        b,c,d,f,g,a = a[1]/2, a[2], a[3]/2, a[4]/2, a[5], a[0]
        up = 2*(a*f*f+c*d*d+g*b*b-2*b*d*f-a*c*g)
        down1=(b*b-a*c)*( (c-a)*np.sqrt(1+4*b*b/((a-c)*(a-c)))-(c+a))
        down2=(b*b-a*c)*( (a-c)*np.sqrt(1+4*b*b/((a-c)*(a-c)))-(c+a))
        res1=np.sqrt(abs(up/down1))
        res2=np.sqrt(abs(up/down2))
        return np.array([res1, res2])
    
    
 
 
 
from scipy.interpolate import interp1d
def poly_min(x,dx,y): #find extrem of polynom 
    return x+(y[0]-y[2])*dx/(2*(y[0]+y[2]-2*y[1]))

def min_fine(x,y): #find extrem with subpixel precision
    i = np.argmin(y)
    if i==0 or i == len(y)-1: return y[i],x[i]    #not working at the edge!
    A = x[i-1:i+2]**2, x[i-1:i+2], np.ones(3)
    a,b,c = linalg.solve(np.array(A).T,y[i-1:i+2])

    if a == 0:  # the 3 points are collinear: no parabola to refine, keep the pixel minimum
        return y[i], x[i]

    ymin =  c-b**2/(4*a)
    xmin = -b/(2*a)
    return  ymin,xmin


    
def extrap1d(xs,ys):

    interpolator = interp1d(xs,ys,axis=0,assume_sorted=True, copy=False)
    def extrapol(xo):
        #just for 1D x and 0. axis of Y
        
        yo = np.empty(xo.shape+ys.shape[1:])

        # Values lower than the minimum "x" are extrapolated at the same time
        low = xo < xs[0]
        yo[low] =  np.squeeze(ys[0] + (xo[low,None]-xs[0])*(ys[1]-ys[0])/(xs[1]-xs[0]))

        # Values higher than the maximum "x" are extrapolated at same time
        high = xo > xs[-1]
        yo[high] = np.squeeze(ys[-1] + (xo[high,None]-xs[-1])*(ys[-1]-ys[-2])/(xs[-1]-xs[-2]))

        # Values inside the interpolation range are interpolated directly
        inside = (xo >= xs[0])&(xo <= xs[-1])
        yo[inside] = interpolator(xo[inside])
        return yo
  

    return  extrapol



from scipy.interpolate import NearestNDInterpolator, LinearNDInterpolator

def get_rho_tan(rhop, magx, magy,XC, YC, npoints=100):

    Rc,Zc = magx[:,0].mean(), magy[:,0].mean()

    magx_ext = (magx[:,-1]-Rc)*10+Rc
    magy_ext = (magy[:,-1]-Zc)*10+Zc

    MagXY = np.c_[np.r_[Rc,np.c_[magx,magx_ext].ravel()] ,np.r_[Zc,np.c_[magy,magy_ext].ravel()]].T

        
    rho_mag = np.outer(np.ones(magx.shape[0]),np.r_[rhop,10])

    LNDI = LinearNDInterpolator(MagXY.T, np.r_[0,rho_mag.ravel()],fill_value=10) #14ms            

    imin = np.minimum(np.argmin(np.hypot(XC-Rc, YC-Zc),0), len(XC)-2)
    
    XC1 = XC[imin  , np.arange(len(imin))]
    XC2 = XC[imin+1, np.arange(len(imin))]
    YC1 = YC[imin  , np.arange(len(imin))]
    YC2 = YC[imin+1, np.arange(len(imin))]
    
    
    xmax = magx[:,-1].max()
    xmin = magx[:,-1].min()
    ymax = magy[:,-1].max()
    ymin = magy[:,-1].min()
    x = np.array((xmin,xmax))[:,None]
    y = (YC2-YC1)/(XC2-XC1)*(x-XC1)+YC1
    y = np.minimum(np.maximum(ymin,y ), ymax)
    x = (XC2-XC1)/(YC2-YC1)*(y-YC1)+XC1
    x = (x[0]+x[1])/2+.5*np.linspace(-1,1,npoints)[:,None]*(x[1]-x[0])*np.sign(XC2-XC1)
    y = (YC2-YC1)/(XC2-XC1)*(x-XC1)+YC1
    
    
    rho = LNDI(np.array((x,y)).T)

    cos_theta = np.zeros(len(rho))
    rho_tangent = np.zeros(len(rho))
    Rtan = np.zeros(len(rho))
    Ztan = np.zeros(len(rho))

    irho = np.arange(len(rho.T))
    for ilos,r  in enumerate(rho):
        rhomin,i_min = min_fine(irho,r)
        rho_tangent[ilos] = rhomin
        Rtan[ilos] = np.interp(i_min, np.arange(len(x)),x[:,ilos])
        Ztan[ilos] = np.interp(i_min, np.arange(len(x)),y[:,ilos]) 
        cos_theta[ilos] = (Rtan[ilos]-Rc)*(YC2[ilos]-YC1[ilos])-( XC2[ilos]-XC1[ilos])*(Ztan[ilos]-Zc)


    rho_tangent*=np.sign(cos_theta)


    return rho_tangent, x,y
        
    
    
def cpu_count():
    import os
    if "SLURM_CPUS_PER_TASK" in os.environ:
        n_cpu = int(os.environ["SLURM_CPUS_PER_TASK"])
    elif "SLURM_NTASKS" in os.environ:
        n_cpu = int(os.environ["SLURM_NTASKS"])
    elif "SLURM_NTASKS_PER_NODE" in os.environ:
        n_cpu = int(os.environ["SLURM_NTASKS_PER_NODE"])
    else:
        n_cpu = os.cpu_count()   # non-SLURM fallback
    return n_cpu


def interruption_requested():
    """True if the GUI asked the worker thread to stop (the CLI does not import Qt)."""
    for mod in ('PyQt6.QtCore', 'PyQt5.QtCore'):
        if mod in sys.modules:
            return sys.modules[mod].QThread.currentThread().isInterruptionRequested()
    return False


# Set inside every task's process by run_parallel: called with the fraction of the current
# task just completed. In a pool worker it adds to a counter shared with the parent; in the
# GUI's own worker thread it updates the progress display and checks for a Stop request.
_report = None


def _init_worker(counter):
    """Pool initializer: route report_progress() in this worker to the shared counter."""
    global _report

    def report(fraction):
        with counter.get_lock():
            counter.value += fraction
    _report = report


def report_progress(fraction):
    """Called from inside a task run by `run_parallel`: `fraction` (0..1) more of this task is
    done. Outside run_parallel it does nothing. When the task runs in this process (no pool),
    this is also where a GUI Stop request takes effect.

    :raises InterruptedError: the task runs in this process and Stop was requested
    """
    if _report is not None:
        _report(fraction)


class _ProgressMeter:
    """Command-line meter (pytomo.utils.tqdm's format) and the GUI progress bar, fed with the
    number of tasks done so far (a float: running tasks report fractions of themselves)."""

    def __init__(self, n_tasks, progress, weight, desc):
        from pytomo.utils.tqdm import StatusPrinter, format_meter
        self._format = format_meter
        self._printer = StatusPrinter(sys.stderr)
        self.n_tasks, self.progress, self.weight = n_tasks, progress, weight
        self.prefix = desc
        self.t0 = time.time()
        self.done = 0.0
        self.update(0.0)

    def update(self, done):
        done = min(max(done, self.done), self.n_tasks)
        self.done = done
        self._printer.print_status(self.prefix + self._format(int(done), self.n_tasks, time.time() - self.t0))
        if self.progress is not None:
            self.progress.setStageFraction(done / self.n_tasks, self.weight)

    def close(self):
        self._printer.print_status('')
        sys.stderr.write('\r')


def _terminate_pool(pool, timeout=10.):
    """pool.terminate(), but never blocking the caller for more than `timeout` seconds.
    Terminating can hang inside CPython's Pool (it joins a task-feeder thread that may be
    blocked writing into a pipe no worker reads any more); a GUI Stop must still return.
    terminate() kills the workers before that join, so a pool given up on here has no
    process left running, only a stuck thread. terminate() is also the pool's exit
    finalizer, which runs only once, so interpreter shutdown does not hang on it again."""
    import threading
    t = threading.Thread(target=pool.terminate, name='pool-terminate', daemon=True)
    t.start()
    t.join(timeout)
    if t.is_alive():
        print('Warning: the worker pool did not shut down cleanly within %gs; '
              'its worker processes were killed, continuing' % timeout)


def run_parallel(func, tasks, n_workers=1, progress=None, desc='', weight=1):
    """Apply `func` to every task, in a pool of `n_workers` processes (in this process if
    `n_workers` <= 1), with a progress meter that moves while the tasks run.

    Every task is dispatched on its own, at most one per worker at a time, and completed tasks
    are collected as they finish; a task reports progress from inside itself with
    `report_progress` (linear_methods does so after every minimum-Fisher iteration). So
    progress advances gradually, not only once all of the tasks are done. Both the
    command-line meter and the GUI's progress bar (`progress.setStageFraction`) show it.

    A GUI Stop request (`interruption_requested`) is checked every 0.1 s while a pool runs,
    and the pool is then terminated, so the worker processes stop at once; without a pool
    it is checked in every `report_progress` call and between tasks.

    :param callable func: picklable function applied to one task
    :param tasks: sequence of tasks, each passed to `func` on its own
    :param int n_workers: number of worker processes; <= 1 runs everything in this process
    :param progress: optional GUI ``IterateProgress``
    :param str desc: description for the command-line meter
    :param float weight: how many of `progress`'s steps this stage counts for

    :raises InterruptedError: Stop was requested; the pool, if any, is already terminated
    :returns list: `func`'s result for every task, in task order
    """
    global _report
    tasks = list(tasks)
    n_tasks = len(tasks)
    results = [None] * n_tasks
    meter = _ProgressMeter(n_tasks, progress, weight, desc)
    try:
        if n_workers <= 1 or n_tasks <= 1:
            n_done = 0.0

            def report(fraction):
                nonlocal n_done
                if interruption_requested():
                    raise InterruptedError('Externally interrupted!')
                n_done += fraction
                meter.update(n_done)

            _report = report
            try:
                for i, task in enumerate(tasks):
                    if interruption_requested():
                        raise InterruptedError('Externally interrupted!')
                    results[i] = func(task)
                    n_done = i + 1.0
                    meter.update(n_done)
                    gc.collect()
            finally:
                _report = None
            return results

        counter = multiprocessing.Value('d', 0.0)
        n_workers = min(n_workers, n_tasks)
        pool = multiprocessing.Pool(n_workers, initializer=_init_worker, initargs=(counter,))
        terminated = False
        try:
            todo = iter(range(n_tasks))
            pending = {}
            # At most one task per worker: a task is handed over only when a worker is free
            # to read it. A task carries the whole geometry matrix, so any extra queued one
            # filled the pipe and blocked the pool's task-feeder thread mid-write; once Stop
            # killed the workers nothing read that pipe again, and Pool.terminate(), which
            # joins the feeder, hung forever (GUI stuck at STOPPING...).
            for i in todo:
                pending[i] = pool.apply_async(func, (tasks[i],))
                if len(pending) >= n_workers:
                    break
            n_done = 0
            while pending:
                if interruption_requested():
                    raise InterruptedError('Externally interrupted!')
                next(iter(pending.values())).wait(0.1)
                for i in [i for i, r in pending.items() if r.ready()]:
                    results[i] = pending.pop(i).get()      # re-raises a task's exception here
                    tasks[i] = None                        # let its data be freed
                    n_done += 1
                    j = next(todo, None)
                    if j is not None:
                        pending[j] = pool.apply_async(func, (tasks[j],))
                # a finished task may not have reported all of itself: never show less than that
                meter.update(max(counter.value, n_done))
            pool.close()
        except BaseException:
            _terminate_pool(pool)   # Stop or a failed task: do not leave workers running
            terminated = True
            raise
        finally:
            if not terminated:
                pool.join()
        return results
    finally:
        meter.close()
