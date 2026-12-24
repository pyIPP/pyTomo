"""Prepare geometry and data for the tomography inversion."""

from copy import deepcopy

import numpy as np
from scipy import sparse
from scipy.sparse import spdiags

from pytomo.core.annulus import get_bd_mat


def prepare_inputs(Tok, data, error_all, dets, tvec, Tmat, normData, G0, reg_params,boundary,regularization):
    
    """Normalize data and geometry and prepare the inversion inputs.

    Prune the geometry outside the boundary, construct smoothing matrices and
    optionally add virtual boundary measurements. Return the matrices, boundary
    coordinates, normalized data and errors, times and transformed initial guess.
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

    #compute averadge position of the magnetic axis
    if hasattr(Tok, 'mag_axis') and Tok.mag_axis != None:
        T = np.linspace(tvec.min(), tvec.max(),100)
        rc = np.ones_like(tvec)*np.mean(np.interp(T,Tok.mag_axis['tvec'],Tok.mag_axis['Rmag']))
        zc = np.ones_like(tvec)*np.mean(np.interp(T,Tok.mag_axis['tvec'],Tok.mag_axis['Zmag']))
        np.c_[rc,zc].T
        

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
    if boundary>0 and Tok.transform_index == 'none':  #if boundary is nonzero, uses the value as precision, recommended value is 50-100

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
