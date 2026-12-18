#!/usr/bin/env python
# -*- coding: utf-8 -*-

import numpy as np
#from  matplotlib.pyplot import *
from  scipy import sparse
from pytomo.core.annulus import get_rho_field_mat
from pytomo.core.mat_deriv_B import calculate_theta_angle, get_coord
from scipy.linalg import qr, solve_triangular
from scipy import sparse
from pytomo.shared_modules import delete_sparse, blur_image, debug
from scipy.interpolate import interp2d
import time

class QR_sparseT():  # it is much faster than to evaluate it directly 
        def __init__(self,A,B):
            self.A = A
            self.B = B
        def __mul__(self,x):
            return self.A*(self.B*x)

class QR_sparse:  # it is much faster than to evaluate it directly 
    """ primitive class with basic operations simulationg a sparse matrix"""
    def __init__(self,r, A,permut=None):

        
        
        self.r = sparse.csc_matrix(r)
        
        corr_ind = np.where(np.abs(self.r.diagonal())>1e-2)[0]

        self.r = self.r[corr_ind][:,corr_ind]
                                                                                                                                                                                                            
        if not permut is None:
            permut = permut[corr_ind ]

        ir = solve_triangular(self.r.todense(),np.eye(*self.r.shape),check_finite=False,overwrite_b=True)

        ind = np.argsort(permut)
        self.A = sparse.csc_matrix(A)[:,np.sort(permut)]

        self.ir = ir[ind,:]
        
        self.permut = permut
        self.int_permut = ind

        self.ir[np.abs(self.ir)<1e-10] = 0 #remove 'noise'
        self.ir = sparse.csc_matrix(self.ir)
        
        self.A.data = self.A.data.astype(np.single,copy=False)
        self.r.data = self.r.data.astype(np.single,copy=False)
        self.ir.data = self.ir.data.astype(np.single,copy=False)

        
        self.T = QR_sparseT(self.ir.T,self.A.T)
        self.shape = self.A.shape
        
        
 
        
        
    def __mul__(self,x):
        return self.A*(self.ir*x)

    def todense(self):
        return self.A*self.ir


def generalized_abel_transform(tokamak,tvec,N_r,N_a,cos_com,sin_com):
    
    extrapolate = 1.01
    M = get_rho_field_mat(tokamak, np.mean(tvec), extrapolate=extrapolate)

    R,Z = np.meshgrid(tokamak.xgrid, tokamak.ygrid)
    rhop,rc, zc = tokamak.mag_equilibrium(tvec,return_mean=True,surf_slice=slice(0,1))
    rc,zc = np.mean(rc),np.mean(zc)
    theta = np.arctan2(Z-zc,R-rc)
    theta = theta.ravel(order='F')[:,None]
    #ensure that in the middle point will be only N pixels
    M_min = np.sort(M.ravel())[N_a]  #else the problems with singularity of the transformation will rise. 
    M-= M_min
    M[M<0] = 0
    

    M[M==M.max()] = M[M!=M.max()].max()

    # interpolate on abel pixels
    M /= np.amax(M)
    c = 1.3
    M = np.tan(M*c)/np.tan(c)
    M**= 0.7


    M *= N_r

    M = M.ravel(order='F')


    M_0 = np.floor(M)
    M_1 = 1- M + M_0
    M_2 = M - M_0

    n_mag = int(np.amax(M_0))
    npix = tokamak.nx*tokamak.ny

    ##build a directly sparse transformation matrix 
    i_ind = []
    j1_ind,j2_ind = [],[]
    data1,data2 = [],[]
    
    
    for  i in range(n_mag):
        #function constant in angle but with triangular profile in radial direction
        ind = np.where(M_0 == i)[0]
        i_ind.append(ind)
        j1_ind.append(np.ones_like(ind)*max(0,i-1))
        j2_ind.append(np.ones_like(ind)*i)

        data1.append(M_1[ind])
        data2.append(M_2[ind])
        


    Transform = sparse.csc_matrix((np.hstack(data1), np.c_[np.hstack(i_ind),np.hstack(j1_ind)].T),shape=(npix, n_mag))
    Transform = Transform+sparse.csc_matrix((np.hstack(data2), np.c_[np.hstack(i_ind),np.hstack(j2_ind)].T),shape=(npix, n_mag))
    Transform_N = [Transform, ]
    
    for  n in range(N_a):
        if sin_com:Transform_N.append(sparse.spdiags(np.sin((n+1)*theta.T),(0,),npix, npix)*Transform)
        if cos_com:Transform_N.append(sparse.spdiags(np.cos((n+1)*theta.T),(0,),npix, npix)*Transform)
 
    Transform = sparse.hstack(Transform_N)
  
    try:
        from spqr.spqr import qr_sparse_r 
        r,e = qr_sparse_r(Transform)
    except Exception as E :
        debug( 'Warning sparseQR is not working! dense QR will be used')
        debug(str(E))
        if sparse.issparse(Transform):
            Transform = Transform.todense()
        r, = qr(Transform,overwrite_a=True,mode='r',check_finite=False)
        r = np.single(r[:r.shape[1],:])
        T = sparse.csc_matrix(np.single(Transform))
        e = np.arange(r.shape[1])
        
    T = QR_sparse(r,Transform,e)
    return T





def global_basis_transform(basis,tokamak, tvec, N_r,N_a,cos_com,sin_com):

    from pytomo.utils.zernike import zernike, bessel, polynom
    from pytomo.core.annulus import get_bd_mat
    transform = {'zernike': zernike, 'bessel': bessel, 'polynom': polynom}[basis]


    extrapolate = 1.01

    nx = tokamak.nx
    ny = tokamak.ny

    rho = get_rho_field_mat(tokamak, tvec.mean(), extrapolate=extrapolate)
    rho /= np.amax(rho)
    
    R,Z = np.meshgrid(tokamak.xgrid, tokamak.ygrid)
    rhop,rc, zc = tokamak.mag_equilibrium(tvec,return_mean=True,surf_slice=slice(0,1))
    rc,zc = np.mean(rc),np.mean(zc)
    theta = np.arctan2(Z-zc,R-rc)
    
    BdMat = get_bd_mat(tokamak, time = tvec.mean())
    mask = np.isnan(rho) | np.array(rho == np.amax(rho)) | BdMat.reshape(ny,nx,order='F')


    Transform = []
    for ia in range(N_a+1):
        for isgn in [-1,1]:
            if isgn == -1 and ia == 0:
                continue
            if not cos_com and isgn == 1 and ia!= 0:
                continue
            if not sin_com and isgn == -1:
                continue
            
            for ir in range(N_r):

                if basis == 'zernike' and ((ir-ia*isgn)%2!=0 or np.abs(ia)>ir):
                    continue
                    
                z = np.asarray(transform(ir,ia*isgn,rho,theta,N_r))
                z[mask] = 0

                z = z.ravel(order='F')
                Transform.append(z)              


    Transform = np.vstack(Transform).T
   
     # orthogonalize base, slow.. 
    Transform_,R = qr(Transform,overwrite_a=True,mode='economic',check_finite=False,pivoting=False)  


    Transform_ = Transform_.astype('single')
    Transform_[:,np.abs(np.diag(R))>1e-6*R[0,0]]  #remove very colinear vectors
    Transform = sparse.csc_matrix(Transform_,copy=False)

    return Transform
 
