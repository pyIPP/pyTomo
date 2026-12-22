#!/usr/bin/env python
# -*- coding: utf-8 -*-

#from matplotlib.pylab import *

import numpy as np
import matplotlib.pyplot as plt
import time
from scipy import sparse
from pytomo.shared_modules import (prepare_inputs, create_derivation_matrix, make_postprocessing,
                                   debug, report_progress)
import scipy.ndimage as ndi
from scipy.optimize import nnls, _nnls
from pytomo.core.annulus import get_bd_mat
from pytomo.core.sparse_cholesky import ldl, to_dense, CholmodError, CholmodWarning
#from scikits.sparse.cholmod import cholesky,CholmodWarning,CholmodError
from  scipy.linalg import qr, qr_multiply, solve_triangular, cholesky_banded,eigh,svd, inv,lstsq,pinv
from scipy.sparse.linalg import svds, eigsh
import warnings


#datatype used to represent the solution

def linear_methods(Tok,input_parameters, data, error, tvec, Tmat,dets, normData,G0, reg_params, boundary,
                    regularization, solver, reconstruct, ifishermax, postprocessing = False,
                    calib_stats=None):
    """
    Pixel tomography based on SVD with anisotropic smoothing.
    This algorithm identify boundaries and create virtual sensors on boundary,
    prepare matrices of derivation, rescale and renormalize all its (Tmat, data, error)
    
    All methods are optimized for npix >> ndets! if is it not true, the algorithms
    will not be efficients, and it is necessary to modify them. 



    :param class tok: ``Class`` of  tokamak with all important data.
    :var double boundary:    If non-zero allow smoothing with boundary => 
    The reconstruction will be zero on the boundary,  Set the pressure forcing
    reconstruction to be zero on boundary. Precision of the virtual senzors (boundary) is min(sigma)/X.
    :param int regularization: Apriory smoothing used for minimalization
    :param bool reconstruct: Perform tomographic reconstruction
    :param bool postprocessing: Perform postprocessing --  entropy, smoothness
    :param dict calib_stats: if given ('cam': camera of each row of data, 'ncam'), filled
        with this block's terms of the camera self-calibration (core.self_calibration)
    :var double danis:    Ratio of anisotropic matrices, B = n*Bperp+1/n*Bpar  => 
    The smaller number the more will reconstruction follow the field For MFI is recommended 0.2, for MDIFF < 0.1
    :var spmatrix diam,diar,dial,diao,diau: Sparse matrices of derivation (elementar directions)


    :var spmatrix Err:  Square root of variation matrix
    :var spmatrix fs:   Normalised data
    :var spmatrix Ts:   Normalised geometry matrix

    :var spmatrix H:    Final version of derivation matrix
    :var list Bmat:     List of smoothing matrices


    .. sectionauthor:: Tomáš Odstrčil <tomasodstrcil@gmail.com>
    .. sectionauthor:: Michal Odstrčil <michalodstrcil@gmail.com>

    
    """
   
    if np.any(np.isnan(error)):
        raise Exception('NaNs in the  errorbars!')
    if np.any(~np.isfinite(data)) :
        raise Exception('NaNs in the data !')
    if np.all(~np.isfinite(error)) :
        raise Exception('all errors are infinity')
    
    global nx, ny, tokamak
    nx = Tok.nx
    ny = Tok.ny
    tokamak  = Tok


    tsteps = len(tvec)
    #rgmin = 1e-4  # very important constant, affects stability of SVD/QR

    t_all = time.time()

    Steps = ifishermax
    

    if input_parameters['main_run'] and input_parameters['rotation_tomography']:
        Steps = 2
    

    bound = False #boundary will be introduced to H matrix in order to make H regular and reduces rank of T

    Bmat,BdMat,bnd, Ts, fs,err,tvec, G  = prepare_inputs(Tok, data, error,dets, tvec, Tmat, normData, G0, reg_params,bound, regularization)
                        
    ndets = np.size(fs, 0)
   

    for step in range(Steps):  # minfisher iterations !!!
        if step:
            report_progress(1 / Steps)   # previous iteration done (run_parallel's progress meter)
        t = time.time()
        
 
        debug('\n======== Linear method -  step === %i' % (step+1))

        H = create_derivation_matrix(G, Bmat,BdMat, regularization, reg_params['danis'], Tok )
        


        last_step = (step == Steps-1)

        H = H.tocsc()
        

        if Tok.transform_index == 0 and boundary > 0:
            H =  H + sparse.spdiags(BdMat*np.sinh(np.maximum(0,boundary))/1000, 0, nx*ny, nx*ny,format='csc')
       
       
       
       
        solvers = {'svd2': PresolveSVD3, 'qr': PresolveQR}
        
   
        debug('--------Prepare - time  %g' % (time.time()-t))

        
       

        decomposition = solvers[solver](Ts,H, Tok.nx,Tok.ny,ndets,BdMat)
        debug('--------Decomposition - time  %g' % (time.time()-t))


        if reconstruct:
            debug('Linear method solving')
            g_fract_0 = None
            
            #input_parameters
            use_gcv = False
            lam_method = input_parameters['lambda_solver']
            positive_constrain = input_parameters['positive_constrain']

            try: g_fract_0 = float(input_parameters['lambda_solver'])
            except: pass

            error_scale = input_parameters['error_scale']
            rapid_solver = input_parameters['rapid_solver']
            
         
            estimate_sigma = input_parameters['estimate_sigma']
            G,retro, chi2,g,SigmaGsample = SolveLinearMetods( decomposition,tvec,
                        fs,ndets,dets, normData/Tok.normTmat,Ts,H,BdMat, error_scale,
                        last_step,lam_method,positive_constrain,
                        g_fract_0,rapid_solver, input_parameters,estimate_sigma,
                        input_parameters['lambda_up_lim'],input_parameters['lambda_low_lim'])
           
   
            wrong_dets = decomposition['wrong_dets']
            #BUG  not compatible wit QR!!
            U = decomposition['U']
            R = 1 if not 'R' in decomposition else decomposition['R']
            
            debug('Compute emissivity ')
            #Emis = FastLinEmisivity(decomposition,  fs, normData/Tok.normTmat, tsteps)

            debug('--------Solve - time  %g' % (time.time()-t))
            
            if debug:
                resid = np.linalg.norm(fs[~wrong_dets]-U*(np.transpose(R)*(R*(U.T.dot(fs[~wrong_dets]).T).T)))/np.linalg.norm(fs)
                resid_ = np.linalg.norm(fs-(Ts*G))/ np.linalg.norm(fs)
                debug( '%d. pass - unexplainable data: %.1f%%, unexplained data %.1f%%'%(step+1,resid*100, resid_*100))
                
            


    if calib_stats is not None and reconstruct:
        from pytomo.core.self_calibration import calibration_normal_matrix
        calib_stats.update(calibration_normal_matrix(decomposition, fs, g,
                                                     calib_stats['cam'], calib_stats['ncam']))

    report_progress(1 / Steps)
    debug('--------Linear method solution - time  %g' % (time.time()-t_all))
    
    
    G *= normData[None,:]/Tok.normTmat   #rescaling

    if Tok.transform_index in [0,4]:
        G[BdMat] = 0  #no emissivity out of the boundary (this emissivity is not contributing to retrofits!)
        if not SigmaGsample is None: 
            SigmaGsample[BdMat] = 0 
    

    retro *= normData[:,None]

    #set corrupted points and points with super large errorbars (also corrupted) to zero
    
    ind = np.where(~np.array(np.isfinite(err.diagonal()))[0] | np.all(np.abs(retro)<1e-5,0))[0]

        
    retro = np.asarray(err*retro.T).T
    
    if np.size(ind): 
        retro[:,ind] = (Tmat[ind]*(tokamak.Transform*G)).T


    
    


    return tvec, G, chi2, g, retro, [bnd]*tsteps,SigmaGsample





#def PresolveQR_(L,C, nx,ny,ndets):
    #"""
    #Source:N Terasaki, Y Hosodab, M Teranishia and N Iwamaa, Linear algebraic algorithms for high speed and stable reconstruction of plasma image
    #Y. Hosoda and T. Torii, A direct method for ill-posed linear operator equations--truncated least-square least-norm solutions

    #:param spmatrix L: Geometry matrix
    #:param spmatrix C: Smoothing matrix



    #"""
    #from scikits.sparse.cholmod import cholesky
    #from  scipy.linalg import qr, qr_multiply, solve_triangular

    
    
    #wrong_dets = np.squeeze(np.array(L.sum(1)==0))
    #L = L[np.where(~wrong_dets)[0],:]
    #M = min(np.sum(~wrong_dets),ndets )

    ##try:
        ##from sparsesvd import sparsesvd
        ##ut, s, vt = sparsesvd(L.tocsc(),np.size(L,0)) 
    ##except:
        ##print 'sparsesvd has failured'

        ##from scipy.sparse.linalg import svds
        ##ut, s, vt = svds(L.tocsc(),np.size(L,0)-1)  #BUG reconstruct only M-1 eigenvectors!
        ##ind = np.where(np.isfinite(s) & (s>1))[0][::-1]
        ##ut,s,vt = ut[:,ind].T,s[ind],vt[ind,:]
 

    #factor = cholesky(C) #C must by  regular
    
    #D = factor.D()
    
    #invsqrtD = sparse.spdiags(1/np.sqrt(D),(0,),len(D),len(D))
    ##t = time.time()
    ##vt = factor.apply_Pt(factor.solve_Lt(invsqrtD*vt.T)).T
    ##vt = (invsqrtD*factor.solve_L(factor.apply_P(vt.T))).T
    ##zero_ind = np.all(vt==0,axis=0)
    ##vt = vt[:,~zero_ind]

    ##vt = factor(vt.T).T
    #
    #

    ##wrong_dets = np.sum(np.fabs(ut),0) < 1e-8

    ##ut = ut[:,~wrong_dets]                           # remove zero columns
    ##LC =  np.dot(vt.T,(ut*s[:,None])).T    #L*C^-1  slow 
    
    #L = L.tocsr()
    #LC = invsqrtD*factor.solve_L(factor.apply_P(L.T))
    #LC = LC.T.toarray()

    #zero_ind = np.all(LC==0,axis=0)
    #LC = LC[:,~zero_ind]
    #
    #

    #Q1,S1,P = qr(LC.T, mode='economic',pivoting=True)       # 1. QR
    #S1_,P_ = qr(LC.T, mode='r',pivoting=True, check_finite=False) 
    ##allclose(LC.T[:, P], np.dot(Q1, S1))
    ##allclose(LC.T, np.dot(Q1, S1[:, P]))
    #
    #
    

    #D = np.diag(S1)                # diagonal values are not sorted!


    #S1 = S1/D[:,None]
    #S1 = S1[:,np.argsort(P)]


    #Q2,R2 = qr(S1.T, mode='economic')   # 2. QR

    #M =  D[:,None]*R2.T/D[None,:]


    ##Q3,R = qr(M, mode='economic')       # 3. QR

    ##V = np.dot(Q1,Q3) 
    #V_,R = qr_multiply(M, Q1, mode='right') # 3. QR


    #U = Q2

    #DR = np.diag(R)

    #R  = D[:,None]*R.T/(D*DR)[None,:]   # lower triangular now!

    #D = D*DR   

    ##V = factor(V).T     
    #V = np.zeros((len(zero_ind),V_.shape[1]))
    
    #
    #
    #V[~zero_ind,:] = V_
    
    #V = factor.apply_Pt(factor.solve_Lt(invsqrtD*V)).T

    ##U = np.dot(U,np.linalg.inv(R.T)).T 
    #U = solve_triangular(R,U.T,lower=True,unit_diagonal=True,overwrite_b=True) 
    ##U is not ortonormal anymore! bot it is not problem in the next solution

    #debug( 'PresolveQR done ')

    ##PlotBaseVectors({'U':U , 'V':V , 'D':D, 'R':R, 'wrong_dets':wrong_dets}, 44,66)
    ##D can be also negative!!!!
    #return {'U':U , 'V':V , 'D':D, 'R':R, 'wrong_dets':wrong_dets}






def PresolveQR(L,C, nx,ny,ndets,BdMat):
    """
    Source:N Terasaki, Y Hosodab, M Teranishia and N Iwamaa, Linear algebraic algorithms for high speed and stable reconstruction of plasma image
    Y. Hosoda and T. Torii, A direct method for ill-posed linear operator equations--truncated least-square least-norm solutions

    :param spmatrix L: Geometry matrix
    :param spmatrix C: Smoothing matrix



    """
    #from scikits.sparse.cholmod import cholesky

    #debug( 'PresolveQR')
    
    
    
    wrong_dets = np.squeeze(np.array(L.sum(1)==0))
    L = L[np.where(~wrong_dets)[0],:]
    m = min(np.sum(~wrong_dets),ndets )

    #try:
        #from sparsesvd import sparsesvd
        #ut, s, vt = sparsesvd(L.tocsc(),np.size(L,0)) 
    #except:
        #print 'sparsesvd has failured'

        #from scipy.sparse.linalg import svds
        #ut, s, vt = svds(L.tocsc(),np.size(L,0)-1)  #BUG reconstruct only M-1 eigenvectors!
        #ind = np.where(np.isfinite(s) & (s>1))[0][::-1]
        #ut,s,vt = ut[:,ind].T,s[ind],vt[ind,:]
 
    

    
    #factor = cholesky(C) #C must by  regular

    try:
        factor = ldl(C)
    except (CholmodError, CholmodWarning):
        #solve case when B is singular
        C_trace = C.diagonal().sum()
        factor = ldl(C, C_trace*1e-18)
    
    D = factor.D()
    
    invsqrtD = sparse.spdiags(1/np.sqrt(D),(0,),len(D),len(D))

    #vt = factor.apply_Pt(factor.solve_Lt(invsqrtD*vt.T)).T
    #vt = (invsqrtD*factor.solve_L(factor.apply_P(vt.T))).T


    #LC =  np.dot(vt.T,(ut*s[:,None])).T    #L*C^-1  slow 
    
    L = L.tocsr()
    LC = to_dense(invsqrtD @ factor.solve_L(factor.apply_P(L.T)))

    zero_ind = np.all(LC==0,axis=1)
    LC = LC[~zero_ind,:]


    S1,P = qr(LC, mode='r',pivoting=True, check_finite=False)      #20ms        # 1. QR
    
    S1 = S1[:m,:]
    #P = P[:]

    D = np.diag(S1)            


    S1 = S1/D[:,None]
    S1 = S1[:,np.argsort(P)]


    Q2,R2 = qr(S1.T, mode='economic',check_finite=False,overwrite_a=True)       # 2. QR

    M =  D[:,None]*R2.T/D[None,:]


    #Q3,R = qr(M, mode='economic')       # 3. QR

    #V = np.dot(Q1,Q3) 
    #V_,R = qr_multiply(M, Q1, mode='right') # 3. QR
    R, = qr(M,mode='r',check_finite=False,overwrite_a=True)                    # 3. QR


    U = Q2

    DR = np.diag(R)

    R  = D[:,None]*R.T/(D*DR)[None,:]   # lower triangular now!

    D = np.abs(D*DR)    #make it positive (there is a freedom in the definition of sign )
    
    
    U = solve_triangular(R,U.T,lower=True,unit_diagonal=True,overwrite_b=True) 
    #U is not ortonormal anymore! bot it is not problem in the next steps of the solution


    V = np.zeros((L.shape[1],len(D) ),dtype=np.single)

    V[~zero_ind,:] = np.dot(U/D[:,None],LC.T).T  #10ms
    
     #theoreticaly this integration step can be applied later on the final solution, it will be  faster( but just about just 20% on total)
    V = factor.apply_Pt(factor.solve_Lt(invsqrtD @ V)).T
    U = U.T
    
    #plot(D)
    #show()
    

    return {'U':np.matrix(U,copy=False) , 'V':np.matrix(V,copy=False) , 'D':D, 
                'R':np.matrix(R,copy=False), 'wrong_dets':wrong_dets}







def PresolveSVD3(K,B,nx,ny, ndets,BdMat):
    """
    :param spmatrix K: Geometry matrix
    :param spamtrix B: Smoothing matrix D.T*D
    Solve SVD by cholesky and svd decomposition. 
    
    BUG Slow due to some bug in cholmod :( ???????

    """
    #T = time.time()
    #print K.shape,ndets

    wrong_dets = np.squeeze(np.array(K.sum(1)==0))
    
    if np.all(wrong_dets):
        raise Exception('Something is wrong with normalized geometry matrix')
        
        
        
    K = K[np.where(~wrong_dets)[0],:]  #1.2ms
    k = min(np.sum(~wrong_dets),ndets,K.shape[1] )
    


    #print K.shape
    #exit()
    #B = B*1e4
    #K = K*1e2
    #solve generalized eigen value problem K.T*K*x = lambda*C*x


    if not debug: warnings.filterwarnings("error")

    
    
    #null = B*np.ones(2400)==0
    B_trace = B.diagonal().sum()
    #singular = np.abs(np.sum( B *(B.sum(1).T==0).T)/B_trace)  <1e-20
    
    
    
    #np.save('B',B)
    #from scikits.sparse import cholmod
        
       
    #B = np.load('B.npy').item()
    #from scikits.sparse.cholmod import cholesky
    #T = time.time()
    #%timeit cholesky(B, mode = 'simplicial')
    #print  time.time()-T
    
    #print K.shape
    #print  'init', time.time()-T
    T = time.time()
    try:
        #assert ~singular, 'singular matrix'
        F = ldl(B) #5ms!!
    except (CholmodError, CholmodWarning):
        #solve case when B is singular
        F = ldl(B, B_trace*1e-18)
        #pass
        
        
    #print  'cholesky',time.time()-T
    T = time.time()

        
    if not debug: warnings.resetwarnings()
    
    if sparse.isspmatrix_csc(K):   K = K.tocsr()
    LPK = F.solve_L(F.apply_P(K.T))  #8ms
    #print 'solved L', time.time()-T

    #D = 
    
    
    #invsqrtD = sparse.spdiags(1/np.sqrt(D),(0,),len(D),len(D))
    zero_ins = np.asarray(LPK.sum(1)==0).ravel()|(F.D()<=0)
    #pcolormesh(F.apply_Pt(double(zero_ins)).reshape(ny,nx,order='F')+BdMat.reshape(ny,nx,order='F'))
    #figure()
    #pcolormesh(BdMat.reshape(ny,nx,order='F'))
    #show()

        
    
    LPK = to_dense(LPK) #2.5ms
        
    LPK = LPK[~zero_ins].T  #.5ms
    #LPK_ = (invsqrtD*LPK_).T
    #print  'F.solve_L',time.time()-T
    T = time.time()

    #LPK_ = LPK.toarray()  #memory consuming 
    sqrtD = np.sqrt(F.D()[~zero_ins])
    
    
    #print 'to array'
    
    
    LPK/= sqrtD

    
    #LPK_ = (invsqrtD*LPK_).T.toarray()  #LC^-1

    #calculate only for nonzero coloumns of LPK_ matrix

    #LPK = LPK.astype('float32')
    #del LPK_
    #LPK = LPK.toarray()

    #LPK = LPK.T

    
    #from scipy.sparse.linalg import svds

    #u, s, vt = svds(LPK,k-1)  #BUG reconstruct only M-1 eigenvalues!!  
    #ind = np.where(np.isfinite(s) & (s>1))[0][::-1] #remove noise vectors
    #s = s[ind]
    #vt = vt[ind,:]
    #ut = u[:,ind].T
    
    
    
    
    #NOTE ugly way how to calulate fast SVD
    
    #t = time.time()
    #u,s,v = svd(LPK, full_matrices=False, overwrite_a=True, check_finite=False)

    #r, = qr(LPK, overwrite_a=False,mode='r', pivoting=False, check_finite=False)
    #r = r[:,:k]
    #u,s,v = svd(r, full_matrices=False, overwrite_a=True, check_finite=False)
    #invR = np.dot(v.T, u.T/s[:,None] )
    ##vt_ = np.dot(invR,LPK )
    #print time.time()-t
    #t = time.time()
    #tol = max(dim(m))*max(D)*.Machine$double.eps
#NOTE http://hackersome.com/p/arbenson/mrtsqr

    #T = np.ascontiguousarray(LPK.T)
    #np.dot(T.T, T)
    
    #from scipy.sparse.linalg import eigsh, svds
        #from scipy.sparse.linalg import svds

    #eigsh( LPK* LPK.T, k=k-1)
    #u, s, vt_ = svds(LPK,k-1)  #BUG reconstruct only M-1 eigenvalues!!  
    #print 'BUG!!!!!\!!'
    #u,s,vt_ = svd(LPK_, full_matrices=False, overwrite_a=True, check_finite=False)
    
    def fast_svd(A):

        transposed = False
        if A.shape[0] >  A.shape[1]:
            transposed = True
            A = A.T
            
            
        #T2 = time.time()

        LL = np.dot(A, A.T)  #Gram matrix
        #print  'Gram matrix',time.time()-T2
        #T2 = time.time()
  
        s,u = eigh(LL,overwrite_a=True, check_finite=False,lower=True)  
        #print  'eigh',time.time()-T2
        #T2 = time.time()

        del LL
        s,u = np.sqrt(np.maximum(s,0))[::-1], u[:,::-1] 

        try:
            rank = np.where(np.cumprod((np.diff(np.log(s[s!=0]))>-5)|(s[s!=0][1:]>np.median(s))))[0][-1]+2
        except:
            print(np.diff(np.log(s[s!=0])))
            for r in s: print(s)
         
    
        #rank = len(s)
        S = s[:rank]
        U = u[:,:rank]
        #rank = 

        VT = np.dot(U.T/S[:,None], A)  #slow...
        #print  'backprojection',time.time()-T2

        
        if transposed:
            return VT.T, S,U.T, rank
        else:
            return U,S,VT,rank 
        



    #T2 = time.time()
    
    #LPK = random.randn(200, 6000)
    
    
    #%timeit np.dot(LPK, LPK.T) 
    
    #print LPK.shape, type(LPK), LPK.dtype
    U,S,vt_, rank = fast_svd(LPK) #22ms
    
    #print  'fast_svd',time.time()-T2
    #T = time.time()
    
        
    
    
    
    del LPK

    #LL = np.dot(LPK_, LPK_.T)
    #s,u = eigh(LL,overwrite_a=True, check_finite=False,lower=True)
    ##print 'LL'

    #del LL
    #s,u = np.sqrt(np.maximum(s,0))[::-1], u[:,::-1]
    ##np.dot(u[:,:rank].T/D[:,None], LPK)
    ##ut = u[:,ind].T
    #
    #
    
    ##r = qr(np.ascontiguousarray(LPK.T),  mode='r',check_finite=False)

    ##from scipy.linalg import cholesky
    
    ##L = cholesky( np.dot(LPK, LPK.T),lower=False, overwrite_a=False, check_finite=False)
    ##U,S,V = svd(L, full_matrices=False, compute_uv=True, overwrite_a=True, check_finite=False)


    
    
    
    

    ##estimate the rank
    ##print s
    ##plot(s)
    ##show()  
    ##print np.where(np.cumprod((np.diff(np.log(s[s!=0]))>-5)))
    ##try:
    #rank = np.where(np.cumprod((np.diff(np.log(s[s!=0]))>-5)|(s[s!=0][1:]>np.median(s))))[0][-1]+2
    ##except:
        #
        #

    ##print 'BUG!!!!!!'
    ##rank-= 1
    ##valid_ind = slice(None, rank+1)
    
    #S = s[:rank]
    #U = u[:,:rank]
    
    ##if np.any(S == 0) or np.any(np.isnan(S)):
        #
        #
    #vt_ = np.dot(U.T/S[:,None], LPK_)  #slow...
    #del LPK_

    #print 'VT'

    #wrong_dets[~wrong_dets] |=~valid_ind
#print time.time()-t
    #t = time.time()

    #ordinary SVD (slow)
    #u, s_, vt_ = svd(LPK,  full_matrices=False,check_finite = False, overwrite_a=True)
    #print time.time()-t


    #valid_ind = np.isfinite(s)
    #valid_ind[valid_ind] &= s[valid_ind] > 0
    
    
    vt = np.zeros(( K.shape[1], len(S)) )
    
    
    
    #print vt_.shape, vt[:,~zero_ins].shape, vt.shape
    
    vt_ /= sqrtD
    vt[~zero_ins] = vt_.T
    #print 'VT2'
    #vt = np.ascontiguousarray(vt.T)

    #vt = vt.astype(single,copy=False)
    del vt_
    V = F.solve_Lt(vt) #7ms
    del vt
    V = F.apply_Pt(V).T #1.5ms
    #print 'Solve L'
    
    #print  'solve_Lt',time.time()-T
    T = time.time()


    #valid_ind = slice(0, np.where(s/s.max() > 1e-7)[0][-1]+1)
    #valid_ind = slice(None,None)
  
    #sort from the most important to the least
    #valid_ind = S > 1e-6
    #S =S
    #U = (K*V)[:,valid_ind].T/S[:,np.newaxis]
    #U = u.T
  ##V = V[:,valid_ind]
    #V = V.T

    
    
    
    
    
    #V = V[:,valid_ind]
    #define decomposition in the same form as for the other methods
    #U =  (K*V).T
    #V = V.T
    
    

    
    
    
    
    #U*S*V*B= K!!
    
    #iterative upgrade of the existing decompostion for a new B. But U is not orthogonal!? 
    #F = cholesky(B)
    #HK = np.asarray(F(K.T).T.todense())
    #V_ = np.dot(U.T/S[:,None],HK)
    #U_ = K*V_.T
    #D_ = S*np.linalg.norm(U,axis=0)
    
    
    #np.sqrt(B.diagonal().sum())/np.sum(S)
    #1/np.sqrt(np.linalg.inv((K*K.T).todense()).trace())/(1/np.sum(1/S))

    #S[0],S[-1]
    
    #np.dot(np.linalg.inv((K*K.T).todense()),K.T)
    #lmin = 1/np.sqrt(np.linalg.inv((K*K.T).todense()).trace())
    #lmax = np.sqrt(B.diagonal().sum())
    #fill =  B.nnz/float(nx*ny)
    #lmax = np.sqrt((square(K.data).sum())/B.diagonal().sum()*(nx*ny)**2)*20
    #lmin = np.sqrt((square(K.data).sum())/B.diagonal().sum()*nx*ny)/5
    #print 
    #print '======== =%.3e  %.3e, %.3e, %.3e'%( lmin,S[-1], lmax,S[0])#, np.sqrt(lmin*lmax)/np.median(S)
    
    #K_ = np.dot(np.dot(U,np.diag(1/S)),V)
    #print 'Decomposition accuracy',np.linalg.norm((K_* K.T)-np.eye(K.shape[0]))#-len(S)+rank
    #exit()


    
    
    #print   time.time()-T

    #exit()

    return {'K':K,'U':np.matrix(U,copy=False), 'V':np.matrix(V,copy=False) , 'D':S, 'wrong_dets':wrong_dets}


def FindNegLocMin(image,lim,neighborhood_size=5):

    if np.all(image >= -lim):
        return []
    
    data_min = ndi.filters.minimum_filter(image, neighborhood_size)
    minima = (image == data_min)&(image < -lim)
    ind_minima = np.where(minima)
    active_set = np.ravel_multi_index(ind_minima,image.shape,order='F')

    return active_set

 
 
 
 
 
 
def ForcePositivity(E,W,g,V,D,prod,resid,ndets,BdMat,chi2,tokamak):
    
    from scipy.optimize import nnls
    
    #find positive solution in the subspace of solutions descrived by basis V

    #minimise |T*g-f|^2+|Dx|^2+  where x > 0
    #using nonlinear minimizer
    # not other method was working or it was too slow. 

    
    for ts, iE in enumerate(E):
    
        if tokamak.transform_index not in [0,4]:
            iE = tokamak.Transform*iE
            BdMat = False
            
     
        lim = iE[iE>0&~BdMat].mean()/3
        
        from scipy.optimize import minimize
        
        A = (W[ts]/D)*V.T/lim
        A[BdMat] = 0
        wdg = W[ts]/D*np.exp(g[ts]/2)
        args = W[ts], wdg, prod[ts], A
            
   
        def cost_fun( x, w, wdg, p, A):
            
            cost = np.sum((w*x-p)**2)+np.sum((x*wdg)**2)
            img = A.dot(x)
            neg = img < 0
            cost += np.sum(img[neg]**2)
   
            jac = 2*(w**2*x-p*w+wdg**2*x)
            jac += 2*np.dot(A[neg].T,img[neg])
    
            return cost, jac
        
        out = minimize(cost_fun, prod[ts],jac=True, method='L-BFGS-B', args=args )   
 
        iE = np.dot(W[ts]*out.x/D, V)
     
        #inverse transformation
        E[ts] = tokamak.Transform.T*iE
        chi2[ts] =  (np.sum((prod[ts]-W[ts]*out.x)**2)+resid[ts])/ndets


    return E, chi2


def SolveLinearMetods(presolved_decomposition,tvec, S,ndets,dets, norm,L, H,BdMat,
                      error_scale,LastCycle, lam_method,positive_constrain,
                      g_fract_0,rapid_solver,inputs=None,estimate_sigma=True,lam_up=1,lam_low=0):
    """
    Algoritms that used preprocessed vectors, data and geometry matrix.

    Source: N Terasaki, Y Hosodab, M Teranishia and N Iwamaa

    :param dict presolved_decomposition: Dictionary with presolved vectors
    :param array S: measured data
    :param int tsteps: Number of time steps
    :param bool LastCycle: compute a GCV or chi2=1. In the other steps is used only guess
    :param bool full_reconstruction: calculate the emisivity profile

    """
    #t = time.time()
    
    

    #TODO plotting as a separate class
    global nx, ny, tokamak 
    #print 'LastCycle',LastCycle
    from os.path import expanduser
    #if LastCycle and debug: savez_compressed(expanduser('~')+'/tomography/H.npz',H=H)
    #print ' BUG!!!!!!!!   s'
    if g_fract_0 == None:
        g_fract_0 = .8   #default value 
        #use_chi2 = not use_gcv
    #else:  
        #use_chi2 = False

    t_total = time.time()

    wrong_dets = presolved_decomposition['wrong_dets']
    


    plotting=True
    #LastCycle = True
    plotting=False

    # small (ndets-sized) quantities in the solver precision, pixel-sized arrays in float32
    dtype = np.dtype((inputs or {}).get('solver_precision', 'float64'))
    U = presolved_decomposition['U'].astype(dtype)
    V = presolved_decomposition['V'].astype(np.float32)
    D = presolved_decomposition['D'].astype(dtype)
 
    #L_ = L[np.where(~wrong_dets)[0], :]
    #K_ = ((U*np.diag(1/D)*V))
    #print '\n\nDecomposition accuracy',np.linalg.norm((K_* L_.T)-np.eye(L_.shape[0]))#-len(S)+rank
    #exit()
    
    #PlotBaseVectors(V, nx,ny,Nmax=np.inf)

    if not np.all(np.fabs(D) > 0):
        print('undetected colinear dimensions!')
        ind = D == 0
        if not np.all(ind):D,V,U = D[ind],V[ind],U[:,ind]
        
        
        
        
    assert np.all(np.fabs(D) > 0), 'undetected colinear dimensions!'
    

    if 'R' in list(presolved_decomposition.keys()):   # QR decomposition
        R =  sparse.csc_matrix(presolved_decomposition['R'])
    else:
        R = 1               # it is universal for SVD and GEV
    
    tsteps = S.shape[1]
    S = S.astype(dtype)
    
 
    chi2 = np.zeros(tsteps)
    g = np.zeros(tsteps)
    doF = np.zeros(tsteps)
    retro = np.zeros((tsteps,ndets ),dtype=dtype)
    from scipy.stats.mstats import mquantiles


    g_min = 2*np.log(mquantiles(D,.1))-1
    g_max = 2*np.log(mquantiles(D,1))+1
    
    
    lam_low = min(g_fract_0, lam_low)
    lam_up  = max(g_fract_0, lam_up)

    g_lim_low,g0,g_lim_up = mquantiles(2*np.log(D),[lam_low,g_fract_0,lam_up])
    
    
    try:
        g0 = mquantiles(2*np.log(D), float(lam_method))[0]
        if float(lam_method) == 0: g0 = -50 
    except:
        pass  


         
    def w_i(g):
        w = 1./(1.+np.exp(g)/D**2)
        w[~np.isfinite(w)] = 0
        return w

        
    def Press(g, prod,resid=0,G0=None):
        #TODO how will be PRESS effected by nonzero resid? 
        
        
        w = w_i(g)
        u = np.array(U,copy=False)

        ind = np.einsum('ij,ij->i',u,u) < np.single(u.shape[1]*.1/u.shape[0])  #  np.diag(U*U.T) - smaller are wrong, linearly dependent? 

        if ind.any(): u = u[~ind]
        return np.sum((np.dot(u, (1-w)*prod)/np.einsum('ij,ij,j->i', u,u, 1-w))**2)/ndets
    
        #np.einsum('ij,ij,j->i', u,u, 1-w) it is np.diag(W*U*U.T) - 1-leverage- sensitivity of retrofit on these measurements
    
        #np.sum(U**2,1)
        
        
        

    def CurvLCurv(g, prod,resid=0):
        #curvature of the Lcurve
        w = w_i(g)
        g = np.exp(g)        

        a = np.linalg.norm(R*((w-1)*prod))**2+resid**2
        b = np.linalg.norm((w/D*prod))**2
        
        
        
        E = np.sum((D*prod)**2/(D**2+g)**3)

        kappa = (a*b/E-g*(a+g*b))/(a+g**2*b)**1.5
        
        return kappa

        
    def QuasiOpt(g, prod,resid=0):
        #Quaisi-Optimum algorithm  PC Hansen Matlab Regularization Tools
        w = w_i(g)
        return 1/(np.linalg.norm(prod/D*w*(1-w))*ndets) #BUG inversion is there to have a minimum!


    def GCV(g, prod,resid=0):
        #generalized crossvalidation
        w = w_i(g)
        #return 1/(1-np.mean(w))

        return (np.sum((R*((w-1)*prod))**2)+resid)/ndets/(1-np.mean(w))**2
    
    
    def AIC(g, prod,resid=0):
        #AIC criteriom

        w = w_i(g)
        n = np.size(prod)
        #k = len(w)-np.sum((1-w)**2)  #number of "parameters" 
        k = np.sum(w)
        chi2 = CHI2(g,prod,resid,bias=True,log_out=False)
        LnL = -.5*chi2*ndets-n*np.log(2*np.pi)/2
        
        return 2*k-2*LnL
        
        
        #ln_chi2 = CHI2(g,prod,resid,bias=True,log_out=True)
        #ln_chi2+= np.log(ndets)
        
        
        

        #return ndets*ln_chi2+2*k
    
    def AICc(g, prod,resid=0):
        #AICc is AIC with a correction for finite sample sizes.
        w = w_i(g)
        #k = len(w)-np.sum((1-w)**2)  #number of "parameters" 
        k = np.sum(w)
        n = np.size(prod)
        chi2 = CHI2(g,prod,resid,bias=True,log_out=False)
        LnL = -.5*chi2*ndets-n*np.log(2*np.pi)/2

        return -2*LnL+2*(k+1)*n/(n-k-2)
        #return -2*LnL+2*k*n/(n-k-1)

        
        #n = np.size(prod)
        #w = w_i(g)
        #k = len(w)-np.sum((1-w)**2)  #number of "parameters" 
        #ln_chi2 = CHI2(g,prod,resid,bias=True,log_out=True)
        
        ##BUG output can be negative!!
        #return n*ln_chi2+2*k*(k+1)/(n-k-1)
    
    
    def BIC(g, prod,resid=0):
        #BIC criteriom
        
        
        
        w = w_i(g)
        n = np.size(prod)
        k = len(w)-np.sum((1-w)**2)  #number of "parameters" 
        chi2 = CHI2(g,prod,resid,bias=True,log_out=False)
        LnL = -.5*chi2*ndets#-n*np.log(2*np.pi)/2
        
        return k*np.log(n)-2*LnL
    
    
        #n = ndets
        #w = w_i(g)
        #k = len(w)-np.sum((1-w)**2)  #nomber of "parameters" 
        #ln_chi2 = CHI2(g,prod,resid,bias=True,log_out=True)
        #ln_chi2+= np.log(ndets)

        #return n*ln_chi2+k*np.log(n)  #BUG zkontroolovat
    
    
    def CHI2(g,prod,resid,bias=True,log_out=False):
        #  discrepancy principle  - chi2
        #ndets = len(D) #BUG!!
        #w = 1/(1+ndets*np.exp(g)/D**2)
        w = w_i(g)
        #nDoF = ndets if bias else ndets-np.sum(w)
        nDoF = ndets  if bias else np.sum((1-w)**2)
        #nDoF = len(D)
        #resid = 0 #BUG but then chi2=0 does not always exist
        
        if  g < g_min-5:
            if log_out:
                return np.log(resid+ndets*np.sum((R*(prod/D**2))**2))+2*g
            else:
                return ndets*np.sum((R*(prod/D**2))**2)*np.exp(2*g)+resid
   
        if log_out:
            return np.log((np.linalg.norm(R*((w-1)*prod))**2+resid)/nDoF)
        else:
            return (np.linalg.norm(R*((w-1)*prod))**2+resid)/nDoF

    def FindMin(F, x0,dx0,prod,resid,tol=0.01):
        #stupid but robust minimum searching algorithm.

        fg = F(x0, prod,resid)

        while np.abs(dx0) > tol:
            fg2 = F(x0+dx0, prod,resid)
                                
            if fg2 < fg:
                fg = fg2
                x0 += dx0
                continue
            else:
                dx0/=-2.
                
        return x0, np.log(fg2)
    
    
        #g_gcv  = np.copy(g0)
        
        #dx0 = 1.0
        #asymptote = np.log(ndets*np.sum((R*(prod[ts]/D**2))**2))#+2*g_gcv

        #fg = np.log(GCV(g_gcv, prod[ts],resid[ts]))

        #while np.abs(dg) > 0.01:
            ##print dg, np.exp(g_gcv)
            #fg2 = np.log(GCV(g_gcv+dg, prod[ts],resid[ts]))
                                
            #if fg2 < fg:# and fg2 < asymptote+2*(g_gcv+dg):
                #fg = fg2
                #g_gcv += dg
                #continue
            #else:
                #dg/=-2

    #clf()
    #plot(w_i(g0))
    #show()
   
   
    #if LastCycle:
            
        
        
    gcv = 0
    g_gcv = 0
    
    S_ = S[~wrong_dets, :]  # remove not important  LOS 
    L_ = L[np.where(~wrong_dets)[0], :]

    #try:
        #prod = np.array(np.dot(S_.T,U))
    prod = np.array(U.T.dot(S_).T)

    #except:
    

    if tsteps > U.shape[1]:
        P = np.eye(U.shape[0])-(R*U.T).T*(R*U.T)
        resid = np.linalg.norm(np.dot(P.astype(np.single),S_) ,axis=0)**2 
    else:
        #print 
        
        
        resid = np.linalg.norm(S_-U*(np.transpose(R)*(R*prod.T)),axis=0)**2 
        #resid = np.linalg.norm(np.dot(P.astype(single),S_) ,axis=0)**2 

        
    resid += np.linalg.norm(S[wrong_dets,:],axis=0)**2 
    #resid[:] = 0


 
    for ts in range(tsteps):
        if (not LastCycle and not lam_method=='chi2') or not lam_method\
            in ['chi2','gcv','press','aic','aicc','bic','qoptimum'] :
            g[ts] = g0   

        
        if (lam_method=='gcv' and LastCycle) or plotting :
            #GCV  minimum finding algorithm 
            g_gcv, fgcv = FindMin(GCV, g0, 1,prod[ts],resid[ts])
            g[ts]  = g_gcv


        if (lam_method=='press' and LastCycle) or plotting :
            #PRESS  predicted sum of squares, a little slower than GCV
            g_press, fpress = FindMin(Press, g0,1,prod[ts],resid[ts])
            g[ts]  = g_press     
              
              
        if (lam_method=='aic' and LastCycle) or plotting :
            #AIC
            g_aic, faic = FindMin(AIC, g0,1,prod[ts],resid[ts])
            g[ts]  = g_aic

            
        if (lam_method=='aicc' and LastCycle) or plotting :
            #AICc
            g_aicc, faicc = FindMin(AICc, g0,1,prod[ts],resid[ts])
            g[ts]  = g_aicc
            

        if (lam_method=='bic' and LastCycle) or plotting:
            #BIC 
            g_bic, fbic = FindMin(BIC, g0,1,prod[ts],resid[ts])
            g[ts]  = g_bic
            
        if (lam_method=='qoptimum' and LastCycle) or plotting:
            #quasioptimum
            g_qopt, fqopt = FindMin(QuasiOpt, g0,1,prod[ts],resid[ts])
            g[ts]  = g_qopt 


            
        #g_tmp = logspace(g_min-10,g_max+10,100,base=np.e)
        #chi2_tmp = np.zeros(100)
        #chi2_tmp2 = np.zeros(100)
        #GCV_tmp = np.zeros(100)
        
        #for i in range(100):
                #w = 1/(1+g_tmp[i]/D**2)
                #chi2_tmp2[i] = CHI2(np.log(g_tmp[i]),prod,resid,False)
                #chi2_tmp[i] = CHI2(np.log(g_tmp[i]),prod,resid)
                #GCV_tmp[i]  = GCV( np.log(g_tmp[i]),prod,resid)
                
        #loglog(g_tmp,chi2_tmp)
        #loglog(g_tmp,chi2_tmp2)

        #loglog(g_tmp,GCV_tmp)
        #axhline(y=1)
        #axvline(np.exp(g_gcv))
        #show()
        
        
        if (lam_method=='chi2' and LastCycle) or plotting:

            if np.sum((R*prod[ts])**2)/ndets < 1+(.1) or resid[ts]/ndets > 1 :  #no root!
                g_chi2, g[ts], f_chi2 = g0,g0, CHI2(g0,prod[ts],resid[ts])
            else:   
                    g1 = g0 - .2
                    g2 = g0 + .2
                    # the derivative can be expressed analytically
                    fg1 = CHI2(g1,prod[ts],resid[ts],log_out=True)
                    fg2 = CHI2(g2,prod[ts],resid[ts],log_out=True)
                    
                    # very simple searching for chi2 = 1
                    steps = 0
                    while np.abs(fg2)>0.01  and steps < 100:
                        steps+= 1
                        dg = -fg2*(g2-g1)/(fg2-fg1)
                        g1 = g2
                        g2 += dg
                        fg1 = fg2
                        #if g2 < g_min:
                            #fg2 = np.log(ndets*np.sum((R*(prod/D**2))**2))+2*g2
                            
                        if g2 > g_max:
                            g2 = g_max
                            fg2 = CHI2(g_max,prod[ts],resid[ts],log_out=True)
                        else:
                            fg2 = CHI2(g2,prod[ts],resid[ts],log_out=True)

                    if steps==100:
                        print('no root find')
                        #g2, fg2 = g0, CHI2(g0,prod[ts],resid[ts],log_out=True)
                        
                    g[ts] = g2
                    g_chi2 = g2
                    f_chi2 = fg2
                    #chi2[ts] = np.exp(fg2)
 
     
            
   
        
    #exit()
    #emulate a rapid solver - use only one median value fo the whole block - it is more stable, lower noise in the timeevolution
    if rapid_solver:
        g[:] = np.median(g)
        
    g = np.minimum(np.maximum(g,g_lim_low), g_lim_up)
    
    
    
    
    

        #ind = Leverage > 4*np.std(Leverage)
        #if np.any(ind):
            #print '\nMost probably broken detectors: ', dets[~wrong_dets][ind]
            #title('Leverage')
            #axhline( 4*np.std(Leverage))
            #plot(dets[~wrong_dets], Leverage,'.');xlabel('Detector');ylabel('Leverage');ylim(0,1),show()
        
    #print '...'
    
    
    
    




        #imshow(np.sqrt(E[ts].reshape(150,100, order='F')))
        #show()
        
        #imshow(R.todense())
        #show()
        
        
        
        #p = np.array(U.T.dot(S_[ts]).T)
        #print p.shape
        #print R.shape
        #exit()
        #if LastCycle:
            ##from matplotlib.pyplot import *
            #plot(L_*E[ts,:])
            #plot(np.dot(np.asarray(U),R.T*R*p) )
            #show()
            
            #imshow(R.T*R)
                
            
        #U*R.T*R*U.T
            
        #V.T.dot(single(w*p/D)[:,None],out=np.ascontiguousarray(E[ts,:]))
        
        #NOTE errorbars!! err = np.sqrt(np.dot(( w_i(g_gcv)/D)**2,V**2))
    #TODO 
    #CookDistance = np.zeros(ndets)
    SigmaGsample = None

    if LastCycle:
        
        E = np.empty(( tsteps,  np.size(V,1) ),dtype=np.float32)  #memory consuming!!
        
        
        #remove this forcycle? and the previos one too? 
        if not sparse.issparse(V):
            V = np.array(V,copy=False)
            
        W = np.zeros_like(prod)
        for ts,(p,r) in enumerate(zip(prod,resid)):
            W[ts] = w_i(g[ts])
            chi2[ts] = CHI2(g[ts],p,r)
            #slowest step 
            if sparse.issparse(V):
                E[ts] = V.T.dot((W[ts]*p/D).astype(np.float32))
            else:
                np.dot((W[ts]*p/D).astype(np.float32), V,out=E[ts])
            p = np.transpose(R)*(R*p)  #for QR decomposition
            retro[ts,~wrong_dets] = np.dot(np.asarray(U),W[ts]*p)
            

        #Leverage = np.einsum('ij,ij,j->i', U,U,w_i( np.median(g))  )        

        #p = np.sum(w_i( np.median(g)))
        #n = ndets
        #er =  np.mean((retro-S.T)**2,0)
        #s2 = np.sum(np.e**2)/n
        #NOTE it is just inspired by Cook's Distance!! 
        #rel_err = er/np.mean(er)
        #CookDistance[~wrong_dets] = rel_err[~wrong_dets]*(Leverage/(1-Leverage))
        #CookDistance[wrong_dets] = np.inf
        
        

        
        
        
        
        
        w = w_i(np.median(g))

        if positive_constrain :
            E,chi2 = ForcePositivity(E,W,g,V,D,prod,resid,ndets, BdMat,chi2,tokamak)
            #print retro.shape, L.shape, E.shape
            retro = np.asarray(L*E.T).T  #retrofit was affected
            #print retro.shape, L.shape, E.shape

                
        if estimate_sigma:
            proj_err = np.sqrt(np.median(chi2))*np.random.randn(U.shape[0],100)
            SigmaGsample = np.dot(V.T,(w/D*norm.mean())[:,None]*np.array(np.dot(U.T,proj_err)))
                
            
    else:
        w = w_i(np.median(g))
        E = np.dot((w*prod.mean(0)/D), V)
        
        
        
        #f,ax = subplots(2, sharex=True)
        #ax[0].plot(CookDistance)
        #ax[0].plot(np.where(~wrong_dets)[0],(Leverage/(1-Leverage)**2))
        #ax[0].plot(rel_err,'--')

        ##figure()
        #ax[1].plot( np.median(S.T,0))
        #ax[1].plot( np.median(retro,0))
        ##ax[1].plot(np.e)

        #show()
        
    #np.linalg.norm(L*E.T-S,axis=0)**2/len(D)
    
    #plot(chi2)
    #plot(np.linalg.norm(L*E.T-S,axis=0)**2/ndets)
    #show()
    


        
    #print '...'

        
#show()

    #E2 = np.copy(E.mean(0))
    #imshow( E.mean(0).reshape(ny,nx,order='F'));colorbar();show()
  
    
    #figure();imshow(E[0].reshape( (ny,nx), order="F")<0,vmin=0,origin='lower')
    
    #positive_constrain = True
    #print chi2
    #solve positivchi2ity constrain !!
    #exit()
    
    #positive_constrain = True
    
    
    #TODO alternatively add virtual detectors at the minima and iterate

        

    #print chih
    #try:
    #np.savez('./tmp/decompostion_%.5f_%-5f.npz'%(tvec[0],tvec[-1]), U=U,W=w_i(np.median(g)),
          #D=D,V=tokamak.Transform*V.T,L=L ,wrong_dets=wrong_dets,chi2=np.median(chi2),norm=norm )
    #except:
        #print 'decompostion_%.5f_%-5f.npz was not saved'%(tvec[0],tvec[-1])
  
    #image = E[0].reshape(ny,nx,order='F')
    #imshow( image,vmin=0,origin='lower');contour(image,(-lim,),colors='w',origin='lower');show()

  
    #figure()
    #imshow(E[0].reshape( (ny,nx), order="F")<0,vmin=0,origin='lower')
    
    
#L
    #plot(S)
    #show()
    
    
    
    ##print chi2
    
    #imshow(E[0].reshape( (ny,nx), order="F"),vmin=0,origin='lower')
    
    #subplot(121)
    #imshow( E.mean(0).reshape(ny,nx,order='F'));colorbar()#;show()
    #contour(E.mean(0).reshape(ny,nx,order='F'),(0,) )
    #subplot(122)
    #imshow( E2.reshape(ny,nx,order='F'));colorbar()#;show()
    #contour(E2.reshape(ny,nx,order='F'),(0,) )

    #show()
    
    
    #if np.any(np.isnan(E)):
    
    
    ##figure()
    #title(LastCycle)

    #imshow( image, vmin =-img_max/100, vmax = img_max/100);show()



        #wmax = np.amax(w)
        #ind = w/wmax>0.01
        #sort_ind = np.argsort(D, order=None)  # D from QR is unsorted
        #for i in sort_ind[::-1]:
            #if w[i]>wmax*0.1:
            #print sort_ind
            #print w[i]
            #print prod[i]
            #print D[i]
            ##prod = np.sum(U*np.reshape(S[:,ts], (-1,1)),0)
            #print prod
            #print np.reshape(S[:,ts], (-1,1))
            #print U
            
            #imshow(np.reshape(w[i]*prod[i]/D[i]*V[i,:], (nx,ny), order="F"))
            #colorbar()
            #show()
            #E[:,ts]  += w[i]*prod[i]/D[i]*V[i,:]

    #debug( '\nlinear solver finished, mean time: %.1fms'%((time.time()-t_total)/(ts+1)*1000))
    
    
    E = E.T
    
    
    
    
    #L*E-S
    #BUG 
    #chi2__ = (np.linalg.norm((L*E)[~wrong_dets]-S,axis=0)**2/ndets)
    #E[E<0] = 0
    #chi2_ = (np.linalg.norm((L*E)[~wrong_dets]-S,axis=0)**2/np.sum(~wrong_dets))
    #print E.shape
    #imshow(E[:,0].reshape( (ny,nx), order="F"),vmin=0,origin='lower')
    #show()
    
    ##plot(chi2__);plot(chi2,'--');show()
    
    
    #K_ = np.dot(np.dot(U,np.diag(1/D)),V)
    #K_ = np.dot(np.dot(U,np.diag(1/D)),V)
    #print 'Decomposition accuracy',
    #print np.linalg.norm((K_* L.T)-np.eye(L.shape[0])[~wrong_dets])
    #imshow((K_* L.T)-np.eye(L.shape[0])[~wrong_dets])
    #colorbar()
    #show()
    
    
    #plot(np.log(chi2))
    #show()
    #g0 = mquantiles(np.log(D**2), g_fract_0)[0]
    
    
    
    
    
    g_ = g
    #normalize gamma as quantil of the singular values
    g = np.interp(g, np.log(D**2)[::-1], np.linspace(0,1,len(D)))
    
    #from scipy.stats import percentileofscore
    
    #percentileofscore(np.log(D**2)[::-1], g_)/100
    #percentileofscore((D**2)[::-1], np.exp(g_))/100

    
     
      
    
    

    #if LastCycle:
        #plot_tomo_error(tvec, E, V,norm,w,D,chi2 )





    #from scikits.sparse.cholmod import cholesky
    
    #factor = cholesky( L_.T*L_ + np.exp(g_[0])*H )
    #E0 = factor( L_.T*S_)
            

    #print '-----------', len(E), np.linalg.norm( E0-E)/np.linalg.norm(E0)
    
    #plot
    
    
    
        
    #import matplotlib.pylab as plt
    
    
    
    
    
    
    #for i, d in enumerate(D):
        #ndof = np.sum((1-w_i(np.log(d)*2))**2)
        #print ndof/len(D),'\t\t', np.interp(np.log(d)*2, np.log(D**2)[::-1], np.linspace(0,1,len(D)))
        
        
        

    ##L, H
    


        
        
    #print np.linalg.norm(L_.T*(L_*E)+g_[0]*H*E-L_.T*S_)/np.linalg.norm(L_.T*S_)
    
    #exit()
    #plot(L.T*(L*E)+g_[0]*H*E-L.T*S)
    #plot(L.T*S)
    #show()
    #print time.time()-t_total

    #PlotBaseVectors2(V, nx,ny)
        

    return E,retro, chi2,g,SigmaGsample#,CookDistance



