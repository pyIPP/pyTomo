"""Randomized (truncated) singular value decompositions."""

import numpy as np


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
