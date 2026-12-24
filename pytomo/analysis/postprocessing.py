"""Post-process reconstructed emissivity and compute flux-surface quantities."""

import time

import numpy as np

from pytomo.core.annulus import get_bd_mat
from pytomo.utils.logger import debug


def make_postprocessing(output,Tok, G,data, error,retro, tvec, dets,SigmaGsample,input_parameters):
    """Add reconstruction diagnostics to output and return it.

    Compute power, position, flux-surface averages and related quantities
    from the emissivity and residuals.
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
