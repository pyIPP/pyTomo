#!/usr/bin/env python
# -*- coding: utf-8 -*-
import sys
import numpy as np
from numpy import linalg
import time
import os,os.path
import gc
from pytomo.utils.logger import debug
from pytomo import config
from pytomo.analysis.postprocessing import make_postprocessing
from pytomo.utils.parallel import run_parallel
from pytomo.analysis.asymmetries import CalcAsymNew

    

try:
    import threading
    threading._DummyThread._Thread__stop = lambda x:40
except:
    pass



def time_postprocessing_stage(label, function, *args, **kwargs):
    """Run a post-solve stage and report its elapsed time."""
    start = time.perf_counter()
    try:
        return function(*args, **kwargs)
    finally:
        print('%s took %.2f s' % (label, time.perf_counter() - start))


def report_post_solve_time(output):
    """Report total elapsed time since the solve completed."""
    print('Total processing after DONE took %.2f s' %
          (time.perf_counter() - output['post_solve_start']))


# progress bar steps the main solve counts for: it takes most of a reconstruction's time
SOLVE_WEIGHT = 4


def tomography(inputs, tokamak, progress = None):
    """Prepare the reconstruction and run the requested tomography workflow.

    Use progress, when supplied, to report progress to the GUI.
    """

    print("="*10+" RECONSTRUCTION STARTED "+"="*10)

    try:
        pass
    except:
        print("Can't find Cholesky decomposition for sparse matrices !!! \nFalling back to slow version (~6x slower)\n Install scikits.sparse package")

    tokamak.rgmin = inputs['rgmin']
    inputs['main_run'] = False #flag that this is not the main run yet
    # ================== PREPROCESSING,CALIBRATION ===========

    #special option for the reconstruction of the MHD modes
    if inputs['rem_back'] and not inputs['substitute_back']:
        tokamak.allow_negative = True
    if tokamak.allow_negative:
        inputs['positive_constrain'] = False
        
  
    debug( "tokamak.default_calb", tokamak.default_calb)

    tokamak.prepare_emiss0( (inputs['tmax']+inputs['tmin'])/2.)
    
    data_all, error_all, tvec, dets, Tmat_all, normData = tokamak.prepare_data(inputs['tmin'], inputs['tmax'], 
                        inputs['data_smooth'], inputs['data_undersampling'], inputs['error_scale'], inputs['prune_dets'], False)

    tsteps = len(tvec)

    data  =  data_all[dets]
    error = error_all[dets]
    Tmat  =  Tmat_all[dets]

    # Progress bar stages, one step each unless weighted: data loading, calibration, presolve,
    # the main solve (SOLVE_WEIGHT steps: it is most of the run time), then what the GUI's
    # MainThread runs afterwards -- make_graphs (always, plus once more for the SVD tab),
    # postprocessing, sawtooths, impurities, poloidal spectrum, asymmetry.
    calibrate = tokamak.default_calb != 'none' and inputs['ratiosolver'] != 'none'
    run_presolve = inputs['solver'] != 'phantom' and (inputs['rem_back'] or inputs['rotation_tomography'])
    num_iter = np.sum(np.r_[1, calibrate, run_presolve, SOLVE_WEIGHT, 1 + inputs['plot_svd'], inputs['postprocessing'],
                            inputs['asymmetry'], inputs['sawtooths'], inputs['impurities'],
                            inputs['plot_poloidal_spectrum']])
    if not progress is None:   #try to determine progress of reconstruction
        progress.setNumSteps(num_iter)
        progress.iterateStep()  #progress for data loading 

    if tokamak.default_calb != 'none':# and  tokamak.allow_self_calibration:
        if inputs['ratiosolver'] != 'none':
            calb = pre_calibrate(tokamak, inputs, inputs['ratiosolver'], inputs['ifishmax'],
                                    data, error, data_all,error_all, tvec, dets,Tmat, normData, progress=progress)
            cams = list(tokamak.detectors_dict.keys())
            calib_file = tokamak.geometry_path+'calibration'+os.sep+'%d.txt'%tokamak.shot
            print('Write calibration factors: ', calib_file)
            f = open(calib_file, 'w')
            for k,i in zip(cams, calb): f.write('%s  %.3f\n'%( k,i ))
            f.close()
            debug(  'calibration factors:'+str(calb))
            if not progress is None: progress.iterateStep()
    
    tsteps = len(tvec)


    if tsteps == 1 or 2*inputs['rapid_blocks'] >= tsteps:
        numSteps = tsteps
    else:
        numSteps = inputs['rapid_blocks']
    nx,ny = inputs['nx'], inputs['ny']
    


    
    ##==================== Phantom Generator==========================
    use_phantom_data = inputs['use_phantom_data']
    if isinstance(inputs['use_phantom_data'],  np.ndarray):
        use_phantom_data = np.array_str(use_phantom_data)

    if str(use_phantom_data) != "None" or inputs['solver'] == 'phantom':

        if str(use_phantom_data) == "None": use_phantom_data = 'Asymmetric'

        from pytomo.core.phantom_generator import phantom_generator
        nx_new = max(min(100, 4*nx),nx)
        ny_new = max(min(150, 4*ny),ny)
        nx_new = 200
        ny_new = 300
        
        scale = np.nanmean(data.ravel())*5#/np.nanmean(data_.ravel())
 
            
        data_,error_, tvec_new, G0 = phantom_generator(tokamak, tvec, nx_new=nx_new, 
                        ny_new=ny_new, profile = use_phantom_data, hollowness = 0.98,
                        edge = 0.7,scale=scale)

        print('generted')
  
        data = data_[dets,:]

        G_phantom = G0
        data_ = np.copy(data)
        
        if use_phantom_data == 'moving_circle':
            error[:] = 1
            
        elif inputs['solver'] != 'phantom' and inputs['error_scale'] >  0.01:

            data[np.isfinite(error)] += error[np.isfinite(error)]*np.random.randn(np.sum(np.isfinite(error)))
            

        tokamak.emiss_0 = np.ones_like(G0)
    else:
        try:
            os.remove(tokamak.tmp_folder+'/Emiss0.npz')
        except:
            pass                

 

    
    #  ================== PRESOLVE CYCLE ========================



    TotTime = time.time()
    
    subst_ind = slice(None,None)
    if inputs['rem_back']:
        #substract averadge of the first 10% of points! 
        subst_ind = slice(0,int(np.ceil(tsteps*inputs['bcg_subst_fract'])))
        
    ifishmax = inputs['ifishmax']
    lam0 = 3*np.ones(numSteps)
    if inputs['solver'] != 'phantom' and (inputs['rem_back'] or inputs['rotation_tomography']):
        print("="*10+" PRESOLVE" +"="*10)
 
        G0,retro_fit, lam0 = presolve(tokamak, data[:,subst_ind], error[:,subst_ind], tvec[subst_ind],
                    Tmat, dets,  normData, inputs['regularization'], ifishmax, inputs, 'none',inputs['rapid_blocks'])
        if not progress is None: progress.iterateStep()
        debug('--------Prepare TIME - time  %g' % (time.time()-TotTime))
    elif inputs['solver'] != 'phantom' or str(inputs['use_phantom_data']) == "None": #None solver
        try:
            G0 = np.single(tokamak.emiss_0*np.mean(data)/np.mean(Tmat*tokamak.emiss_0)) #make a size of profile more similar
        except:
            print('error np.single(tokamak.emiss_0*np.mean(data)/np.mean(Tmat*tokamak.emiss_0)) ')
            print(tokamak.emiss_0.shape, Tmat.shape)

    
    #===================== Remove background (if requested) ==================================  

    if inputs['rem_back'] and tokamak.allow_negative and tsteps > 1:
        debug( 'rem back')
        if hasattr( tokamak,'mag_axis') and tokamak.name != 'DIIID' :

            
            #try to substract the position peturbation of the plasma core
            #if the plasma is moving, the movement of the bacground profile+LBO profile together
            #will create large false assymetries close to the core
    


            
            from  scipy.interpolate import RectBivariateSpline
          
            G0_ = np.mean(G0[:,subst_ind],axis=1).reshape((ny,nx), order='F')

            interp2 = RectBivariateSpline(tokamak.ygrid, tokamak.xgrid,G0_)
            ind = (tokamak.mag_axis['tvec']>=tvec.min()-0.05)&(tokamak.mag_axis['tvec']<=tvec.max()+0.05)

            Zmag = tokamak.mag_axis['Zmag'][ind]
            Rmag = tokamak.mag_axis['Rmag'][ind]
            mag_tvec = np.copy(tokamak.mag_axis['tvec'][ind])

            R,z = np.interp(tvec,mag_tvec, Rmag),np.interp(tvec,mag_tvec, Zmag)
            R0,z0 = np.mean(R[subst_ind]), np.mean(z[subst_ind])
            dR,dz = R-R0, z-z0
            
            data0 = np.median(data[:,subst_ind],axis=1)
            data -= data0[:,None]

            G0_ = G0_.ravel(order='F')
            data_diff = np.zeros_like(data)
            peak_perturb = G0.max(0)/G0_.max()
            if G0.ndim==2:
               peak_perturb =  np.nanmean(data,0)/np.nanmean(data0)
            
            #remove movements of the plasma during LBO 
            for it in range(tsteps): 
                G0_i = interp2(tokamak.ygrid-dz[it],tokamak.xgrid-dR[it])
                data_diff[:,it] = Tmat*(G0_i.ravel(order='F')-G0_)*peak_perturb[it]
             

            data -= data_diff
            G0    = np.mean(G0[:,subst_ind],axis=1)[:,None]
            if not tokamak.allow_negative:
                data += Tmat*G0_[:,None]
            
            if str(use_phantom_data) != "None" or inputs['solver'] == 'phantom':
                G_phantom-= np.mean(G_phantom[:,subst_ind],axis=1)[:,None]
            corrupted = np.isinf(error)
            error = np.tile(data[:,subst_ind].std(1)*inputs['error_scale'], (len(tvec),1)).T
            error[corrupted] = np.inf
            
        else:         

            data -= np.mean(data[:,subst_ind],axis=1)[:,None]
            error = np.tile(data[:,subst_ind].std(1)*inputs['error_scale'], (len(tvec),1)).T
            error[:] = error.mean()  #assume the same error for all LOS 
            corrupted = np.isinf(error)
            
            error[corrupted] = np.inf

            G0    = np.mean(G0[:,subst_ind],axis=1)[:,None]
            if not tokamak.allow_negative:
                data += Tmat*G0

            if str(use_phantom_data) != "None" or inputs['solver'] == 'phantom':
                G_phantom-= np.mean(G_phantom[:,subst_ind],axis=1)[:,None]
                
                G0 = G_phantom
    else:
        #some channels can be due to a noise below zero
        pass

    ##==============MAIN CYCLE =======================

    if inputs['solver'] in config.SOLVERS:
        print("="*10+" MAIN SOLVE "+"="*10)
        time_0 = time.time()

        inputs['main_run'] = True #flag that this is the main run

        ind = [slice(i*tsteps//numSteps,(i+1)*tsteps//numSteps) for i in range(numSteps)]
        


        if np.size(G0,1)== 1:
            G0 = [G0 for i in range(numSteps)]
        elif np.size(G0,1)== tsteps:
            G0 = [G0[:,ii] for ii in ind]

        
 
        if np.size(lam0) != numSteps:
            lam0 = np.ones(numSteps)*np.mean(lam0)
        
        worker_inputs = {k: v for k, v in inputs.items() if k != 'mds_server'}
             
            
        postprocessing = True
        sequence = np.asarray([(i,data[:,ii],error[:,ii],tvec[ii],Tmat,dets, normData[ii],
                    G0[i],lam0[i],  numSteps, postprocessing,worker_inputs, tokamak,
                    inputs['solver'], inputs['ifishmax'], time_0,postprocessing)  for i,ii in enumerate(ind)],dtype=object)    
            
        # one task per block, each dispatched on its own, so that progress and Stop work while
        # the solve runs (inputs['solid_parallel'] is no longer read)
        n_workers = 1 if config.DEBUG or config.no_multiprocessing else inputs['n_cpu']
        try:
            results = run_parallel(main_cycle, sequence, n_workers, progress, desc='Main cycle: ',
                                   weight=SOLVE_WEIGHT)
        except InterruptedError:
            raise
        except Exception as e:
            print('Error '+str(e))     #try to find the error
            results = run_parallel(main_cycle, sequence, 1, progress, desc='Main cycle (serial): ',
                                   weight=SOLVE_WEIGHT)

        sys.stdout.write("\r MAIN SOLVE DONE\n")
        if not progress is None: progress.iterateStep(SOLVE_WEIGHT)


        if numSteps == 1:
            output = results[0]

        else:
            keys = list(results[0].keys())
            output = {}
            keys.remove('bnd')

            for key in keys:   
                output[key] = np.concatenate([d[key] for d in results],0)
                for d in results: del d[key]
            output['bnd'] = []
            for d in results: output['bnd'].extend(d['bnd'])

        debug('--------Prepare TIME 3 - time  %g' % (time.time()-TotTime))

    else:
        raise ValueError('solver %r not implemented' % inputs['solver'])
    
    
    TotTime = time.time()-TotTime
    print('Reconstruction time %.1fs' % TotTime )
    #=======================================
    print('DONE ..... ')
    post_solve_start = time.perf_counter()
    gc.collect()        # free unused RAM memory !!!


    mean_chi2 = np.exp(np.nansum(np.log(output['chi2']))/tsteps)
    mean_lam = np.median(output['lam0'])
    
    print('Statistics: \n Mean time: %.3gs \n Mean Chi2: %.3g \n Mean Lam: %.3g \n Time slices: %d\n Blocks: %d'\
            %(TotTime/tsteps,mean_chi2,mean_lam,tsteps ,numSteps ))
    if 'mag_rho' in output:
        output['mag_rho'] =  output['mag_rho'][0]
    output['data'] = data.T
    output['tvec'] = tvec
    output['error']= error.T
    output['dets'] = dets
    output['data_all']  = data_all.T
    output['error_all'] = error_all.T
    output['Tmat_all']  = Tmat_all


    if str(use_phantom_data) != "None":

        
        Emiss0 = np.load(tokamak.tmp_folder+'/Emiss0.npz')
        
        xgridc = Emiss0['xgridc']
        ygridc = Emiss0['ygridc']
        ygridc_out = Emiss0['Zc']
        xgridc_out = Emiss0['Rc']
        G0 = Emiss0['G0']#.flatten(order='F')
        from scipy.interpolate import RectBivariateSpline

        emissivity_out = np.zeros((tsteps,len(xgridc), len(ygridc) ))
        for it in range(tsteps):
            Rint = RectBivariateSpline(xgridc_out,ygridc_out,output['g'][it].reshape(nx, ny,order='C'),kx=1,ky=1)                        
            emissivity_out[it] = Rint(xgridc,ygridc)
                
  
        dif  = linalg.norm(output['g'].T-G_phantom)/linalg.norm(G_phantom)
        dif2 = linalg.norm(emissivity_out-G0.T)/linalg.norm(G0)
        
     
        print('Comparism with phantom %.3f%%  %.3f%%'%(dif*100,dif2*100 ))
        dif3 = linalg.norm(output['retro']-data_.T)/linalg.norm(data_)
        dif4 = linalg.norm(output['data'] -data_.T)/linalg.norm(data_)

        f=open('out','a')
        f.write('%d %d %.5f %.5f %.5f %.5f\n'%(tokamak.nx,tokamak.ny, dif ,dif2, dif3,dif4  ))
        

    print('Result preparation took %.2f s' % (time.perf_counter() - post_solve_start))
    return {'inputs': inputs, 'tokamak': tokamak, 'progress': progress, 'results': output,
            'post_solve_start': post_solve_start}



def pre_calibrate(tokamak, inputs, solver,ifishmax, data, error,
                        data_all,error_all, tvec, dets, Tmat,normData, progress=None):

    """Estimate relative detector calibration using the selected presolver."""

    inputs['tmin']
    inputs['tmax']
    inputs['data_smooth'] * 4  # slower changes !!!   
    inputs['data_undersampling']
    inputs['error_scale']
    inputs['prune_dets']
  
    Ndets = tokamak.Ndets
   
    
    regularization = inputs['regularization']


    if Ndets == 1:
        return [1,]


    if solver == 'joint':
        return joint_calibration(tokamak, inputs, data, error, data_all, error_all, tvec, dets,
                                 Tmat, normData, progress=progress)

    G0,retro_fit,lam = presolve(tokamak, data, error, tvec, Tmat, dets,  normData,
                      regularization, ifishmax,inputs,solver,inputs['rapid_blocks'], progress=progress)
 
    new_calib = np.ones(Ndets)  #multiplicative modification of the orig calibration 

    det_ind = np.where([np.any(np.isin(ind, dets)) for ind in tokamak.dets_index])[0]

        

    R = retro_fit.T
    D = data
    E = (1/error).mean(1)
    Eind = E == 0
    E[Eind ] = np.inf
    E[~Eind]= 1/E[~Eind]

    calib = np.ones(len(det_ind))
    for i,ind in enumerate(det_ind):
        ind = tokamak.dets_index[ind]
        ind = np.isin(dets,ind)
        if np.any(ind):
            calib[i] = np.mean(D[ind]*R[ind]/E[ind,None])/np.mean(D[ind]**2/E[ind,None])+1e-5

    new_calib[det_ind] = calib
    new_calib[np.isnan(new_calib)] = 1
    
    if len(new_calib) == len(tokamak.get_calb()):
        new_calib *= tokamak.get_calb()
 

    mean_corr = np.exp(np.mean([np.log(np.abs(new_calib[i])) for i in det_ind]))
    new_calib /= mean_corr
    

    for i,ii in enumerate(det_ind):
        ind = tokamak.dets_index[ii]
        dind = np.isin(dets,ind)
        data[dind]*= calib[i]
        error[dind]*= calib[i]
        data_all[ind]*= calib[i]
        error_all[ind]*= calib[i]

    return new_calib



def joint_calibration(tokamak, inputs, data, error, data_all, error_all, tvec, dets,
                      Tmat, normData, progress=None):
    """
    Relative calibration of the cameras estimated jointly with the emissivity
    (core.self_calibration): the factors minimize the regularized misfit of the SVD2
    presolve summed over all time slices, with the emissivity eliminated exactly.
    A few outer iterations update lambda and the minimum-Fisher weights for the corrected
    data. data, error, data_all and error_all are corrected in place.

    Options (inputs): calib_iter (outer iterations, default 3), calib_prior (expected
    relative spread of the calibration, default 0.3, inf for no prior).

    :return array: calibration factors of all cameras, nominal calibration included
    """
    from pytomo.core.self_calibration import camera_of_channel, solve_calibration

    Ndets = tokamak.Ndets
    ncam = len(tokamak.dets_index)
    cam = camera_of_channel(tokamak.dets_index, dets)
    active = np.zeros(ncam + 1, bool)                     # last index: channels in no camera
    active[np.unique(cam[cam >= 0])] = True
    names = list(tokamak.detectors_dict.keys())
    n_iter = int(inputs.get('calib_iter', 3))
    prior = float(inputs.get('calib_prior', 0.3))

    s = np.ones(ncam + 1)
    sigma = np.zeros(ncam + 1)
    for it in range(n_iter):
        row = s[np.where(cam < 0, ncam, cam)][:, None]
        stats = {'cam': cam, 'ncam': ncam}
        presolve(tokamak, data*row, error*row, tvec, Tmat, dets, normData, inputs['regularization'],
                 inputs['ifishmax'], inputs, 'svd2', inputs['rapid_blocks'],
                 progress=progress if it == 0 else None, calib_stats=stats)
        ds, sigma, chi2 = solve_calibration(stats['K'], active, s, prior, stats['ndata'])
        s *= ds
        s[active] /= np.exp(np.mean(np.log(np.abs(s[active]))))   # geometric mean 1
        print('Self-calibration, iteration %d: misfit/ndata = %.3g, max change %.2f%%'
              % (it + 1, chi2, 100*np.abs(ds[active] - 1).max()))
        if np.abs(ds[active] - 1).max() < 1e-3:
            break

    for k in np.where(active[:ncam])[0]:
        name = names[k] if k < len(names) else str(k)
        print('   %-12s %.3f +- %.3f' % (name, s[k], s[k]*sigma[k]))

    calib = s[:ncam]
    new_calib = np.ones(Ndets)
    new_calib[:ncam] = calib
    if len(new_calib) == len(tokamak.get_calb()):
        new_calib *= tokamak.get_calb()

    for k in np.where(active[:ncam])[0]:
        ind = tokamak.dets_index[k]
        dind = np.isin(dets, ind)
        data[dind] *= calib[k]
        error[dind] *= calib[k]
        data_all[ind] *= calib[k]
        error_all[ind] *= calib[k]

    return new_calib



def presolve(tokamak, data, error, tvec, Tmat, dets,  normData,
             regularization,ifishmax, inputs, solver,rapid_blocks,G0=None, progress=None,
             calib_stats=None):
    """Compute an initial emissivity estimate for background removal or rotation tomography.

    Use progress to report parallel work and accumulate camera calibration terms
    in calib_stats when requested.
    """
    inputs = inputs.copy()
    inputs['regularization'] = regularization
    inputs['postprocessing'] = False
    inputs['calib_cam'] = inputs['calib_ncam'] = None
    if calib_stats is not None:
        inputs['calib_cam'], inputs['calib_ncam'] = calib_stats['cam'], calib_stats['ncam']
    tsteps = len(tvec)

    if solver == 'none' or tsteps == 1 or  2*rapid_blocks > tsteps:
        numSteps = tsteps
    else:
        numSteps = rapid_blocks

    lam0 = 3 *np.ones(numSteps)
    retro = None
    postprocessing=False
    
    worker_inputs = {k: v for k, v in inputs.items() if k != 'mds_server'}
        
    if solver in ('svd2', 'qr'):
        if G0 == None:
            G0 = np.single(tokamak.emiss_0)
        time_0 = time.time()
        nt = np.size(tvec)
        
        ind = [slice(i*nt//numSteps,(i+1)*nt//numSteps) for i in range(numSteps)]
        sequence = np.asarray([(i,data[:,ii],error[:,ii],tvec[ii],Tmat,dets, normData[ii],G0.mean(-1),lam0[i],
                         numSteps, False,worker_inputs, tokamak,
                        solver, ifishmax, time_0, postprocessing)  for i,ii in enumerate(ind)],dtype=object) 



        n_workers = 1 if config.DEBUG or config.no_multiprocessing else inputs['n_cpu']
        out = run_parallel(main_cycle, sequence, n_workers, progress, desc='Presolver: ')
    
    
        if numSteps == 1:
            G0 =  out[0]['g'].T
        else:
            G0 = np.concatenate([d['g'] for d in out],0).T
        lam0 = np.concatenate([d['lam0'] for d in out],0)
        retro = np.concatenate([d['retro'] for d in out],0)
        if calib_stats is not None:
            for key in ('K', 'ndata'):
                calib_stats[key] = sum(d['calib'][key] for d in out)

        gc.collect()
        sys.stdout.write("\r PRESOLVE DONE\n")
        


    if solver == 'none':
        print("NO PRESOLVE")
        G0 = tokamak.emiss_0
        G0*= np.mean(data)/np.mean(Tmat*G0) #make a size of profile more similar 
        Tmat*G0
        
    gc.collect()
    


    return G0,retro, lam0





def main_cycle(input):
    """
        Cycle iterating over the numSteps, (rapid_blocks), and reconstruct blocks/timeslices.

        :param int step: Number of current step from  range numSteps
        :param array data:      Measured data
        :param array error:     Expected errors of data
        :param array tvec:      Time vector
        :param array dets:      Array of allowed detectors
        :param array Tmat:      Geometry matrix
        :param int normTmat:    Norm of geometry matrix
        :param array normData:  Maximum of data in each timeslice
        :param array G0:        Initial guess of emissivity
        :param int numSteps:  Number of steps of recontruction, depends on tsteps and number of rapid blocks
        :param dict inputs:  dictionary with all setting generated by `main` and `loadSetting`
        :param double time_0:   Initial time of recontruction, it is used to guess remaining time
    """
    debug('Starter main cycle')
    if os.name != 'nt':
        os.nice(3)

    

    step,data,error,tvec, Tmat,dets,  normData, G0,lam0,  numSteps, \
            _postprocessing, inputs, tokamak, solver, _ifishmax,time_0,postprocessing = input


    boundary = inputs['boundary']
    regularization = inputs['regularization']
    
    reg_params = {}
    reg_params['danis'] =  inputs['danis']
    reg_params['pfx_weight'] = inputs.get('pfx_weight', 4)
    reg_params['sol_weight'] = inputs.get('sol_weight', 2)
    reg_params['pedestal'] = inputs.get('pedestal', 0)
    reg_params['pedestal_factor'] = inputs.get('pedestal_factor', 0.03)
    data = data.T
    error = error.T

    
    if G0.ndim >= 2 and solver != 'phantom':
        G0 = np.mean(G0,-1)
        
     
 
    lam0 = np.median(lam0)
    output = {}

    calib_stats = None
    if inputs.get('calib_cam') is not None:   # camera self-calibration (pre_calibrate)
        calib_stats = {'cam': inputs['calib_cam'], 'ncam': inputs['calib_ncam']}

    if solver in ('svd2', 'qr'):
        from pytomo.core.linear_methods import linear_methods
        tvec, g , chi2, lam0,retro,bnd,SigmaGsample  =  linear_methods(tokamak,inputs,
                data, error, tvec, Tmat,dets, normData, G0,  reg_params, boundary,regularization,
                solver,  True,_ifishmax, _postprocessing, calib_stats=calib_stats)
    elif solver == 'phantom':  # no inversion, return the phantom (testing of the postprocessing)
        if (G0.shape[-1] == 1 and  len(tvec)!= 1) or G0.ndim == 1:
            g = np.tile(G0, (1,len(tvec)))
        else: g = G0
        retro = (Tmat*G0).T
        chi2 = linalg.norm((retro-data)/error,axis=1)**2/np.sum(np.isfinite(error),1)
        bnd = tokamak.get_boundary(N=100,time=np.mean(tvec))
        bnd = [bnd]*len(tvec)
        SigmaGsample = G0

    else:
        raise ValueError('unknown solver %r' % solver)

    if np.isscalar(chi2): chi2 = np.ones_like(tvec)*chi2
    if np.isscalar(lam0): lam0 = np.ones_like(tvec)*lam0

    if tokamak.transform_index != 'none' and solver != 'phantom':
        g = tokamak.Transform*g
        if SigmaGsample is not None:
            SigmaGsample = tokamak.Transform*SigmaGsample

    if calib_stats is not None and 'K' in calib_stats:
        output['calib'] = {k: calib_stats[k] for k in ('K', 'ndata')}
    output['g'] = g.T
    if SigmaGsample is not None:
        output['g_samples'] = SigmaGsample.T[None]
        
    output['retro'] = retro
    output['lam0'] = lam0
    output['bnd']  = bnd
    output['chi2'] = chi2
    output['chi2_real'] = linalg.norm((retro-data)/error,axis=1)**2/np.sum(np.isfinite(error),1)


    #place for the varius post-processing evaluated in multithreading
    if inputs['postprocessing'] and postprocessing:
        output = make_postprocessing(output,tokamak,g,data, error,retro, tvec, 
                                      dets,SigmaGsample,inputs)


    if inputs['asymmetry'] and postprocessing:
        output = CalcAsymNew(output,tokamak,g,data, error,retro, tvec, dets,
                             SigmaGsample,inputs)

    return output
