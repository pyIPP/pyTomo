#!/usr/bin/env python
# -*- coding: utf-8 -*-
#AUTOR: Tomas Odstrcil  odstrcilt@fusion.gat.com

import numpy as np
import sys,os
from pytomo.tokamak import Tokamak
from collections import OrderedDict
from pytomo import config
from shutil import copyfile
from scipy.interpolate import interp1d
from pytomo.shared_modules import read_config, warning, debug

import time 
#from matplotlib.pylab import *


global loader
global loader2
 
 
class DIIID(Tokamak):
    """
    Representation of class of tokamak. Contain basic information about 
geometry, 
    borde, magnetic field and basic setting used for recontruction and 
postprocessing.

    >>> DIIID(input_path, 'SXR',  shot, nx, ny,virt_chord )


    :var str name:  Name of tokamak
    :var int index: Index of the tokamak
    :var double xmin, xmax, ymin, ymax: boundarys of recontructed area of 
tokamak emissivity
    :var str geometry_path: Path to saved geometry, boundary or data
    :var double sigma:  Expected noise in data  += ``sigma``* np.sqrt(data) * 
np.sqrt(max(data))  (Poisson like noise)
    :var double min_error: Expected noise in data  += ``min_error`` * 
np.sqrt(max(data))
    :var int shot:  NUmber of selected shot
    :var int norm: Used to normalize input parameters to meters
    :var str t_name:  Physical units used to measure time for the tokamak
    :var int npix:  total number of pixels (nx*ny)
    :var double dx: Width of one cell
    :var double dy: Height of one cell
    :var bool local_network: True if it is possible to load data from network

    :var array data: Input signals from main diagnostics
    :var array tvec: Time vector that belongs to the ``data``
    :var array tsteps: Lenght of tvec /  data
    :var array error: Expected errors of data,
    :var array dets: Array of all detectors in diagnostics
    :var array wrong_dets: Array of deleted detectors in diagnostics
    :var array magx, magy: Arrays of magnetic lines possitions
    :var spmatrix Tmat: Matrix of geometry
    :var array Xchords, Ychords: Arrays of chords coordinates, used in 
``make_plots``
    :var array boundary: Coordinates of points on boundary of tokamak
    """


    def __init__(self, input_diagn, input_parameters,  only_prepare = False,load_data_only=False  ):
        """ Initialize new tokamak and set default values.

            :param dict input_parameters:   List of selected paramerers
            :param str input_diagn:  Name of main diagnostics
            :param array magfield_shift: artificial shift of magnetic field

        """

        name  = 'DIIID'

        self.mds_server = input_parameters['mds_server']
        self.rad_profile = 'Gaussian'
        self.mag_diag = input_parameters['mag_diag']
        self.mag_exp  = input_parameters['mag_exp']
        self.mag_ed   = input_parameters['mag_ed']
        self.input_diagn = input_diagn
        fast_data = False
        if input_diagn.endswith('fast'):
            fast_data = True
            input_diagn = input_diagn[:-5]
        
        #PFM matrix dictionary can be provided as input 
        self.PFM = input_parameters.get('PFM',None)

        path = ['geometry',name,input_diagn,'']

        self.local_path =  input_parameters['local_path']
        self.program_path =  input_parameters['program_path']
        # package data in machines/, user files and caches in local_path/geometry/
        self.geometry_path_program = os.path.join(self.program_path, 'machines', *path[1:])
        path = os.path.join(self.local_path,*path)
        
        self.load_power = input_parameters.get('load_power', True)
      
        if not os.path.exists(path):
             os.makedirs(path)

        self.shot = input_parameters['shot']
        sshot = str(self.shot)

        coord= [0.95,2.45, -1.38, 1.38]

        sigma = 0.001
        min_error = 0.001
        norm = 1.0
        t_name = 's'
        
        
        self.min_tvec = 0.
        self.max_tvec = 10

        self.wrong_dets_damaged  = []


 
        calib_path = os.path.join(path,'calibration','')
        if not os.path.exists(calib_path):  os.mkdir(calib_path)
            
        wch_path = os.path.join(path,'wrong_channels','')
        if not os.path.exists(wch_path):  os.mkdir(wch_path)
            
        calib_path_orig = os.path.join(self.geometry_path_program,'calibration',sshot+'.txt')
        if (not os.path.isfile(calib_path+sshot+'.txt') or not config.useCache) and os.path.isfile(calib_path_orig):
            if os.path.normpath(calib_path_orig)!= os.path.normpath(calib_path+sshot+'.txt'):
                copyfile(calib_path_orig,calib_path+sshot+'.txt')

        wch_path_orig = os.path.join(self.geometry_path_program,'wrong_channels',sshot)        
        if (not os.path.isfile(wch_path+sshot) or not config.useCache) and os.path.isfile(wch_path_orig):
            if os.path.normpath(wch_path_orig)!= os.path.normpath(wch_path+sshot):
                copyfile(wch_path_orig,wch_path+sshot)

        if os.path.exists(self.geometry_path_program+'virt_chord_profile.txt'):
            if os.path.normpath(self.geometry_path_program+'virt_chord_profile.txt')!= os.path.normpath(path+'virt_chord_profile.txt'):
                copyfile(self.geometry_path_program+'virt_chord_profile.txt',path+'virt_chord_profile.txt')
        
        if os.path.exists(self.geometry_path_program+'border.txt'):
            if os.path.normpath(self.geometry_path_program+'border.txt')!= os.path.normpath(path+'border.txt'):
                copyfile(self.geometry_path_program+'border.txt',path+'border.txt')
        if os.path.exists(self.geometry_path_program+'border_sas.txt'):
            if os.path.normpath(self.geometry_path_program+'border_sas.txt')!= os.path.normpath(path+'border_sas.txt'):
                copyfile(self.geometry_path_program+'border_sas.txt',path+'border_sas.txt')
        
        
        border_file = 'border_sas.txt' if self.shot > 168847 else 'border.txt' 
    
        self.VesselStructures()
        if 'inner boundary' in self.struct_dict:
            self.vessel_boundary = np.array(self.struct_dict['inner boundary']).T
        else:
            self.vessel_boundary = np.loadtxt(path+border_file)

       
        Tokamak.__init__(self, input_parameters, input_diagn, coord,
                         name, norm, sigma, min_error, path,t_name)

        #if self.mds_server is string, connect to it, else assume that a MDS connection was provided
        # self.MDSconn is never None after this point: fail here, with the reason, instead of
        # letting the loaders crash later on a None connection
        if isinstance(self.mds_server,str):
            import threading
            self._mds_error = None
            P = threading.Thread(target=self.connect_mdsplus, daemon=True)
            P.start()
            P.join(timeout=2)
            if self.MDSconn is None:
                reason = repr(self._mds_error) if self._mds_error is not None else 'timed out after 2 s'
                raise ConnectionError('MDSplus connection to "%s" failed (%s); DIII-D %s data cannot be loaded'
                                      % (self.mds_server, reason, input_diagn))
            print('MDSplus connected')
        else:
            self.MDSconn = self.mds_server
        if self.MDSconn is None:
            raise ConnectionError('No MDSplus connection was provided for DIII-D %s data' % input_diagn)

        if input_diagn == 'SXR':
            self.SXR(fast_data,toroidal=False)
            self.index = 21+fast_data
        if input_diagn == 'BOLO':
            self.BOLO()   
            self.index = 23
        if input_diagn == 'DISRAD':
            self.DISRAD()
            self.index = 24

        #print('VesselStructures')
        
        self.load_geom()
        #print('load_geom')

        self.allow_negative = False


        Tokamak._post_init(self)
        self.Tokamak = Tokamak
        self.input_diagn =input_diagn 

 
        if not only_prepare:
            self.prepare_tokamak()
        
        if load_data_only:
            return
        
        if input_diagn == 'SXR':
            self.load_others()
        self.load_LBO()



    
    
    #@killer_call(timeout=4)E
    def connect_mdsplus(self):
        import MDSplus as mds
        self.MDSconn = None
        try:
            self.MDSconn = mds.Connection(self.mds_server)
        except Exception as e:  # reported by __init__ in the main thread
            self._mds_error = e
    
    def SXR(self, fast_data=False,toroidal=False):
        
        
        self.default_calb = 'variable'   
        self.allow_self_calibration = False
        self.sigma = 0.01 #just guess!!
        self.min_error = 0.005#just guess!!
        self.allow_negative = True
        from pytomo.machines.DIIID.SXR.load_SXR import loader_SXR
        self.error_is_noise = True  # the loader's errors are the white noise of one sample


        global loader
        loader = loader_SXR(self.shot,self.geometry_path,self.MDSconn, fast_data, toroidal)
        
        from copy import deepcopy
        self.detectors_dict = deepcopy(loader.detectors_dict)

        self.calb_0 = loader.calb_0
        self.sxr_filter_ids = loader.filter_ids
        self.nl =  loader.nl
        
        self.dets_index = loader.dets_index
        self.dets = loader.dets
        self.tvec = loader.tvec
        self.Phi = [loader.Phi[k] for k in list(self.detectors_dict.keys())]
    
        if self.input_diagn in ['SXR', 'SXR fast'] :
            global loader2
            try:
                loader2 = loader_SXR(self.shot,self.geometry_path,self.MDSconn, fast_data, not toroidal)
                for k, i in loader2.detectors_dict.items():
                    self.detectors_dict[k] = i
                
                self.calb_0 = np.r_[self.calb_0,loader2.calb_0]
                
                self.dets_index+=[ind+self.nl for ind in  loader2.dets_index]
                self.Phi += [loader2.Phi[k] for k in list(loader2.detectors_dict.keys())]
              
                self.dets = np.r_[ self.dets, self.nl+loader2.dets]
                self.tvec2 = loader2.tvec
                self.nl +=  loader2.nl
            except:
                loader2 = None
            

        self.sample_freq = len(self.tvec)/(self.tvec[-1]-self.tvec[0])


        #if not fast_data: 
        #    self.sample_freq = 1e3  #data are downsampled

            
        self.Phi = np.deg2rad(np.hstack(self.Phi))

    def BOLO(self):
        
        self.default_calb = 'variable'   
        self.allow_self_calibration = False
        # Five percent calibration uncertainty is systematic and is added
        # after time averaging by the shared data preparation path.
        self.sigma = 0.05
        self.min_error = 0.0
        self.error_is_noise = True  # average statistical noise, then add the systematic floor
        global loader

        from pytomo.machines.DIIID.BOLO.BOLO import loader_BOLO
        
        loader = loader_BOLO(self.shot,self.geometry_path,self.MDSconn)
        
        self.detectors_dict= loader.detectors_dict

        self.calb_0 = loader.calb_0
        self.nl =  loader.nl
        
        self.dets_index = loader.dets_index
        self.dets = loader.dets
        self.tvec = loader.tvec
        
        self.sample_freq = len(self.tvec)/(self.tvec[-1]-self.tvec[0])
    
        
        if self.load_power:
            self.total_rad = loader.get_total_rad()
            


    def load_equilibrium(self):
        """Poloidal flux matrix of the EFIT run (self.mag_diag, falling back to EFIT01 and
        EFITRT1), or of self.PFM if a flux matrix was given in the inputs."""
        from pytomo.core.equilibrium import FluxEquilibrium
        if self.PFM is not None:  # {'pfm' (R, Z, t) normalized, 't_eq', 'Rmesh', 'Zmesh'[, 'Rmag', 'Zmag']}
            p = self.PFM
            psin = np.moveaxis(np.asarray(p['pfm']), -1, 0)
            if 'Rmag' in p:
                Rmag, Zmag = p['Rmag'], p['Zmag']
            else:  # axis at the minimum of psin
                i = psin.reshape(len(psin), -1).argmin(1)
                Rmag, Zmag = np.asarray(p['Rmesh'])[i // psin.shape[2]], np.asarray(p['Zmesh'])[i % psin.shape[2]]
            return FluxEquilibrium(p['t_eq'], p['Rmesh'], p['Zmesh'], psin, Rmag, Zmag)

        from pytomo.machines.DIIID import map_equ
        eqm = map_equ.equ_map(self.MDSconn)
        for diag, exp, ed in ((self.mag_diag, self.mag_exp, self.mag_ed), ('EFIT01', 'DIIID', 0), ('EFITRT1', 'DIIID', 0)):
            if eqm.Open(self.shot, diag=diag, exp=exp, ed=ed) and np.size(eqm.t_eq) > 2:
                break
            warning('equilibrium %s for shot %d was not found, trying another one' % (diag, self.shot))
        else:
            raise IOError('no equilibrium found for shot %d' % self.shot)
        eqm._read_pfm()
        eqm._read_scalars()
        psin = (eqm.pfm - eqm.psi0) / (eqm.psix - eqm.psi0)  # (R, Z, t)
        return FluxEquilibrium(eqm.t_eq, eqm.Rmesh, eqm.Zmesh, np.moveaxis(psin, -1, 0),
                               eqm.ssq['Rmag'], eqm.ssq['Zmag'])

    def load_geom(self):
 
        global loader

        loader.load_geom(self.geometry_path_program)
        if self.input_diagn in ['SXR', 'SXR fast'] :
            global loader2
            if loader2 is not None:
                loader2.load_geom(self.geometry_path_program)

  
            
    def get_data(self, failsave = True,tmin = -np.inf,tmax = np.inf):

        t = time.time()
        global loader

    
        tvec, data, error = loader.get_data(tmin,tmax)
        wrong_dets_damaged = np.where(np.isin(loader.all_los,loader.wrong_dets_damaged))[0]
      

        if self.input_diagn in ['SXR', 'SXR fast']:
            global loader2
            if loader2 is not None:
                tvec2, data2, error2 = loader2.get_data(tmin,tmax)
                nt = min(tvec.size, tvec2.size)
                data = np.hstack((data[:nt], data2[:nt]))
                error = np.hstack((error[:nt],error2[:nt]))
                tvec = tvec[:nt]
                #BUG funguje to i pro rychla data?

                wrong_dets_damaged2 = np.where(np.isin(loader2.all_los,loader2.wrong_dets_damaged))[0]
                wrong_dets_damaged = np.r_[wrong_dets_damaged,wrong_dets_damaged2+loader.nl]
             
                O = np.zeros((loader.nl,loader2.nl))
              
            
        self.wrong_dets_damaged  = np.unique(np.r_[self.wrong_dets_damaged,wrong_dets_damaged])
       
        ind_t = slice(None,None)
        if  len(tvec) > 5000:  ind_t = np.random.randint(len(tvec),size=1000)

        mean_data = np.nanmean(data[ind_t],axis=0)

        if not self.error_is_noise:
            #include also "nonstatistical noise"  by min_error and sigma
            # new array: error may be a view of the loader cache, which must not be modified
            error = np.hypot(error, np.single(mean_data*self.sigma))
            error += np.abs(mean_data)*self.min_error
        # else error is the noise alone: prepare_data averages it and then adds them

        print('loading time: %.1f s'%( time.time()-t))

        return  tvec, data, error 
         
        
        
        
        
    def VesselStructures(self):
        self.struct_dict = {}
        
        try:
            from pytomo.machines.DIIID.map_equ import get_gc
            comp_r,comp_z = get_gc(self.shot, self.mds_server)
            self.struct_dict['inner boundary'] = comp_r['vessel'],comp_z['vessel']
        except:
            pass
        


       
    def bremsstrahlung_power(self,n_e, T_e,Zeff):
        '''
        Calculate the radiation power density from bremsstrahlung radiation.
        This calcuation uses the popular formula in cgs/eV/A units giving power in W/cm**3
        or equivalently MW/m**3
        power = [1.89e-28 * gff * n_e**2 * Zeff / (np.sqrt(T_e)*lambda**2)] * exp[-hc/(T_e*lambda)]
        here gff = 1.35 T_e**0.15 and n_e in (cm**-3), T_e in (eV) and lambda in (A).
        for these units hc=1.2400e4
        Total bremsstrahlung (NRL Formulary) power in W/cm**3 is
        power = 1.69e-32 ne**2 np.sqrt(Te) Zeff

        inputs
        (none) : Returns total bremsstrahlung radiation.
        wavelength: scalar or array where scalar used for a VB filterscope system
            and array used for SXR or other system with wavelength dependent response.
            Must be ascending in wavelength.
        transmission: Filter transmisson function of (ascending) wavelength.
        outputs
        Radiated power in (time,space) for total bremsstrahlung power (W/cm**3 or MW/m**3)
        visible bremsstrahlung at wavelength (W/cm**3/A) or filtered,
        wavelength integrated emissivity for SXR (W/cm**3)
        '''
        
        h = 6.6261e-34
        c = 2.9979e8
        q = 1.6022e-19
        
        filter_dict = np.loadtxt(os.path.join(self.geometry_path,'radiation','adas414_adf35_Be125_Si300.dat'))
        # Energy in eV
        energy = filter_dict[::-1,0]
        # Filter response on energy(ascending) and wavelength(descending) grid
        transmission = filter_dict[::-1,1]
        # Wavelength in A
        wavelength = h*c/(energy*q)*1.e10
        from scipy import  integrate
        T_e = np.maximum(T_e,1)
        # Free-free gaunt factor
        gff = 1.35 * T_e**0.15
        # hc for the quantity [hc/(Te*lambda)] for T_e in (eV) and lambda in (A)
        hc = 1.24e4

        coeff = 1.89e-28 * (n_e*1e-6)**2 * Zeff * gff / np.sqrt(T_e)

        vb_wl = np.outer(coeff , transmission/wavelength**2) * np.exp(-hc / np.outer(T_e,wavelength))
        vb_wl_int = integrate.simpson(vb_wl, x=wavelength, axis=1)
        
        return vb_wl_int*1e6
        
        
    def load_LBO(self):

        lbo_path = os.path.join(self.local_path,'geometry','DIIID','LBO','')
        
        if not os.path.exists(lbo_path):
            os.mkdir(lbo_path)

        lbo_path += "LBO_"+str(self.shot)+".txt"
    
        
        try:
            self.impur_inject_t = np.atleast_1d(np.loadtxt(lbo_path))             
            if np.all(np.isnan(self.impur_inject_t)):
                self.impur_inject_t = None
        except Exception as e:
            

            try:
       

                if self.shot<180289:   # suggested by Tomas, 9/24/19
                        #LBOSYNC  = self.MDSconn.get('PTDATA("LBOSYNC", %d) '%self.shot).data()
                        LBOSHUTT = self.MDSconn.get('_x = PTDATA("LBOSHUTT", %d)'%self.shot).data()
                        LBOQSWCH = self.MDSconn.get('_x = PTDATA("LBOQSWCH", %d)'%self.shot).data()
                        assert len(LBOSHUTT) != 1, 'no lbo data'

                        tvec = self.MDSconn.get('dim_of(_x)').data()
                else:

                        self.MDSconn.openTree('lbo', self.shot)
                        LBOSHUTT = self.MDSconn.get(r'\lbo::TOP.ACQ:INPUT_06').data()
                        LBOQSWCH = self.MDSconn.get(r'\lbo::TOP.ACQ:INPUT_05').data()

                        tvec = self.MDSconn.get(r'dim_of(\lbo::TOP.ACQ:INPUT_02,0)').data()*1000


                LBOQSWCH  = LBOQSWCH >= 1
                LBOSHUTT  = LBOSHUTT >= 1 #BUG

                assert np.any(LBOQSWCH&LBOSHUTT), 'no LBO'

                lbo_times = tvec[np.where((np.diff(np.double(LBOQSWCH&LBOSHUTT)) > 0 ))]/1e3
                
                if config.useCache:
                    np.savetxt(lbo_path, lbo_times,fmt='%3.5f' )
                self.impur_inject_t = lbo_times


                print('LBO times: '+ str(lbo_times))


            except:
                #raise
                self.impur_inject_t = None
                if config.useCache:
                    np.savetxt(lbo_path, (np.nan,))
            

    def load_others(self):
        #load centrifugal asymmetry profile and bremsstrahlung level 
        def unique_time_samples(tvec, *arrays):
            tvec = np.asarray(tvec).reshape(-1)
            unique_tvec, indices = np.unique(tvec, return_index=True)
            return (unique_tvec,) + tuple(np.take(array, indices, axis=0) for array in arrays)

        filter_states = set(getattr(self, 'sxr_filter_ids', {}).values())
        if len(filter_states) != 1:
            print('Warning: cannot select one DIII-D SXR filter table from settings %s; skipping radiation model'
                  % sorted(filter_states))
            return
        filter_state = int(next(iter(filter_states)))
        filter_tables = {3: 15, 5: 14}  # 12.7 um Be, 127 um Be
        filt = filter_tables.get(filter_state)
        if filt is None:
            print('Warning: DIII-D SXR filter setting %d has no matching atomic table; skipping radiation model'
                  % filter_state)
            return

        loaded = False
        data_path = self.geometry_path+'Bremsstrahlung_%d.npz'%self.shot
        if os.path.isfile(data_path) and config.useCache:
            try:
                with np.load(data_path, allow_pickle=True) as cached:
                    if 'filter_table' in cached and int(cached['filter_table']) == filt:
                        return
            except Exception:
                pass
        print('Loading radiation data ')

        try:

            kin_data = np.load( self.geometry_path+'kin_data_%d.npz'%self.shot,allow_pickle=True)
            
            
            ne = kin_data['ne'].item()
            ne_data = ne['data']
            ne_rho  = ne['rho']
            ne_tvec = ne['tvec']
            ne_err  = ne['err']
            
            
            Ti = kin_data['Ti'].item()
            Ti_data = Ti['data']
            Ti_rho  = Ti['rho']
            Ti_tvec = Ti['tvec']
            Ti_err  = Ti['err']
            
            Te = kin_data['Te'].item()
            Te_data = Te['data']
            Te_rho  = Te['rho']
            Te_tvec = Te['tvec']
            Te_err  = Te['err']
            
            omega =  kin_data['omega'].item()
            omega_data = omega['data']
            omega_rho  = omega['rho']
            omega_tvec = omega['tvec']
            omega_err  = omega['err']
            
            if 'Zeff' in kin_data:
                Zeff = kin_data['Zeff'].item()
                Zeff_data = Zeff['data']
                Zeff_rho  = Zeff['rho']
                Zeff_tvec = Zeff['tvec']
                Zeff_err  = Zeff['err']
            else:
                nimp = kin_data['nC6'].item()
                nimp_data = nimp['data']
                Zeff_rho  = nimp['rho']
                Zeff_tvec = nimp['tvec']
                nimp_err  = nimp['err']
                ne_tvec, ne_data, ne_err = unique_time_samples(ne_tvec, ne_data, ne_err)
                Zeff_tvec, nimp_data, nimp_err = unique_time_samples(Zeff_tvec, nimp_data, nimp_err)
                Zimp = 6  #carbon
                Zmain = 1  #carbon
                ne = interp1d(ne_tvec, ne_data,axis=0)(np.clip(Zeff_tvec, ne_tvec[0], ne_tvec[-1]))+1
                Zeff_data  = np.clip(Zimp*(Zimp-Zmain)*nimp_data/ne + Zmain,1,6)

            print('Loaded from kindata')
 
            loaded = True
        except Exception as e:
            #print(e)
            pass
        
 
        if not loaded:
            try:
                #assert not loaded, 'already loaded' 
 
                
                self.MDSconn.openTree('IONS', self.shot)
                Ti_data = self.MDSconn.get('_x=\\IONS::TOP.PROFILE_FITS.ZIPFIT.ITEMPFIT').data()*1e3
                Ti_rho  = self.MDSconn.get('dim_of(_x,0)').data()
                Ti_tvec = self.MDSconn.get('dim_of(_x,1)').data()/1e3
                Ti_err  = np.abs(self.MDSconn.get('error_of(_x)').data())*1e3
                
                omega_data = self.MDSconn.get('_x=\\IONS::TOP.PROFILE_FITS.ZIPFIT.TROTFIT').data()*1e3
                omega_rho  = self.MDSconn.get('dim_of(_x,0)').data()
                omega_tvec = self.MDSconn.get('dim_of(_x,1)').data()/1e3
                omega_err  = np.abs(self.MDSconn.get('error_of(_x)').data())*1e3

                nimp = self.MDSconn.get('_x=\\IONS::TOP.PROFILE_FITS.ZIPFIT.ZDENSFIT').data()*1e19
                Zeff_rho  = self.MDSconn.get('dim_of(_x,0)').data()
                Zeff_tvec = self.MDSconn.get('dim_of(_x,1)').data()/1e3
                nimp_err  = np.abs(self.MDSconn.get('error_of(_x)').data())*1e19
                Zimp = 6  #carbon
                Zmain = 1  #carbon

                self.MDSconn.closeTree('IONS', self.shot)
                
                self.MDSconn.openTree('ELECTRONS', self.shot)

                ne_data = self.MDSconn.get('_x=\\ELECTRONS::TOP.PROFILE_FITS.ZIPFIT.EDENSFIT').data()*1e19
                ne_rho  = self.MDSconn.get('dim_of(_x,0)').data()
                ne_tvec = self.MDSconn.get('dim_of(_x,1)').data()/1e3
                ne_err  = np.abs(self.MDSconn.get('error_of(_x)').data())*1e19

                Te_data = self.MDSconn.get('_x=\\ELECTRONS::TOP.PROFILE_FITS.ZIPFIT.ETEMPFIT').data()*1e3
                Te_rho  = self.MDSconn.get('dim_of(_x,0)').data()
                Te_tvec = self.MDSconn.get('dim_of(_x,1)').data()/1e3
                Te_err  = np.abs(self.MDSconn.get('error_of(_x)').data())*1e3
                
                ne_tvec, ne_data, ne_err = unique_time_samples(ne_tvec, ne_data, ne_err)
                ne_ = interp1d(ne_tvec, ne_data, axis=0, bounds_error=False)(Zeff_tvec)
                Zeff_data  = (Zimp**2*nimp - Zimp*Zmain*nimp + Zmain*ne_)/ne_

                self.MDSconn.closeTree('ELECTRONS', self.shot)
            except Exception as e:
                print('loading of ZIPFIT failed: '+str(e)) 
                
                return 
                
            
        ne_tvec, ne_data, ne_err = unique_time_samples(ne_tvec, ne_data, ne_err)
        Ti_tvec, Ti_data, Ti_err = unique_time_samples(Ti_tvec, Ti_data, Ti_err)
        Te_tvec, Te_data, Te_err = unique_time_samples(Te_tvec, Te_data, Te_err)
        omega_tvec, omega_data, omega_err = unique_time_samples(omega_tvec, omega_data, omega_err)
        Zeff_tvec, Zeff_data = unique_time_samples(Zeff_tvec, Zeff_data)
        tvec = np.unique(np.r_[Te_tvec,ne_tvec,Zeff_tvec,omega_tvec,Ti_tvec])
 
        rind = ne_rho<=1
        
      

        
        rhot = ne_rho[rind]
        Ti = interp1d(Ti_tvec, Ti_data[:,rind], axis=0, bounds_error=False)(tvec)
        Ti_err = interp1d(Ti_tvec, Ti_err[:,rind], axis=0, bounds_error=False)(tvec)

        omega = interp1d(omega_tvec, omega_data[:,rind], axis=0, bounds_error=False)(tvec)
        omega_err = interp1d(omega_tvec, omega_err[:,rind], axis=0, bounds_error=False)(tvec)

        Zeff = interp1d(Zeff_tvec, Zeff_data[:,rind], axis=0, bounds_error=False,fill_value="extrapolate")(tvec)
        
        Te = interp1d(Te_tvec, Te_data[:,rind], axis=0, bounds_error=False)(tvec)
        Te_err = interp1d(Te_tvec, Te_err[:,rind], axis=0, bounds_error=False)(tvec)

        ne = interp1d(ne_tvec, ne_data[:,rind], axis=0, bounds_error=False)(tvec)
        ne_err = interp1d(ne_tvec, ne_err[:,rind], axis=0, bounds_error=False)(tvec)



        sys.path.append( self.geometry_path)
        from pytomo.machines.DIIID.SXR.radiation.Bremsstrahlung import (CalcBackgroundRadiation,
                                                                        CalcRadiation, CalcZ,
                                                                        LoadAtomData, LoadFile)
        
        
        BR = np.ones_like(Te)*np.nan
        BR_low = np.ones_like(Te)*np.nan
        BR_up = np.ones_like(Te)*np.nan
        W = np.ones_like(Te)*np.nan
        W_low = np.ones_like(Te)*np.nan
        W_up = np.ones_like(Te)*np.nan
            
        ind = np.isfinite(Te)&np.isfinite(ne)
        ind2 = np.isfinite(Te)&np.isfinite(ne)&np.isfinite(Zeff)

        BR[ind2 ] = CalcBackgroundRadiation(ne[ind2],Te[ind2], Zeff[ind2],filt=filt)
        BR_low[ind2]= CalcBackgroundRadiation(np.maximum(1,ne-ne_err)[ind2],np.maximum(1,Te-Te_err)[ind2], Zeff[ind2]/1.1,filt=filt)
        BR_up[ind2] = CalcBackgroundRadiation((ne+ne_err)[ind2],(Te-Te_err)[ind2], Zeff[ind2]*1.3,filt=filt)
    
    
        W[ind]  = CalcRadiation(ne[ind],Te[ind],1e-4,filt=filt)
        W_low[ind]  = CalcRadiation(np.maximum(1,ne-ne_err)[ind],np.maximum(1,Te-Te_err)[ind],1e-4,filt=filt)
        W_up[ind]   = CalcRadiation((ne+ne_err)[ind],(Te+Te_err)[ind],1e-4,filt=filt)


        from scipy.constants import e,m_p,m_u, mu_0


        m_i = 2
        m_z = 183
        Z_i = 1.


        R0 = 1.7
        a0 = 0.5  
        R_cxrs = R0+a0*rhot
        vtor = omega*R_cxrs#/(2*np.pi)   
        mach = np.sqrt(np.abs(2*m_u/e*vtor**2/(2*Ti)))

        Z_w  = CalcZ(Te,element='W')


        M02 = (mach**2*m_z/m_i*(1-(m_i/m_z*Z_w*Zeff)*Te/(Ti+Zeff*Te)))/R_cxrs**2*R0**2
        
        prof_LFS = np.exp((M02/R0**2)*(R_cxrs**2-R_cxrs**2)) # = 1
        prof_HFS = np.exp((M02/R0**2)*((R0-a0*rhot)**2-R_cxrs**2))
        asym = np.abs(prof_LFS-prof_HFS)/(prof_HFS+prof_LFS) #not consistent with tomography definition for large Mach! 
  
        np.savez_compressed(data_path,
                    tvec=np.single(tvec),
                    rho=np.single(rhot), #rho toroidal 
                    BR=np.single(BR),
                    BR_low=np.single(BR_low),
                    BR_high=np.single(BR_up),
                    W=np.single(W),
                    W_low=np.single(W_low),
                    W_high=np.single(W_up),
                    asym=np.single(asym),
                    filter_table=np.int16(filt))
         
