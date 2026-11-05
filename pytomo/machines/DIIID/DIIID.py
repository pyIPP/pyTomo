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
        if isinstance(self.mds_server,str):
            try:
                import threading
                P = threading.Thread(target=self.connect_mdsplus )
                P.start()
                P.join(timeout=2)
                if self.MDSconn is None:
                    raise TimeoutError
                print('MDSplus connected')
            except TimeoutError:
                print('MDS connection with server "%s" was not established'%self.mds_server) 
                self.MDSconn = None
        else:
            self.MDSconn = self.mds_server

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

       
        self.load_mag_equilibrium()

    
    
    #@killer_call(timeout=4)E
    def connect_mdsplus(self):
        import MDSplus as mds
        self.MDSconn = None
        self.MDSconn = mds.Connection(self.mds_server ) 
    
    def SXR(self, fast_data=False,toroidal=False):
        
        
        self.default_calb = 'variable'   
        self.allow_self_calibration = False
        self.sigma = 0.01 #just guess!!
        self.min_error = 0.005#just guess!!
        self.allow_negative = True
        from pytomo.machines.DIIID.SXR.load_SXR import loader_SXR    
 

        global loader
        loader = loader_SXR(self.shot,self.geometry_path,self.MDSconn, fast_data, toroidal)
        
        from copy import deepcopy
        self.detectors_dict = deepcopy(loader.detectors_dict)

        self.calb_0 = loader.calb_0
        self.nl =  loader.nl
        
        self.dets_index = loader.dets_index
        self.dets = loader.dets
        self.tvec = loader.tvec
        self.Phi = [loader.Phi[k] for k in list(self.detectors_dict.keys())]
    
        if self.input_diagn in ['SXR', 'SXR fast'] :
            global loader2
            try:
                loader2 = loader_SXR(self.shot,self.geometry_path,self.MDSconn, fast_data,~toroidal)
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
        self.sigma = 0.005 #just guess!!
        self.min_error = 0.005#just guess!!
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
            
        self.use_pfm = True


    def init_equ(self):
        # initialise equ_map from cached or loaded data
        from pytomo.machines.DIIID import map_equ
        eqm = map_equ.equ_map(None)
        
        for k, v in self.PFM.items():
            setattr(eqm,k,v )
        if 'Rmag' in self.PFM:
            eqm.ssq = {'ERROR':None, 'Rmag': eqm.Rmag, 'Zmag': eqm.Zmag,} 
        eqm.eq_open=True 
        
        return eqm

    def get_psi(self, tvec,xgridc, ygridc):
        eqm = self.init_equ()
        R,Z = np.meshgrid(xgridc,ygridc)
        Psi = eqm.rz2rho(R[None],Z[None],tvec,coord_out='Psi')  
      
        return np.squeeze(np.sqrt(np.maximum(0,Psi)))
    
    def get_mag_contours(self,tvec,rho):
        eqm = self.init_equ()
        eqm.psi0 = eqm.t_eq*np.nan
        eqm.eq_open=True        
        
        return eqm.rho2rz(rho**2, tvec,'Psi',True)  
            
  
                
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

       #include also "nonstatistical noise"  by min_error and sigma
        # new array: error may be a view of the loader cache, which must not be modified
        error = np.hypot(error, np.single(mean_data*self.sigma))
        error += np.abs(mean_data)*self.min_error

        print('loading time: %.1f s'%( time.time()-t))

        return  tvec, data, error 
         
        
        
        
        
    def load_mag_equilibrium(self):
        
         #BUG!!!!  eqm do not support TRANSP CDF files with equlibrium
         
        eq_path = os.path.join(self.local_path,'geometry','DIIID','equilibrium','')

        if not os.path.exists(eq_path):
            os.mkdir(eq_path)

        eq_path += 'MagField_fast_%d.npz'%self.shot

        if not os.path.isfile(eq_path):
            
            if os.name == 'nt': #for windows!
                os.system("""ssh  odstrcilt@cybele.gat.com -p 2039 " ssh omega 'module load intel; python /fusion/projects/codes/pytomo/load_eq.py %d %s'" """%(self.shot, self.mag_diag))
                os.system('scp omega:/local-scratch/odstrcilt/MagField_fast_%d.npz   \\Users\\odstrcil\\tomography\\geometry\\DIIID\\equilibrium\\'%self.shot)
                
            else:
          
                print('No cached equilibrum file ' )
                

                
                
                
                eq_diags = ((self.mag_diag,self.mag_exp,self.mag_ed),('EFIT01','DIIID',0),('EFITRT1','DIIID',0) )
                
                stat = False
                
                if self.PFM is None:
                    from pytomo.machines.DIIID import map_equ
                    if not hasattr(self,'eqm'):
                        eqm = map_equ.equ_map(self.MDSconn)   
                        
                    for diag,mag_exp,mag_ed  in eq_diags:
                        stat = eqm.Open(self.shot, diag=diag, exp=mag_exp, ed=mag_ed)
                       
                        if stat and np.size(eqm.t_eq) >2 : break
                        warning('Warning: equlibrium for shot:%d diag:%s  exp:%s  ed:%d  was not found!! other will be used'%(self.shot,diag,mag_exp,mag_ed))

                    if not stat:
                        raise Exception('equlibrium for shot:%d diag:%s  exp:%s  ed:%d  was not found!! use another one'%(self.shot,self.mag_diag,self.mag_exp,self.mag_ed))
                    mag_diag = self.mag_diag
                    from pytomo.machines.DIIID.mag_equ import Equlibrium

                    EQU = Equlibrium(self.MDSconn, eqm, self.shot, mag_diag,self.mag_exp,self.mag_ed)
                else:
                    eqm = self.init_equ()
             
                    from pytomo.machines.DIIID.mag_equ import Equlibrium

                    EQU = Equlibrium(eqm = eqm) 
                    mag_diag = 'EFIT'
                
    
                
                if 'TRA' in mag_diag:
                    output = EQU.getTranspEquilibrium()
                else:
                    output = EQU.getStandartEquilibrium()
                output[mag_diag] = mag_diag

                
                self.tsurf = output['tsurf']
                self.surf_coeff = output['surf_coeff']
                self.mag_axis = output
                self.mag_axis['tvec'] = output['tvec_fast']
            
                try:
                        
                    pfm = np.copy(eqm.pfm)
                    pfm-= eqm.psi0
                    pfm/= (eqm.psix-eqm.psi0)
                    pfm_tvec = eqm.t_eq
                    pfm_R = eqm.Rmesh
                    pfm_Z = eqm.Zmesh
                    self.PFM = {'pfm':pfm,'t_eq':pfm_tvec,'Rmesh':pfm_R,'Zmesh':pfm_Z}
                    output.update(self.PFM)
                except:
                    pass
           
           
                np.savez_compressed(eq_path,diag=mag_diag,exp=self.mag_exp,
                                ed=self.mag_ed,**output)


                self.MDSconn.closeAllTrees()

      
        if os.path.isfile(eq_path) and not hasattr(self, 'surf_coeff'):
            data = np.load(eq_path,allow_pickle=True)
            self.tsurf = data['tsurf']
            self.surf_coeff = data['surf_coeff']
            mag_diag = data['diag'].item()
            if isinstance(mag_diag,bytes): mag_diag = mag_diag.decode('utf-8')
            if mag_diag != self.mag_diag and not (self.mag_diag == 'EQI' and mag_diag == 'EQH'):
                warning('Warning: requested equilibrium differs from the stored: %s vs %s'%(mag_diag, self.mag_diag))

            self.mag_axis = {'tvec':data['tvec_fast'], 'Rmag':data['Rmag'], \
            'Zmag':data['Zmag'],'ahor':data['ahor'],'bver':data['bver']}
            
            if 'pfm' in data:
                try:
                    self.PFM = {'pfm':data['pfm'],'t_eq':data['pfm_tvec'],'Rmesh':data['pfm_R'],'Zmesh':data['pfm_Z']}
                except:
                    self.PFM = {'pfm':data['pfm'],'t_eq':data['t_eq'],    'Rmesh':data['Rmesh'],'Zmesh':data['Zmesh']}
        
        try:
            self.mag_dt = np.amax(np.diff(self.mag_axis['tvec']))
        except:
            self.mag_dt = 1e-3
            
        self.mag_axis['Rmag'] = np.copy(self.surf_coeff[:,-1,0,0])
        self.mag_axis['Zmag'] = np.copy(self.surf_coeff[:,-1,0,1])
        self.surf_coeff[:,-1,0,:2] = 0
        if np.size(self.mag_axis['ahor']) == 1 and (self.mag_axis['ahor'] is None or self.mag_axis['ahor'].item() is None):
            self.mag_axis['ahor'] = np.ones_like(self.mag_axis['tvec'])
            self.mag_axis['bver'] = np.ones_like(self.mag_axis['tvec'])

    def VesselStructures(self):
        self.struct_dict = {}
        
        try:
            from pytomo.machines.DIIID.map_equ import get_gc
            comp_r,comp_z = get_gc(self.shot, self.mds_server)
            self.struct_dict['inner boundary'] = comp_r['vessel'],comp_z['vessel']
        except:
            pass
        


       
    def mag_equilibrium(self, tvec, preferCache = True, dryRun = False, return_mean = False,
                  surf_slice=slice(None,None),n_rho=60,n_theta=100,rho=None, radial_coordinate=None):
    
    
        """ Method to load magnetic field (contours). Try to load from local cache, if it is not possible try 
        to load from JET network and store it localy. Loaded field is only with limited precision (max 100 timeslices and it is interpolated)
         
        :param array tvec: Time vector  of requested  magnetic field
        :param bool dryRun: Do not return interpolated field
        :param bool preferCache: Use cached data if possible, it is faster

        :var array magx, magy: Arrays of magnetic lines possitions
        :var array tsurf: Time vector that belongs to ``magx``, ``magy``
        :raises Asseration: No connection to JET network"
        :rtype:  Coordinates of magnetic field interpolated to the requested time vector ``tvec``
        """
        
                
        def surf_polyval(rho,theta, p_rcos,p_zcos,p_rsin,p_zsin):
            #evaluate equilibrium polynom
            nmom = np.size(p_rcos,-1)
            rho = np.atleast_1d(rho)

            P = np.double(np.dstack((p_rcos,p_zcos,p_rsin,p_zsin)))
            moments = np.zeros((nmom, 4, np.size(rho)))
                
            #horner scheme
            for p in P:
                moments *= rho[None,None]
                moments += p[:,:,None]
            

            angle = np.outer(np.arange(nmom),theta )
            C = np.cos(angle)
            S = np.sin(angle)
            r_plot = np.tensordot(moments[:,0].T,C,axes=([-1,0])) #rcos
            r_plot+= np.tensordot(moments[:,2].T,S,axes=([-1,0])) #rsin
            z_plot = np.tensordot(moments[:,1].T,C,axes=([-1,0])) #zcos
            z_plot+= np.tensordot(moments[:,3].T,S,axes=([-1,0])) #zsin
        
            
            return r_plot.T, z_plot.T


        if rho is None:
            rho = np.linspace(0,1,n_rho)#[surf_slice]
        tvec = np.atleast_1d(tvec).astype('double')
        

      
        tvec  =  np.copy(tvec)

        tvec[tvec<self.tsurf[0]] = self.tsurf[0]
        tvec[tvec>self.tsurf[-1]] = self.tsurf[-1]

        
        
        ind  = slice(max(0,np.searchsorted( self.tsurf, tvec.min()-self.mag_dt*2)-1), 
                     min(len(self.tsurf),np.searchsorted( self.tsurf, tvec.max()+self.mag_dt*2)+1))

        from pytomo.shared_modules import MovingAveradge

        theta = np.linspace(-np.pi,np.pi,n_theta)
        fast_tvec = self.mag_axis['tvec']

        #calculate separatrix
        if len(tvec) > 1:
            n_smooth = max(int(np.mean(np.diff(tvec))/np.mean(np.diff(fast_tvec))),1)
        else:
            n_smooth = sum((fast_tvec<tvec[-1]+self.mag_dt)&(fast_tvec>tvec[0]-self.mag_dt))
    
        surf_coeff = np.copy(self.surf_coeff[ind])
        if np.any(np.isnan(surf_coeff)):
            raise Exception('nans in surf_coeff!!')
        
        
        tsurf = np.copy(self.tsurf[ind])

        surf_coeff = interp1d(tsurf, surf_coeff,axis=0,copy=False, bounds_error=False, fill_value=np.nan)(tvec)

        if return_mean:
            ind_fast = slice(fast_tvec.searchsorted(tvec[0]-self.mag_dt),
                             fast_tvec.searchsorted(tvec[-1]+self.mag_dt)+1)
            
            #print self.mag_axis['ahor']
            ahor = np.atleast_1d(np.median(self.mag_axis['ahor'][ind_fast]))
            bver = np.atleast_1d(np.median(self.mag_axis['bver'][ind_fast]))
            R0   = np.atleast_1d(np.median(self.mag_axis['Rmag'][ind_fast]))
            Z0   = np.atleast_1d(np.median(self.mag_axis['Zmag'][ind_fast]))
            
        else :
            fast_tvec = fast_tvec

            Dt = (tvec[-1]-tvec[0])/len(tvec)+(fast_tvec[-1]-fast_tvec[0])/fast_tvec.size
            tmin = max(tvec[0],fast_tvec[0 ])#- Dt*(n_smooth+1)
            tmax = min(tvec[-1],fast_tvec[-1])#+Dt*(n_smooth+1)
            imin = len(fast_tvec)-(-fast_tvec[::-1]).searchsorted(-tmin)
            imax = fast_tvec.searchsorted(tmax)
            imin = max(0, imin-n_smooth-1 )
            imax = min(len(fast_tvec), imax+n_smooth+1 ) #BUG can couse problems at the begining and end

            ahor = MovingAveradge(np.double(np.copy(self.mag_axis['ahor'][imin:imax])),n_smooth)
            bver = MovingAveradge(np.double(np.copy(self.mag_axis['bver'][imin:imax])),n_smooth)
            R0   = MovingAveradge(np.double(np.copy(self.mag_axis['Rmag'][imin:imax])),n_smooth)
            Z0   = MovingAveradge(np.double(np.copy(self.mag_axis['Zmag'][imin:imax])),n_smooth)
            mag_tvec = fast_tvec[imin:imax]
            
            ahor = np.interp(tvec,mag_tvec, ahor)
            bver = np.interp(tvec,mag_tvec, bver)
            R0   = np.interp(tvec,mag_tvec,   R0)
            Z0   = np.interp(tvec,mag_tvec,   Z0)
                

             
        #renormalize almost circular  flux surfaces by fast equilibrium data
        surf_coeff[...,0::2] *= ahor[:,None,None,None]
        surf_coeff[...,1::2] *= bver[:,None,None,None]

        surf_coeff[:,-1,0,0] += R0
        surf_coeff[:,-1,0,1] += Z0
        
        
        
             
        #apply shift from the config file
        #input_parameters = read_config(self.local_path+'/tomography.cfg')
       # self.magfield_shift_core = input_parameters['magfield_shift_core']
       # self.magfield_shift_lcfs = input_parameters['magfield_shift_lcfs']
      
       # if hasattr( config, 'magfield_shift') and  config.magfield_shift != (0,0):
        #    self.magfield_shift_core = config.magfield_shift
        #    print('config shift')
        #else:
        #    self.magfield_shift_core = input_parameters['magfield_shift_core']
    
        #shift only the center, not the separatrix            
        #surf_coeff[:,-1,0,:2] += self.magfield_shift_core
        #s#urf_coeff[:,-2,0,:2] -= self.magfield_shift_core
       # surf_coeff[:,-2,0,:2] += self.magfield_shift_lcfs


        if np.any(np.isnan(surf_coeff)):
            raise Exception('nans in surf_coeff!!')
        
        
        if  return_mean:      
            p_rcos,p_zcos,p_rsin,p_zsin = np.mean(surf_coeff, 0).T
            magx,magy = surf_polyval( rho ,theta, p_rcos.T,p_zcos.T,p_rsin.T,p_zsin.T)

        else:
            p_rcos,p_zcos,p_rsin,p_zsin = surf_coeff.T
            p_rcos,p_zcos,p_rsin,p_zsin = p_rcos.T,p_zcos.T,p_rsin.T,p_zsin.T
            
            magx = np.empty((np.size(theta), np.size(rho),np.size(tvec)),dtype='single')
            magy = np.empty((np.size(theta), np.size(rho),np.size(tvec)),dtype='single')
            

            for it, t in enumerate(tvec): #slowest
                magx[:,:,it],magy[:,:,it] = surf_polyval( rho ,theta, p_rcos[it],p_zcos[it],p_rsin[it],p_zsin[it])

   
        if np.any(np.isnan(magx)):
            raise Exception('nans in mag. surfaces!!')
        
        
        if radial_coordinate is None: radial_coordinate = self.radial_coordinate
        
        if radial_coordinate == 'r_a'  and np.size(rho)>1:
            self.convert_rho_2_r_a(rho, magx,magy)
        
        if radial_coordinate == 'r_V'  and np.size(rho)>1:
            self.convert_rho_2_r_V(rho, magx,magy)
        
        

        
        return rho,magx, magy
        
        

        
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
        loaded = False
        
        data_path = self.geometry_path+'Bremsstrahlung_%d.npz'%self.shot
        if os.path.isfile(data_path) and config.useCache:
            return 
            #pass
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
                
                ne_ = interp1d(ne_tvec, ne_data, axis=0, bounds_error=False)(Zeff_tvec)
                Zeff_data  = (Zimp**2*nimp - Zimp*Zmain*nimp + Zmain*ne_)/ne_

                self.MDSconn.closeTree('ELECTRONS', self.shot)
            except Exception as e:
                print('loading of ZIPFIT failed: '+str(e)) 
                
                return 
                
            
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

        filt = 14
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
                    asym=np.single(asym))
         
