#!/usr/bin/env python
# -*- coding: utf-8 -*-
import os
import numpy as np
from scipy import sparse
from pytomo.utils.logger import debug
from pytomo.utils.signal import MovingAveradge, mean_noise_factor
from pytomo.core.orthogonal_trans import generalized_abel_transform, global_basis_transform
import time
from scipy.stats.mstats import mquantiles
from scipy.ndimage import median_filter
#from copy import deepcopy
from pytomo import config
from pytomo.core.annulus import get_bd_mat
import gc
from scipy.interpolate import splprep, splev
from scipy.interpolate import interp1d

#AUTOR: Tomas Odstrcil  tomas.odstrcil@ipp.mpg.de


def _time_slice(tvec, tmin, tmax, undersampling):
    """Select the nearest sample for a single requested time."""
    if tmin == tmax:
        i = int(np.argmin(np.abs(tvec - tmin)))
        return slice(i, i + 1)
    imin, imax = tvec.searchsorted((tmin, tmax))
    return slice(imin, imax + 1, undersampling)


def _interp_per_slice(x, y, xq):
    """Linear interpolation along the radial axis when every time slice has its own grid.

    :param array x:  (n_rho, n_t) radial grids, increasing down each column
    :param array y:  (n_theta, n_rho, n_t) values on those grids
    :param array xq: (n_q, n_t) query points, one column per time slice
    :return: (n_theta, n_q, n_t)

    Replaces one `interp1d` per time slice. The per-column searches are done by a single
    `searchsorted`: shifting column `c` by `c*width` puts each grid in its own interval of
    one globally increasing array, so the global position minus `c*n_rho` is the local one.
    Query points outside a column's grid are extrapolated from its end interval, where
    `interp1d` would have raised (its `bounds_error` default); both grids here start at the
    magnetic axis, where the radial coordinate is 0, so that case does not arise.
    """
    n_rho, n_t = x.shape
    lo, width = x.min(), x.max() - x.min() + 1.
    shift = np.arange(n_t)*width - lo
    k = np.searchsorted((x+shift).ravel(order='F'), (xq+shift).ravel(order='F'))
    k -= np.repeat(np.arange(n_t)*n_rho, xq.shape[0])
    k = np.clip(k, 1, n_rho-1).reshape(xq.shape, order='F')

    cols = np.arange(n_t)
    x0, x1 = x[k-1, cols], x[k, cols]
    w = (xq-x0)/(x1-x0)
    return y[:, k-1, cols]*(1-w) + y[:, k, cols]*w


class Tokamak(object):
    """
    Representation of class of tokamak. Contain basic information about geometry, 
    borde, magnetic field and basic setting used for recontruction and postprocessing.

    >>> JET(input_path, 'SXR-slow',  shot, nx, ny,virt_chord )


    :var str name:  Name of tokamak
    :var int index: Index of the tokamak
    :var double xmin, xmax, ymin, ymax: boundaries of recontructed area of tokamak emissivity
    :var str geometry_path: Path to saved geometry, boundary or data
    :var double sigma:  Expected noise in data  += ``sigma``* sqrt(data) * sqrt(max(data))  (Poisson like noise)
    :var double min_error: Expected noise in data  += ``min_error`` * sqrt(max(data))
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
    :var array Xchords, Ychords: Arrays of chords coordinates, used in ``make_plots``
    :var array BdMat: Matrix that is nonzero inside the tokamak
    :var array boundary: Coordinates of points on boundary of tokamak
    :var array emiss_0: First guess of plasma emissivity, improve convergence
    :var bool error_is_noise: get_data returns the white noise of one sample (pytomo.utils.signal.noise_std)
        without systematic errors; prepare_data averages it, see _average_noise
    """

    error_is_noise = False


        
    def __getstate__(self):
        """Serialize reconstruction data without live diagnostic connections.

        Loaders and connections remain available on the original instance.
        A deserialized tokamak can be used for reconstruction but cannot
        access the diagnostic server until its connection is re-established.
        """
        state = self.__dict__.copy()
        for name in ('_loader', '_loader2', 'MDSconn', 'dd'):
            state.pop(name, None)
        if 'mds_server' in state and not isinstance(state['mds_server'], (str, type(None))):
            state.pop('mds_server')
        return state

    def __init__(self, input_parameters,  input_diagn, coord,  name, norm, sigma, min_error, path,t_name):
        """ Initialize new tokamak and set default values.

            :param str input_diagn:  Name of main diagnostics
            :param int shot:
            :param int nx:
            :param int ny:
            :param int virt_chord:
            :param array magfield_shift: artificial shift of magnetic field

        """

        for a in ['shot',  'nx', 'ny', 'virt_chord',  'magfield_shift_core',
                  'magfield_shift_lcfs','transform_order_a', 'radial_coordinate',
                  'transform_order_r',  'boundary_width', 'transform_index',
                'prune_dets',    
                "boundary",'cos_com','sin_com','use_median_filter' ]:
            setattr(self, a, input_parameters[a])
        print("=========  TOKAMAK: "+ name+ " ====================")


        # BASIC PARAMETERS
        
        self.name = name
        self.xmin = coord[0]  #NOTE left side of most left pixel!!!
        self.xmax = coord[1]  #NOTE right side of right most pixel!!!
        self.ymin = coord[2]
        self.ymax = coord[3]
        self.plot_coord = coord # default expectation => coord contains whole vessel 
        self.geometry_path = os.path.normpath(path)+os.sep
        os.makedirs(self.geometry_path, exist_ok=True)
        self.tmp_folder = input_parameters['tmp_folder']
 
        self.allow_self_calibration = False  #  use special recontruction to obtain optimal ratios of detectords

        self.wrong_dets_damaged = []
        self.wrong_dets = []

        self.rad_profile = 'Emiss' 
        self.set_resolution(self.nx, self.ny)
        self.sigma = sigma
        self.min_error = min_error
        self.norm = norm
        self.t_name = 's'   # time in seconds
        self.nl = np.nan   # default number of chord is unknown
        self.default_calb  = 'const'  # const, none, variable
        self.camera = False  # in the case of tangential  camera => True
        self.allow_negative = True  # negative values are most often unphysical but not always 
        self.beta = 0

        if self.radial_coordinate == 'r_a':
            self.rho_label = '$r/a$'
        elif self.radial_coordinate == 'rho_pol':
            self.rho_label = r'$\rho_\theta$'
        elif self.radial_coordinate == 'r_V':
            self.rho_label = r'$\rho_V$'
        else:
            raise Exception('Coordinate is not implemented')
        
        
        
        self.expect_zero = False
        self.impur_inject_t = None   #times of laser blow off or other kinds of impurity innjections
        self.shift = 10    #initial guess of the MFI method    (non necessery for linear-like methods)
        self.geometry_version=None #if more different version of geometry was avalible (due to diagnostics changes etc..)
        self.boundary_lcfs = True# the boundary is given by the last closed flux surface
        if not hasattr(self,'vessel_boundary'):
            print('loading vessel')
            self.vessel_boundary = np.loadtxt(self.geometry_path+'border.txt')
        
        if np.all(self.vessel_boundary[0,:] != self.vessel_boundary[-1,:]):   # first and last point are different            
            self.vessel_boundary = np.r_[self.vessel_boundary, self.vessel_boundary[(0,),:]]
            
        
        
        # transformations =========================================================

        self.wide_boundary = False
        self.boundaryWidth = 10


    def _post_init(self):
        """ 
        Commands that needs to be run after the data loading 
        """
        self.Ndets = len(self.dets_index)   #  number of standalone detectors 
        
        wrong_dets_file = os.path.join(self.geometry_path,'wrong_channels',str(self.shot))
        if os.path.isfile(wrong_dets_file):
            with open(wrong_dets_file,'r') as file:
                wrong_dets_stored = [int(float(a)) for a in file if a.strip()]
            # the channels the user removed when this shot was opened before. They go to
            # "wrong_dets_defined" as well, because "wrong_dets_pref" is overwritten later
            # by the automatic detection of invalid channels of some diagnostics.
            config.wrong_dets_defined = np.unique(np.r_[
                wrong_dets_stored, np.asarray(config.wrong_dets_defined, dtype=int).ravel()])
            config.wrong_dets_pref = np.unique(np.r_[
                wrong_dets_stored, np.asarray(config.wrong_dets_pref, dtype=int).ravel()])
 

        
    def set_resolution(self,nx, ny):
        self.nx = nx
        self.ny = ny
        self.npix = nx*ny
        
        #width of the pixels
        self.dx =(self.xmax-self.xmin)/np.double(self.nx)
        self.dy =(self.ymax-self.ymin)/np.double(self.ny)

        #NOTE coordinates of the lower left corner of the pixel! 
        self.xgrid = np.linspace(self.xmin,self.xmax,self.nx,endpoint=False)
        self.ygrid = np.linspace(self.ymin,self.ymax,self.ny,endpoint=False)

        
        self.area_axis = np.r_[self.xmin,self.xmax, self.ymin, self.ymax]
        # axis for geometry generation (camera)
        self.geometry_axis = np.r_[self.xmin,self.xmax, self.ymin, self.ymax, -self.xmax, self.xmax]


    def generate_transform(self, tvec):


        tvec = np.asarray(tvec.mean())
        debug('Transformation : ' + str(self.transform_index) ) 
        params = [self,tvec, self.transform_order_r,self.transform_order_a,
                         self.cos_com, self.sin_com]
        
        if   self.transform_index == 'none': # None
            Transform = sparse.eye(self.npix,self.npix)
        elif self.transform_index == 'abel': # Abel
            Transform= generalized_abel_transform(*params)
            self.wide_boundary = True
            
        elif self.transform_index == 'cormack': # Cormack
            Transform = global_basis_transform('zernike',*params)
            self.wide_boundary = True
            
        elif self.transform_index == 'bessel': # Fourier-Bessel
            Transform = global_basis_transform('bessel',*params)
            self.wide_boundary = True
        else:
            raise Exception("missing transform")
            return        

        self.npix = np.size(Transform,1)

        debug('Transform done')
        
        return  Transform


    def get_boundary(self,N=100, coords = None,time=None,k=1):

        if  coords is None:
            if self.boundary_lcfs and not time is None and self.boundary > 0:
                #get the separatrix
                rho,magr,magz=self.mag_equilibrium(time,surf_slice=[-1,],rho=1)
                coords = np.hstack((magr,magz))[:,:,0]
            else:
                coords = self.vessel_boundary
      
        if np.any(coords[-1,:] != coords[0,:]) and np.linalg.norm(coords[-1,:]-coords[0,:])<1e-10:
            #rounding error
            coords[0,:] = coords[-1,:]
        elif np.any(coords[-1,:] != coords[0,:]):
            coords = np.r_[coords, coords[(0,),:]]
        
        try:
            tckp,u = splprep(coords.T,s=1e-5,k=k, per=1)
            boundary_p = np.array(splev(np.linspace(0,1,N),tckp)).T
        except:
            return coords

        return boundary_p



        
    def prepare_tokamak(self):
        debug('prepare_tokamak')

        if True or not 'Tmat' in vars(self) or np.size(self.Tmat,1) != self.nx*self.ny :
            from pytomo.core.geom_mat_setting import geom_mat_setting
            self.Tmat , self.Xchords, self.Ychords = geom_mat_setting(self,self.nx,  self.ny, self.virt_chord)
        
        # First guess of emissivity, can improve first step and convergence ??
        print("===========create tokamak===========")
            
        # used for normalization in MFI
        self.normTmat = self.Tmat.sum()/self.Tmat.nnz
 
        debug( "object tokamak done")


    def get_data(self, failsave = True,tmin = -np.inf,tmax = np.inf,return_err=False,tind=None):
        """
        Returns loaded data from cache -> prevents memory issues
        """        
        #BUG very ugly solution!!!
        
  
        try:
            
            
            debug( 'load from cache')
            d = np.load(self.geometry_path+'data_cache.npz')

            if d['shot'] != self.shot:
                raise  Exception('wrong shot number')
           
            d['dets_pruned']

            if return_err:
           
                saturated = d['saturated'] if 'saturated' in d else None 
                return d['err'], saturated
            
            
            data = d['data']
            tvec = d['tvec']

            assert np.shape(data)[0] == len(tvec), "Wrong size of saved data,\
                regenerate data !!" + str(np.shape(data)) + " "+str(np.shape(self.dets))
                
            t_ind = slice(*tvec.searchsorted([tmin,tmax]))
   

            
            errors = self.generate_errors(data[t_ind],t_ind,all_types=True)
            return tvec[t_ind],data[t_ind], errors
    
            print('data loaded from cache')
        except Exception as e:
            print('get_data '+str(e))

            if failsave:
                time.sleep(1)
                print('get_data self.prepare_tokamak()')
                return self.get_data( False, tmin = tmin,tmax = tmax,return_err=return_err)
            else:
                print('failsave '+str(failsave))
                raise
 
    def save_data(self, data, tvec=None, dets=None, err=None, saturated=None):
        """
        Store data (ndets, nt) in the cache read by `get_data` (used by TCV loaders).
        err: offset error (ndets,) or (ndets, nt); saturated: bool (ndets, nt)
        """
        out = dict(shot=self.shot, tvec=tvec, data=np.asarray(data, dtype=np.single).T,
                   dets_pruned=self.dets if dets is None else dets,
                   err=np.zeros(np.shape(data)[0]) if err is None else np.asarray(err).T)
        if saturated is not None and np.ndim(saturated) == 2:
            out['saturated'] = np.asarray(saturated).T
        np.savez(self.geometry_path+'data_cache.npz', **out)

    def generate_errors(self, data,t_ind,all_types=True):
        """
        Try to generate expected errors according to values of min_error and sigma in
        class tokamak. The expected errors are partially constant and partialy depends on emissivity
        """
        N,ndet = data.shape
        error  = np.fabs(data)+1e-10
        std_offset,saturated = self.get_data(return_err=True)
        if np.ndim(std_offset) == 2:  # (nt, ndets); a constant offset error is (ndets,)
            std_offset = std_offset[t_ind]
        
        if std_offset is None or np.size(std_offset) == 1: #not defined
            std_offset = np.zeros_like(data[0])

        if saturated is None or np.size(saturated) == 1: #not defined
            saturated = np.zeros_like(data,dtype='bool')
        else:
            saturated = saturated[t_ind]
  
        saturated |= data < - np.abs(np.mean(data))*0.1  #sometimes are saturated channels negative
        std_offset[np.isnan(std_offset)] = 0   #error from the remooving of the offset
        
   

        ind = slice(None,None)   if N < 1000 else np.random.randint(N, size=1000)
        tmp_error = error[ind]
        if N>10:  m = mquantiles(tmp_error, 0.9,axis=0)
        else:     m = np.nanmean(tmp_error,axis=0)

        
        Nsmooth = max(1,N//20)


        error = (1/error[:(N//Nsmooth)*Nsmooth].reshape(N//Nsmooth, Nsmooth,ndet)).mean(1)
        error[error!= 0] = error[error!= 0]
        error[error== 0] = np.inf
        error = 1/np.repeat(np.c_[error.T, error.T[:,-1]], Nsmooth, 1)[:,:N].T        

        error[(data.mean(0) <= 1e-6)|np.isnan(error)] = np.inf
        error[saturated] = np.inf

        error = np.sqrt(error, out = error)   # ugly fix for old  numpy
 
        error *= self.sigma*np.sqrt(np.abs(m))

        error += self.min_error * np.nanmean(data.ravel())
        error += std_offset

        if np.any(np.isnan(error)):
            print('nans in errors')

        return error
    


    # ------------------------------------------------------------ magnetic equilibrium
    # Supported machines implement load_equilibrium() returning a core.equilibrium.FluxEquilibrium
    # (poloidal flux matrix as stored in the database). It is loaded once per tokamak object (shot).

    @property
    def equilibrium(self):
        if getattr(self, '_equilibrium', None) is None:
            self._equilibrium = self.load_equilibrium()
        return self._equilibrium

    @property
    def mag_axis(self):
        """Magnetic axis {'tvec', 'Rmag', 'Zmag'}."""
        if getattr(self, '_mag_axis', None) is None and hasattr(self, 'load_equilibrium'):
            eq = self.equilibrium
            return {'tvec': eq.tvec, 'Rmag': eq.Rmag, 'Zmag': eq.Zmag}
        return self._mag_axis

    @mag_axis.setter
    def mag_axis(self, value):
        self._mag_axis = value

    def _shift(self, rho):
        """Artificial shift of the equilibrium (config magfield_shift_core/lcfs), in m."""
        core = np.asarray(getattr(self, 'magfield_shift_core', (0, 0)) or (0, 0), dtype=float)
        lcfs = np.asarray(getattr(self, 'magfield_shift_lcfs', (0, 0)) or (0, 0), dtype=float)
        if not core.any() and not lcfs.any():
            return 0, 0
        rho = np.asarray(rho)
        return (core[0] + rho * (lcfs[0] - core[0])) * self.norm, (core[1] + rho * (lcfs[1] - core[1])) * self.norm

    def mag_equilibrium(self, tvec, return_mean=False, surf_slice=slice(None, None), n_rho=60,
                        n_theta=100, rho=None, radial_coordinate=None, **legacy):
        """Flux surfaces (R, Z) of shape (n_theta, n_rho) (return_mean: mean over tvec)
        or (n_theta, n_rho, len(tvec)), at radial coordinate values `rho` (default
        linspace(0, 1, n_rho)) of `radial_coordinate` (default self.radial_coordinate).

        Returns rho, R, Z (float32). Surfaces are closed: theta from -pi to pi.
        """
        if not hasattr(self, 'load_equilibrium'):  # unsupported legacy machines
            return self._mag_equilibrium_legacy(tvec, return_mean=return_mean, surf_slice=surf_slice,
                                                n_rho=n_rho, n_theta=n_theta, rho=rho, **legacy)
        from pytomo.core.equilibrium import to_rho_pol
        eq = self.equilibrium
        coord = radial_coordinate or self.radial_coordinate
        rho = np.linspace(0, 1, n_rho) if rho is None else np.atleast_1d(np.asarray(rho, dtype=float))
        rho = rho[surf_slice]
        tvec = np.atleast_1d(tvec).astype(float).ravel()

        def surfaces(t0, t1=None):
            R, Z = eq.surfaces(to_rho_pol(rho, eq.mapping(coord, t0, t1)) ** 2, t0, t1, n_theta)
            dR, dZ = self._shift(rho)
            return R + dR, Z + dZ

        if return_mean:
            R, Z = surfaces(tvec.min(), tvec.max())
        else:  # (n_theta, n_rho, nt), also for a single time
            R, Z = map(np.dstack, zip(*[surfaces(t) for t in tvec]))
        return rho, R.astype(np.float32), Z.astype(np.float32)

    def psin_grid(self, tvec, nx=None, ny=None, return_mean=False, mirror_pfr=True):
        """psin on the pixel centres, shape (ny, nx) or (len(tvec), ny, nx); nan outside the
        equilibrium grid. The private flux region (psin < 1 outside the separatrix) is
        mirrored to psin > 1, so that psin > 1 means outside the plasma everywhere.

        `mirror_pfr=False` returns psin as the equilibrium gives it, with psin < 1 in the
        private flux region: what a method written in the poloidal flux itself needs, such
        as the imgesson regularization, which locates the private flux region that way."""
        from matplotlib.path import Path
        eq = self.equilibrium
        nx, ny = nx or self.nx, ny or self.ny
        x = np.linspace(self.xmin, self.xmax, nx + 1)
        y = np.linspace(self.ymin, self.ymax, ny + 1)
        X, Y = np.meshgrid((x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2)
        tvec = np.atleast_1d(tvec).astype(float).ravel()
        windows = [(tvec.min(), tvec.max())] if return_mean else [(t, None) for t in tvec]
        out = np.empty((len(windows), ny, nx), dtype=np.float32)
        for i, (t0, t1) in enumerate(windows):
            dR, dZ = self._shift(np.sqrt(np.maximum(eq.psin_rz(X, Y, t0, t1), 0)))
            psin = eq.psin_rz(X - dR, Y - dZ, t0, t1)
            if mirror_pfr:
                R, Z = eq.surfaces([1.0], t0, t1, n_theta=400)
                inside = Path(np.c_[R[:, 0] + self._shift(1)[0], Z[:, 0] + self._shift(1)[1]]
                              ).contains_points(np.c_[X.ravel(), Y.ravel()]).reshape(X.shape)
                pfr = ~inside & (psin < 1)
                psin[pfr] = 2 - psin[pfr]
            out[i] = psin
        return out[0] if return_mean or len(tvec) == 1 else out

    def get_mag_contours(self, tvec, rho_pol):
        """Contours psin = rho_pol**2 (also open ones outside the separatrix), for plotting.
        Returns R, Z: [time][level] -> array (the longest contour piece of each level)."""
        import contourpy
        eq = self.equilibrium
        R, Z = np.meshgrid(eq.R, eq.Z, indexing='ij')
        out_r, out_z = [], []
        for t in np.atleast_1d(tvec):
            spl = eq.at(t)[0]
            gen = contourpy.contour_generator(R, Z, spl.ev(R, Z))
            rs, zs = [], []
            for lev in np.atleast_1d(rho_pol) ** 2:
                lines = gen.lines(lev)
                c = max(lines, key=len) if lines else np.full((1, 2), np.nan)
                rs.append(c[:, 0]); zs.append(c[:, 1])
            out_r.append(rs); out_z.append(zs)
        return out_r, out_z

    def _mag_equilibrium_legacy(self, tvec, preferCache = True, dryRun = False, return_mean = False,
                      surf_slice=slice(None,None),n_rho=None,n_theta=None,rho=None):
    
        """ Method to load magnetic field (contours). Try to load from local cache,
        if it is not possible try to load from JET network and store it localy. 
        Loaded field is only with limited precision (max 100 timeslices and it is interpolated)

        :param array tvec: Time vector  of requested  magnetic field
        :param bool dryRun: Do not return interpolated field
        :param bool preferCache: Use cached data if possible, it is faster

        :var array magx, magy: Arrays of magnetic lines possitions
        :var array tsurf: Time vector that belongs to ``magx``, ``magy``
        :raises Asseration: No connection to JET network"
        :rtype:  Coordinates of magnetic field interpolated to the requested time vector ``tvec``
        :int n_rho   number of returned flux surfaces (not avaible for all tokakamks!!) 
        :int n_theta   number of returned flux surfaces angles (not avaible for all tokakamks!!) 

        """
        
        mag_path = os.path.join(self.geometry_path,'equilibrium','MagField_'+str(self.shot)+'.npz')

        
        if not hasattr(self, 'magx'):
            try:
                assert  preferCache, 'Load regulary data'   #  (self.name == "JET" and self.local_network)
                
                d = np.load( mag_path )
                

                self.tsurf = d['tsurf']
                magx = d['magx']
                magy = d['magy']
                
    

                ntheta,nrho,nt = magx.shape
                

                
                if self.name == 'JET':   
                    #Correction of wrong equilibria from JET!!!

                    R = np.mean(np.std(magx, axis = 0), axis = 1)
                    ind  = np.argsort(R)
                    self.magx = np.zeros((ntheta,nrho+1,nt))
                    self.magy = np.zeros((ntheta,nrho+1,nt))

                    self.magx[:,1:,:] = magx[:,ind,:]
                    self.magy[:,1:,:] = magy[:,ind,:]

                    xc = magx[:,0,:].mean(0)[None,:]
                    yc = magy[:,0,:].mean(0)[None,:]
                    
                    self.magx[:,0,:] = (magx[:,ind[0],:]-xc)/10+xc
                    self.magy[:,0,:] = (magy[:,ind[0],:]-yc)/10+yc
                
                else:
                    self.magx = magx
                    self.magy = magy


            except Exception as e:
                print("preferCache", preferCache, str(e))
                #download the equilbrium
                self.load_mag_equilibrium()
                
        
        rho = np.linspace(0,1,self.magx.shape[1])[surf_slice]
        magx = self.magx[:,surf_slice,:]
        magy = self.magy[:,surf_slice,:]


        if not dryRun:
            # FIXME in case when the data are out of intepolation range

            tvec = np.copy(tvec)
            tvec = np.reshape(tvec, (-1))

            tvec[tvec < self.tsurf[0]] = self.tsurf[0]
            tvec[tvec > self.tsurf[-1]] = self.tsurf[-1]
            
            
            from scipy.interpolate import  interp1d
            if not return_mean or len(tvec) == 1:
                magx=interp1d(self.tsurf,magx,assume_sorted=True,copy=False)(tvec)
                magx = magx.astype('float32')
                magy=interp1d(self.tsurf,magy,assume_sorted=True,copy=False)(tvec)
                magy = magy.astype('float32')

            else:
                # save memory usage
                ind = slice(max(0,self.tsurf.searchsorted(np.amin(tvec))-1), 
                            self.tsurf.searchsorted(np.amax(tvec)))

                magx = np.mean(magx[:,:,ind],2)   #take mean field during tvec and omitted the center of field [:,0]
                magy = np.mean(magy[:,:,ind],2)
        
            from pytomo.utils.config_io import read_config

            input_parameters = read_config(os.path.expanduser(os.path.join('~','tomography','tomography.cfg')))
        
            if getattr(config, 'magfield_shift', (0,0)) != (0,0):  #set by the command line
                self.magfield_shift = config.magfield_shift
            else:
                self.magfield_shift = input_parameters['magfield_shift_core']
           
            self.magfield_shift_lcfs = input_parameters['magfield_shift_lcfs']

            if self.magfield_shift != [0,0]:
                x_shift = self.magfield_shift[0]+rho*(self.magfield_shift_lcfs[0]-self.magfield_shift[0])
                y_shift = self.magfield_shift[1]+rho*(self.magfield_shift_lcfs[1]-self.magfield_shift[1])

                if np.ndim(magx) == 3:
                    magx += x_shift[:,None]*self.norm
                    magy += y_shift[:,None]*self.norm
                else:
                    magx += x_shift*self.norm
                    magy += y_shift*self.norm
                    
        #in place conversion (as in ASDEX.mag_equilibrium)
        if self.radial_coordinate == 'r_a'  and np.size(rho)>1:
            self.convert_rho_2_r_a(rho, magx,magy)
        
        if self.radial_coordinate == 'r_V'  and np.size(rho)>1:
            self.convert_rho_2_r_V(rho, magx,magy)
 
                    
        return rho,magx, magy
   
                 
    def convert_rho_2_r_a(self, rho, magx,magy ):
        #convert from rho_pol to r/a 
        r_a  = np.hypot(magx-magx[:,(0,)], magy-magy[:,(0,)]).mean(0)
        lfs = np.amax(magx,axis=0)
        hfs = np.amin(magx,axis=0)
        r_a = (lfs-hfs)/2

        i_rho_sep = rho.searchsorted(1)
        r_a /= r_a[(i_rho_sep,)]
        if magx.ndim == 2:
            r_a = np.squeeze(r_a)
            magx[:] = interp1d(r_a, magx,axis=1,assume_sorted=True)(np.minimum(rho, r_a[-1]))
            magy[:] = interp1d(r_a, magy,axis=1,assume_sorted=True)(np.minimum(rho, r_a[-1]))
        else:
            rho_q = np.minimum(rho[:,None], r_a[-1])
            magx[:], magy[:] = (_interp_per_slice(r_a, magx, rho_q),
                                _interp_per_slice(r_a, magy, rho_q))
  
    def convert_rho_2_r_V(self,rho, magx,magy, ):
        #convert from rho_pol to r_V
        i_rho_sep = rho.searchsorted(1)

        V = np.sum(2*np.pi*((magx[1:]+np.roll(magx[1:],1,0))/2)**2*(magy[1:]-np.roll(magy[1:],1,0)),0)/2
        r_V = np.sqrt(np.maximum(0,V/V[i_rho_sep]))
       
        if magx.ndim == 2:
            magx[:] = interp1d(r_V, magx,axis=1,assume_sorted=True)(np.minimum(rho, r_V[-1]))
            magy[:] = interp1d(r_V, magy,axis=1,assume_sorted=True)(np.minimum(rho, r_V[-1]))
        else:
            rho_q = np.minimum(rho[:,None], r_V[-1])
            magx[:], magy[:] = (_interp_per_slice(r_V, magx, rho_q),
                                _interp_per_slice(r_V, magy, rho_q))



    def mag_theta_star(self,time,rho,magr,magz,rz_grid=True, extrapolate = 1.1, nx=None,ny=None):

        if self.radial_coordinate  == 'r_a':
            raise Exception('for r_a coordinate is not posssible to calculate mag_theta_star!!')
            
        n_theta, n_rho = magr.shape
        theta = np.linspace(0,2*np.pi,n_theta,endpoint=False)

        #is it OK?
        magr, magz = np.copy(magr.T), np.copy(magz.T)
        
        r0,z0 = magr[0].mean(), magz[0].mean()
        #calculate gradient of Phi with resoect to R and z
        magr[0] +=  (magr[1]-magr[0])/100  #coorrection of the singularity in the  center
        magz[0] +=  (magz[1]-magz[0])/100


        drdrho,drtheta = np.gradient(magr)
        dzdrho,dztheta = np.gradient(magz)
        dpsidrho,dpsitheta = np.gradient(np.tile(rho**2, (n_theta,1)).T )

        grad_rho = np.dstack((drdrho,dzdrho,dpsidrho ))
        grad_theta = np.dstack((drtheta,dztheta,dpsitheta))
        normal = np.cross(grad_rho,grad_theta,axis=-1)

                

        dpsi_dr = -normal[:,:,0]/(normal[:,:,2]+1e-8) #Bz
        dpsi_dz = -normal[:,:,1]/(normal[:,:,2]+1e-8) #Br

    #WARNING not defined on the magnetics axis

        # The magnetic-axis value (rho=0) is a coordinate singularity. Use the
        # first off-axis value there so it cannot inject inf/nan into the integral.
        dtheta_star = np.empty_like(magr, dtype=float)
        dtheta_star[:, 1:] = (((magr[:, 1:]-r0)**2 + (magz[:, 1:]-z0)**2) /
                              (dpsi_dz[:, 1:]*(magz[:, 1:]-z0) +
                               dpsi_dr[:, 1:]*(magr[:, 1:]-r0)) / magr[:, 1:] + 1e-12)
        dtheta_star[:, 0] = dtheta_star[:, 1]
        theta = np.arctan2(magz-z0,-magr+r0)

        
        theta = np.unwrap(theta-theta[:,(0,)],axis=1)


        
        from scipy.integrate import cumulative_trapezoid

        #definition of the thetat star by integral
        theta_star = cumulative_trapezoid(dtheta_star,theta,axis=1,initial=0)
        correction = (n_theta-1.)/n_theta
        if np.all(magr[:,0]==magr[:,-1]) and np.all(magz[:,0]==magz[:,-1]):
            correction = 1
        theta_star/= theta_star[:,(-1,)]/(2*np.pi)/correction     #normalize to 2pi
            
            
        if not rz_grid:
            return theta_star

        
        from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
        if not (self.boundary_lcfs and self.boundary) or rho.max() < 1:
            bdx,bdy = self.get_boundary(np.size(magr,1),time=time).T
        else:
            bdx,bdy = magr[-1], magz[-1]
        
        magx_out = (bdx-np.mean(bdx))*extrapolate/rho[-1]+np.mean(bdx)
        magy_out = (bdy-np.mean(bdy))*extrapolate/rho[-1]+np.mean(bdy)
        
        Ninterp = NearestNDInterpolator(np.c_[magr[-1],magz[-1]],theta_star[-1])
        magz = np.c_[magz.T, magy_out].T
        magr = np.c_[magr.T, magx_out].T
        
        theta_out = Ninterp(np.c_[ magx_out,magy_out ])
        theta_star_ = np.c_[theta_star.T, theta_out].T


        cos_th, sin_th = np.cos(theta_star_), np.sin(theta_star_)
        

        Linterp = LinearNDInterpolator(np.c_[magr.ravel(),magz.ravel()], cos_th.ravel())
        
        
        if nx is None: nx = self.nx
        if ny is None: ny = self.ny

        #centers of the pixels
        xgridc = np.linspace(self.xmin,self.xmax,nx+1)
        xgridc = (xgridc[1:]+xgridc[:-1])/2
        ygridc = np.linspace(self.ymin,self.ymax,ny+1)
        ygridc = (ygridc[1:]+ygridc[:-1])/2
        
        BdMat = get_bd_mat(self, nx, ny ,boundary=np.c_[bdx,bdy])

        X,Y = np.meshgrid(xgridc,ygridc)  #centers of pixels
        X,Y = X.flatten('F')[~BdMat],Y.flatten('F')[~BdMat]
        cos_grid = Linterp(np.c_[X.ravel(),Y.ravel()]).reshape(X.shape)
        Linterp.values[:,0] = sin_th.ravel()#trick save a some  computing time
        sin_grid = Linterp(np.c_[X.ravel(),Y.ravel()]).reshape(X.shape)  
       
        theta_star_ = np.arctan2(sin_grid, cos_grid)
        
    
        theta_star_rz = np.zeros((nx,ny))
        theta_star_rz.flat[~BdMat] =  theta_star_
        
       
        return theta_star_rz, theta_star
        
        
    def prepare_emiss0(self, time):
        
        from pytomo.core.phantom_generator import phantom_generator
        self.emiss_0 = phantom_generator(self,np.asarray(time), self.nx, self.ny, 
                                        profile = self.rad_profile )[3]

        self.emiss_0  = np.reshape(self.emiss_0, (-1,1))
        
        
        

    def prepare_data(self, tmin, tmax, data_smooth, data_undersampling, error_scale, 
                        prune_dets = 1,  detsCutOff = True, allowed_dets = None):
        """
        Main function that prepare data.

        *   Crops data to slected range ``tmin``, ``tmax``
        *   Use under sampling to decrease number of reconstructed/plotted timeslices.
        *   Use moving average to smooth the data.
        *   Remove data that belongs to ``wrong_dets``
        *   Remove NaN detectors
        *   Renormalize data form sensors according to tokamak.calb


        :param class self: ``Class`` of  tokamak with all important data.
        :param double tmin, tmax: Time range reconstruction
        :param int data_smooth: Number bins used for regularization (moving average)
        :param int data_undersampling:    Use every `n`-th snapshot
        :param double error_scale:  Increase size of expected errobars
        :param bool detsCutOff:  Remove wrong detectors from data
        :var array data:  Final array of data
        :var array tvec:  Final array of time vecor
        :var array dets:  Final array of dets
        :var int normTmat:    Norm of geometry matrix
        :var array normData:  Maximum of data in each timeslice
        """

   
        max(data_smooth * data_undersampling, 10)  # errobars should be always smoothed
        
        dt = data_smooth/self.sample_freq/2*1.1
        if self.error_is_noise:  # noise_std needs a few of its 1000-sample segments
            dt = max(dt, 2000 / self.sample_freq)

        tvec,data,error = self.get_data(tmin=tmin-dt,tmax=tmax+dt)

        data_smooth = min(max(int(data_smooth),1), len(tvec))

        if self.error_is_noise:
            # pickup measured on means of 5 ms, see mean_noise_factor; before data is smoothed
            n = data_smooth if len(tvec) > 1 else 1
            sample_freq = (len(tvec) - 1) / (tvec[-1] - tvec[0]) if len(tvec) > 1 else self.sample_freq
            noise_factor = mean_noise_factor(data, n, max(2, int(round(0.005 * sample_freq)))).T
        
        data,error = np.copy(data.T), np.copy(error.T) 
     

        Tmat = self.Tmat if hasattr(self,'Tmat') else None

        debug('\nGenerate errors')
   

        dets = self.dets if allowed_dets is None else allowed_dets
            
    
        self.nl = len(dets)  #number of LOS
        np.mean(data)
        
     
        dets = np.asarray(dets)

        if self.use_median_filter and data_smooth < 1000:
            debug('Median filter of data ')
            # ndimage's median filter takes every channel in one call; mode='constant' with
            # cval=0 is the zero padding signal.medfilt did, so the result is unchanged
            width = (data_smooth//2)*2+1
            data[dets] = median_filter(data[dets], size=(1,width), mode='constant', cval=0.)
            # channels with a non-finite error bar are left alone, as before
            finite = np.isfinite(error[dets]).all(1)
            error[dets[finite]] = 1/median_filter(1/error[dets[finite]], size=(1,width),
                                                  mode='constant', cval=0.)

        elif np.size(data,1) > 1 and data_smooth > 1:
            data[dets] = MovingAveradge(data[dets], data_smooth, -1)
            # the error bars are averaged only over the samples that have one, so the number
            # of samples differs per channel and this part stays a loop
            for i in dets:
                ind = (np.isfinite(error[i])) & (error[i] > 0)
                if np.sum(ind) > data_smooth:
                    error[i,ind] =  1./MovingAveradge(1./error[i,ind],data_smooth,-1)
                error[i,~ind] = np.inf
        
        t_ind = _time_slice(tvec, tmin, tmax, data_undersampling)

        if self.error_is_noise:
            data, error, tvec = self._average_noise(data, error, tvec, t_ind, data_smooth, noise_factor)
        else:
            data, error, tvec = self._scatter_errors(data, error, tvec, t_ind, data_smooth)

        if np.any(np.isnan(data)): debug( 'data prepare nan!!')
        ind_correct = self.get_correct_dets(data)

        dets_index = self.dets_index
        self.calb = np.array(self.get_calb())
  
        
        if not np.all(self.calb==1):
            # both branches end up with one factor per line of sight: either it is given per
            # LOS already, or a detector's factor is spread over the lines of sight it owns
            calb_los = None
            if len(self.calb) == self.Ndets:
                calb_los = np.ones(len(data))
                for ind, c in zip(dets_index, self.calb):
                    calb_los[ind] = np.mean(c)   # in case of a different time vector
            elif len(self.calb) == self.nl:
                calb_los = self.calb

            if calb_los is not None:
                data *= calb_los[:,None]
                error *= calb_los[:,None]
                
     

        dets = dets[ind_correct]

        if detsCutOff:
            if not np.any(ind_correct):
                raise Exception('All data channels was removed!! ')

            if Tmat!= None: Tmat= Tmat[dets,:]
            error=error[ind_correct,:]
            data= data[ind_correct,:]
        
    
            
        if len(tvec) > 2: #remove "blocked detectors"
            error[:,np.all(np.abs(data-np.nanmean(data))<1e-3,0)]  = np.inf
        
        normData = np.nanmax(data, axis=0) + np.nanmax(data)*1e-6

        gc.collect()

        error *= error_scale
        
        
        if data.dtype != np.float32 or error.dtype != np.float32:
            print('Warning Data or error are not in a single precision', data.dtype, error.dtype)
            data = data.astype(np.float32, copy=False)
            error = error.astype(np.float32, copy=False)

        debug( "prepare data done")
       
        return data, error, tvec, dets, Tmat, normData


    def _scatter_errors(self, data, error, tvec, t_ind, data_smooth):
        """Errors of the smoothed and undersampled data: the scatter of the data added to `error`."""
        nerr =  max(min(5,data_smooth ),2)

        du = max(1,int(np.round(min(data_smooth, len(tvec))/float(nerr))))

        data_reshaped = data[:,:len(tvec)//du*du].reshape(-1,len(tvec)//du,du)
        data_reshaped = data_reshaped.mean(-1)
        nt = data_reshaped.shape[-1]
        du2 = min(nerr, nt)

        data_reshaped = data_reshaped[:,:nt//du2*du2].reshape(-1,nt//du2,du2)
        data_reshaped = np.diff(data_reshaped, axis=2)
        std_data = np.einsum('ijk,ijk->ij', data_reshaped,data_reshaped)/(du2-1)-data_reshaped.mean(2)**2

        std_tvec = tvec[:len(tvec)//du*du].reshape(len(tvec)//du,du)
        std_tvec = std_tvec.mean(-1)
        std_tvec = std_tvec[:nt//du2*du2].reshape(nt//du2,du2).mean(-1)



        
        std_data[std_data<0] = 0  #numerical errors
        std_data[~np.isfinite(std_data)] = 0  #overflow
        
        std_data = np.sqrt(std_data)
        std_data/= np.sqrt(du2)


        data  = data[:,t_ind]   #use every n-th snapshot
        error = error[:,t_ind]
        tvec  =  tvec[t_ind]

        error /= np.sqrt(np.sqrt(data_smooth)) #just guess!!
        std_tvec[[0,-1]] =  tvec[0],  tvec[-1]
        if len(std_tvec) > 1 or len(std_tvec) != len(tvec):
            error+= interp1d( std_tvec, std_data,axis=1,assume_sorted=True)(tvec)
        else:
            error+= std_data
        return data, error, tvec

    def _average_noise(self, data, error, tvec, t_ind, data_smooth, noise_factor):
        """Errors of the smoothed and undersampled data when `error` is the white noise of one
        sample (self.error_is_noise): the noise of their mean over `data_smooth` samples, plus the
        systematic errors self.sigma and self.min_error, which no averaging reduces.

        :param array data, error: (n_channels, nt) after smoothing over `data_smooth` samples
        :param slice t_ind: time slices kept
        :param array noise_factor: (n_channels, nt) mean_noise_factor of the data before smoothing
        :return: data, error, tvec of the kept time slices
        """
        factor = noise_factor[:, t_ind]
        if data_smooth > 1 and self.use_median_filter and data_smooth < 1000:  # as prepare_data chooses
            factor = factor * np.sqrt(np.pi / 2)  # a median of white noise is noisier than the mean
        mean_data = np.abs(np.nanmean(data, axis=1))[:, None]
        error = np.hypot(error[:, t_ind] * factor, self.sigma * mean_data) + self.min_error * mean_data
        return data[:, t_ind], error, tvec[t_ind]


    def get_calb(self):
        
        calib_file = self.geometry_path+'calibration'+os.sep+'%d.txt'%(self.shot)
        calb = self.calb_0

            
        if self.default_calb != 'none' and self.Ndets > 1:# and  tokamak.allow_self_calibration:
            if not os.path.exists(self.geometry_path+'calibration'):
                os.makedirs(self.geometry_path+'calibration')
                
            if not os.path.isfile(calib_file): 
                from os import listdir
    
                files = listdir(self.geometry_path+'calibration')
                shots = []
                for f in files:
                    if not f.endswith('.txt'): continue
                    num =  f.split('.')[0]
                    if num.isdigit(): shots.append(int(num))
                    
                if len(shots):
                    shots.sort()
                    ifile = np.argmin(np.abs(np.array(shots)-self.shot))
                    calib_file = self.geometry_path+'calibration'+os.sep+'%d.txt'%(shots[ifile])
 
            #BUG OLD AND NEW FORMAT OF THE CALIBRATION FILES
            try:
                cams,calb_ = np.loadtxt(calib_file, dtype={'names': ('cam', 'calib'),'formats': ('S4', 'd')}, unpack=True)
            except:
                #old format
                try:
                    calb_ = np.asarray(np.loadtxt(calib_file))
                    cams = np.asarray(list(self.detectors_dict.keys()))
                    f = open(calib_file, 'w')
                    for k,i in zip(cams, calb_):
                        f.write('%s  %.3f\n'%( k,i ))
                    f.close()
                except:
                    calb_ = None
      
                if not calb_ is None:
                    calb_ = {c:c_ for c,c_ in zip(cams,calb_)}
                    try:
                        calb_ = [calb_[c] for c in list(self.detectors_dict.keys())]
                        if np.size(calb_) in (self.Ndets,self.nl):    calb = calb_ 
                        else:
                            print('wrong length of the calibration file', np.size(calb_), np.size(self.dets_index), self.Ndets)
                    except Exception as e:
                        print(e)
                                    
            if not calb_ is None and len(calb_) == len(self.dets_index):
                calb = calb_ 

        #save calibration
        if self.default_calb != 'none':
            if not os.path.exists(self.geometry_path+'calibration'): 
                os.makedirs(self.geometry_path+'calibration')
            cams = list(self.detectors_dict.keys())
            f = open(calib_file, 'w')
            for k,i in zip(cams, calb):  f.write('%s  %.3f\n'%( k,i ))
            f.close()    
            

        calb = np.asarray(calb)
        calb[(calb == 0)|~np.isfinite(calb)] = 1  
   
        return calb

    def get_correct_dets(self, data = None, wrong_dets = [] , include_pref  = True,
                         include_defined = True):

        ind_correct = np.ones_like(self.dets, dtype=bool)
        if include_pref:
            ind_correct &= ~np.isin(self.dets, config.wrong_dets_pref)         # is in "wrong_dets_pref"

        if include_defined:
            # channels removed by the user: -w/--wrong_dets, the GUI, or the selection
            # stored for this shot. They are kept apart from "wrong_dets_pref", which is
            # overwritten by the automatic detection of invalid channels.
            ind_correct &= ~np.isin(self.dets, config.wrong_dets_defined)

        ind_correct &= ~np.isin(self.dets, self.wrong_dets_damaged)         # is in damaged detectors,
        ind_correct &= ~np.isin(self.dets, wrong_dets)
        
  

        if not data is None:
            if np.any(np.isnan(data)):
                debug( 'NaNs in the data detected!!')
        
                ind_correct &= ~np.any(np.isnan(data),1)             # have NaN values

            if not self.camera:
                ind_correct[ind_correct]= ~np.all(data[ind_correct]<=1e-5,1)                 # selected range values are zeros

        return ind_correct


