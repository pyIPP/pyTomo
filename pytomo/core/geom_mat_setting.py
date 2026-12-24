#!/usr/bin/env python
# -*- coding: utf-8 -*-
import time
from scipy import sparse
import os
import numpy as np
from pytomo.core.annulus import get_bd_mat
from pytomo.utils.logger import debug
from pytomo import config


    
def geom_mat_setting(tokamak,nx, ny, virt_chord, path=None):
    """Load the geometry matrix from cache or generate it for the tokamak grid."""

    xmin = tokamak.xmin
    xmax = tokamak.xmax
    ymin = tokamak.ymin
    
 
    ver = '' if tokamak.geometry_version is None else str(tokamak.geometry_version)
    name = 'Geom_matrix_%dx%d-%d-%1.2f-%1.2f-%1.2f-%.2f_%s_%s.npz'\
        %(nx,ny,virt_chord,xmin,xmax,ymin,ymin,str(tokamak.nl),ver)
  
    try:
         
        
        assert config.useCache or (tokamak.name=='DIIID' and tokamak.input_diagn=='BOLO'),  "Use cache for DIII-D bolometers or Don't use cache"
 
        
        try:
            path = tokamak.geometry_path_program
            print(path,name)
            d = np.load(path+name, allow_pickle=True,encoding='latin1')
        except:
            path = tokamak.geometry_path
            print(path,name)
            d = np.load(path+name, allow_pickle=True,encoding='latin1')

        print('Load geometry matrix from: ',path  )

        Tmat = d['T'].item();Xchords = d['X'];Ychords = d['Y'];

    except Exception as e:
        # DIII-D bolometer sightlines have hand-built, more accurate matrices.
        # Never replace them with matrices generated from approximate endpoints.
        if tokamak.name == 'DIIID' and tokamak.input_diagn == 'BOLO':
            raise FileNotFoundError(
                f'Precomputed DIII-D BOLO geometry matrix {name} was not found in '
                f'{tokamak.geometry_path_program} or {tokamak.geometry_path}; '
                'refusing to generate an approximate replacement.'
            ) from e
 
        if hasattr(tokamak, 'load_geom'):
            tokamak.load_geom()
            
        t = time.time()
        print('Generating geom. matrix... ',end='')
        if tokamak.camera:
            # The tangential-camera generator (`generate_3D_matrix`) was removed: its first
            # statement imported a `geom_mat_gen_3D` module that is nowhere in the package,
            # so it raised ModuleNotFoundError on entry and had not worked for years. The
            # `camera` flag itself still selects camera behaviour elsewhere.
            raise NotImplementedError(
                'Geometry matrices for tangential cameras are not supported; '
                f'{tokamak.name} sets camera = True, so it needs a precomputed matrix in '
                f'{tokamak.geometry_path}.'
            )

        xchords, ychords, distance, nl,virt_chord  = loadgeometry(tokamak.geometry_path, list(tokamak.detectors_dict.keys()),   virt_chord)   

        #plot_projection_space(tokamak,xchords, ychords, virt_chord,nl)

        assert np.isnan(tokamak.nl) or nl == tokamak.nl, 'wrong number of LOS  '+str(nl)+' '+str(tokamak.nl)

        Tmat,Xchords,Ychords = generate_matrix(xchords, ychords, distance,virt_chord,nl,nx, ny, tokamak)
        tokamak.Xchords = np.single(Xchords)
        tokamak.Ychords = np.single(Ychords)
        print('  in %.2fs'%(time.time()-t))
        #just for "ilustration" it calculated for the midlle of the tvec
        try:
            BdMat = get_bd_mat(tokamak, nx, ny, time=(tokamak.min_tvec+tokamak.max_tvec)/2)    # nx can be differnet of tokamk.nx !!!
        except:
            BdMat= None
        path = tokamak.geometry_path
        np.savez_compressed(path+name, T=Tmat,X=Xchords, Y=Ychords, xgrid = tokamak.xgrid,
                  ygrid = tokamak.ygrid, BdMat = BdMat)


    Tmat = sparse.csr_matrix(Tmat)


    return Tmat,Xchords,Ychords


def prune_geo_matrix(Tmat,BdMat):
    """Zero the contributions of the pixels outside the boundary, in place.

    `Tmat.indices` holds the pixel (column) index of every stored element and runs parallel
    to `Tmat.data`, so the whole matrix is masked at once; the row slices this used to walk
    only partitioned the same two arrays.
    """
    Tmat = Tmat.tocsr()
    BdMat = BdMat.flatten('F')
    Tmat.data *= ~BdMat[Tmat.indices]
    Tmat.eliminate_zeros()
    return Tmat




def loadgeometry(geometry_path,cameras, virt_chord):
    """
    Load geometry from ``geometry_path`` and prepare for processing.

    *Expected names of detectors are detector_[num]_[x,y].txt. Each file has 2-3
    columns. If there are 2, then the first is beginning of chord and the second
    is end, it is only X or Y coordinate. If there are 3 columns, the the first 
    two are range for virtual chords and the last is the other side (position of pinhole)*
    """


     #========================  Locations of detectors  ========================
    ychords = []
    xchords = []
    distance = []
    nl = 0

    for i,c in enumerate(cameras):
        xchord= np.loadtxt(geometry_path+'detector_'+c+'_x.txt')
        ychord= np.loadtxt(geometry_path+'detector_'+c+'_y.txt')
    
        ychord = np.atleast_2d(ychord).T
        xchord = np.atleast_2d(xchord).T
        
        ndet_los = np.size(xchord,1)
        if len(xchord) == 2 and len(ychord) == 2 and virt_chord > 1 :
            print("cannot use virtual chords !!")
            virt_chord = 1
        try:
            dist_tmp = np.loadtxt(geometry_path+'dist_'+c+'.txt')
            if np.size(dist_tmp) == 1:
                dist_tmp = np.ones(ndet_los)*dist_tmp
                
        except:
            dist_tmp = np.zeros(ndet_los) ;  #distance of chords from the main axes, usually = 0
            
        nl += ndet_los
     
        xchord, ychord, dist  = virt_chords(xchord, ychord, virt_chord, dist_tmp)
        ychords.append(ychord), xchords.append(xchord), distance.append(dist)

    if nl == 0:
        raise NameError("Program couldn't import any geometric chords, check \
            input path and format of geometric data\n"+geometry_path+'detector_%%s_x.txt')

    #=====================  Generate the geometric matrix ======================
    return np.hstack(xchords), np.hstack(ychords), np.hstack(distance), nl, virt_chord



def virt_chords(achord, bchord, virt_chord, dist):
    """
    Prepare virtual chords from loaded data if there are three columns in file.
    """
    n_chord = np.size(achord,1)
    n_senz = virt_chord*n_chord

    distance = np.repeat(dist,virt_chord)


    swap = False
    if len(achord) == 3:     #swap x,y if expansion is not in bchord
        swap = True
        achord ,bchord  = bchord , achord 
    elif len(bchord) == 2:
        bchord = np.vstack((bchord[0,:], bchord[1,:]))
        return achord, bchord, distance


    achords = np.tile(achord, (virt_chord,1)).reshape(2,-1,order='F')
 
    bchords =  np.zeros((2, n_senz))

    bchords[1,:] = np.tile(bchord[2,:], (virt_chord,1)).flatten(order='F')

    # Fan `virt_chord` rays per detector between the two aperture edges, evenly in angle.
    # Chord i's rays occupy bchords[0, i*virt_chord : (i+1)*virt_chord], which is what
    # ravelling a (n_chord, virt_chord) array row by row gives.
    da = achord[1,:] - achord[0,:]
    alpha_1 = np.arctan2(bchord[0,:]-bchord[2,:], da)
    alpha_2 = np.arctan2(bchord[1,:]-bchord[2,:], da)
    dalpha = (alpha_1-alpha_2+np.pi)%(2*np.pi)-np.pi

    j = np.arange(virt_chord)
    bchords[0,:] = (np.tan(alpha_2[:,None] + dalpha[:,None]/(virt_chord-1+1e-6)*(j+0.5e-6))
                    * da[:,None] + bchord[2,:][:,None]).ravel()

    if swap:
        achords,bchords = bchords, achords  

    return achords, bchords, distance


def plot_projection_space(tokamak,xchords, ychords, virt_chord,nl):
    
    #plot detectors in the projection space, tested only for Asdex!!!
    import matplotlib.pylab as plt

    xchords = xchords.reshape(2,nl,virt_chord)
    ychords = ychords.reshape(2,nl,virt_chord)
    
    dets_dict = tokamak.detectors_dict if hasattr(tokamak, 'detectors_dict') else None

    from collections import OrderedDict
    cam_ind = OrderedDict()
    colors = ('b','k','r','g','y')

    for det_index, key in zip(tokamak.dets_index,list(dets_dict.keys())):
        if len(key)==2 and key[1].isdigit() : key =  key[0]  #convect different cameras from AUG together :(
        if tokamak.name=='DIIID' and len(key)==6 and key[1].isdigit() : key =  key[:-1]  #convect different cameras from AUG together :(
        
        if tokamak.name=='DIIID' and key in ['45R1','195R1'] : 
            key =  'SXR-TA'  #convect different cameras from AUG together :(

        if not key in  cam_ind: cam_ind[key] = []
        
        color = colors[len(cam_ind[key])]
        if key == 'SXR-TA':
            color = colors[len(cam_ind[key])+2]

        cam_ind[key].append((det_index,color))
        
    
    def Transformation(x,y,x0,y0):
 
        A,C = x
        B,D = y

        E,F = x0,y0  #center of the plasma 
        xi = np.arctan2( (D-B),(C-A))

        p = ((B-F)/(D-B)+(E-A)/(C-A))/np.hypot(1/(C-A), 1/(D-B))
        return -p*np.sign(xi+np.pi/2)*np.sign(xi-np.pi/2),np.pi-(xi+np.pi)%np.pi
    
    def TransformBoundary(bx,by,x0,y0,theta):
        
        proj_boundary = np.zeros((len(theta), 2))
        bx = bx - x0
        by = by - y0
        for i,t in enumerate(theta):
            bx*np.cos(t)-by*np.sin(t)
            by_ = bx*np.sin(t)+by*np.cos(t)
            proj_boundary[i] = by_.min(), by_.max()
            
        return -proj_boundary
        
    time = tokamak.tvec.mean()
    
    rhop,X0,Y0 = tokamak.mag_equilibrium(tokamak.tvec.mean(), return_mean=True,surf_slice=[0,])
    X0,Y0 = X0[:,0].mean(),Y0[:,0].mean()
    
    theta = np.linspace(0,np.pi,100)
    
    
    xbnd, ybnd  = np.loadtxt(tokamak.geometry_path+'border.txt',unpack=True)


    chamber_bnd = TransformBoundary(xbnd, ybnd,X0,Y0,theta)


    fig,ax = plt.subplots()
    rho_max = np.amax(abs(chamber_bnd))
    ax.fill_between(np.rad2deg(theta),chamber_bnd[:,0] , rho_max, interpolate=True, color='.9',edgecolor='k')
    ax.fill_between(np.rad2deg(theta),chamber_bnd[:,1], -rho_max, interpolate=True, color='.9',edgecolor='k')
    ax.set_ylim(-rho_max,rho_max)
    xbnd, ybnd = tokamak.get_boundary(1000, time=time).T
    from matplotlib.ticker import MaxNLocator

    chamber_bnd = TransformBoundary(xbnd, ybnd,X0,Y0,theta)
    ax.plot(np.rad2deg(theta),chamber_bnd ,'k--')
    proj_space_coord = []    
    for i,(det, ind_colors) in enumerate(cam_ind.items()):
        
        ncam = len(ind_colors)
        X = xchords.mean(-1)[:,ind_colors[ncam//2][0]]
        Y = ychords.mean(-1)[:,ind_colors[ncam//2][0]]
        

        ndets = X.shape[1]
        p,xi = Transformation(X[:,12*ndets//20],Y[:,12*ndets//20],X0,Y0)

        ax.text(np.rad2deg(xi.T),p.T,det,backgroundcolor='w',fontsize=13)

        
        for ind,c in ind_colors:
            c= 'k' if ncam == 1 else c

            p,xi = Transformation( xchords[:,ind],ychords[:,ind],X0,Y0)
            
            ax.plot(np.rad2deg(xi.T),p.T,','+c)
            ax.plot(np.rad2deg(xi[:,virt_chord//2]),p[:,virt_chord//2],'o'+c)
           
            proj_space_coord.append([np.rad2deg(xi[:,virt_chord//2]),p[:,virt_chord//2]])
    
            
    ax.set_xlabel('$\\xi $ [deg]')
    ax.set_ylabel('p [m]')
    ax.set_ylim(-rho_max,rho_max)
    ax.set_xlim(0,180)
    ax.axhline(0,ls='--',c='k')
    ax.text(1.01/np.pi*180,0.02,'Plasma core')
    ax.text(.39/np.pi*180,-.73,'LCFS')
    ax.text(.69/np.pi*180,-0.90,'Borders')
    ax.xaxis.set_major_locator(MaxNLocator(6))

    plt.show()


    from pytomo.core.phantom_generator import phantom_generator
    print('ready')

    _,_,_,G0 = phantom_generator(tokamak, np.array(4), profile = 'Gaussian', hollowness = 0.98,edge = 0.7)
    G0 =  G0.mean(1).reshape(tokamak.ny, tokamak.nx,order='F')
    rvec, zvec = tokamak.xgrid+tokamak.dx/2, tokamak.ygrid+tokamak.dy/2
    try:
        #load a specific profile
        name = 'Emissivity_4.513-4.514_rec_30812.npz'
        data = np.load('./tmp/'+name)
        G0 = (np.single(data['gres'])*data['gres_norm']).mean(-1)
        rvec, zvec = data['rvec'], data['zvec']
    except:
        pass

    theta = np.linspace(0,np.pi,200)
    p = np.linspace(ax.get_ylim()[0], ax.get_ylim()[1],200)
    sinogram = np.zeros((len(theta), len(p)),dtype=np.single)

    
    
    scaling = np.array([rvec[1]-rvec[0],zvec[1]-zvec[0]])
    offset = np.array([rvec[0],zvec[0]])
    
    from scipy.ndimage import map_coordinates
    #WARNING it is not exact flax surface averadge!!
    X,Y = np.meshgrid(p,p)


    
    from scipy.integrate import trapz

    for i,t in enumerate(theta):
        X_ = X*np.cos(t)-Y*np.sin(t)+X0
        Y_ = X*np.sin(t)+Y*np.cos(t)+Y0

        coords = np.c_[X_.ravel(),Y_.ravel()].T
        idx = (coords-offset[:,None])/ scaling[:,None]
        map_prof = map_coordinates(G0.T,idx,order=2)
        map_prof = map_prof.reshape(X.shape)
        
        sinogram[i] =  trapz(map_prof, p, axis=1)
    

    sinogram/= np.amax(sinogram)
    
    ax.contour(theta/np.pi*180, p, sinogram[::-1].T,np.linspace(0.01,1,10),vmin=0,vmax=1,colors='0.5', linewidths = 0.5)

    plt.figure()

    proj_space = np.hstack(proj_space_coord)
    
    
    data = np.load('./tmp/data_%d.npz'%tokamak.shot)
    dets = data['dets']
    err = data['err'][:,dets].mean(0)
    data = data['data'][:,dets].mean(0)
    ind = np.isfinite(err)
    proj_space = proj_space[:,dets][:,ind]
    data = data[ind]

    
    from scipy.interpolate import griddata
   
    grid_x, grid_y = np.mgrid[-1.2:1.2:1000j, 0:180:1000j]
    
    plt.figure()

    pointsx = np.hstack((proj_space[0],proj_space[0]-180,180+proj_space[0]))
    pointsy = np.hstack((proj_space[1],-proj_space[1],-proj_space[1]))
    values = np.hstack((data,)*3)
    D = griddata( (pointsx,pointsy), values,  (grid_y, grid_x), method='nearest',rescale=True)
    plt.pcolormesh(grid_y.T, grid_x.T,np.sqrt(D).T,vmin=0,vmax=np.sqrt(np.amax(data)),cmap='nipy_spectral')
    plt.plot(proj_space[0],proj_space[1],'wo',markeredgecolor='k')
    plt.ylim(-.7, .7)
    plt.xlabel('$\\xi$ [deg]')
    plt.ylabel('p [m]')
    plt.xlim(0,180)
    c = plt.colorbar()
    c.set_label('Intensity [W/m$^2$]')
    
    
    I,J = 6,-2 #IL
    I,J = 3,-2 #HL
    I,J = 9,-1 #MJ
    I,J = 1,-3 #GK
    I,J = -4,-1 #K1M
    I,J = -3,-1 #K2M
    I,J = 6,-1 #IM

    

    
    pairs = {'IL':(6,-2),\
    'HL':(3,-2),\
    'MJ':(9,-1),\
    'GK':(1,-3),\
    'K1M':(-4,-1),\
    'K2M':(-3,-1),\
    'IM':(6,-1)}

    for name,(I,J) in list(pairs.items()):
        stop=False
        for i in range(len(proj_space_coord[I][0])-1):
            if stop:break
            for j in range(len(proj_space_coord[J][0])-1):
                Q0 = np.c_[proj_space_coord[I]][:,i]
                P0 = np.c_[proj_space_coord[J]][:,j]
                Q1 = np.diff(np.c_[proj_space_coord[I]][:,i:i+2],axis=1)
                P1 = np.diff(np.c_[proj_space_coord[J]][:,j:j+2],axis=1)
                t = np.linalg.solve(np.c_[P1,-Q1],Q0-P0)
                #print i,j,t
                if np.all((t>0)&(t<1)) and abs(Q1[0])< 10 and abs(P1[0])< 10 :
                    i = i+t[1]+np.sum([len(a[0]) for a in proj_space_coord[:I]])
                    j = j+t[0]+np.sum([len(a[0]) for a in proj_space_coord[:J]])
                    stop=True
                    pairs[name] = (i,j)
                    break

    
    data = np.load('./tmp/data_%d.npz'%tokamak.shot)
    data['tvec']
    dets_dict = data['dets_dict']
    data = data['data']
    
    

    from scipy.interpolate import interp1d

    plt.figure()
    proj_space = np.hstack(proj_space_coord)
    ticks = []
    c= 'r','g','b','k','y','m','0.5'
    for i,(name,(I,J)) in enumerate(pairs.items()):
        x = np.arange(proj_space.shape[1])
        if np.floor(I) in dets and np.ceil(I) in dets and np.floor(J) in dets and np.ceil(J) in dets:
            y1 = np.exp(interp1d(x, np.log(data),axis=1,kind='linear',assume_sorted=True)(I))
            y2 = np.exp(interp1d(x, np.log(data),axis=1,kind='linear',assume_sorted=True)(J))
            plt.errorbar(len(ticks),np.nanmean(y2/y1), np.std(y2/y1),c='r',fmt='x')
            ticks.append(name)
    plt.xticks( np.arange(len(ticks)),ticks, rotation='horizontal')
    plt.xlim(-.5,len(ticks)-.5)
    plt.ylim(.8,1.2)
    plt.axhline(1)

    
  
    
    


def generate_matrix(xchords, ychords, distance,virt_chord,nl,nx, ny,  tokamak):

    """Generate the geometry matrix from loaded chord coordinates and tokamak settings.

    Use distance for nonlinear chords and virt_chord for the virtual chord sampling.
    """


    geometry_path = tokamak.geometry_path
    
    #===================== use custom profile of chords =======================

    fk = np.ones(virt_chord)/virt_chord
        
    if virt_chord > 1:
        if os.path.isfile(geometry_path+'virt_chord_profile.txt'):
            fk =  np.loadtxt(geometry_path+'virt_chord_profile.txt').T
            fk  = np.interp(np.linspace(0,1,virt_chord), np.linspace(0,1,len(fk)),fk)
            fk = fk/np.sum(fk)
        else:
            debug( 'virt_chord_profile not availible')
    
    from pytomo.core.geom_mat_numba import geom_mat_gen  # imports numba only when needed
    Tmat,Xchords,Ychords = geom_mat_gen(xchords, ychords, distance, tokamak, nx, ny, fk)

    # chord coordinates of the central virtual chord, used in ``make_plots``
    Xchords = Xchords[:,virt_chord//2::virt_chord]
    Ychords = Ychords[:,virt_chord//2::virt_chord]

    return Tmat ,Xchords,Ychords
