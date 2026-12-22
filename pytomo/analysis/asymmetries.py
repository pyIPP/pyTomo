#!/usr/bin/env python
# -*- coding: utf-8 -*-
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from scipy.interpolate import LSQUnivariateSpline, UnivariateSpline, interp1d
from scipy.stats.mstats import mquantiles
from matplotlib.colors import LogNorm
from time import time
from matplotlib.ticker import MaxNLocator, LogFormatter, ScalarFormatter, NullFormatter
from pytomo.shared_modules import debug
from matplotlib.figure import Figure
from matplotlib import colorbar
from matplotlib.backends.backend_agg import FigureCanvas as FigureCanvas

from pytomo.utils.plots import my_cmap_
my_cmap1 = my_cmap_
my_cmap2 = matplotlib.colormaps['RdBu']
my_cmap2._init()
my_cmap2._lut[:-3,:] = my_cmap2._lut[-4::-1,:]
my_cmap2._lut[-3:-1,:] = my_cmap2._lut[-3:-1,:][::-1]
my_cmap2._lut/= my_cmap2._lut.max(0)


class LogFormatterTeXExponent(LogFormatter, object):
    """Extends pylab.LogFormatter to use 
    tex notation for tick labels."""
    
    def __init__(self, *args, **kwargs):
        super(LogFormatterTeXExponent, 
              self).__init__(*args, **kwargs)
        
    def __call__(self, *args, **kwargs):
        """Wrap call to parent class with 
        change to tex notation."""
        label = super(LogFormatterTeXExponent, 
                      self).__call__(*args, **kwargs)

        label = label.replace('--','-')
        x = float(label)
        label = '%.1e'%x
        
        if abs(np.log10(abs(x)+1e-10)) >2.001 and abs(x)>1e-10:  
            label_ = plt.re.sub(r'e(\S)0?(\d+)',r'\\cdot 10^{\1\2}',str(label))

            label_ = "$" + label_ + "$"
            label_ = label_.replace('+','')
        elif abs(x)>1e-10:
            n = max(0,-int(np.log10(abs(x))-1))
            label_ = ('$%.'+str(n)+'f$')%x
        else:
            label_ = '$0$'
 
        return label_
        


class MyFormatter(ScalarFormatter): 
    def __call__(self, x, pos=None): 
        if pos==0: 
            return '' 
        else: return ScalarFormatter.__call__(self, x, pos)  



def asymmetry_overview(state, fig):
    """In/out (and up/down) asymmetry and the zero order profile versus time and rho."""
    tvec, rho = state['tvec'], state['rho_pol']
    G0, GC, GS = state['G0'].T.copy(), state['Gc'].T.copy(), state['Gs'].T.copy()
    rho_icrh, rem_back = state['rho_icrh'], state['rem_back']
    nrows = 3 if state['plot_up_down'] else 2
    axes = []
    ax = None
    for i in range(nrows):
        ax = fig.add_subplot(nrows, 1, i + 1, sharex=ax)
        if i < nrows - 1:
            for label in ax.get_xticklabels():
                label.set_visible(False)
            ax.xaxis.offsetText.set_visible(False)
        axes.append(ax)
    fig.subplots_adjust(hspace=0.00, wspace=0.05)

    G0[~np.isfinite(G0) | (G0 == 0)] = np.nan
    GS /= G0
    GC /= G0
    extent = (tvec.min(), tvec.max(), rho.max(), rho.min())
    limG = np.amax(abs(mquantiles(G0[np.isfinite(G0)], (0.001, 0.999))))
    if not rem_back:
        limC = np.amax(abs(mquantiles(GC[np.isfinite(GC) & (G0 > .1 * limG)], (.01, .995))))
        limS = np.amax(abs(mquantiles(GS[np.isfinite(GS) & (G0 > .1 * limG)], (.01, .995))))
    else:
        limC, limS = 0.3, 0.3

    im1 = axes[0].imshow(GC, vmax=limC, vmin=-limC, aspect='auto', cmap=my_cmap2, extent=extent)
    if state['plot_up_down']:
        im2 = axes[1].imshow(GS, vmax=limS, vmin=-limS, aspect='auto', cmap=my_cmap2, extent=extent)
    im3 = axes[-1].imshow(G0, aspect='auto', cmap=my_cmap2 if rem_back else my_cmap1,
                          extent=extent, norm=LogNorm(vmin=.002 * limG, vmax=limG))
    try:
        axes[-1].contour(tvec, rho, G0, 20, colors='k', linewidths=.05, alpha=.2)
    except Exception:
        pass

    for ax in axes:
        ax.set_ylabel(state['rho_label'])
        if rho_icrh is not None and np.any(np.isfinite(rho_icrh)):
            ax.plot(tvec, rho_icrh, 'k-', lw=1.5)    # LFS
            ax.plot(tvec, -rho_icrh, 'b--', lw=1.5)  # HFS
        ax.set_ylim(1, 0)
        ax.yaxis.set_major_formatter(MyFormatter())
        for lbo in state['impur_inject_t']:
            if np.amin(tvec) <= lbo <= np.amax(tvec):
                ax.axvline(x=lbo, color='w', lw=1, ls='-')
                ax.axvline(x=lbo, color='k', lw=1, ls='--')
    axes[-1].set_xlabel('time [s]')
    axes[0].yaxis.set_major_formatter(ScalarFormatter())

    for ax, im, label in zip(axes, [im1] + ([im2] if state['plot_up_down'] else []) + [im3],
                             ['in/out asymmetry'] + (['up/down asymmetry'] if state['plot_up_down'] else [])
                             + ['zero order']):
        cax, kw = colorbar.make_axes(ax)
        cb = fig.colorbar(im, cax=cax, **kw)
        cb.set_label(label)
        if label != 'zero order':
            cb.locator = MaxNLocator(nbins=5)
            cb.update_ticks()


def _fit_signed(x, g, g_norm, n_nods):
    """Smoothing spline of g(x), x the radial coordinate signed by the side (-1..1),
    fitted in arcsinh(g / g_norm) (robust for profiles over orders of magnitude)."""
    x, g = np.asarray(x), np.asarray(g)
    finite = np.isfinite(x) & np.isfinite(g)
    x, g = x[finite], g[finite]
    x, ind = np.unique(x, return_index=True)
    g = g[ind]
    x = np.r_[-1.005, x, 1.005]
    g = np.r_[0, g, 0]
    data_scale = np.max(np.abs(g)) if g.size else 0.0
    norm = max(abs(float(g_norm)) if np.isfinite(g_norm) else 0.0,
               data_scale * 1e-6, np.finfo(float).tiny)
    y = np.arcsinh(g / norm)
    degree = min(4, len(x) - 1)

    # LSQUnivariateSpline requires enough distinct samples for every knot and the
    # Schoenberg-Whitney condition. Sparse single-slice sectors can need fewer knots.
    max_knots = min(max(0, int(n_nods)), len(x) - degree - 1)
    for n_knots in range(max_knots, -1, -1):
        knots = np.linspace(-.95, .95, n_knots) if n_knots else []
        try:
            spline = LSQUnivariateSpline(x, y, knots, bbox=[-1.01, 1.01], k=degree)
            break
        except ValueError:
            continue
    else:
        # FITPACK's automatic knot placement handles irregularly spaced radii better.
        spline = UnivariateSpline(x, y, k=degree, s=0)

    def evaluate(r):
        # Quartic fits can overshoot between sparse radial samples. Keep predictions
        # within the fitted data range so sinh cannot overflow on a one-slice sector.
        pred = np.clip(spline(r), np.min(y), np.max(y))
        return np.sinh(pred) * norm

    return x, g, evaluate


def asymmetry_analysis(results, tokamak, inputs):
    """Poloidal asymmetry of the reconstructed emissivity for every time slice.

    The radial coordinate of the pixels comes from the flux matrix. Pixels inside the
    boundary are split into 45-degree sectors around the magnetic axis: HFS / LFS, and
    Up / Down separately left and right of the axis. In each pair the emissivity versus the
    signed radial coordinate (negative on the HFS / Down side) is fitted by a spline and
    evaluated on `rho_pol`; G0 = (HFS + LFS) / 2, Gc = (LFS - HFS) / 2 and
    Gs = (Up - Down) / 2 (mean of left and right) on that grid.
    Returns a dict for `asymmetry_overview` and `asymmetry_slice`.
    """
    from pytomo.core.annulus import get_bd_mat, get_rho_field_mat

    tvec = results['tvec']
    G = results['g'].T
    rem_back = inputs['rem_back']
    if rem_back:   # subtract the mean of the first time slices
        subst_ind = slice(0, int(np.ceil(len(tvec) * inputs['bcg_subst_fract'])))
        G = G - G[:, subst_ind].mean(1)[:, None]
    G = G.reshape((tokamak.ny, tokamak.nx, -1), order='F')

    rhop, magx, magy = tokamak.mag_equilibrium(tvec, n_rho=20, n_theta=50, return_mean=False)
    rc, zc = magx[:, 0, :].mean(0), magy[:, 0, :].mean(0)          # magnetic axis
    rho = np.minimum(get_rho_field_mat(tokamak, tvec), 1)           # (nt, ny, nx)
    R, Z = np.meshgrid(tokamak.xgrid + tokamak.dx / 2, tokamak.ygrid + tokamak.dy / 2)
    inside = ~get_bd_mat(tokamak, time=tvec.mean()).reshape(R.shape, order='F')

    rho_pol = np.linspace(0, .95, 200)
    n_nods = int(min(np.sqrt(tokamak.nx * tokamak.ny) / 7 + 10, tokamak.nx * tokamak.ny / 8))
    rho_icrh = Icrh_rho(tokamak, tvec, magx, magy)[0]

    names = ('LFS', 'HFS', 'Up', 'Down', 'Up2', 'Down2')
    fits = {k: np.zeros((len(tvec), len(rho_pol)), np.float32) for k in names}
    points = []
    for jt in range(len(tvec)):
        dR, dZ = R - rc[jt], Z - zc[jt]
        hfs, lfs = (dR < -abs(dZ)) & inside, (dR > abs(dZ)) & inside
        up, down = (dZ > abs(dR)) & inside, (dZ < -abs(dR)) & inside
        r, g = rho[jt], G[:, :, jt]
        sel = (hfs | lfs) & np.isfinite(r) & np.isfinite(g)
        mid_values = g[sel]
        if not mid_values.size:
            zero_points = (np.array([-1.005, 1.005]), np.array([0., 0.]))
            points.append([zero_points, zero_points, zero_points])
            continue
        g_norm = abs(np.median(mid_values)) / 2 + abs(np.mean(mid_values)) / 10.
        mid = _fit_signed(np.where(hfs, -r, r)[sel], g[sel], g_norm, n_nods)
        fits['LFS'][jt], fits['HFS'][jt] = mid[2](rho_pol), mid[2](-rho_pol)
        pts = [mid[:2]]
        for side, keys in ((dR < 0, ('Up', 'Down')), (dR > 0, ('Up2', 'Down2'))):
            sel = (up | down) & side & np.isfinite(r) & np.isfinite(g)
            fit = _fit_signed(np.where(down, -r, r)[sel], g[sel], g_norm, n_nods)
            fits[keys[0]][jt], fits[keys[1]][jt] = fit[2](rho_pol), fit[2](-rho_pol)
            pts.append(fit[:2])
        points.append([(x.astype(np.float32), y.astype(np.float32)) for x, y in pts])

    G0 = (fits['HFS'] + fits['LFS']) / 2
    Gc = (fits['LFS'] - fits['HFS']) / 2
    Gs = (fits['Up'] + fits['Up2'] - fits['Down'] - fits['Down2']) / 4
    return dict(tvec=tvec, rho_pol=rho_pol, fits=fits, points=points, G0=G0, Gc=Gc, Gs=Gs,
                rho_icrh=rho_icrh, rem_back=rem_back, shot=tokamak.shot,
                rho_label=tokamak.rho_label, plot_up_down=inputs['plot_up_down_asym'],
                log_lin=inputs['plot_loglin'], auto_scale=inputs['plot_autoscale'],
                ylim=((G.min() if rem_back else 0) / 1e3, G.max() / 1e3 * 1.05),
                impur_inject_t=np.atleast_1d(np.array(getattr(tokamak, 'impur_inject_t', None) or [], dtype=float)
                                             if np.ndim(getattr(tokamak, 'impur_inject_t', None)) == 0
                                             else tokamak.impur_inject_t))


def asymmetry_slice(state, fig, jt):
    """Profiles of time slice jt: midplane cut (HFS negative), vertical cut (Down negative,
    if plot_up_down) and the relative asymmetries versus rho."""
    rho, f = state['rho_pol'], state['fits']
    (x1, g1), (x2, g2), (x3, g3) = state['points'][jt]
    nplots = 3 if state['plot_up_down'] else 2
    axes = fig.subplots(1, nplots, sharey=False)
    ax1, ax3 = axes[0], axes[-1]
    fig.subplots_adjust(hspace=0, wspace=0, bottom=0.15)
    ylim = (g1.min() / 1e3, g1.max() / 1e3 * 1.1) if state['auto_scale'] else state['ylim']

    lfs = x1 > 0
    ax1.plot(x1[lfs], g1[lfs] / 1e3, 'b,')
    ax1.plot(x1[~lfs], g1[~lfs] / 1e3, 'r,')
    ax1.plot(rho, f['LFS'][jt] / 1e3, 'b', label='LFS')
    ax1.plot(-rho, f['HFS'][jt] / 1e3, 'b', label='HFS')
    ax1.plot(rho, f['HFS'][jt] / 1e3, 'r', label='mirror HFS')
    ax1.set_title('Midplane cut, shot %d, %.4f s' % (state['shot'], state['tvec'][jt]))
    ax1.set_xlabel('%s (negative for HFS)' % state['rho_label'])
    ax1.set_ylabel(r'$\varepsilon$ [kW/m$^3$]')
    ax1.text(0.25, 0.8, 'HFS', backgroundcolor='w', transform=ax1.transAxes)
    ax1.text(0.75, 0.8, 'LFS', backgroundcolor='w', transform=ax1.transAxes)
    cuts = [ax1]

    if state['plot_up_down']:
        ax2 = axes[1]
        ax2.plot(x2, g2 / 1e3, 'r,')
        ax2.plot(x3, g3 / 1e3, 'b,')
        ax2.plot(rho, f['Up'][jt] / 1e3, 'r', label='HFS up')
        ax2.plot(-rho, f['Down'][jt] / 1e3, 'r', label='HFS down')
        ax2.plot(rho, f['Down'][jt] / 1e3, 'm', lw=.5, label='mirror HFS down')
        ax2.plot(rho, f['Up2'][jt] / 1e3, 'b--', label='LFS up')
        ax2.plot(-rho, f['Down2'][jt] / 1e3, 'b--', label='LFS down')
        ax2.plot(rho, f['Down2'][jt] / 1e3, 'y--', lw=.5, label='mirror LFS down')
        ax2.set_xlabel('%s (negative for Down)' % state['rho_label'])
        ax2.yaxis.set_major_formatter(NullFormatter())
        ax2.text(0.25, 0.8, 'Down', backgroundcolor='w', transform=ax2.transAxes)
        ax2.text(0.75, 0.8, 'Up', backgroundcolor='w', transform=ax2.transAxes)
        cuts.append(ax2)

    for ax in cuts:
        ax.set_xlim(-1, 1)
        if state['log_lin']:
            ax.set_yscale('symlog', linthresh=np.mean(abs(g1)) / 10 / 1e3)
        ax.set_ylim(*ylim)
        ax.axvline(x=0, ls='-.')
        ax.yaxis.set_major_locator(MaxNLocator(5))

    G0 = state['G0'][jt] + 1e-6
    ax3.plot(rho, state['Gc'][jt] / G0, 'b', label='in/out')
    if state['plot_up_down']:
        ax3.plot(rho, state['Gs'][jt] / G0, 'r--', label='up/down')
    ri = state['rho_icrh']
    if ri is not None and np.any(np.isfinite(ri[jt])):
        for ax in (ax1, ax3):
            ax.axvline(np.nanmean(ri[jt]), c='0.5')
    ax3.axhline(y=0, ls='--', c='k', lw=.5)
    ax3.yaxis.tick_right()
    ax3.yaxis.set_label_position('right')
    ax3.set_ylabel(r'$(\varepsilon-\langle \varepsilon \rangle )/ \langle \varepsilon \rangle$')
    ax3.set_xlabel(state['rho_label'])
    ax3.set_xlim(0, 1)
    ax3.set_ylim(-.6, .9)
    ax3.grid(True)
    ax3.legend(loc='upper left')


def EvalAsymmetry(input_data):
    """Asymmetry analysis after a reconstruction: saves the profiles (tmp folder) and, with
    plot_all, the plots; returns the state for the GUI (asymmetry_slice / asymmetry_overview)."""
    print('EvalAsymmetry')
    inputs = input_data['inputs']
    tokamak = input_data['tokamak']
    progress = input_data['progress']
    results = input_data['results']
    state = asymmetry_analysis(results, tokamak, inputs)
    tvec, tmp = state['tvec'], tokamak.tmp_folder
    np.savez_compressed(tmp + '/asym_data_%d_%.3f' % (tokamak.shot, np.mean(tvec)), tvec=tvec,
                        GC=np.single(state['Gc'].T), GS=np.single(state['Gs'].T),
                        G0=np.single(state['G0'].T), rho=state['rho_pol'], rho_icrh=state['rho_icrh'])

    if inputs['plot_all'] or len(tvec) == 1:
        for jt in range(len(tvec)):
            fig = Figure((16, 6))
            FigureCanvas(fig)
            asymmetry_slice(state, fig, jt)
            fig.savefig(tmp + 'asymmetry_plot_%.4d.png' % jt, bbox_inches='tight', dpi=80)
            if inputs['enable_output']:
                fig.savefig(inputs['output_path'] + 'asymmetry_plot_%.4d.pdf' % jt, bbox_inches='tight')
    if len(tvec) > 1:
        fig = Figure((13, 6.5))
        FigureCanvas(fig)
        asymmetry_overview(state, fig)
        fig.savefig(tmp + 'asymmetry_2D_%d.png' % tokamak.shot, bbox_inches='tight', dpi=80)

    if 'asym_error_sin' in results:      # profiles from the reconstruction (CalcAsymNew)
        rho_p = np.linspace(0, 1, results['asym_error_sin'].shape[1])
        profiles = {'tvec': tvec, 'rho_p': rho_p, 'FSA': np.single(results['asym_0']),
                    'Fc': np.single(results['asym_cos']), 'Fs': np.single(results['asym_sin']),
                    'FSA_err': np.single(results['asym_error_0']),
                    'Fc_err': np.single(results['asym_error_cos']),
                    'Fs_err': np.single(results['asym_error_sin'])}
        np.savez_compressed(tmp + 'asymmetry_results%d_%.1f.npz' % (tokamak.shot, tvec[0]), **profiles)
    return state


def CalcAsymNew(output,Tok, G,data, error,retro, tvec, dets,SigmaGsample,input_parameters):
    
    

    tsteps = len(tvec)
    
    BdMat = output['bnd'][0]
    tcalc = time()

    from scipy.ndimage import map_coordinates

    if 'magx' in output:
        magx = output['magx'].T
        magy = output['magy'].T
        rhop = output['mag_rho']

    else:
        rhop,magx, magy = Tok.mag_equilibrium(tvec, return_mean=False)
        output['magx'] = magx.T
        output['magy'] = magy.T
        # leading axis matches shared_modules.make_postprocessing's 'mag_rho' convention:
        # main.py's tomography() always does output['mag_rho'][0] after the per-block merge
        output['mag_rho'] = rhop[None]
    
    #WARNING it is not exact flax surface averadge!!
    n_mag = np.size(magx,1)
    n_theta = np.size(magx,0)

    profile_cos = np.zeros((tsteps,n_mag),dtype=np.single)
    profile_sin = np.zeros((tsteps,n_mag),dtype=np.single)
    profile_0   = np.zeros((tsteps,n_mag),dtype=np.single)
    rc = magx[:,0,:].mean(0)
    zc = magy[:,0,:].mean(0)
        
    scaling = np.array([Tok.dx,Tok.dy])
    offset  = np.array([Tok.xmin,Tok.ymin])+scaling/2
    theta = np.arctan2(magy-zc,magx-rc)
    theta = np.single(np.unwrap(theta, axis=0))
    
    wrong = abs(theta[0,1]- theta[-1,1]-2*np.pi) >1e-3
    theta[:,1,wrong] =  theta[:,2,wrong]  #correction in case of poor magnetic data
    G = G.reshape(Tok.ny,Tok.nx,tsteps,order='F')
    theta0 = np.linspace(-np.pi,np.pi,n_theta, endpoint=False)

    from scipy.linalg import lstsq,qr_multiply,solve_triangular
    
    
    A = np.ones((n_theta,3))
    for i in range(tsteps): 
        coords = np.c_[magx[:,:,i].ravel(),magy[:,:,i].ravel()].T
        idx = (coords-offset[:,None])/ scaling[:,None] 
        map_prof = map_coordinates(G[...,i].T,idx,order=1)
        map_prof = map_prof.reshape((n_theta,n_mag))

        for j in range(n_mag):
            A[:,1] = np.cos(theta[:,j,i])
            A[:,2] = np.sin(theta[:,j,i])
            x,r,r,s=lstsq(A,map_prof[:,j],overwrite_a=True,overwrite_b=False, check_finite=False)
            profile_cos[i,j] = x[1]/x[0]
            profile_sin[i,j] = x[2]/x[0]
            profile_0[i,j] = x[0]
    profile_cos[:,0] = 0
    profile_sin[:,0] = 0
    profile_0[:,0] = profile_0[:,1]

    
    output['asym_0'] = profile_0
    output['asym_cos'] = profile_cos
    output['asym_sin'] = profile_sin
    


    asym_error_0   = np.zeros((tsteps, n_mag),dtype=np.single)
    asym_error_cos = np.zeros((tsteps, n_mag),dtype=np.single)
    asym_error_sin = np.zeros((tsteps, n_mag),dtype=np.single)
    
    if SigmaGsample is None:
        SigmaGsample = np.zeros((Tok.ny*Tok.nx, 1))
    SigmaGsample = np.copy(SigmaGsample)

    n_samples =  SigmaGsample.shape[-1]
    SigmaGsample = SigmaGsample.reshape((Tok.ny, Tok.nx,n_samples), order='F')
    map_prof = np.zeros((n_samples,n_theta,n_mag))
    for it,t in enumerate(tvec): 

        err_cos = np.zeros((n_mag, n_samples),dtype=np.single)
        err_sin = np.zeros((n_mag, n_samples),dtype=np.single)
        err_0   = np.zeros((n_mag, n_samples),dtype=np.single)
        eq_err_r,eq_err_z = input_parameters['expected_mag_eq_err']
        for i in range(n_samples): 
            dr = eq_err_r*np.random.randn()
            dz = eq_err_z*np.random.randn()
            coords = np.c_[magx[:,:,it].ravel()+dr,magy[:,:,it].ravel()+dz].T
            idx = (coords-offset[:,None])/ scaling[:,None] 
            map_prof[i] = map_coordinates((SigmaGsample[...,i]+G[:,:,it]).T,idx,order=1).reshape((n_theta,n_mag))

        for j in range(n_mag-1):
            A[:,1] = np.cos(theta[:,j,it])
            A[:,2] = np.sin(theta[:,j,it])
            x,r,r,s=lstsq(A,map_prof[:,:,j].T,overwrite_a=True,overwrite_b=False, check_finite=False)
            #BUG!!! use the integral, proper scalar product!!

            err_cos[j] = x[1]/x[0]
            err_sin[j] = x[2]/x[0]
            err_0[j] = x[0]


        edge_err = 1e-3*profile_0[it].max()/(abs(profile_0[it])+1e-5) #edge accuracy error - it should not be more accurate than 0.1%of max

        asym_error_0[it]   = np.std(err_0,1)*input_parameters['error_scale']
        asym_error_cos[it] = np.std(err_cos,1)*input_parameters['error_scale']+edge_err
        asym_error_sin[it] = np.std(err_sin,1)*input_parameters['error_scale']+edge_err
        asym_error_cos[it][0] = 1e-3
        asym_error_sin[it][0] = 1e-3

  
    output['asym_error_0']   = asym_error_0
    output['asym_error_cos'] = asym_error_cos
    output['asym_error_sin'] = asym_error_sin
    

    debug('asymmetry calc time %.3f'%(time()-tcalc ))
    
    return output
  
    


def Icrh_rho(tokamak,tvec,magx=None,magy=None ):
    
    rho_icrh,r_icrh = None,None

    if hasattr(tokamak, 'ICRH_rezonance'):
        r_icrh = interp1d(tokamak.ICRH_rezonance['tvec'],tokamak.ICRH_rezonance['R'],
                          axis=0,bounds_error=False,assume_sorted=True)(tvec)
        if magx is None or magy is None:
            rhop,magx, magy = tokamak.mag_equilibrium(tvec)
            
        n_mag = np.size(magy,1)
        
        r_in = magx.min(0)
        r_out = magx.max(0)
        rho_mag = np.linspace(-1,1,n_mag*2)
        rho_icrh = np.empty_like(r_icrh)  #can be negative!!
        for i in range(len(tvec)): 
            r = np.r_[r_in[::-1,i],r_out[:,i]]
            rho_icrh[i,:] = np.interp(r_icrh[i,:],r[r!=0], rho_mag[r!=0] )
        
        rho_icrh[np.isnan(r_icrh)] = np.nan
    return rho_icrh, r_icrh

            
            
