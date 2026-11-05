#!/usr/bin/env python 
# -*- coding: utf-8 -*-

import numpy as np
from scipy.signal import argrelmin, find_peaks_cwt, medfilt, argrelmax

from scipy.interpolate import InterpolatedUnivariateSpline
from scipy.interpolate import interp1d
from scipy.stats.mstats import mquantiles ,skew
from pytomo.utils.tqdm import trange
from pytomo.shared_modules import fsvd, poly_min
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvas as FigureCanvas
from matplotlib.ticker import MaxNLocator,NullFormatter
from multiprocessing import Process

# 29460: bad detection, nothing identified
# identify sawteeth from the profile and compute FSA only in their vicinity?

def MAD(x):     return np.median(abs(x-np.median(x)))*1.3

def win_diff(x,w=1):
    dx = np.zeros_like(x)
    dx[w:] = x[:-w]
    dx[:-w]-= x[w:]
    dx/= w
    dx[:w] = 0
    dx[-w:] = 0
    return -dx




def inverse_radius_tcv(tokamak,rho, events,sawtooths):
    # take the innermost one enclosing the centre, with a minimal and maximal size?
    # plot the inversion radius in the tomogram?
    #less sensitive to the error in equilibrium
    import matplotlib._cntr as cntr
    R,Z = np.meshgrid(tokamak.xgrid,tokamak.ygrid )
    _,rc,zc = tokamak.mag_equilibrium(sawtooths, surf_slice=[0,])
    rc = rc.mean(0)[0]
    zc = zc.mean(0)[0]
    
    
    rhop,magx, magy = tokamak.mag_equilibrium( sawtooths,surf_slice=slice(6,None,6),n_rho=11)
    rho_inv = []
    
    
    for i, t  in enumerate(sawtooths):
        u,s,v = fsvd(events[i],2,i=0)

        
        c = cntr.Cntr(R,Z, u[:,1].reshape(tokamak.ny,tokamak.nx,order='F') )
        nlist = c.trace(level0=0,level1=0,nchunk=0)
        lines = nlist[:len(nlist)//2]
        lines = [l for l in lines if len(l)>10 ]
        dist = []
        for l in lines:  dist.append(np.mean(np.hypot(l[:,0]-rc[i], l[:,1]-zc[i])))
        line = lines[np.argmin(dist)]

        #works also if the plasma position is not right! 
        r_inv = np.hypot(line[:,0]-np.mean(line[:,0]), line[:,1]-np.mean(line[:,1])).mean()
        r_rho = np.hypot(magx[:,:,i]-rc[i],magy[:,:,i]-zc[i]).mean(0)
        rho_inv.append(np.interp(r_inv, r_rho,rhop ))
        
    
    return sawtooths, rho_inv
    
    

def inverse_radius(rho, events,sawtooths):
    #alternative!
    #https://crpplocal.epfl.ch/wiki/SoftX_analysis#Hints_about_.CF.81inv_computation

    
    #compute an inversion radius for the given sawtooth careshes (events) 
    std_emiss = np.r_[[e.std(0)/e.mean(0) for e in events]]

    t,r_ind = argrelmin(std_emiss,axis=1, order=np.sum(rho<.05))

    rho = np.linspace(0,1,std_emiss.shape[1])


    rho_inv = []
    rho_inv_tvec = []
    dx = np.mean(np.diff(rho))

    #subpixel precision of the minimum 
    for i in range(len(r_ind)):
        it = t[i]
        x = rho[r_ind[i]]
        if x > .6 or x < 0.05:
            continue
    
        y1,y2,y3 = std_emiss[it,r_ind[i]-1],std_emiss[it,r_ind[i]],std_emiss[it,r_ind[i]+1]

        rho_inv.append(poly_min(x, dx, (y1,y2,y3)))
        rho_inv_tvec.append(sawtooths[it])

    return rho_inv_tvec, rho_inv
    


def sawtooth_signal(tvec, emiss, rho, crash_time, max_dt):
    """Normalised crash indicator from flux-surface-averaged emissivity `emiss` (nt, nrho):
    ratio of the second to the first SVD component inside rho < 0.6, high-pass filtered
    over `crash_time`, background removed over `max_dt` and scaled by its median deviation.
    Crashes are positive peaks."""
    u, s, v = fsvd(emiss[:, rho < 0.6], 2)
    sig = u[:, 1] / (u[:, 0] + 1e-7)
    sig = sig / np.mean(sig)
    dt = (tvec[-1] - tvec[0]) / len(tvec)

    sig = -win_diff(sig, max(1, int(crash_time / dt)))   # simple high pass filter

    n_smooth = max(1, min(len(sig) // 2, 2 * (int(max_dt / dt) // 2) + 1))
    for i in range(len(sig) // n_smooth + 1):           # remove background
        ind = slice(i * n_smooth, min((i + 1) * n_smooth, len(sig)))
        if ind.start >= len(sig):
            break
        sig[ind] -= np.median(sig[ind])

    n = 6 * (int(max_dt / dt) // 2) + 1
    for i in range(len(sig) // n + 1):                  # normalize
        ind = slice(i * n, min((i + 1) * n, len(sig)))
        if ind.start < len(sig):
            sig[ind] /= 2 * np.median(abs(sig[ind]))

    if np.all(np.isfinite(sig)):
        sig *= np.sign(skew(sig))
    return sig


def detect_crashes(tvec, sig, threshold, crash_time):
    """Indices and (sub-sample) times of peaks of `sig` above `threshold`."""
    dt = (tvec[-1] - tvec[0]) / len(tvec)
    if not np.all(np.isfinite(sig)):
        return np.array([], dtype=int), np.array([])
    i_saw = argrelmax(sig, order=max(1, int(2 * crash_time / dt)))[0]
    i_saw = i_saw[(sig[i_saw] > threshold) & (i_saw > 0) & (i_saw < len(sig) - 1)]
    times = np.array([poly_min(tvec[i], (tvec[i + 1] - tvec[i - 1]) / 2, sig[i - 1:i + 2]) for i in i_saw])
    return i_saw, times


def fsa_emissivity(results, tokamak):
    """Flux surface averaged emissivity (nt, n_rho) and its rho grid."""
    tvec = results['tvec']
    G = results['g'].T
    tsteps = len(tvec)
    tind = np.int_(np.linspace(0, len(tvec) - 1, 20))
    rhop, magx, magy = tokamak.mag_equilibrium(tvec[tind], return_mean=False)

    scaling = np.array([tokamak.dx, tokamak.dy])
    offset = np.array([tokamak.xmin, tokamak.ymin]) + scaling / 2
    from scipy.ndimage import map_coordinates
    gres = G.reshape(tokamak.ny, tokamak.nx, tsteps, order='F')
    emiss = np.zeros((tsteps, np.size(magx, 1)))
    for i in trange(tsteps, desc='Mapping Emiss to rho: '):
        it = np.argmin(abs(tvec[tind] - tvec[i]))
        coords = np.c_[magx[:, :, it].ravel(), magy[:, :, it].ravel()].T
        idx = (coords - offset[:, None]) / scaling[:, None]
        map_prof = map_coordinates(gres[..., i].T, idx, order=1).reshape(magy.shape[:2])
        emiss[i] = np.mean(map_prof, 0)
    return rhop, emiss


def sawtooth_analysis(results, tokamak, params):
    """Everything that does not depend on the detection threshold (the slow part)."""
    tvec = results['tvec']
    if len(tvec) < 20:
        raise Exception('Too short signal')
    rhop, emiss = fsa_emissivity(results, tokamak)
    sig = sawtooth_signal(tvec, emiss, rhop, params['crash_time'], params['max_dt'])
    return dict(tvec=tvec, G=results['g'].T, emiss=emiss, rho=np.linspace(0, 1, emiss.shape[1]),
                sig=sig, crash_time=params['crash_time'], threshold=params['threshold'],
                rho_label=tokamak.rho_label)


def plot_sawtooths(state, fig, threshold=None):
    """Detect the crashes for `threshold` and draw the overview into `fig`.
    Returns (crash times, (times, inversion radii))."""
    tvec, sig, emiss, rho = state['tvec'], state['sig'], state['emiss'], state['rho']
    threshold = state['threshold'] if threshold is None else threshold
    i_sawtooth, sawtooths = detect_crashes(tvec, sig, threshold, state['crash_time'])

    fig.clear()
    axis = np.empty((2, 2), dtype=object)
    for i in range(axis.size):
        axis.flat[i] = fig.add_subplot(2, 2, i + 1, sharex=axis[0, 0])
    fig.subplots_adjust(hspace=0.07, wspace=0.07)

    [axis[0, 0].axvline(x=t, c='k', lw=.3) for t in sawtooths]
    axis[0, 0].plot(tvec, sig, lw=.5)
    axis[0, 0].axhline(y=MAD(sig))
    axis[0, 0].axhline(y=-MAD(sig))
    axis[0, 0].axhline(y=threshold, ls='--')     # the threshold actually used for the detection
    axis[0, 0].plot(sawtooths, sig[i_sawtooth], 'o')
    axis[0, 0].set_ylabel('Sawtooth signal')
    axis[0, 0].set_xlim(tvec[0], tvec[-1])
    if np.all(np.isfinite(sig)):
        axis[0, 0].set_ylim(min(mquantiles(sig, 0.02)[0], threshold), max(sig.max(), threshold) * 1.05)

    dt = np.diff(sawtooths) * 1e3
    axis[1, 0].plot((sawtooths[1:] + sawtooths[:-1]) / 2, dt, 'x')
    axis[1, 0].set_xlabel('time [s]')
    axis[1, 0].set_ylabel(r'$\Delta$ t [ms]')
    axis[1, 0].grid(True)
    if np.size(dt) > 0:
        axis[1, 0].set_ylim(0., mquantiles(dt, 0.95)[0] * 1.3)
    axis[1, 0].set_xlim(tvec[0], tvec[-1])
    if np.size(dt) > 2:
        axis[1, 0].axhline(y=np.median(dt))
        axis[1, 0].text(.2, .8, str('%.1fms' % np.median(dt)), transform=axis[1, 0].transAxes)

    # analyze single sawtooth crashes to identify an inversion radius
    sawtooths = sawtooths[(sawtooths < tvec[-1] - 4e-3) & (sawtooths > tvec[0] + 2e-3)]
    events_fsa = [emiss[tvec.searchsorted(s - 2e-3):tvec.searchsorted(s + 4e-3) - 1] for s in sawtooths]

    for ax in axis[0]:
        for label in ax.get_xticklabels():
            label.set_visible(False)
        ax.xaxis.offsetText.set_visible(False)

    axis[0, 1].grid(True)
    axis[0, 1].set_ylabel('inversion radius ' + state['rho_label'])
    axis[0, 1].set_ylim(0, .5)
    axis[0, 1].set_xlim(tvec[0], tvec[-1])
    axis[0, 1].yaxis.tick_right()
    axis[0, 1].yaxis.set_label_position("right")

    rho_inv_tvec, rho_inv = [], []
    if len(events_fsa) > 0:  # evaluate only if some crashes were detected
        rho_inv_tvec, rho_inv = inverse_radius(rho, events_fsa, sawtooths)
    if len(rho_inv):
        axis[1, 1].axhline(y=np.median(rho_inv), c='w')
        axis[0, 1].plot(rho_inv_tvec, rho_inv, 'b.')
        axis[0, 1].axhline(y=np.median(rho_inv))
        axis[0, 1].text(.1, .8, str('$\\rho_{inv}$=%.2f' % np.median(rho_inv)), transform=axis[0, 1].transAxes)

    axis[1, 1].set_xlabel('time [s]')
    [axis[1, 1].axvline(x=t + np.mean(np.diff(tvec)), c='w', lw=.5) for t in sawtooths]
    [axis[1, 1].axvline(x=t + np.mean(np.diff(tvec)), c='k', lw=.5, ls='--') for t in sawtooths]
    axis[1, 1].yaxis.tick_right()
    axis[1, 1].yaxis.set_label_position("right")
    axis[1, 1].set_ylabel('emissivity/max(emissivity)')
    axis[1, 1].set_xlim(tvec[0], tvec[-1])
    norm_emiss = emiss / np.amax(emiss, 1)[:, None]
    axis[1, 1].imshow(norm_emiss.T, vmin=0, vmax=mquantiles(norm_emiss, .999)[0],
                      extent=(tvec[0], tvec[-1], 0, 1), origin='lower', aspect='auto')
    axis[1, 1].set_ylim(0, 1)
    return sawtooths, (np.array(rho_inv_tvec), np.array(rho_inv))


def sawtooth_parameters(inputs):
    """[Sawtooths] section of tomography.cfg, overridden by values present in `inputs`."""
    from pytomo.shared_modules import read_config
    params = read_config(inputs['local_path'] + '/tomography.cfg')
    params.setdefault('min_dt', 1e-3)
    for key in ('min_dt', 'max_dt', 'crash_time', 'threshold'):
        if key in inputs:
            params[key] = inputs[key]
    return params


def sawtooths_detection(input_data, threshold=None):
    """Detect sawtooth crashes in the reconstructed emissivity, save the overview plot
    and the crash times / inversion radii. Returns the analysis state, which can be
    re-plotted with another threshold by `plot_sawtooths` (GUI slider)."""
    print('============== Sawtooths detection ===========')
    inputs, tokamak, progress, results = input_data
    tmp_folder = inputs['tmp_folder']
    state = sawtooth_analysis(results, tokamak, sawtooth_parameters(inputs))
    if threshold is not None:
        state['threshold'] = threshold
    if not np.all(np.isfinite(state['sig'])):
        print('Sawtooth indicator is not finite')
        return state
    save_sawtooths(state, inputs, tokamak.shot)
    return state


def save_sawtooths(state, inputs, shot, threshold=None):
    fig = Figure((15, 6))
    FigureCanvas(fig)
    sawtooths, (rho_inv_tvec, rho_inv) = plot_sawtooths(state, fig, threshold)
    tmp_folder = inputs['tmp_folder']
    fig.savefig(tmp_folder + '/sawtooths' + str(shot) + '.png', bbox_inches='tight', transparent=True, dpi=82)
    if inputs['enable_output']:
        fig.savefig(inputs['output_path'] + '/sawtooths' + str(shot) + '.' + inputs['output_type'],
                    bbox_inches='tight', transparent=True, dpi=82)
    np.savetxt(tmp_folder + '/sawtooths_%d.txt' % shot, sawtooths, fmt='%.5g', header='sawtooth crashes [s]')
    if len(rho_inv):
        np.savetxt(tmp_folder + '/sawtooth_inversion_radius_%d.txt' % shot, np.c_[rho_inv_tvec, rho_inv],
                   fmt='%.5g', header='sawtooth crashes [s], inversion radius')
    return sawtooths
