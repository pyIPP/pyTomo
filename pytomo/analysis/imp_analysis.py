"""Impurity analysis (SXR): tungsten concentration and Zeff from the reconstructed
emissivity and modelled Bremsstrahlung and tungsten radiation.

The models are read from `Bremsstrahlung_<shot>.npz` in the geometry path or its
`radiation/` folder (arrays tvec, rho, BR, BR_low, BR_high, W and optionally W_low,
W_high, as (time, rho) or (rho, time); W for c_W = 1e-4; example: DIIID/SXR/radiation/
Bremsstrahlung_174079.npz) or from `./asymmetry/asymmetry_emiss_<shot>_{,low,up}.npz`.
Without them the analysis is skipped.

impurity_analysis() computes everything; impurity_slice() and impurity_overview() draw
one time slice and the time evolution into a figure (GUI); imp_analysis() also writes
the results and the plots like before.
"""
import numpy as np
import matplotlib
from matplotlib.ticker import MaxNLocator
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvas
from matplotlib import colorbar
from scipy.ndimage import map_coordinates
from scipy.signal import order_filter
from scipy.stats.mstats import mquantiles

MODEL_KEYS = ('BR', 'BR_low', 'BR_high', 'W', 'W_low', 'W_high')


def load_radiation_models(tokamak):
    """Model profiles {tvec, rho (nt, nr), BR, BR_low, ..., W_high} or None."""
    import os
    name = 'Bremsstrahlung_%d.npz' % tokamak.shot
    for path in (os.path.join(tokamak.geometry_path, name),
                 os.path.join(tokamak.geometry_path, 'radiation', name)):
        if not os.path.exists(path):
            continue
        d = np.load(path)
        nt = len(d['tvec'])
        m = {k: np.double(d[k]) for k in MODEL_KEYS if k in d}
        for k in m:                                  # stored as (rho, time): transpose
            if m[k].shape[0] != nt and m[k].shape[1] == nt:
                m[k] = m[k].T
        m['tvec'] = np.double(d['tvec'])
        m['rho'] = np.tile(d['rho'], (nt, 1))
        m['BR_high'][np.isinf(m['BR_high'])] = np.amax(m['BR_high'][np.isfinite(m['BR_high'])])
        if 'W_low' not in m or 'W_high' not in m:
            m['W_low'], m['W_high'] = m['W'] * .8, m['W'] * 1.2
        return m
    try:
        name = './asymmetry/asymmetry_emiss_%d_%s.npz'
        d, lo, hi = (np.load(name % (tokamak.shot, s)) for s in ('', 'low', 'up'))
        return dict(tvec=d['tvec'], rho=d['rho_pol'], BR=d['Bremsstrahlung'], W=d['W_Radiation'],
                    BR_low=lo['Bremsstrahlung'], W_low=lo['W_Radiation'],
                    BR_high=hi['Bremsstrahlung'], W_high=hi['W_Radiation'])
    except OSError:
        return None


def _midplane_emissivity(G, magx, magy, tokamak):
    """Emissivity along the outermost (LFS) and innermost (HFS) points of the flux surfaces."""
    nt, nr, n_theta = magx.shape
    scaling = np.array([tokamak.dx, tokamak.dy])
    offset = np.array([tokamak.xmin, tokamak.ymin]) + scaling / 2      # pixel centres
    out = []
    for pick in (np.argmax, np.argmin):
        ind = pick(magx.reshape(-1, n_theta), 1)
        R = magx.reshape(-1, n_theta)[np.arange(nr * nt), ind].reshape(nt, nr)
        Z = magy.reshape(-1, n_theta)[np.arange(nr * nt), ind].reshape(nt, nr)
        emiss = np.zeros((nt, nr), dtype=np.single)
        for i in range(nt):
            idx = (np.c_[R[i], Z[i]].T - offset[:, None]) / scaling[:, None]
            emiss[i] = map_coordinates(G[i].T, idx, order=2)
        out.append(emiss)
    return out          # LFS, HFS


def impurity_analysis(results, tokamak, inputs):
    """Profiles of the emissivity, the models, c_W (in 1e-4) and Zeff for every time slice,
    or None if no radiation models are available."""
    models = load_radiation_models(tokamak)
    if models is None:
        print('no radiation data!!!')
        return None

    tvec = results['tvec']
    fsa = results['fsa_emiss']
    rho = np.linspace(0, 1, fsa.shape[1])
    G = results['g'].reshape(-1, tokamak.ny, tokamak.nx, order='F')
    LFS, HFS = _midplane_emissivity(G, results['magx'], results['magy'], tokamak)

    # models averaged over the time slice and interpolated on rho
    for k in MODEL_KEYS + ('rho',):
        models[k] = np.array(models[k], dtype=np.double)
    models['BR'][np.isinf(models['BR'])] = np.nan
    models['W'][np.isinf(models['W'])] = np.nan
    dt = np.mean(np.diff(tvec)) if np.size(tvec) > 1 else 0
    prof = {k: np.zeros((len(tvec), len(rho))) for k in MODEL_KEYS}
    for it, t in enumerate(tvec):
        ind = slice(models['tvec'].searchsorted(t - dt), models['tvec'].searchsorted(t + dt) + 1)
        r = np.nanmean(models['rho'][ind], 0)
        for k in MODEL_KEYS:
            prof[k][it] = np.interp(rho, r, np.nanmean(models[k][ind], 0))

    if tokamak.name == 'ASDEX':     # the AUG models assume Zeff = 1.1
        zeff = inputs['zeff']
        for k in ('BR', 'BR_low', 'BR_high'):
            prof[k] *= zeff / 1.1
    else:
        zeff = 1
    BR, BR_low, BR_high, W, W_low, W_high = (prof[k] for k in MODEL_KEYS)
    W_high[np.isnan(W_high)] = np.inf
    BR_high[np.isnan(BR_high)] = np.inf
    BR_low[BR_low == 0] = BR_low[BR_low != 0].min()

    cw, cw_low, cw_high = (np.full_like(fsa, np.nan, dtype=float) for _ in range(3))
    Zeff, Zeff_up, Zeff_low = (np.full_like(fsa, np.nan, dtype=float) for _ in range(3))
    for it in range(len(tvec)):
        if np.all(np.isnan(W[it]) | np.isnan(BR[it])):
            continue
        br, w = BR[it].copy(), W[it].copy()
        br[np.isnan(br)] = br[np.isfinite(br)][0]
        w[np.isnan(w)] = w[np.isfinite(w)][0]
        cw[it] = (fsa[it] - br) / w
        cw_high[it] = (fsa[it] - BR_low[it]) / (W_low[it] + 1e-6)
        cw_low[it] = (fsa[it] - BR_high[it]) / (W_high[it] + 1e-6)
        # c_W is undefined where Bremsstrahlung explains more than half of the emissivity
        cw[it, (fsa[it] - BR_low[it]) / fsa[it] < .5] = np.nan
        Zeff[it] = HFS[it] / (br / zeff)
        Zeff_up[it] = (HFS[it] - W_low[it] / 2) / BR_low[it]
        Zeff_up[it, w / br > 0.3] = 6
        Zeff_low[it] = (HFS[it] - W_high[it] * 2) / (BR_high[it] / 1.3 / zeff * 1.1)

    gmax = order_filter(fsa.max(1), np.ones(11), 10)          # running maximum
    fact, unit = (1e-6, 'MW') if gmax.max() > 1e6 else (1e-3, 'kW') if gmax.max() > 1e3 else (1, 'W')
    if inputs['plot_loglin']:
        fact, unit = 1, 'W'
    core = np.nanmax(np.where(np.isfinite(cw[:, rho < 0.4]), cw[:, rho < 0.4], -np.inf), 1)
    cw_max = np.maximum(2 * order_filter(core, np.ones(11), 10), 1e-4)
    if not inputs['plot_autoscale']:
        cw_max[:] = np.max(cw_max[np.isfinite(cw_max)]) if np.isfinite(cw_max).any() else 1
    return dict(tvec=tvec, rho=rho, shot=tokamak.shot, rho_label=tokamak.rho_label, fsa=fsa,
                LFS=LFS, HFS=HFS, BR=BR, BR_low=BR_low, BR_high=BR_high, W=W, W_low=W_low,
                W_high=W_high, cw=cw, cw_low=cw_low, cw_high=cw_high, Zeff=Zeff,
                Zeff_up=Zeff_up, Zeff_low=Zeff_low, gmax=gmax, cw_max=cw_max, fact=fact,
                unit=unit, autoscale=inputs['plot_autoscale'], loglin=inputs['plot_loglin'])


def impurity_slice(state, fig, it):
    """Emissivity and models, c_W and Zeff versus rho for time slice it."""
    s, rho, f = state, state['rho'], state['fact']
    ax = fig.subplots(1, 3, sharex=True)
    ax[0].set_xlim(0, 1)
    top = (max(s['gmax'][it], np.nanmax(s['BR'][it])) if s['autoscale']
           else max(np.nanmax(s['gmax']), np.nanmax(s['BR']))) * f * 1.2

    def band(a, low, high, color, ymax):
        a.fill_between(rho, np.clip(low, 0, ymax), np.clip(high, 0, ymax), alpha=.3,
                       facecolor=color, edgecolor='None')

    band(ax[0], s['BR_low'][it] * f, s['BR_high'][it] * f, 'b', top)
    ax[0].plot(rho, s['BR'][it] * f, 'b', label='Bremsstrahlung')
    band(ax[0], s['W_low'][it] * f, s['W_high'][it] * f, 'r', top)
    ax[0].plot(rho, s['W'][it] * f, 'r', label='W radiation $c_w=10^{-4}$')
    ax[0].plot(rho, s['fsa'][it] * f, 'k', label='FSA emissivity')
    ax[0].plot(rho, s['LFS'][it] * f, 'k--')
    ax[0].plot(rho, s['HFS'][it] * f, 'k--')
    ax[0].set_ylim(0, top)
    if s['loglin']:
        ax[0].set_yscale('symlog', linthresh=np.nanmax(s['BR'][it]) * f)
    ax[0].set_ylabel('Emissivity [%sm$^{-3}$]' % s['unit'], fontsize=13)
    leg = ax[0].legend(loc='upper right', fancybox=True)
    leg.get_frame().set_alpha(0.7)

    cmax = s['cw_max'][it] if np.isfinite(s['cw_max'][it]) else 1
    band(ax[1], s['cw_low'][it], s['cw_high'][it], 'k', cmax)
    ax[1].plot(rho, s['cw'][it], 'k')
    ax[1].set_ylim(0, cmax)
    ax[1].set_ylabel('$10^4 c_W$', fontsize=13)
    ax[1].text(.05, .9, 'time %.3fs' % s['tvec'][it], transform=ax[1].transAxes)

    band(ax[2], s['Zeff_low'][it], s['Zeff_up'][it], 'k', 6)
    ax[2].plot(rho, s['Zeff'][it], 'k')
    ax[2].set_ylim(0, 3)
    ax[2].set_yticks([0, 1, 2, 3])
    ax[2].axhline(1, c='k')
    ax[2].set_ylabel('$Z_{eff}$', fontsize=13)
    for a in ax:
        a.set_xlabel(s['rho_label'], fontsize=15)
        a.yaxis.set_major_locator(MaxNLocator(5))
    fig.subplots_adjust(wspace=0.3, bottom=0.15)


def impurity_overview(state, fig):
    """c_W, emissivity and modelled W radiation versus time and rho."""
    s, rho, tvec, f = state, state['rho'], state['tvec'], state['fact']
    ax = fig.subplots(1, 3, sharex=True, sharey=True)
    fig.subplots_adjust(hspace=0.13, wspace=0)
    cmap = matplotlib.colormaps['jet'].copy()
    cmap.set_over('brown')
    cmap.set_under('black')

    cw = np.nan_to_num(s['cw'])
    vmax = np.nanmax(np.where(np.isfinite(s['cw'][:, rho < .4]), s['cw'][:, rho < .4], np.nan), 1)
    vmax = max(mquantiles(vmax[np.isfinite(vmax)], 0.9)[0] if np.isfinite(vmax).any() else 1, 1e-5)
    panels = [(cw.T, vmax, 1, 'both', r'W concentration [$10^{-4}$]'),
              (s['fsa'].T, mquantiles(np.nanmax(s['fsa'], 1), 0.95)[0], f, 'max',
               r'Emissivity [%s/m$^3$]' % s['unit']),
              (s['W'].T, mquantiles(np.nanmax(s['W'], 1)[np.isfinite(np.nanmax(s['W'], 1))], 0.95)[0],
               f, 'max', r'10$^{-4}$ W [%s/m$^3$]' % s['unit'])]
    for a, (z, vmax, scale, extend, title) in zip(ax, panels):
        levels = np.linspace(0, vmax, 15) * scale
        cm = a.contourf(tvec, rho, z * scale, levels, vmin=0, vmax=vmax * scale,
                        extend=extend, cmap=cmap)
        cax, kw = colorbar.make_axes(a)
        cb = fig.colorbar(cm, cax=cax, **kw)
        cb.locator = MaxNLocator(nbins=4)
        cb.update_ticks()
        a.set_title(title)
        a.set_xlabel('time [s]')
    for a in ax[1:]:
        for label in a.get_yticklabels():
            label.set_visible(False)
    ax[0].set_ylabel(s['rho_label'], fontsize=15)
    ax[0].set_xlim(tvec[0], tvec[-1])
    ax[0].set_ylim(0, 1)


def imp_analysis(input_data):
    """Impurity analysis after a reconstruction with postprocessing: saves the profiles
    (tmp folder) and the plots (all slices with plot_all); returns the state for the GUI."""
    print('Impurity analysis...')
    inputs, tokamak, progress, results = input_data
    state = impurity_analysis(results, tokamak, inputs)
    if state is None:
        return None
    shot, tvec, tmp = tokamak.shot, state['tvec'], tokamak.tmp_folder
    out, dpi = inputs['output_path'], inputs['dpi']
    np.savez_compressed(tmp + '/imp_analysis_%d' % shot, tvec=tvec, rho=state['rho'],
                        BR=np.single(state['BR']), W=np.single(state['W']),
                        emiss=np.single(state['fsa']), LFS_emiss=np.single(state['LFS']),
                        HFS_emiss=np.single(state['HFS']), cw=np.single(state['cw'] * 1e-4))

    if inputs['plot_all'] or len(tvec) == 1:
        for it in range(len(tvec)):
            fig = Figure((17, 6))
            FigureCanvas(fig)
            impurity_slice(state, fig, it)
            fig.savefig(tmp + 'imp_plot_%.4d.png' % it, bbox_inches='tight', transparent=True, dpi=dpi)
            if inputs['enable_output']:
                fig.savefig(out + 'impurities_%.4d_%d.%s' % (it, shot, inputs['output_type']),
                            dpi=dpi, bbox_inches='tight', transparent=True)
    if len(tvec) > 1:
        fig = Figure((16, 5.5))
        FigureCanvas(fig)
        impurity_overview(state, fig)
        fig.savefig(tmp + 'impurities_2D_%d.png' % shot, dpi=dpi, bbox_inches='tight', transparent=True)
        if inputs['enable_output']:
            fig.savefig(out + 'impurities_2D_%d.%s' % (shot, inputs['output_type']),
                        dpi=dpi, bbox_inches='tight', transparent=True)
    return state
