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


def _finite_mean(values, axis=0):
    """Mean finite model values without warnings for empty or all-NaN windows."""
    values = np.asarray(values, dtype=float)
    valid = np.isfinite(values)
    count = valid.sum(axis=axis)
    total = np.where(valid, values, 0).sum(axis=axis)
    return np.divide(total, count, out=np.full(np.shape(total), np.nan, dtype=float),
                     where=count > 0)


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
    prof = {k: np.full((len(tvec), len(rho)), np.nan) for k in MODEL_KEYS}
    for it, t in enumerate(tvec):
        model_times = models['tvec']
        start = model_times.searchsorted(t - dt, side='left')
        stop = model_times.searchsorted(t + dt, side='right')
        if start >= stop or start >= len(model_times):
            nearest = int(np.clip(model_times.searchsorted(t), 0, len(model_times) - 1))
            start, stop = nearest, nearest + 1
        r = _finite_mean(models['rho'][start:stop], 0)
        for k in MODEL_KEYS:
            values = _finite_mean(models[k][start:stop], 0)
            valid = np.isfinite(r) & np.isfinite(values)
            if not np.any(valid):
                continue
            order = np.argsort(r[valid])
            r_unique, unique_ind = np.unique(r[valid][order], return_index=True)
            values_unique = values[valid][order][unique_ind]
            if r_unique.size == 1:
                prof[k][it] = values_unique[0]
            else:
                prof[k][it] = np.interp(rho, r_unique, values_unique)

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


def _band_verts(x, low, high, ymax):
    """The polygons fill_between(x, low, high) would draw, clipped to [0, ymax]: one per
    run of points where both edges are finite, so a gap in the models stays a gap."""
    low, high = np.asarray(low, dtype=float), np.asarray(high, dtype=float)
    ok = np.isfinite(low) & np.isfinite(high)
    low, high = np.clip(low, 0, ymax), np.clip(high, 0, ymax)
    verts = []
    edges = np.flatnonzero(np.diff(np.r_[False, ok, False]))
    for start, stop in zip(edges[::2], edges[1::2]):
        sl = slice(start, stop)
        verts.append(np.column_stack([np.r_[x[sl], x[sl][::-1]],
                                      np.r_[low[sl], high[sl][::-1]]]))
    return verts


class ImpurityPlot:
    """Emissivity and models, c_W and Zeff versus rho, as persistent artists.

    The axes, the legend and the ticks are built once; update(it) only pushes the time
    slice's profiles into the existing artists. Rebuilding them per slice (which is what
    impurity_slice used to do) spends most of its time in Axes.cla and Figure.subplots,
    far too slow to redraw while dragging the slider.
    """

    def __init__(self, state, fig):
        s, rho, f = state, state['rho'], state['fact']
        self.state, self.fig = state, fig
        self.ax = ax = fig.subplots(1, 3, sharex=True)
        ax[0].set_xlim(0, 1)
        nan = rho * np.nan

        def band(a, color):
            # an empty fill_between, refilled per slice through set_verts
            return a.fill_between(rho, nan, nan, alpha=.3, facecolor=color, edgecolor='None')

        self.band_BR = band(ax[0], 'b')
        self.l_BR, = ax[0].plot(rho, nan, 'b', label='Bremsstrahlung')
        self.band_W = band(ax[0], 'r')
        self.l_W, = ax[0].plot(rho, nan, 'r', label='W radiation $c_w=10^{-4}$')
        self.l_fsa, = ax[0].plot(rho, nan, 'k', label='FSA emissivity')
        self.l_LFS, = ax[0].plot(rho, nan, 'k--')
        self.l_HFS, = ax[0].plot(rho, nan, 'k--')
        ax[0].set_ylabel('Emissivity [%sm$^{-3}$]' % s['unit'], fontsize=13)
        leg = ax[0].legend(loc='upper right', fancybox=True)
        leg.get_frame().set_alpha(0.7)
        # without autoscale the range is the same for every slice: set it once
        self.top = None if s['autoscale'] else \
            max(np.nanmax(s['gmax']), np.nanmax(s['BR'])) * f * 1.2
        if self.top is not None:
            ax[0].set_ylim(0, self.top)

        self.band_cw = band(ax[1], 'k')
        self.l_cw, = ax[1].plot(rho, nan, 'k')
        ax[1].set_ylabel('$10^4 c_W$', fontsize=13)
        self.time_text = ax[1].text(.05, .9, '', transform=ax[1].transAxes)

        self.band_Zeff = band(ax[2], 'k')
        self.l_Zeff, = ax[2].plot(rho, nan, 'k')
        ax[2].set_ylim(0, 3)
        ax[2].set_yticks([0, 1, 2, 3])
        ax[2].axhline(1, c='k')
        ax[2].set_ylabel('$Z_{eff}$', fontsize=13)
        for a in ax:
            a.set_xlabel(s['rho_label'], fontsize=15)
            a.yaxis.set_major_locator(MaxNLocator(5))
        fig.subplots_adjust(wspace=0.3, bottom=0.15)

    def update(self, it):
        """Show time slice `it`."""
        s, rho, f = self.state, self.state['rho'], self.state['fact']
        ax = self.ax
        top = self.top
        if top is None:
            top = max(s['gmax'][it], np.nanmax(s['BR'][it])) * f * 1.2
            if s['loglin']:
                # a symlog axis needs its linear threshold before its limits
                ax[0].set_yscale('symlog', linthresh=max(np.nanmax(s['BR'][it]) * f, 1e-30))
            ax[0].set_ylim(0, top)
        elif s['loglin'] and not isinstance(ax[0].yaxis._scale, type(ax[0].yaxis._scale)):
            pass

        self.band_BR.set_verts(_band_verts(rho, s['BR_low'][it] * f, s['BR_high'][it] * f, top))
        self.l_BR.set_ydata(s['BR'][it] * f)
        self.band_W.set_verts(_band_verts(rho, s['W_low'][it] * f, s['W_high'][it] * f, top))
        self.l_W.set_ydata(s['W'][it] * f)
        self.l_fsa.set_ydata(s['fsa'][it] * f)
        self.l_LFS.set_ydata(s['LFS'][it] * f)
        self.l_HFS.set_ydata(s['HFS'][it] * f)

        cmax = s['cw_max'][it] if np.isfinite(s['cw_max'][it]) else 1
        self.band_cw.set_verts(_band_verts(rho, s['cw_low'][it], s['cw_high'][it], cmax))
        self.l_cw.set_ydata(s['cw'][it])
        ax[1].set_ylim(0, cmax)
        self.time_text.set_text('time %.3fs' % s['tvec'][it])

        self.band_Zeff.set_verts(_band_verts(rho, s['Zeff_low'][it], s['Zeff_up'][it], 6))
        self.l_Zeff.set_ydata(s['Zeff'][it])


def impurity_slice(state, fig, it):
    """Emissivity and models, c_W and Zeff versus rho for time slice it, into an empty
    figure. For repeated slices keep an ImpurityPlot instead and call its update()."""
    ImpurityPlot(state, fig).update(it)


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
    inputs = input_data['inputs']
    tokamak = input_data['tokamak']
    progress = input_data['progress']
    results = input_data['results']
    state = impurity_analysis(results, tokamak, inputs)
    if state is None:
        return None
    shot, tvec, tmp = tokamak.shot, state['tvec'], tokamak.tmp_folder
    out, dpi = inputs['output_path'], inputs['dpi']
    np.savez_compressed(tmp + '/imp_analysis_%d' % shot, tvec=tvec, rho=state['rho'],
                        BR=np.single(state['BR']), W=np.single(state['W']),
                        emiss=np.single(state['fsa']), LFS_emiss=np.single(state['LFS']),
                        HFS_emiss=np.single(state['HFS']), cw=np.single(state['cw'] * 1e-4))

    # The figures are only built for an export: the GUI draws its own from `state`
    # (main_window.changeImage_Impur), and nothing reads the PNGs that used to be written
    # into the tmp folder unconditionally -- building and saving the 2D overview alone
    # cost about a second on every run.
    if inputs['enable_output']:
        if inputs['plot_all'] or len(tvec) == 1:
            fig = Figure((17, 6))
            FigureCanvas(fig)
            plot = ImpurityPlot(state, fig)
            for it in range(len(tvec)):
                plot.update(it)
                fig.savefig(out + 'impurities_%.4d_%d.%s' % (it, shot, inputs['output_type']),
                            dpi=dpi, bbox_inches='tight', transparent=True)
        if len(tvec) > 1:
            fig = Figure((16, 5.5))
            FigureCanvas(fig)
            impurity_overview(state, fig)
            fig.savefig(out + 'impurities_2D_%d.%s' % (shot, inputs['output_type']),
                        dpi=dpi, bbox_inches='tight', transparent=True)
    return state
