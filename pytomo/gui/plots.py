"""Embedded Matplotlib views for the GUI.

ReconstructionView draws the measured / retrofitted brightness and the
emissivity for one time slice. Changing the slice only updates the artists'
data and blits them onto a cached background, so scrolling through hundreds of
frames stays interactive. The same figure is used for the PDF and movie export.
"""
import numpy as np
from matplotlib.figure import Figure

from .qt import QLabel, QSizePolicy, Qt, QVBoxLayout, QWidget   # sets QT_API for matplotlib
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as _FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT

from .draggable_colorbar import DraggableColorbar
from pytomo.utils.plots import symlogNorm


class PdfFigureCanvas(_FigureCanvas):
    def get_default_filetype(self):
        return 'pdf'

    def get_default_filename(self):
        import re
        fig = self.figure
        parts = [fig.get_label()]
        if fig._suptitle is not None:
            parts.append(fig._suptitle.get_text())
        for ax in fig.axes:
            parts.extend((ax.get_title(), ax.get_ylabel(), ax.get_xlabel()))
        text = next((part.strip() for part in parts if part and part.strip()), 'plot')
        name = re.sub(r'[^A-Za-z0-9]+', '_', text).strip('_').lower()
        return name or 'plot'


class ScaledImage(QLabel):
    """QLabel showing a pixmap scaled to the widget, keeping its aspect ratio."""

    def __init__(self, *args):
        super().__init__(*args)
        self._pixmap = None
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        self.setMinimumSize(100, 100)

    def setPixmap(self, pixmap):
        self._pixmap = pixmap
        self._rescale()

    def pixmap(self):
        return self._pixmap

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._rescale()

    def _rescale(self):
        if self._pixmap is None or self._pixmap.isNull():
            return super().setPixmap(self._pixmap) if self._pixmap is not None else None
        size = self.size() * self._pixmap.devicePixelRatio()
        scaled = self._pixmap.scaled(size, Qt.AspectRatioMode.KeepAspectRatio,
                                     Qt.TransformationMode.SmoothTransformation)
        scaled.setDevicePixelRatio(self._pixmap.devicePixelRatio())
        super().setPixmap(scaled)


class FigurePanel(QWidget):
    """An interactive Matplotlib figure (zoom, pan, save) that follows the widget size.

    set_figure() takes a Figure made elsewhere, e.g. in the worker thread by make_graphs,
    and gives it a Qt canvas; the figure is laid out again whenever the panel is resized."""

    def __init__(self, parent=None, message='no results yet'):
        super().__init__(parent)
        self.layout_ = QVBoxLayout(self)
        self.layout_.setContentsMargins(0, 0, 0, 0)
        self.canvas = self.toolbar = None
        self.set_figure(None, message)

    def set_figure(self, fig, message='not computed', layout=True):
        for w in (self.toolbar, self.canvas):
            if w is not None:
                self.layout_.removeWidget(w)
                w.deleteLater()
        self.placeholder = fig is None
        if fig is None:
            fig = Figure()
            fig.text(0.5, 0.5, message, ha='center', va='center', color='gray')
        elif layout and hasattr(fig, 'set_layout_engine') and not any(hasattr(ax, '_colorbar') for ax in fig.axes):
            # constrained layout cannot be switched on after a colorbar was attached;
            # set_layout_engine itself only exists since matplotlib 3.6
            fig.set_layout_engine('constrained')
        self.figure = fig
        self.canvas = PdfFigureCanvas(fig)
        self.canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.canvas.setMinimumSize(150, 120)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.toolbar.setVisible(True)
        self.layout_.addWidget(self.toolbar, 0)
        self.layout_.addWidget(self.canvas, 1)
        # keep references alive: mpl_connect does not keep the callback object itself alive
        self._draggable_cbars = [DraggableColorbar(ax._colorbar) for ax in fig.axes if hasattr(ax, '_colorbar')]
        for draggable in self._draggable_cbars:
            draggable.connect()
        self.canvas.draw_idle()


    def draw_with(self, plot):
        """Clear the panel's own figure and redraw it with plot(fig) (e.g. a slider moved)."""
        if self.placeholder:
            self.set_figure(Figure(), layout=False)    # the plot functions place their axes
        self.figure.clear()
        plot(self.figure)
        self.canvas.draw_idle()


def _nan_join_columns(X, Y):
    """Several flux surfaces, as the columns of 2D (n_points, n_surfaces) arrays, joined into
    one (x, y) pair separated by NaNs -- so the whole set draws and updates as one Line2D
    instead of one artist per surface."""
    pad = np.full((1, X.shape[1]), np.nan)
    return np.vstack([X, pad]).T.ravel(), np.vstack([Y, pad]).T.ravel()


def _nan_join_list(xs, ys):
    """Several (possibly ragged) contour segments joined into one (x, y) pair, NaN-separated."""
    if not len(xs):
        return np.array([np.nan]), np.array([np.nan])
    px, py = [], []
    for x, y in zip(xs, ys):
        px.append(np.asarray(x, dtype=float)); px.append([np.nan])
        py.append(np.asarray(y, dtype=float)); py.append([np.nan])
    return np.concatenate(px), np.concatenate(py)


def _mean_contour(xs, ys):
    """Average corresponding contours, resampling ragged curves by arc length."""
    curves = []
    for x, y in zip(xs, ys):
        xy = np.column_stack((x, y)).astype(float)
        xy = xy[np.isfinite(xy).all(axis=1)]
        if len(xy) < 2:
            continue
        distance = np.r_[0., np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
        keep = np.r_[True, np.diff(distance) > 0]
        xy, distance = xy[keep], distance[keep]
        if len(xy) < 2 or distance[-1] == 0:
            continue
        curves.append((xy, distance / distance[-1]))
    if not curves:
        return np.array([np.nan]), np.array([np.nan])
    samples = np.linspace(0, 1, max(len(xy) for xy, _ in curves))
    aligned = []
    for xy, distance in curves:
        curve = np.column_stack([np.interp(samples, distance, xy[:, k]) for k in range(2)])
        if aligned:
            ref = aligned[0]
            closed = np.allclose(ref[0], ref[-1]) and np.allclose(curve[0], curve[-1])
            if closed:
                curve = curve[:-1]
                target = ref[:-1]
                shift = np.argmin(np.linalg.norm(curve - target[0], axis=1))
                curve = np.roll(curve, -shift, axis=0)
                reverse = np.concatenate((curve[:1], curve[:0:-1]))
                if np.linalg.norm(reverse - target) < np.linalg.norm(curve - target):
                    curve = reverse
                curve = np.vstack((curve, curve[0]))
            elif np.linalg.norm(curve[::-1] - ref) < np.linalg.norm(curve - ref):
                curve = curve[::-1]
        aligned.append(curve)
    mean = np.mean(aligned, axis=0)
    return mean[:, 0], mean[:, 1]


def _update_errorbar(container, x, y, yerr):
    """New data into an existing errorbar container (make_graphs.update_errorbar)."""
    plotline, caplines, barlinecols = container
    plotline.set_data(x, y)
    for j, pos in enumerate(((x, y - yerr), (x, y + yerr))):
        if j < len(caplines):
            caplines[j].set_data(pos)
    barlinecols[0].set_segments(list(zip(zip(x, y - yerr), zip(x, y + yerr))))


def _errorbar_artists(container):
    """The drawable children of an errorbar container, for blitting."""
    plotline, caplines, barlinecols = container
    return [plotline, *caplines, *barlinecols]


def _camera_groups(plot_details):
    """Detector indices per camera, grouped exactly as make_graphs.matplotlib_data_tg
    groups them (cameras sharing a poloidal port are drawn in one subplot)."""
    from collections import OrderedDict
    cam_ind = OrderedDict()
    dets_dict = plot_details.get('detectors_dict')
    dets_index = plot_details.get('dets_index')
    if not dets_dict or dets_index is None:
        return cam_ind
    for det, key in zip(dets_index, list(dets_dict.keys())):
        if len(key) == 2 and key[-1].isdigit():
            key = key[0]        # the AUG SXR cameras of one port belong together
        cam_ind.setdefault(key, []).append(det)

    def merge(name, *keys):
        """Join `keys` into one group called `name`, placed first."""
        if not all(k in cam_ind for k in keys):
            return
        merged = OrderedDict()
        merged[name] = sum((cam_ind.pop(k) for k in keys), [])
        merged.update(cam_ind)
        cam_ind.clear()
        cam_ind.update(merged)

    name, diagn = plot_details.get('name'), plot_details.get('input_diagn') or ''
    if name == 'ASDEX' and diagn[:3] == 'SXR':
        merge('F+G', 'F', 'G')
    if name == 'ASDEX' and diagn == 'AXUV':
        merge('D13+DVC', 'D13', 'DVC')
    if name == 'DIIID':
        merge('45R1+195R1', '45R1', '195R1')
        merge('90RM1a+90RM1b', '90RM1a', '90RM1b')   # called before RP so RP ends up first,
        merge('90RP1a+90RP1b', '90RP1a', '90RP1b')   # as in matplotlib_data_tg
    return cam_ind


def _grid_shape(n_plots):
    """The (n_row, n_col) grid with the fewest empty cells, as matplotlib_data_tg picks it."""
    n_col, n_row, waste = n_plots, 1, np.inf
    for i_col in range(int(np.ceil(np.sqrt(max(n_plots, 1)))) + 1):
        for i_row in range(i_col + 1):
            left = (i_col + 1) * (i_row + 1) - n_plots
            if 0 <= left < waste:
                waste, n_col, n_row = left, i_col + 1, i_row + 1
    return n_row, n_col


def _round_up(v, steps=(1., 1.5, 2., 3., 5., 7., 10.)):
    """`v` rounded away from zero to the next 1/1.5/2/3/5/7 x 10**k."""
    if v == 0 or not np.isfinite(v):
        return 0.
    mag = 10. ** np.floor(np.log10(abs(v)))
    for s in steps:
        if abs(v) <= s * mag * (1 + 1e-9):
            return np.sign(v) * s * mag
    return np.sign(v) * 10 * mag


def _power_unit(gmax):
    """(factor, unit) for an emissivity colorbar, as matplotlib_image picks them: the
    values are multiplied by the factor and read in W, kW or MW per m^3."""
    if gmax > 1e6:
        return 1e-6, 'MW'
    if gmax > 1e3:
        return 1e-3, 'kW'
    return 1.0, 'W'


def _unit_scale(vmax):
    """(divisor, SI prefix) keeping brightness tick labels short, as make_graphs picks them."""
    if vmax > 2e8:
        return 1.0, ''
    if vmax > 2e5:
        return 1e6, 'M'
    if vmax > 2e2:
        return 1e3, 'k'
    return 1.0, ''


class _BrightnessPanel:
    """The measured / retrofitted brightness, as persistent artists.

    Same content as make_graphs' matplotlib_data_tg (per-camera subplots against the
    tangent flux-surface label) and matplotlib_data (one axes against detector index),
    but built once and updated in place, so a frame change costs a few set_data calls
    instead of a complete figure rebuild.
    """

    def __init__(self, fig, subspec, ctx):
        self.ctx = ctx
        self.pd = ctx['plot_details']
        self.data, self.error, self.retro = ctx['data'], ctx['error'], ctx['retro']
        self.dets = np.asarray(ctx['dets'])
        self.gres = ctx['gres']
        self.limits = ctx['limits'][0]
        self.linthresh = ctx['linthresh'][0]
        self.autoscale = bool(self.pd.get('plot_autoscale'))
        self.tangent = bool(ctx.get('plot_data_rho_tg', True)) and ctx.get('mag_field') is not None
        self.artists = []
        self.axes = []
        self._tan_cache = {}
        self._ylim = None
        # the whole run sets the units once, so the tick labels do not jump between frames
        self.fac, self.pre = (1.0, '') if self.linthresh is not None \
            else _unit_scale(float(np.nanmax(np.abs(self.retro))))
        if self.tangent:
            self._build_tangent(fig, subspec)
        else:
            self._build_channel(fig, subspec)

    # ------------------------------------------------------------------ build
    def _common(self, ax):
        from matplotlib.ticker import MaxNLocator
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.get_yaxis().set_tick_params(direction='in')
        ax.get_xaxis().set_tick_params(direction='in')
        ax.axhline(y=0, c='k', zorder=0)
        if self.linthresh is not None:
            ax.set_yscale('symlog', linthresh=self.linthresh * 2)

    def _build_tangent(self, fig, subspec):
        from matplotlib.ticker import FormatStrFormatter
        pd, fac = self.pd, self.fac
        self.cam_ind = _camera_groups(pd)
        n_row, n_col = _grid_shape(len(self.cam_ind))
        gs = subspec.subgridspec(n_row, n_col, hspace=0.05, wspace=0.06)
        colors = 'k', 'b', 'g'
        dmin, dmax = self.limits
        self.art = []
        ax = None
        for i, (cam, inds) in enumerate(self.cam_ind.items()):
            ax = fig.add_subplot(gs[i], sharex=ax, sharey=ax)
            self._common(ax)
            ax.xaxis.grid(True)
            ax.set_xlim(-1.1, 1.1)
            if pd.get('input_diagn') == 'AXUV' and pd.get('name') == 'ASDEX':
                ax.set_xlim(-1.2, 1.2)
            if not self.autoscale:
                ax.set_ylim((-np.amax(self.retro[:, self.dets]) * .05 + dmin) / fac, dmax / fac)
            if i < len(self.cam_ind) - n_col:
                ax.xaxis.offsetText.set_visible(False)
                for label in ax.get_xticklabels():
                    label.set_visible(False)
            else:
                ax.set_xlabel('tangent %s' % self.ctx.get('rho_label', r'$\rho$'))
                ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
            if i % n_col:
                ax.yaxis.offsetText.set_visible(False)
                for label in ax.get_yticklabels():
                    label.set_visible(False)
            else:
                ax.set_ylabel('Brightness [%sW/m$^2$]' % self.pre)

            art = dict(retro_spline=ax.plot([], [], 'k', animated=True)[0],
                       retro_points=[], data_points=[], data_points_removed=[], resid=[])
            for j in range(len(inds)):
                art['retro_points'].append(ax.plot([], [], colors[j % 3] + 'x', animated=True)[0])
                art['data_points'].append(ax.errorbar(0, 0, 0, fmt=colors[j % 3] + '_'))
                art['data_points_removed'].append(ax.errorbar(0, 0, 0, fmt='.', c='r'))
                art['resid'].append(ax.errorbar(0, 0, 0, fmt=colors[j % 3] + '_', capsize=0))
            self.art.append(art)
            self.axes.append(ax)

            if '+' in cam:
                cameras = cam.split('+')
            elif (pd.get('input_diagn') or '')[:3] == 'SXR' and pd.get('name') == 'ASDEX':
                cameras = [k for k in pd['detectors_dict'] if k[0] == cam]
            else:
                cameras = (cam,)
            for k, (name, color) in enumerate(zip(cameras, colors)):
                ax.text(0.3, 0.2 - k / 15., name, transform=ax.transAxes, color=color)

            for key in ('retro_points', 'data_points', 'data_points_removed', 'resid'):
                for c in art[key]:
                    if key == 'retro_points':
                        self.artists.append(c)
                    else:
                        for a in _errorbar_artists(c):
                            a.set_animated(True)
                            self.artists.append(a)
            self.artists.append(art['retro_spline'])
        self.show_resid = bool(pd.get('show_fit_residuum')) \
            and not (pd.get('rem_back') or pd.get('plot_svd'))

    def _build_channel(self, fig, subspec):
        from matplotlib.ticker import AutoMinorLocator, MaxNLocator
        pd = self.pd
        n_dets = self.data.shape[1]
        ax = fig.add_subplot(subspec)
        self.axes = [ax]
        self._common(ax)
        ax.xaxis.set_major_locator(MaxNLocator(10))
        ax.yaxis.set_minor_locator(AutoMinorLocator())
        ax.xaxis.set_minor_locator(AutoMinorLocator())
        cam_ind = _camera_groups(pd)
        self.cam_bands = []
        for i, (cam, inds) in enumerate(cam_ind.items()):
            lo, _hi = np.min(np.hstack(inds)) - .5, np.max(np.hstack(inds)) + .5
            if i:
                ax.axvline(x=lo, ls='--', c='0.7', lw=.8, zorder=0)
            self.cam_bands.append((cam, np.hstack(inds), 'b'))

        self.errorbar_good, self.errorbar_bad, self.retro_points = [], [], []
        for cam, inds, color in self.cam_bands:
            self.errorbar_good.append(ax.errorbar(0, 0, 0, fmt='+', c=color))
            self.errorbar_bad.append(ax.errorbar(0, 0, 0, fmt='.', c='r'))
            self.retro_points.append(ax.plot([], [], '-', c='k', lw=1, zorder=99, animated=True)[0])
        if not self.cam_bands:    # no camera dictionary: one series for everything
            self.cam_bands = [('', np.arange(n_dets), 'b')]
            self.errorbar_good.append(ax.errorbar(0, 0, 0, fmt='+b'))
            self.errorbar_bad.append(ax.errorbar(0, 0, 0, fmt='.r'))
            self.retro_points.append(ax.plot([], [], 'k-', lw=1, zorder=99, animated=True)[0])
        self.errorbar_good[0][0].set_label('input data')
        self.errorbar_bad[0][0].set_label('removed data')
        self.retro_points[0].set_label('retrofit')
        leg = ax.legend(loc='upper right', fancybox=True)
        leg.get_frame().set_alpha(0.5)

        if pd.get('detectors_dict'):
            ax2 = ax.twiny()
            ax2.set_xticks([np.median(ind) for ind in pd['dets_index']])
            ax2.set_xticklabels(list(pd['detectors_dict'].keys()))
            ax2.set_xlim(-0.5, n_dets - 0.5)
            ax2.tick_params(axis='x', which='major', pad=0)

        ax.set_xlabel('detector')
        ax.set_ylabel('Brightness [%sW/m$^2$] ' % self.pre)
        ax.set_xlim(-0.5, n_dets - 0.5)
        dmin, dmax = self.limits
        ax.set_ylim(dmin / self.fac, dmax / self.fac)
        for c in self.errorbar_good + self.errorbar_bad:
            for a in _errorbar_artists(c):
                a.set_animated(True)
                self.artists.append(a)
        self.artists += self.retro_points

    # ----------------------------------------------------------------- update
    def _tangent_coords(self, i):
        """Tangent coordinates for a slice, or the mean surface when i is None."""
        if i not in self._tan_cache:
            from pytomo.utils.geometry import get_rho_tan
            mag_field = self.ctx['mag_field']
            field = np.mean(mag_field, axis=-1) if i is None else mag_field[..., i]
            self._tan_cache[i] = get_rho_tan(self.pd['mag_field_rhop'], field[0],
                                             field[1], self.pd['Xchords'], self.pd['Ychords'])
        return self._tan_cache[i]

    def _frame_data(self, i):
        if i is None:
            return (np.nanmean(self.retro, axis=0), np.nanmean(self.data, axis=0),
                    np.nanmean(self.error, axis=0))
        return self.retro[i], self.data[i], self.error[i]

    def update(self, i):
        """Draw slice i; returns True when the axis limits moved (needs a full redraw)."""
        if self.tangent:
            return self._update_tangent(i)
        return self._update_channel(i)

    def _update_tangent(self, i):
        from scipy.ndimage import map_coordinates                  # heavy import, GUI only
        from pytomo.utils.math import extrap1d
        from pytomo.utils.signal import MovingAveradge
        pd, fac = self.pd, self.fac
        rho_tangent, chordsx, chordsy = self._tangent_coords(i)
        fc, data, error = self._frame_data(i)
        scaling = np.array([pd['dx'], pd['dy']])
        offset = np.array([pd['xmin'], pd['ymin']]) + scaling / 2
        unsample = 5
        vmax = 0
        for art, (cam, inds) in zip(self.art, self.cam_ind.items()):
            rho_tg_cam, retro_interp_cam = [], []
            for j, ind in enumerate(inds):
                ind = np.asarray(ind)
                orientation = np.sign(np.mean(pd['Ychords'][-1, ind] - pd['Ychords'][0, ind]))
                correct = np.isin(ind, self.dets) & np.isfinite(error[ind])
                rhotg = orientation * rho_tangent[ind]
                art['retro_points'][j].set_data(rhotg, fc[ind] / fac)

                # retrofit interpolated in between the measured chords: upsample the
                # lines of sight and integrate the emissivity along them
                x = (np.arange(unsample * len(ind)) - unsample / 2) / unsample
                X = extrap1d(np.arange(len(ind)), chordsx[:, ind].T)(x)
                Y = extrap1d(np.arange(len(ind)), chordsy[:, ind].T)(x)
                idx = (np.c_[X.ravel(), Y.ravel()] - offset) / scaling
                if i is None and not hasattr(self, '_mean_gres'):
                    self._mean_gres = np.mean(self.gres, axis=-1)
                gres = self._mean_gres if i is None else self.gres[..., i]
                interp_g = map_coordinates(gres.T, idx.T, order=2).reshape(X.shape)
                ifc = (np.hypot(np.gradient(X)[1], np.gradient(Y)[1]) * interp_g).sum(1)
                retro_interp = MovingAveradge(np.copy(ifc), unsample)  # finite LOS width
                # make the spline pass exactly through the real retrofit values
                retro_interp -= np.interp(ind[0] + x, ind, np.interp(ind, ind[0] + x, retro_interp))
                retro_interp += np.interp(ind[0] + x, ind, fc[ind])
                rho_tg_cam.append(extrap1d(ind, rhotg)(ind[0] + x))
                retro_interp_cam.append(retro_interp)

                good = ind[correct]
                _update_errorbar(art['data_points'][j], orientation * rho_tangent[good],
                                 data[good] / fac, error[good] / fac)
                if len(good):
                    vmax = max(vmax, np.nanmax(data[good]))
                bad = ind[~correct]
                _update_errorbar(art['data_points_removed'][j], orientation * rho_tangent[bad],
                                 data[bad] / fac, error[bad] / fac)
                if self.show_resid:
                    _update_errorbar(art['resid'][j], orientation * rho_tangent[good],
                                     (data[good] - fc[good]) / fac, error[good] / fac)

            # average the profile over the near-identical cameras of this port
            flat = np.hstack(rho_tg_cam)
            rho = np.linspace(np.amin(flat), np.amax(flat), 200)
            weight = np.zeros_like(rho)
            retro_avg = np.zeros_like(rho)
            for r, retro_i in zip(rho_tg_cam, retro_interp_cam):
                sort_ind = np.argsort(r)
                w = np.interp(rho, r[sort_ind], np.ones_like(r), left=0, right=0)
                weight += w
                retro_avg += np.interp(rho, r[sort_ind], retro_i[sort_ind]) * w
            ok = weight != 0           # weight == 0: gap between the detector arrays
            retro_avg[ok] /= weight[ok]
            art['retro_spline'].set_data(rho[ok], retro_avg[ok] / fac)
            finite = ok & np.isfinite(retro_avg)  # a camera's retrofit can be all-NaN
            vmax = max(vmax, np.nanmax(retro_avg[finite]) if finite.any() else 0)

        if not self.autoscale:
            return False
        if self.linthresh is not None:
            ylim = (0, vmax / fac * 1.1)
        elif pd.get('rem_back') or pd.get('plot_svd'):
            v = np.amax(np.abs(fc[self.dets])) / fac * 1.1
            ylim = (-v, v)
        else:
            ylim = (-vmax / fac * .05, vmax / fac * 1.1)
        return self._set_ylim(ylim)

    def _update_channel(self, i):
        fac = self.fac
        n_dets = self.data.shape[1]
        fc, data, error = self._frame_data(i)
        bad_all = ~np.isin(np.arange(n_dets), self.dets) | ~np.isfinite(error)
        for (cam, inds, color), good_bar, bad_bar, line in zip(
                self.cam_bands, self.errorbar_good, self.errorbar_bad, self.retro_points):
            good = inds[~bad_all[inds]]
            _update_errorbar(good_bar, good, data[good] / fac, error[good] / fac)
            bad = inds[bad_all[inds]]
            _update_errorbar(bad_bar, bad, data[bad] / fac, error[bad] / fac)
            line.set_data(inds, fc[inds] / fac)
        if not self.autoscale:
            return False
        dmin = min(0, self.limits[0])
        return self._set_ylim((dmin / fac, np.nanmax(fc) * 1.1 / fac))

    def _set_ylim(self, ylim):
        """Autoscale with hysteresis: the tick labels are part of the static background, so
        every change of the range costs a full redraw instead of a blit. Rescale only when
        the frame does not fit the current range, or when it uses less than half of it --
        otherwise the range stays and the brightness still scrolls smoothly."""
        if not np.all(np.isfinite(ylim)) or ylim[1] <= ylim[0]:
            return False
        if self._ylim is not None:
            lo, hi = self._ylim
            if lo <= ylim[0] and ylim[1] <= hi and (ylim[1] - ylim[0]) > .25 * (hi - lo):
                return False
        # snap to a round number, so neighbouring frames keep asking for the same range
        ylim = _round_up(ylim[0]), _round_up(ylim[1])
        self._ylim = ylim
        self.axes[0].set_ylim(*ylim)      # the axes share y
        return True


class ReconstructionView(PdfFigureCanvas):
    """Brightness (left) and emissivity (right) of one reconstructed time slice.

    Frame 0 is the time average, frame i > 0 is time slice i-1 (the convention
    of the original PNG previews and of the GUI slider). Built once; every frame
    change only pushes new data into the existing artists and blits, instead of
    rebuilding the figure (which is what made the equivalent matplotlib_data_tg/
    matplotlib_image path too slow to call live, per frame).
    """

    def get_default_filetype(self):
        return 'pdf'

    def get_default_filename(self):
        """Suggested name for the toolbar save dialog, based on this view and frame."""
        kind = 'brightness' if self.mode == 'data' else 'emission'
        shot = getattr(self, 'shot', 'image')
        if hasattr(self, 'tvec'):
            time = self.frame_arrays(self.frame)[0]
            return '%s_%s_%06.1fms' % (kind, shot, time * 1000)
        return '%s_%s' % (kind, shot)

    def __init__(self, parent=None, cmap='inferno', mode='both'):
        self.mode = self._mode = mode      # _mode: the view's own mode, see _set_image_only
        self.figure = Figure(figsize=(5, 4.5) if mode != 'both' else (9, 4.5))
        super().__init__(self.figure)
        self.setParent(parent)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.cmap = cmap
        self.symmetric = False
        self.frame = 0
        self._background = None
        self._artists = []
        self.mpl_connect('draw_event', self._on_draw)

    # ------------------------------------------------------------------ data
    def set_results(self, results, tokamak, symmetric=False):
        """Take the arrays from `tomography()` and build the figure once; `symmetric`:
        colour scale symmetric around zero (fluctuations, SVD tab). `results['plot_rec']`
        (make_graphs.py), when present, carries the flux-surface contours and the
        colorbar-scaling mode set up for the Main tab."""
        self.symmetric = symmetric
        nx, ny = tokamak.nx, tokamak.ny
        self.tvec = np.asarray(results['tvec'])
        g = np.asarray(results['g'], dtype=np.float32)          # (nt, nx*ny)
        self.G = g.reshape(-1, ny, nx, order='F')                 # (nt, ny, nx)
        self.data = np.asarray(results['data'], dtype=np.float32)    # (nt, nch)
        self.retro = np.asarray(results['retro'], dtype=np.float32)
        self.error = np.asarray(results['error'], dtype=np.float32)
        self.extent = [tokamak.xmin, tokamak.xmax, tokamak.ymin, tokamak.ymax]
        # the vessel outline, drawn thin: get_boundary() without a time never returns the
        # separatrix (tokamak.py), which comes per slice from plot_details['boundary']
        self.vessel = np.asarray(tokamak.get_boundary(100))
        self.tokamak_name = tokamak.name
        self.shot = tokamak.shot
        # chi2 is already reduced (main.py: norm((retro-data)/error)**2 / n_finite), so this
        # is chi2/n, not the raw sum
        self.chi2 = np.asarray(results['chi2']) if 'chi2' in results else None
        # normalised regularisation coefficient, one per time slice (main.py)
        self.lam = np.atleast_1d(np.asarray(results['lam0'], dtype=float)) \
            if results.get('lam0') is not None else None
        plot_rec = results.get('plot_rec', {})
        self.plot_rec = plot_rec
        self._mean_contours = {}
        if plot_rec:
            # the emissivity exactly as the exported figures show it: in W/m^3 and cropped
            # to tokamak.plot_coord, which is what plot_rec's vmin/vmax refer to
            # np.array, not asarray: this copy is rescaled below, gres itself must stay in
            # W/m^3 for _BrightnessPanel's line integration
            self.G = np.moveaxis(np.array(plot_rec['gres'], dtype=np.float32), -1, 0)
            self.boundary = plot_rec['plot_details'].get('boundary')
        else:
            self.boundary = None
        self.mag_field = plot_rec.get('mag_field')     # (2, n_points, n_surf, tsteps) or None
        self.mag_out = plot_rec.get('mag_out')         # (magr_out, magz_out), each [ts][surf] or None
        self.plot_autoscale = plot_rec.get('plot_autoscale', False)
        self.plot_vmax_cfg = plot_rec.get('plot_vmax')
        self.sym_colorbar_cfg = plot_rec.get('sym_colorbar', False)
        # matches make_graphs.py's own my_cmap switch: Remove background (or FSA removal) makes
        # the emissivity go negative, so the diverging colormap is swapped in with the symmetric
        # colorbar, together, same as sym_colorbar_cfg's own condition
        cmap_neg_cfg = plot_rec.get('cmap_neg')
        self.img_cmap = cmap_neg_cfg if (self.sym_colorbar_cfg and cmap_neg_cfg and cmap_neg_cfg != 'none') \
            else self.cmap
        # linthresh[1] (make_graphs.py): the image's log-linear ("symlog") threshold, as
        # matplotlib_image's symlogNorm(linthresh[1]/8.5, ...) uses it; None means linear
        self.prof_linthresh = plot_rec.get('linthresh', (None, None))[1]
        if plot_rec:
            self.vmin0, self.vmax0 = plot_rec['vmin'], plot_rec['vmax']
        else:
            self.vmin0 = self.vmax0 = None
        # Read the emissivity in W, kW or MW per m^3, whichever keeps the colorbar's
        # numbers short. Everything the colour scale touches is converted once, here, so
        # the image, the limits and the symlog threshold stay in one unit. A symlog scale
        # spans the decades itself and is always labelled in W (as matplotlib_image does).
        gmax = abs(self.vmax0) if self.vmax0 is not None else float(np.nanmax(np.abs(self.G)))
        self.gfact, self.gunit = (1.0, 'W') if self.prof_linthresh is not None \
            else _power_unit(gmax)
        if self.gfact != 1.0:
            self.G *= self.gfact
            if self.vmin0 is not None:
                self.vmin0, self.vmax0 = self.vmin0 * self.gfact, self.vmax0 * self.gfact
            if self.plot_vmax_cfg is not None:
                self.plot_vmax_cfg *= self.gfact
        self._build()
        self.show_frame(0)        # fills the titles

    def frame_arrays(self, frame):
        """(time, G, data, retro, error) for a slider frame."""
        if frame == 0:
            return (self.tvec.mean(), self.G.mean(0), np.nanmean(self.data, 0),
                    self.retro.mean(0), np.nanmean(self.error, 0))
        i = min(frame, len(self.tvec)) - 1
        return self.tvec[i], self.G[i], self.data[i], self.retro[i], self.error[i]

    def _contour_index(self, frame):
        """Return the time-slice index for frames after the mean frame."""
        return max(0, min(frame, len(self.tvec)) - 1)

    @property
    def n_frames(self):
        return len(self.tvec) + 1

    # -------------------------------------------------------------- drawing
    def _build(self):
        fig = self.figure
        fig.clear()
        fig.patch.set_facecolor('white')
        # One panel per mode: 'data' and 'tomogram' each own a whole canvas (the Main tab
        # puts them side by side as two widgets), 'both' splits one canvas in two. Only the
        # panels this mode shows are created, so every axes sits in a real gridspec slot and
        # the toolbar's "configure subplots" keeps working.
        if self.mode == 'both':
            fig.subplots_adjust(left=0.06, right=0.985, bottom=0.12, top=0.9, wspace=0.16)
            gs = fig.add_gridspec(1, 2, width_ratios=[1.4, 1])
            gs_data, gs_image = gs[0], gs[1]
        elif self.mode == 'data':
            fig.subplots_adjust(left=0.1, right=0.96, bottom=0.12, top=0.9)
            gs_data, gs_image = fig.add_gridspec(1, 1)[0], None
        else:
            fig.subplots_adjust(left=0.08, right=0.95, bottom=0.12, top=0.9)
            gs_data, gs_image = None, fig.add_gridspec(1, 1)[0]
        self.brightness = None
        self.im = self.cbar = self.title = None
        self.data_title = None
        self._artists = []
        if gs_data is not None:
            self._build_data_panel(fig, gs_data)
        if gs_image is not None:
            self._build_image_panel(fig, gs_image)
        self._background = None
        self.draw()

    def _build_data_panel(self, fig, subspec):
        if self.plot_rec:
            self.brightness = _BrightnessPanel(fig, subspec, self.plot_rec)
            ax_b = self.brightness.axes[0]
        else:
            # SVD tab and any caller without plot_rec: a plain data/retrofit overview
            ax_b = fig.add_subplot(subspec)
            ch = np.arange(self.data.shape[1])
            finite = self.data[np.isfinite(self.data)]
            top = 1.1 * max(np.nanmax(self.retro), finite.max() if finite.size else 0, 1e-12)
            bottom = min(0, np.nanmin(self.retro), finite.min() if finite.size else 0)
            self.l_data, = ax_b.plot(ch, ch * np.nan, '+', label='data', animated=True)
            self.l_retro, = ax_b.plot(ch, ch * np.nan, '-', lw=1, label='retrofit', animated=True)
            ax_b.set_xlim(-1, len(ch))
            ax_b.set_ylim(1.1 * bottom, top)
            ax_b.set_xlabel('channel')
            ax_b.set_ylabel('brightness')
            ax_b.legend(loc='upper right')
        self.data_title = ax_b.set_title('', animated=True, loc='left', fontsize=12)
        self._artists += [self.data_title]
        self._artists += self.brightness.artists if self.brightness is not None \
            else [self.l_data, self.l_retro]

    def _build_image_panel(self, fig, subspec):
        ax_g = fig.add_subplot(subspec)

        if self.vmin0 is not None:
            vmin, vmax = self.vmin0, self.vmax0
        else:
            vmax = max(float(np.nanmax(np.abs(self.G) if self.symmetric else self.G)), 1e-12)
            vmin = -vmax if self.symmetric else min(0, float(np.nanmin(self.G)))
        if self.symmetric or self.sym_colorbar_cfg:
            vmin, vmax = min(vmin, -vmax), max(-vmin, vmax)
        kw = dict(origin='lower', extent=self.extent, cmap=self.img_cmap,
                  interpolation='bilinear', animated=True)
        if self.prof_linthresh is None:
            self.im = ax_g.imshow(self.G[0], vmin=vmin, vmax=vmax, **kw)
            self.cbar_ticks = None
        else:
            # log-linear colour scale, same threshold as matplotlib_image's
            self.im = ax_g.imshow(self.G[0], norm=symlogNorm(self.prof_linthresh / 8.5,
                                                             vmin=vmin, vmax=vmax), **kw)
            # a linear tick locator is useless on a symlog scale: place a decade each,
            # down from the top one, as matplotlib_image does
            ticks = [10 ** np.ceil(np.log10(max(vmax, 1e-12)))]
            for _ in range(3):
                ticks.insert(0, float('%.1g' % (ticks[0] / 10)))
            # below the linear threshold the decades collapse onto zero, so drop them
            ticks = [t for t in ticks if t > self.prof_linthresh / 8.5]
            self.cbar_ticks = [-t for t in ticks[::-1]] + [0] + ticks \
                if (self.symmetric or self.sym_colorbar_cfg) else [0] + ticks
        # animated artists are blitted over the static ones, so the outlines must be among them:
        # self.im is repainted whole on every blit and would otherwise cover the vessel again
        self.l_vessel, = ax_g.plot(*self.vessel.T, '-', c='0.6', lw=1.2, animated=True)
        self.l_bnd, = ax_g.plot([], [], '-', c='gray' if self.symmetric else 'w',
                                lw=2, animated=True)       # plasma boundary: per slice, thick
        self.l_core, = ax_g.plot([], [], '--', c='0.5', lw=.5, animated=True)
        self.l_sol, = ax_g.plot([], [], ':', c='0.5', lw=.5, animated=True)
        ax_g.set_xlabel('R [m]')
        ax_g.set_ylabel('Z [m]')
        ax_g.set_aspect('equal')
        # Size the axes box itself to the vessel's R/Z aspect, instead of leaving
        # a square box padded blank around the (usually taller-than-wide) image.
        ax_g.set_box_aspect((self.extent[3] - self.extent[2]) / (self.extent[1] - self.extent[0]))
        # the colour scale follows the frame, so the bar's tick labels have to be redrawn
        # with it: blitted as a whole axes, not baked into the static background
        self.cbar = fig.colorbar(self.im, ax=ax_g, ticks=self.cbar_ticks,
                                 label='Emissivity [%s/m$^3$]' % self.gunit)
        self.cbar.ax.set_animated(True)
        self._draggable_cbar = DraggableColorbar(self.cbar)   # kept alive: see draggable_colorbar.py
        self._draggable_cbar.connect()
        self.title = ax_g.set_title('', animated=True)
        self._artists += [self.im, self.l_vessel, self.l_bnd, self.l_core, self.l_sol,
                          self.title, self.cbar.ax]

    def _on_draw(self, event=None):
        if event is not None and event.canvas is not self:   # savefig with another backend
            return
        self._background = self.copy_from_bbox(self.figure.bbox)
        self._draw_artists()

    def _draw_artists(self):
        for a in self._artists:
            self.figure.draw_artist(a)

    def _update_colorbar(self, g):
        if self.plot_autoscale:
            vmin, vmax = min(0, float(np.nanmin(g))), float(np.nanmax(g))
        elif self.plot_vmax_cfg is not None:
            vmin, vmax = min(0, float(np.nanmin(g))), self.plot_vmax_cfg
        elif self.vmin0 is not None:
            vmin, vmax = self.vmin0, self.vmax0
        else:
            return  # fixed at the clim set in _build
        if self.symmetric or self.sym_colorbar_cfg:
            vmin, vmax = min(vmin, -vmax), max(-vmin, vmax)
        self.im.set_clim(vmin, vmax)

    def _update_contours(self, frame):
        i = self._contour_index(frame)
        if self.boundary is not None:
            if frame == 0:
                if 'boundary' not in self._mean_contours:
                    boundaries = [np.asarray(b) for b in self.boundary]
                    self._mean_contours['boundary'] = _mean_contour(
                        [b[:, 0] for b in boundaries], [b[:, 1] for b in boundaries])
                self.l_bnd.set_data(*self._mean_contours['boundary'])
            else:
                bnd = np.asarray(self.boundary[i])
                self.l_bnd.set_data(bnd[:, 0], bnd[:, 1])
        if self.mag_field is not None:
            if frame == 0:
                if 'core' not in self._mean_contours:
                    field = np.mean(self.mag_field, axis=-1)
                    self._mean_contours['core'] = _nan_join_columns(field[0], field[1])
                self.l_core.set_data(*self._mean_contours['core'])
            else:
                self.l_core.set_data(*_nan_join_columns(self.mag_field[0, :, :, i],
                                                        self.mag_field[1, :, :, i]))
        if self.mag_out is not None:
            magr_out, magz_out = self.mag_out
            if frame == 0:
                if 'outer' not in self._mean_contours:
                    contours = [_mean_contour([r[j] for r in magr_out], [z[j] for z in magz_out])
                                for j in range(len(magr_out[0]))]
                    self._mean_contours['outer'] = _nan_join_list(
                        [c[0] for c in contours], [c[1] for c in contours])
                self.l_sol.set_data(*self._mean_contours['outer'])
            else:
                self.l_sol.set_data(*_nan_join_list(magr_out[i], magz_out[i]))

    def _update_artists(self, frame):
        """Push slice `frame` into the artists; True when something outside them (an axis
        limit, a colorbar) moved too and the cached background has to be redrawn."""
        t, g, data, retro, _ = self.frame_arrays(frame)
        stale = False
        if self.mode != 'tomogram':
            if self.brightness is not None:
                stale = self.brightness.update(None if frame == 0 else self._contour_index(frame))
            else:
                self.l_data.set_ydata(data)
                self.l_retro.set_ydata(retro)
        if self.mode != 'data':
            self.im.set_data(g)
            clim = self.im.get_clim()
            self._update_colorbar(g)
            if self.im.get_clim() != clim:
                self.cbar.update_normal(self.im)     # new ticks for the new scale
                if self.cbar_ticks is not None:
                    self.cbar.set_ticks(self.cbar_ticks)   # update_normal reinstates the locator
            self._update_contours(frame)
        label = 'mean %.4f-%.4f s' % (self.tvec[0], self.tvec[-1]) if frame == 0 else 't = %.4f s' % t
        if self.mode != 'data':
            self.title.set_text('%s  %s' % (self.tokamak_name, label))
        if self.chi2 is not None:
            chi2n = np.nanmean(self.chi2) if frame == 0 else self.chi2[self._contour_index(frame)]
            txt = r'#%s, %s, $\chi^2$/n=%.3g' % (self.shot, label, chi2n)
            if self.lam is not None:
                lam = np.nanmean(self.lam) if frame == 0 or self.lam.size == 1 \
                    else self.lam[min(self._contour_index(frame), self.lam.size - 1)]
                txt += r', $\lambda$=%.3g' % lam
            if self.mode != 'tomogram':
                self.data_title.set_text(txt)
        return stale

    def show_frame(self, frame):
        """Fast update: new data into the existing artists, then blit."""
        if not self._artists:
            return
        self.frame = int(frame)
        if self._update_artists(self.frame):
            self._background = None     # axis limits or colour scale moved: full redraw
        if self._background is None:
            self.draw()          # triggers _on_draw
            return
        self.restore_region(self._background)
        self._draw_artists()
        self.blit(self.figure.bbox)

    # --------------------------------------------------------------- export
    def _render_static(self, frame):
        """Animated artists are skipped by savefig; render them normally for export."""
        self._update_artists(frame)
        for a in self._artists:
            a.set_animated(False)

    def _restore_animated(self):
        for a in self._artists:
            a.set_animated(True)
        self.draw()
        self.show_frame(self.frame)

    def _set_image_only(self, only):
        """Export the tomogram alone, without the brightness/data panel: rebuild the figure
        in 'tomogram' mode, and back to the view's own mode with `only=False`. A rebuild is
        cheap next to writing the file, and it keeps every axes in a real gridspec slot --
        unlike moving axes around by hand, which the toolbar's subplot tool then undoes."""
        mode = 'tomogram' if only else self._mode
        if mode == self.mode:
            return
        self.mode = mode
        self._build()
        self.show_frame(self.frame)

    def save_figure(self, path, frames=None, image_only=False, extra_figures=(), companion_views=()):
        """Save reconstruction frames and any companion figures to one PDF.

        PDF pages contain each requested reconstruction frame followed by the other plots
        generated for this run. PNG export saves only the current reconstruction frame.
        """
        from pytomo.utils.tqdm import tqdm
        frames = [self.frame] if frames is None else frames
        try:
            if image_only:
                self._set_image_only(True)
            if str(path).lower().endswith('.pdf'):
                from matplotlib.backends.backend_pdf import PdfPages
                with PdfPages(path) as pdf:
                    for f in tqdm(frames, desc='Saving PDF', leave=True):
                        for view in (self, *companion_views):
                            view._render_static(f)
                            pdf.savefig(view.figure)
                    for figure in extra_figures:
                        if figure is not self.figure:
                            pdf.savefig(figure)
            else:
                self._render_static(frames[0])
                self.figure.savefig(path)
        finally:
            if image_only:
                self._set_image_only(False)
            self._restore_animated()
            for view in companion_views:
                view._restore_animated()

    def save_movie(self, path, fps=10, image_only=False):
        """Save all time slices as a movie: mp4 with ffmpeg, gif with pillow.
        `image_only`: export the tomogram alone, without the brightness/data panel.

        :raises RuntimeError: `path` asks for an mp4 but ffmpeg is not installed. Silently
            writing a gif instead, under the .mp4 name the user picked, would leave them
            with a file that is not what they asked for and does not even look broken.
        """
        from matplotlib import animation
        from pytomo.utils.tqdm import tqdm
        if path.endswith('.gif'):
            writer = 'pillow'
        elif animation.writers.is_available('ffmpeg'):
            writer = 'ffmpeg'
        else:
            raise RuntimeError("Can't save an mp4: ffmpeg is not installed "
                                "(conda/mamba install ffmpeg, or pick a .gif path instead)")
        frames = range(1, self.n_frames)
        try:
            if image_only:
                self._set_image_only(True)
            self._render_static(1)
            # save_count makes FuncAnimation's own frame count explicit, since the tqdm-wrapped
            # generator below has no len(); tqdm then reports progress as anim.save() consumes it
            anim = animation.FuncAnimation(self.figure, lambda f: self._update_artists(f) or self._artists,
                                           frames=tqdm(frames, desc='Saving movie', leave=True),
                                           save_count=len(frames), blit=False)
            anim.save(path, writer=writer, fps=fps)
        finally:
            if image_only:
                self._set_image_only(False)
            self._restore_animated()
        return path


def save_results(path, results, tokamak):
    """Export the reconstruction as .npz: emissivity stored as float16 with a
    per-slice scale (same layout as the `Emissivity_*.npz` files of make_graphs)."""
    nx, ny = tokamak.nx, tokamak.ny
    gres = np.asarray(results['g'], dtype=np.float64).T.reshape(ny, nx, -1, order='F')
    norm = np.maximum(np.abs(gres).max((0, 1)), 1e-30) / 65504.   # float16 max
    np.savez_compressed(path, gres=(gres / norm).astype(np.float16), gres_norm=norm,
                        tvec=results['tvec'],
                        rvec=tokamak.xgrid + tokamak.dx / 2, zvec=tokamak.ygrid + tokamak.dy / 2,
                        data=results['data'], error=results['error'], retro=results['retro'],
                        chi2=results['chi2'], lam0=results['lam0'])
    return path
