"""Embedded Matplotlib views for the GUI.

ReconstructionView draws the measured / retrofitted brightness and the
emissivity for one time slice. Changing the slice only updates the artists'
data and blits them onto a cached background, so scrolling through hundreds of
frames stays interactive. The same figure is used for the PDF and movie export.
"""
import numpy as np
from matplotlib.figure import Figure

from .qt import QLabel, QSizePolicy, Qt, QVBoxLayout, QWidget   # sets QT_API for matplotlib
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT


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
        elif layout and not any(hasattr(ax, '_colorbar') for ax in fig.axes):
            # constrained layout cannot be switched on after a colorbar was attached
            fig.set_layout_engine('constrained')
        self.figure = fig
        self.canvas = FigureCanvas(fig)
        self.canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.canvas.setMinimumSize(150, 120)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.layout_.addWidget(self.toolbar)
        self.layout_.addWidget(self.canvas)
        self.canvas.draw_idle()


    def draw_with(self, plot):
        """Clear the panel's own figure and redraw it with plot(fig) (e.g. a slider moved)."""
        if self.placeholder:
            self.set_figure(Figure(), layout=False)    # the plot functions place their axes
        self.figure.clear()
        plot(self.figure)
        self.canvas.draw_idle()


class ReconstructionView(FigureCanvas):
    """Brightness (left) and emissivity (right) of one reconstructed time slice.

    Frame 0 is the time average, frame i > 0 is time slice i-1 (the convention
    of the original PNG previews and of the GUI slider).
    """

    def __init__(self, parent=None, cmap='inferno'):
        self.figure = Figure(figsize=(9, 4.5), layout='constrained')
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
        colour scale symmetric around zero (fluctuations, SVD tab)."""
        self.symmetric = symmetric
        nx, ny = tokamak.nx, tokamak.ny
        self.tvec = np.asarray(results['tvec'])
        g = np.asarray(results['g'], dtype=np.float32)          # (nt, nx*ny)
        self.G = g.reshape(-1, ny, nx, order='F')                 # (nt, ny, nx)
        self.data = np.asarray(results['data'], dtype=np.float32)    # (nt, nch)
        self.retro = np.asarray(results['retro'], dtype=np.float32)
        self.error = np.asarray(results['error'], dtype=np.float32)
        self.extent = [tokamak.xmin, tokamak.xmax, tokamak.ymin, tokamak.ymax]
        self.boundary = np.asarray(tokamak.get_boundary(100))
        self.tokamak_name = tokamak.name
        self._build()
        self.show_frame(0)

    def frame_arrays(self, frame):
        """(time, G, data, retro, error) for a slider frame."""
        if frame == 0:
            return (self.tvec.mean(), self.G.mean(0), np.nanmean(self.data, 0),
                    self.retro.mean(0), np.nanmean(self.error, 0))
        i = min(frame, len(self.tvec)) - 1
        return self.tvec[i], self.G[i], self.data[i], self.retro[i], self.error[i]

    @property
    def n_frames(self):
        return len(self.tvec) + 1

    # -------------------------------------------------------------- drawing
    def _build(self):
        fig = self.figure
        fig.clear()
        ax_b, ax_g = fig.subplots(1, 2, width_ratios=[1.3, 1])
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

        vmax = max(float(np.nanmax(np.abs(self.G) if self.symmetric else self.G)), 1e-12)
        vmin = -vmax if self.symmetric else min(0, float(np.nanmin(self.G)))
        self.im = ax_g.imshow(self.G[0], origin='lower', extent=self.extent, cmap=self.cmap,
                              vmin=vmin, vmax=vmax,
                              interpolation='bilinear', animated=True)
        # animated artists are blitted over the static ones, so the outline must be one of them
        self.l_bnd, = ax_g.plot(*self.boundary.T, 'k-' if self.symmetric else 'w-', lw=1, animated=True)
        ax_g.set_xlabel('R [m]')
        ax_g.set_ylabel('Z [m]')
        ax_g.set_aspect('equal')
        fig.colorbar(self.im, ax=ax_g, label='emissivity')
        self.title = ax_g.set_title('', animated=True)

        self._artists = [self.l_data, self.l_retro, self.im, self.l_bnd, self.title]
        self._background = None
        self.draw()

    def _on_draw(self, event=None):
        if event is not None and event.canvas is not self:   # savefig with another backend
            return
        self._background = self.copy_from_bbox(self.figure.bbox)
        self._draw_artists()

    def _draw_artists(self):
        for a in self._artists:
            self.figure.draw_artist(a)

    def _update_artists(self, frame):
        t, g, data, retro, _ = self.frame_arrays(frame)
        self.l_data.set_ydata(data)
        self.l_retro.set_ydata(retro)
        self.im.set_data(g)
        label = 'mean %.4f-%.4f s' % (self.tvec[0], self.tvec[-1]) if frame == 0 else 't = %.4f s' % t
        self.title.set_text('%s  %s' % (self.tokamak_name, label))

    def show_frame(self, frame):
        """Fast update: new data into the existing artists, then blit."""
        if not self._artists:
            return
        self.frame = int(frame)
        self._update_artists(self.frame)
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

    def save_figure(self, path, frames=None):
        """Save the current frame (or `frames`) as a PDF/PNG; multi-page for PDFs."""
        frames = [self.frame] if frames is None else frames
        try:
            if str(path).lower().endswith('.pdf') and len(frames) > 1:
                from matplotlib.backends.backend_pdf import PdfPages
                with PdfPages(path) as pdf:
                    for f in frames:
                        self._render_static(f)
                        pdf.savefig(self.figure)
            else:
                self._render_static(frames[0])
                self.figure.savefig(path)
        finally:
            self._restore_animated()

    def save_movie(self, path, fps=10):
        """Save all time slices as a movie: mp4 with ffmpeg, otherwise an animated gif."""
        from matplotlib import animation
        writer = 'ffmpeg' if animation.writers.is_available('ffmpeg') and not path.endswith('.gif') else 'pillow'
        if writer == 'pillow' and not path.endswith('.gif'):
            path = path.rsplit('.', 1)[0] + '.gif'
        frames = range(1, self.n_frames)
        try:
            self._render_static(1)
            anim = animation.FuncAnimation(self.figure, lambda f: self._update_artists(f) or self._artists,
                                           frames=frames, blit=False)
            anim.save(path, writer=writer, fps=fps)
        finally:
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
