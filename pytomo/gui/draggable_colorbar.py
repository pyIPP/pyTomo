"""A colorbar whose scale can be dragged with the mouse, for interactive GUI figures.

Adapted from the SPRED diagnostic's draggableColorbar.py: left-drag on the colorbar moves
its upper limit, right-drag moves its lower limit, scrolling cycles through colormaps.
"""
import matplotlib.pyplot as plt


class DraggableColorbar:
    """Binds a `Colorbar` to its mouse/scroll events so its limits and colormap can be
    adjusted interactively. Call `connect()` once the colorbar's figure has a live Qt canvas.
    """

    def __init__(self, cbar):
        self.cbar = cbar
        self.mappable = cbar.mappable
        self.press = None
        self.cycle = sorted(plt.colormaps())
        self.index = self.cycle.index(cbar.cmap.name) if cbar.cmap.name in self.cycle else 0
        self._cids = []

    def connect(self):
        """Connect to the press/release/motion/scroll events of the colorbar's canvas."""
        canvas = self.cbar.ax.figure.canvas
        self._cids = [
            canvas.mpl_connect('button_press_event', self.on_press),
            canvas.mpl_connect('button_release_event', self.on_release),
            canvas.mpl_connect('motion_notify_event', self.on_motion),
            canvas.mpl_connect('scroll_event', self.on_scroll),
        ]

    def disconnect(self):
        canvas = self.cbar.ax.figure.canvas
        for cid in self._cids:
            canvas.mpl_disconnect(cid)
        self._cids = []

    def on_press(self, event):
        if event.inaxes != self.cbar.ax:
            return
        self.press = event.ydata, event.button

    def on_scroll(self, event):
        """Scroll over the colorbar cycles through colormaps."""
        if event.inaxes != self.cbar.ax:
            return
        self.index = (self.index + (1 if event.button == 'up' else -1)) % len(self.cycle)
        cmap = self.cycle[self.index]
        self.mappable.set_cmap(cmap)
        self.cbar.ax.set_title(cmap, fontsize='small')
        self.cbar.ax.figure.canvas.draw_idle()

    def on_motion(self, event):
        if self.press is None or event.inaxes != self.cbar.ax:
            return
        yprev, button = self.press
        ylim = self.cbar.ax.get_ylim()
        dy = (event.ydata - yprev) / (ylim[1] - ylim[0])
        self.press = event.ydata, button

        scale = self.cbar.norm.vmax - self.cbar.norm.vmin
        if button == 1:
            self.cbar.norm.vmax -= scale * dy
        elif button == 3:
            self.cbar.norm.vmin -= scale * dy

        self.mappable.set_norm(self.cbar.norm)
        self.cbar.ax.figure.canvas.draw_idle()

    def on_release(self, event):
        self.press = None
        self.mappable.set_norm(self.cbar.norm)
        self.cbar.ax.figure.canvas.draw_idle()
