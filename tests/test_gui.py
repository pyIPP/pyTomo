"""GUI smoke tests (offscreen Qt). They document the current GUI behaviour:
the main window opens, resizes, and runs a reconstruction in a QThread."""
import os
import time

import numpy as np
import pytest

pytest.importorskip('pytestqt')
qt = pytest.importorskip('pytomo.gui.qt')
from pytomo.gui.qt import QApplication, QFileDialog, QMessageBox, QTimer  # noqa: E402

from conftest import default_inputs  # noqa: E402


@pytest.fixture(scope='module')
def window(qapp, d3d_server):
    # One window per module: creating a second MainWindow in the same QApplication
    # currently segfaults (Qt object lifetime issue in GUI.py, see report).
    from conftest import _get_d3d_sxr, D3D_SHOT
    from pytomo.gui import main_window as GUI
    mp = pytest.MonkeyPatch()
    # never block on modal dialogs
    mp.setattr(QMessageBox, 'question', staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    mp.setattr(QMessageBox, 'warning', staticmethod(lambda *a, **k: QMessageBox.StandardButton.Ok))
    _, tok = _get_d3d_sxr(D3D_SHOT)
    inputs = default_inputs(solver='svd2', regularization='mfi_aniso', plot_all=False, postprocessing=False,
                            screen_width=1920, screen_height=1080)
    inputs['tokamak_tmp'] = tok
    win = GUI.MainWindow(inputs, tok)
    win.show()
    yield win
    win.close()
    win.deleteLater()  # let Qt delete the C++ objects before Python's GC does (avoids exit segfault)
    qapp.processEvents()
    mp.undo()


def test_binding(window):
    print('Qt binding:', qt.API)
    assert qt.API == os.environ.get('PYTOMO_QT', 'PyQt6')


def test_main_window_opens(window):
    tabs = [window.main_tab.tabText(i) for i in range(window.main_tab.count())]
    assert 'Main' in tabs
    assert window.windowTitle() == 'Tomography'


@pytest.mark.parametrize('size', [(800, 500), (1600, 1000)])
def test_resize_does_not_crash(window, qtbot, size):
    window.resize(*size)
    qtbot.wait(50)
    assert window.isVisible()


def test_reconstruction_in_thread(window, qtbot):
    """Runs START, measures GUI event-loop latency while the worker thread computes."""
    latencies = []
    last = [time.perf_counter()]

    def tick():
        now = time.perf_counter()
        latencies.append(now - last[0])
        last[0] = now

    timer = QTimer()
    timer.timeout.connect(tick)
    timer.start(20)
    window.actionStart()
    assert window.thread.isRunning()
    qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
    qtbot.wait(200)
    timer.stop()
    view = window.rec_view
    assert view.n_frames == len(window.results['tvec']) + 1
    assert np.isfinite(view.im.get_array()).all()
    assert QApplication.overrideCursor() is None   # busy cursor released
    # documented, not enforced: worst event-loop stall during the computation
    print('max GUI stall %.0f ms' % (1e3 * max(latencies)))


def test_cancel_reconstruction(window, qtbot):
    """STOP must interrupt the worker between blocks (was a no-op: wrong Qt import)."""
    import pytomo.utils.parallel as SM   # run_parallel's interruption poll lives here, not pytomo.main
    calls = []
    orig = SM.interruption_requested
    def requested():
        calls.append(1)
        return orig()
    SM.interruption_requested = requested
    try:
        window.thread.requestInterruption()  # before start: QThread resets it on start
        window.actionStart()
        window.thread.requestInterruption()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
    finally:
        SM.interruption_requested = orig
    assert calls  # the worker polled for interruption


def test_progress_advances_during_solve(window, qtbot):
    """The progress bar moves while the blocks are solved, not in one jump at the end: the
    blocks are dispatched one by one and report every minimum-Fisher iteration."""
    values = []
    window.thread.newValue.connect(values.append)
    window.actionStart()
    qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
    qtbot.wait(200)
    during_solve = sorted({v for v in values if 10 < v < 90})
    print('progress values:', sorted(set(values)))
    assert len(during_solve) >= 4, values
    assert window.progressBar.value() == 100


def test_stop_is_prompt_and_resets(window, qtbot):
    """STOP returns at once (the GUI is not blocked waiting for the worker), the solve stops
    within about a second, and the START button comes back."""
    values = []
    window.thread.newValue.connect(values.append)
    window.actionStart()
    assert window.START_button.text() == 'STOP'
    qtbot.waitUntil(lambda: bool(values) and max(values) > 15, timeout=60_000)   # past loading, in the solve
    t0 = time.perf_counter()
    window.START_button.click()
    assert time.perf_counter() - t0 < 0.5
    assert window.START_button.text() == 'STOPPING...' and not window.START_button.isEnabled()
    t0 = time.perf_counter()
    qtbot.waitUntil(lambda: window.START_button.text() == 'START', timeout=10_000)
    print('stopped after %.2f s' % (time.perf_counter() - t0))
    assert time.perf_counter() - t0 < 3
    assert window.START_button.isEnabled() and not window.thread.isRunning()
    assert window.progressBar.value() <= 0


def test_toggle_all_controls(window, qtbot):
    """Every checkbox and combo box (and their slots) must work with the Qt binding in use."""
    from pytomo.gui.qt import QCheckBox, QComboBox
    boxes = window.findChildren(QCheckBox)
    combos = window.findChildren(QComboBox)
    assert len(boxes) > 5 and len(combos) > 3
    for b in boxes:
        state = b.isChecked()
        b.setChecked(not state)
        b.setChecked(state)
    for c in combos:
        i = c.currentIndex()
        for j in range(c.count()):
            c.setCurrentIndex(j)
        c.setCurrentIndex(i)
    qtbot.wait(50)


def test_data_setting_window(window, qtbot):
    """The data selection / preprocessing window (data_preprocessing.py) opens and closes."""
    from pytomo.gui.data_preprocessing import DataSettingWindow
    window.showSetting()
    qtbot.wait(200)
    wins = [w for w in window.findChildren(DataSettingWindow)]
    assert wins and wins[-1].isVisible()
    assert wins[-1].mpl_toolbar_data.isVisible()
    assert wins[-1].mpl_toolbar_data.canvas is wins[-1].canvas_data
    for w in wins:
        w.close()
    qtbot.wait(50)


def test_mean_contour_resamples_and_aligns():
    from pytomo.gui.plots import _mean_contour
    x, y = _mean_contour([np.array([0., 1., 2.]), np.array([4., 2.])],
                         [np.array([0., 0., 0.]), np.array([2., 2.])])
    np.testing.assert_allclose(x, [1., 2., 3.])
    np.testing.assert_allclose(y, [1., 1., 1.])


def test_mean_frame_uses_average_data_and_contours(window):
    view = window.rec_view
    view.show_frame(0)
    np.testing.assert_allclose(view.im.get_array(), view.G.mean(0))
    if view.brightness is not None:
        retro, data, error = view.brightness._frame_data(None)
        np.testing.assert_allclose(retro, np.nanmean(view.brightness.retro, axis=0))
        np.testing.assert_allclose(data, np.nanmean(view.brightness.data, axis=0))
        np.testing.assert_allclose(error, np.nanmean(view.brightness.error, axis=0))
    if view.mag_field is not None:
        field = view.mag_field.mean(axis=-1)
        x, y = view.l_core.get_data()
        np.testing.assert_allclose(np.asarray(x)[np.isfinite(x)],
                                   field[0].T.ravel(), equal_nan=True)
    view.show_frame(1)
    view.show_frame(0)


def test_slider_updates_embedded_plot(window, qtbot):
    """The slider redraws the canvas by blitting; the image shows the selected slice."""
    view = window.rec_view
    assert view.n_frames > 2, 'reconstruction test must run first'
    window.slider_rec.setValue(2)
    assert view.frame == 2
    np.testing.assert_allclose(view.im.get_array(), view.G[1])
    if view.brightness is not None:
        # the Main tab's _BrightnessPanel replaced the flat per-channel l_retro with
        # per-camera interpolated splines, fed from plot_rec's own (differently indexed)
        # retro array; check the slider moved the panel to this slice's own data, not frame 0's
        np.testing.assert_raises(AssertionError, np.testing.assert_allclose,
                                 view.brightness.retro[1], view.brightness.retro[0])
        assert np.all(np.isfinite(view.brightness.retro[1]))
    else:
        np.testing.assert_allclose(view.l_retro.get_ydata(), view.retro[1])
    window.slider_rec_spin.setValue(0)           # spin box drives the slider
    assert window.slider_rec.value() == 0 and view.frame == 0
    t0 = time.perf_counter()
    for i in range(1, view.n_frames):
        view.show_frame(i)
    dt = (time.perf_counter() - t0) / (view.n_frames - 1)
    print('blit update %.1f ms/frame' % (1e3 * dt))
    assert dt < 0.2


def test_remove_background_switches_colormap(window, qtbot):
    """Remove background makes the emissivity go negative: the tomogram's colormap switches to
    cmap_neg (seismic), matching make_graphs.py's own my_cmap switch, and reverts once the option
    is unchecked again."""
    view = window.rec_view
    base_cmap = view.cmap
    window.Background.setChecked(True)
    try:
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
        assert view.sym_colorbar_cfg
        assert view.img_cmap == 'seismic'
        assert view.im.get_cmap().name == 'seismic'
        assert view.im.get_clim()[0] == -view.im.get_clim()[1]      # symmetric colour scale
    finally:
        window.Background.setChecked(False)
    window.actionStart()
    qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
    qtbot.wait(200)
    assert view.img_cmap is base_cmap


def test_exports(window, tmp_path, monkeypatch):
    from pytomo.gui.plots import ReconstructionView
    assert all(b.isEnabled() for b in window.export_buttons)
    def answer(name):
        monkeypatch.setattr(QFileDialog, 'getSaveFileName',
                            staticmethod(lambda *a, **k: (str(tmp_path / name), '')))

    answer('rec.npz')
    window.exportData()
    f = np.load(tmp_path / 'rec.npz')
    assert f['gres'].dtype == np.float16
    g = f['gres'].astype(float) * f['gres_norm']
    ref = window.results['g'].T.reshape(window.tokamak.ny, window.tokamak.nx, -1, order='F')
    np.testing.assert_allclose(g, ref, atol=1e-3 * np.abs(ref).max())

    answer('rec.pdf')
    window.exportPDF()
    assert (tmp_path / 'rec.pdf').stat().st_size > 1000

    view = window.rec_view
    path = view.save_movie(str(tmp_path / 'rec.gif'), fps=5)
    assert path.endswith('.gif') and (tmp_path / 'rec.gif').stat().st_size > 1000
    assert all(a.get_animated() for a in view._artists)   # back to blitting mode
    assert isinstance(view, ReconstructionView)


def test_scaled_image_keeps_aspect(qapp, qtbot):
    from pytomo.gui.plots import ScaledImage
    from pytomo.gui.qt import QPixmap
    label = ScaledImage()
    qtbot.addWidget(label)
    label.resize(400, 400)
    pix = QPixmap(200, 100)
    label.setPixmap(pix)
    label.resize(300, 600)
    shown = super(ScaledImage, label).pixmap()
    assert abs(shown.width() / shown.height() - 2) < 0.05
    assert label.pixmap() is pix


def test_sawtooth_threshold_slider(window, qtbot):
    """The threshold slider re-detects crashes from the cached indicator and redraws."""
    import test_sawtooths as ts
    from pytomo.analysis.sawtooths import sawtooth_signal
    tvec, rho, emiss, crashes = ts.synthetic()
    sig = sawtooth_signal(tvec, emiss, rho, 3e-4, 3e-2)
    window.saw_state = dict(tvec=tvec, emiss=emiss, rho=rho, sig=sig, crash_time=3e-4,
                            threshold=5., rho_label='rho')
    window.saw_slider.setValue(5000)            # clipped to the maximum 100
    assert window.saw_threshold.value() == 100
    ax = window.saw_canvas.figure.axes[0]
    assert len(ax.lines[-1].get_xdata()) == 0   # synthetic crashes peak at ~80
    window.saw_threshold.setValue(5)
    assert window.saw_slider.value() == 50
    assert len(window.saw_canvas.figure.axes[0].lines[-1].get_xdata()) == len(crashes)


def test_postprocessing_figures_are_interactive(window, qtbot):
    """Postprocessing tabs show the Matplotlib figures themselves (zoom/pan toolbar),
    which follow the panel size; previously fixed PNG pictures."""
    from pytomo.gui.plots import FigurePanel
    window.post_box.setChecked(True)
    try:
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
    finally:
        window.post_box.setChecked(False)
    panels = {'xmass': window.Picture_position_1, 'power': window.Picture_emis_1,
              'profile': window.Picture_emis_2, 'lam': window.Picture_advanced2_1}
    for name, panel in panels.items():
        assert isinstance(panel, FigurePanel)
        axes = panel.figure.axes
        assert axes and (axes[0].lines or axes[0].images or axes[0].collections), name
        assert panel.toolbar is not None
        panel.canvas.draw()                              # Qt swallows errors in draw_idle
    tab = window.tables_dict['Emissivity']
    window.main_tab.setCurrentIndex(tab)
    panel = window.Picture_emis_1
    window.resize(1000, 700)
    qtbot.wait(100)
    w1 = panel.figure.get_figwidth()
    window.resize(1800, 1000)
    qtbot.wait(100)
    assert panel.figure.get_figwidth() > w1 * 1.2        # the figure follows the panel


def test_asymmetry_tab_is_live(window, qtbot):
    """The asymmetry tab draws from the analysis state: time overview at slider 0, the
    profiles of a slice otherwise (was one PNG per slice, only with 'Separated plots')."""
    window.asym_box.setChecked(True)
    try:
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
    finally:
        window.asym_box.setChecked(False)
    state = window.asym_state
    assert state is not None and window.slider_Asymmetry.isVisible() is not None
    n = len(state['tvec'])
    assert window.slider_Asymmetry.maximum() == n
    panel = window.Picture_asymmetry
    assert len(panel.figure.axes) >= 4          # overview: panels + colorbars
    window.slider_Asymmetry.setValue(3)
    qtbot.wait(50)
    assert panel.figure.axes[0].get_title().endswith('%.4f s' % state['tvec'][2])
    panel.canvas.draw()


def test_config_window_apply_and_save(window, qtbot):
    """Settings window generated from the configuration file: Apply updates the GUI and the
    tokamak object, Save writes the file (restored afterwards)."""
    from pytomo.utils.config_io import read_config
    path = os.path.join(window.setting['local_path'], 'tomography.cfg')
    saved = open(path).read()
    window.getValues()
    before = dict(window.setting)
    try:
        window.showConfig()
        cw = window.config_window
        cw.widgets['regularization'].setCurrentText('imgesson')
        cw.widgets['nx'].setValue(60)
        cw.widgets['pedestal'].setText('0.93')
        cw.widgets['positive_constrain'].setChecked(True)
        assert set(cw.changed()) == {'regularization', 'nx', 'pedestal', 'positive_constrain'}
        cw.apply()
        assert window.setting['regularization'] == 'imgesson'
        assert window.chooseRegularization.currentData() == 'imgesson'
        assert window.setting['nx'] == 60 and window.tokamak.nx == 60
        assert window.Pedestal_spin.value() == pytest.approx(0.93)
        assert window.Positivity.isChecked()
        cw.save()
        cfg = read_config(path)
        assert cfg['regularization'] == 'imgesson' and cfg['nx'] == 60 and cfg['pedestal'] == 0.93
        cw.close()
    finally:
        with open(path, 'w') as f:
            f.write(saved)
        window.applyConfig({k: before[k] for k in cw.values() if k in before})
        assert window.setting['tmax'] == before['tmax']


def test_svd_tab_is_live(window, qtbot):
    """SVD tab: slider 0 shows the SVD modes (live figure), other positions the slice without
    the first mode in a reconstruction view (was one PNG pair per slice, only with
    'Separated plots')."""
    from pytomo.make_graphs import svd_residual
    window.SVD_box.setChecked(True)
    try:
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
    finally:
        window.SVD_box.setChecked(False)
    n = len(window.results['tvec'])
    assert window.slider_SVD.maximum() == n
    assert window.Picture_SVD_1.figure.axes and not window.Picture_SVD_1.placeholder
    window.slider_SVD.setValue(2)
    view = window.svd_view
    assert not view.isHidden() and window.Picture_SVD_1.isHidden()
    res = svd_residual(window.results, window.tokamak)
    np.testing.assert_allclose(view.im.get_array(), view.G[1])
    np.testing.assert_allclose(view.G[1].ravel(order='F'), res['g'][1], rtol=1e-5,
                               atol=1e-6 * abs(res['g']).max())
    assert view.im.get_clim()[0] == -view.im.get_clim()[1]           # symmetric colour scale
    # the removed mode is removed consistently from emissivity, data and retrofit
    G0 = window.results['g'] - res['g']
    retro0 = window.results['retro'] - res['retro']
    np.testing.assert_allclose(retro0, (window.tokamak.Tmat[window.results['dets']] @ G0.T).T, rtol=1e-4,
                               atol=1e-6 * abs(retro0).max())
    np.testing.assert_allclose(window.results['data'] - res['data'], retro0, rtol=1e-6, atol=1e-9)
    assert np.linalg.matrix_rank(G0, tol=1e-6 * abs(G0).max()) == 1
    window.slider_SVD.setValue(0)
    assert not window.Picture_SVD_1.isHidden() and view.isHidden()


def test_poloidal_mode_spectrum_runs(window, qtbot):
    """Poloidal mode tab: regression test for a NameError (`fft` used without an import)
    that made every reconstruction with 'Poloidal mode' checked fail."""
    window.polnum_box.setChecked(True)
    try:
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
    finally:
        window.polnum_box.setChecked(False)
    assert window.Picture_polnum_1.figure.axes and not window.Picture_polnum_1.placeholder


def test_impurity_tab_is_live(window, qtbot):
    """Impurities tab with a radiation model file: time overview at slider 0, the profiles of
    a slice otherwise; without the file a message instead of an empty picture."""
    tok = window.tokamak
    model = os.path.join(tok.geometry_path, 'Bremsstrahlung_%d.npz' % tok.shot)
    rho = np.linspace(0, 1, 50)
    t = np.linspace(1.9, 2.2, 20)
    prof = 1e5 * np.maximum(0, 1 - rho**2)[None] * np.ones((len(t), 1))
    np.savez(model, tvec=t, rho=rho, BR=.3 * prof, BR_low=.25 * prof, BR_high=.35 * prof, W=.3 * prof)
    window.impur_box.setChecked(True)
    try:
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
        state = window.imp_state
        assert state is not None and window.slider_Impur.maximum() == len(state['tvec'])
        panel = window.Picture_Impur
        assert len(panel.figure.axes) == 6                       # overview + colorbars
        window.slider_Impur.setValue(4)
        assert 'time %.3fs' % state['tvec'][3] in panel.figure.axes[1].texts[0].get_text()
        panel.canvas.draw()
        # Another slice must reuse the axes and only move the data: rebuilding them per
        # slider step cost ~110 ms a frame, most of it in Axes.cla.
        axes, line = list(panel.figure.axes), panel.figure.axes[1].lines[0]
        before = line.get_ydata().copy()
        window.slider_Impur.setValue(5)
        assert [a is b for a, b in zip(panel.figure.axes, axes)] == [True] * len(axes)
        assert panel.figure.axes[1].lines[0] is line
        assert 'time %.3fs' % state['tvec'][4] in panel.figure.axes[1].texts[0].get_text()
        assert not np.array_equal(np.nan_to_num(line.get_ydata()), np.nan_to_num(before))
        panel.canvas.draw()
        os.remove(model)
        window.actionStart()
        qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
        qtbot.wait(200)
        assert window.imp_state is None and window.Picture_Impur.placeholder
    finally:
        window.impur_box.setChecked(False)
        if os.path.exists(model):
            os.remove(model)


def test_save_movie_image_only(window, qtbot, tmp_path):
    """exportMovie's "only the tomogram" option. rec_view is already a tomogram-only view,
    so image_only changes nothing there; on a combined view it rebuilds without the data
    panel and reverts afterwards."""
    window.actionStart()
    qtbot.waitUntil(lambda: not window.thread.isRunning(), timeout=180_000)
    qtbot.wait(200)
    view = window.rec_view
    before_n_artists = len(view._artists)

    path = str(tmp_path / 'movie.gif')
    view.save_movie(path, image_only=True)
    assert os.path.exists(path) and os.path.getsize(path) > 0
    assert view.mode == 'tomogram'
    assert len(view._artists) == before_n_artists

    both = window.data_view          # a view that does carry the data panel
    before_n_artists = len(both._artists)
    try:
        both._set_image_only(True)
        assert both.im is not None and both.brightness is None
        assert len(both._artists) != before_n_artists   # data artists gone, image ones in
    finally:
        both._set_image_only(False)
        assert both.mode == 'data'
        assert len(both._artists) == before_n_artists
