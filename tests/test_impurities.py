"""Impurity analysis (analysis/imp_analysis.py) on the true emissivity of the synthetic
D3D shot with model radiation profiles BR = 0.4 eps and W = 0.3 eps (W for c_W = 1e-4):
c_W must be (1 - 0.4) / 0.3 = 2 (x 1e-4) and Zeff = 1 / 0.4 = 2.5."""
import os

import numpy as np
import pytest
from matplotlib.figure import Figure

import fake_mds
from conftest import default_inputs, phantom_on_grid
from pytomo.analysis.imp_analysis import (imp_analysis, impurity_analysis, impurity_overview,
                                          impurity_slice)


@pytest.fixture
def case(d3d_server, d3d_sxr):
    _, eq = d3d_server
    _, tok = d3d_sxr
    tvec = np.linspace(2.0, 2.05, 12)
    rho, magx, magy = tok.mag_equilibrium(tvec, return_mean=False)     # (n_theta, n_rho, nt)
    psin = eq.psin(magx[0], magy[0])                                    # (n_rho, nt) per surface
    fsa = (fake_mds.PROFILES['peaked'](psin) * fake_mds.time_trace(tvec)[None]).T
    results = dict(tvec=tvec, g=phantom_on_grid(tok, eq, tvec).T, fsa_emiss=fsa,
                   magx=magx.T, magy=magy.T)
    model = os.path.join(tok.geometry_path, 'Bremsstrahlung_%d.npz' % tok.shot)
    np.savez(model, tvec=tvec, rho=np.linspace(0, 1, fsa.shape[1]),
             BR=0.4 * fsa, BR_low=0.35 * fsa, BR_high=0.45 * fsa, W=0.3 * fsa)
    yield tok, results
    os.remove(model)


def test_concentration_and_zeff(case):
    tok, results = case
    s = impurity_analysis(results, tok, default_inputs())
    core = (s['rho'] > 0.05) & (s['rho'] < 0.85)
    np.testing.assert_allclose(s['cw'][:, core], 2, rtol=0.02)
    np.testing.assert_allclose(s['Zeff'][:, core], 2.5, rtol=0.05)   # HFS emissivity from the grid
    assert np.all(s['cw_low'][:, core] < 2) and np.all(s['cw_high'][:, core] > 2)


def test_no_models_no_analysis(d3d_server, d3d_sxr, tmp_path, monkeypatch):
    _, tok = d3d_sxr
    monkeypatch.chdir(tmp_path)
    assert impurity_analysis({'tvec': np.r_[2.]}, tok, default_inputs()) is None


def test_plots_and_outputs(case):
    """The profiles are always saved; the figures are built only for an export, since the
    GUI draws its own from the returned state."""
    tok, results = case
    inputs = default_inputs(plot_all=True)
    s = imp_analysis(dict(inputs=inputs, tokamak=tok, progress=None, results=results))
    fig = Figure()
    impurity_slice(s, fig, 3)
    assert len(fig.axes) == 3 and 'time %.3fs' % s['tvec'][3] in fig.axes[1].texts[0].get_text()
    fig = Figure()
    impurity_overview(s, fig)
    assert len(fig.axes) == 6
    assert os.path.exists(os.path.join(tok.tmp_folder, 'imp_analysis_%d.npz' % tok.shot))
    for f in ('imp_plot_0011.png', 'impurities_2D_%d.png' % tok.shot):
        assert not os.path.exists(os.path.join(tok.tmp_folder, f)), f

    inputs = default_inputs(plot_all=True, enable_output=True, output_type='png')
    imp_analysis(dict(inputs=inputs, tokamak=tok, progress=None, results=results))
    out = inputs['output_path']
    for f in ('impurities_0011_%d.png' % tok.shot, 'impurities_2D_%d.png' % tok.shot):
        assert os.path.exists(os.path.join(out, f)), f


def test_exported_slices_differ(case):
    """Every exported slice is its own figure: ImpurityPlot is reused across them, so a
    stale artist would silently export the same profile n times."""
    tok, results = case
    inputs = default_inputs(plot_all=True, enable_output=True, output_type='png')
    imp_analysis(dict(inputs=inputs, tokamak=tok, progress=None, results=results))
    out = inputs['output_path']
    sizes = {os.path.getsize(os.path.join(out, 'impurities_%.4d_%d.png' % (it, tok.shot)))
             for it in range(len(results['tvec']))}
    assert len(sizes) > 1


_D3D_GEOMETRY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             'pytomo', 'machines', 'DIIID', 'SXR', '')


@pytest.mark.skipif(
    not os.path.exists(os.path.join(_D3D_GEOMETRY, 'radiation', 'Bremsstrahlung_174079.npz')),
    reason='device data is no longer in version control (commit d8e6886); keep a local copy '
           'in machines/DIIID/SXR/radiation/ to run this')
def test_shipped_example_model_loads():
    """The DIII-D example (radiation folder of the geometry, stored as (rho, time))."""
    from types import SimpleNamespace
    from pytomo.analysis.imp_analysis import load_radiation_models
    m = load_radiation_models(SimpleNamespace(geometry_path=_D3D_GEOMETRY, shot=174079))
    nt = len(m['tvec'])
    assert m['BR'].shape == (nt, 101) and m['W_high'].shape == (nt, 101)
    assert m['rho'].shape == (nt, 101)
    ok = np.isfinite(m['BR_low']) & np.isfinite(m['BR'])           # slices without profiles: NaN
    assert ok.sum() > 1000 and np.all(m['BR_low'][ok] <= m['BR'][ok]) and m['BR'][ok].max() > 0
