"""Poloidal asymmetry analysis (analysis/asymmetries.py) on a synthetic emissivity with a
known in/out and up/down asymmetry: eps(rho) (1 + a cos(theta)) (1 + b sin(theta)),
theta the poloidal angle around the magnetic axis."""
import numpy as np
import pytest
from matplotlib.figure import Figure

from conftest import default_inputs, phantom_on_grid
from pytomo.analysis.asymmetries import asymmetry_analysis, asymmetry_overview, asymmetry_slice


def asymmetric_results(tok, eq, a, b, nt=4):
    tvec = np.linspace(2.0, 2.03, nt)
    E = phantom_on_grid(tok, eq, tvec, 'peaked')                  # (npix, nt), Fortran order
    R, Z = np.meshgrid(tok.xgrid + tok.dx / 2, tok.ygrid + tok.dy / 2)
    R0, Z0 = eq.magnetic_axis
    theta = np.arctan2(Z - Z0, R - R0).ravel(order='F')
    E = E * ((1 + a * np.cos(theta)) * (1 + b * np.sin(theta)))[:, None]
    return dict(tvec=tvec, g=E.T)


@pytest.fixture
def state(d3d_server, d3d_sxr):
    _, eq = d3d_server
    _, tok = d3d_sxr
    inputs = default_inputs(plot_up_down_asym=True, rem_back=False)
    return asymmetry_analysis(asymmetric_results(tok, eq, 0.2, -0.1), tok, inputs)


def test_known_asymmetry(d3d_server, d3d_sxr, state):
    rho = state['rho_pol']
    mid = (rho > 0.2) & (rho < 0.8)
    ac = (state['Gc'] / state['G0'])[:, mid]
    as_ = (state['Gs'] / state['G0'])[:, mid]
    # the 90-degree sectors average cos(theta) to ~0.9
    assert np.all((ac > 0.75 * 0.2) & (ac < 1.05 * 0.2))
    assert np.all((as_ < 0.75 * -0.1) & (as_ > 1.05 * -0.1))


def test_symmetric_profile(d3d_server, d3d_sxr):
    _, eq = d3d_server
    _, tok = d3d_sxr
    s = asymmetry_analysis(asymmetric_results(tok, eq, 0, 0), tok, default_inputs(plot_up_down_asym=True))
    mid = (s['rho_pol'] > 0.1) & (s['rho_pol'] < 0.85)
    assert np.abs(s['Gc'] / s['G0'])[:, mid].max() < 0.03
    assert np.abs(s['Gs'] / s['G0'])[:, mid].max() < 0.03


def test_plots(state):
    fig = Figure()
    asymmetry_slice(state, fig, 1)
    assert len(fig.axes) == 3 and fig.axes[0].lines
    fig = Figure()
    asymmetry_overview(state, fig)
    assert len(fig.axes) == 6        # 3 panels + colorbars
    fig.canvas.draw() if fig.canvas else None
