"""TCV XTOMO (SXR) and BOLO workflows on a synthetic shot (fake MDSplus nodes, tests/fake_tcv.py)."""
import os

import numpy as np
import pytest

from conftest import TCV_INPUTS, get_tokamak, reconstruct, phantom_grid

# Device calibration files are not version-controlled (commit d8e6886), so on a checkout
# without them these workflows cannot load their data; skip instead of erroring.
TCV_CALIBRATION = os.path.join(os.path.dirname(__file__), '..', 'pytomo', 'machines',
                               'TCV', 'XTOMO', 'new_xtomo_calibration_2008.res')
pytestmark = pytest.mark.skipif(not os.path.exists(TCV_CALIBRATION),
                               reason='TCV device data not in this checkout')

T0 = 0.8           # flat top of the synthetic TCV shot
TRACE = dict(t_on=0.2, t_off=1.6)


def rel(a, b):
    return np.linalg.norm(np.asarray(a) - b) / np.linalg.norm(b)


def xtomo_inputs():
    return dict(TCV_INPUTS, diagnostic="TCV_XTOMO", tmin=T0, tmax=T0 + 0.002)   # 5 kHz -> 11 slices


def bolo_inputs():
    return dict(TCV_INPUTS, diagnostic="TCV_BOLO", tmin=T0, tmax=T0 + 0.005)   # 2 kHz -> 11 slices


@pytest.fixture
def xtomo(tcv_db):
    return get_tokamak(**xtomo_inputs())


@pytest.fixture
def tcv_bolo(tcv_db):
    return get_tokamak(**bolo_inputs())


def _calibration_ratio(tok, bright, t1):
    data, error, tvec, dets, Tmat, normData = tok.prepare_data(T0, t1, 1, 1, 1.0, None, False)
    assert data.dtype == np.float32 and error.dtype == np.float32
    assert data.shape == error.shape == (len(bright), len(tvec))
    lit = bright > 0.05 * bright.max()
    return data, np.median(data, 1)[lit] / bright[lit]


# ------------------------------------------------------------------ XTOMO

def test_xtomo_setup(xtomo):
    _, tok = xtomo
    assert tok.name == 'TCV' and tok.index == 15
    assert list(tok.detectors_dict) == list('ABCDEFGHIJ')
    assert tok.nl == 200 and tok.Tmat.shape == (200, tok.nx * tok.ny)


def test_xtomo_data_calibrated(tcv_db, xtomo):
    # gains, etendue, diode efficiency (TOMOCal), cabling permutation, reversed camera I
    _, tok = xtomo
    data, ratio = _calibration_ratio(tok, tcv_db[1]['bright'], T0 + 0.01)
    assert data.shape[1] >= 50
    assert abs(np.median(ratio) - 1) < 0.005
    assert np.mean(abs(ratio - 1) < 0.02) > 0.95, ratio


def test_xtomo_broken_channels_flagged(xtomo):
    _, tok = xtomo
    data = tok.prepare_data(T0, T0 + 0.01, 1, 1, 1.0, None, False)[0]
    ok = tok.get_correct_dets(data)
    assert not ok[[47, 162]].any()   # dead diode, permanently wrong channel 163 (TCV.XTOMO)


def test_xtomo_flux_surfaces(tcv_db, xtomo):
    # LIUQE psi matrix used directly (core.equilibrium), surfaces in rho_pol
    eq = tcv_db[0]
    _, tok = xtomo
    t = tok.equilibrium.tvec[3]
    rho, R, Z = tok.mag_equilibrium(t, return_mean=True, radial_coordinate='rho_pol')
    psin = eq.psin(R, Z)
    assert np.abs(psin - rho**2)[:, 1:].max() < 0.005


def test_xtomo_svd2_reconstruction(tcv_db, xtomo):
    eq = tcv_db[0]
    _, tok = xtomo
    _, out = reconstruct(tok, xtomo_inputs(), solver=3, regularization=1)
    P = phantom_grid(tok, eq, 'peaked', out['tvec'], **TRACE)
    err = rel(out['g'].T, P)
    print('phantom error %.3f' % err)
    assert err < 0.05      # 0.017
    assert abs(out['g'].sum() / P.sum() - 1) < 0.02


# ------------------------------------------------------------------ BOLO

def test_bolo_data_calibrated(tcv_db, tcv_bolo):
    _, tok = tcv_bolo
    assert tok.index == 17 and tok.nl == 64
    data, ratio = _calibration_ratio(tok, tcv_db[2]['bright'], T0 + 0.01)
    # get_bolo's derivative filter (bilinear of a digital Bessel filter) has a ~0.5% DC gain
    assert abs(np.median(ratio) - 1) < 0.01
    assert np.mean(abs(ratio - 1) < 0.02) > 0.9, ratio


def test_bolo_broken_channels_flagged(tcv_bolo):
    _, tok = tcv_bolo
    data = tok.prepare_data(T0, T0 + 0.01, 1, 1, 1.0, None, False)[0]
    assert not tok.get_correct_dets(data)[5]   # disconnected channel


def test_bolo_svd2_positive_reconstruction(tcv_db, tcv_bolo):
    eq = tcv_db[0]
    _, tok = tcv_bolo
    _, out = reconstruct(tok, bolo_inputs(), solver=3, regularization=1, positive_constrain=True)
    P = phantom_grid(tok, eq, 'radiation', out['tvec'], **TRACE)
    err = rel(out['g'].T, P)
    print('phantom error %.3f' % err)
    assert err < 0.35      # 0.255 with 64 LOS
    assert abs(out['g'].sum() / P.sum() - 1) < 0.06
