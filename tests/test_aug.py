"""ASDEX Upgrade SXR and foil bolometer workflows on a synthetic shot (fake shotfiles, tests/fake_aug.py)."""
import numpy as np
import pytest

from conftest import AUG_INPUTS, get_tokamak, reconstruct, phantom_grid

T0 = 2.0  # flat top of the synthetic shot
SXR = dict(AUG_INPUTS, diagnostic="AUG_SXR", tmin=T0, tmax=T0 + 0.004)   # 5 kHz -> 21 time slices
BOLO = dict(AUG_INPUTS, diagnostic="AUG_BOLO", tmin=T0, tmax=T0 + 0.01)  # 1 kHz -> 11 time slices


def rel(a, b):
    return np.linalg.norm(np.asarray(a) - b) / np.linalg.norm(b)


@pytest.fixture
def aug_sxr(aug_db):
    return get_tokamak(**SXR)


@pytest.fixture
def aug_bolo(aug_db):
    return get_tokamak(**BOLO)


def _index(tok, names):
    import sys
    loader = sys.modules['pytomo.machines.ASDEX.ASDEX'].loader  # module global of the last ASDEX object
    return [list(loader.all_los).index(n) for n in names]


# ------------------------------------------------------------------ SXR

def test_sxr_setup(aug_db, aug_sxr):
    _, sxr, _ = aug_db
    _, tok = aug_sxr
    assert tok.name == 'ASDEX' and tok.index == 9
    assert list(tok.detectors_dict) == list(sxr['detectors_dict']) == [
        'F', 'G', 'H1', 'H2', 'H3', 'I1', 'I2', 'I3', 'J1', 'J2', 'J3', 'K1', 'K2', 'L', 'M']
    assert tok.nl == 208 and tok.Tmat.shape == (208, tok.nx * tok.ny)


def test_sxr_data_calibrated(aug_db, aug_sxr):
    _, sxr, _ = aug_db
    _, tok = aug_sxr
    data, error, tvec, dets, Tmat, normData = tok.prepare_data(T0, T0 + 0.01, 1, 1, 1.0, None, False)
    assert data.dtype == np.float32 and error.dtype == np.float32
    assert data.shape == error.shape == (208, len(tvec)) and len(tvec) == 51
    b = sxr['bright']
    lit = b > 0.05 * b.max()
    ratio = np.median(data, 1)[lit] / b[lit]
    assert abs(np.median(ratio) - 1) < 0.005
    assert np.mean(abs(ratio - 1) < 0.02) > 0.95, ratio
    assert np.all(error[np.isfinite(error)] > 0)


def test_sxr_damaged_channels_flagged(aug_sxr):
    _, tok = aug_sxr
    data = tok.prepare_data(T0, T0 + 0.01, 1, 1, 1.0, None, False)[0]
    ok = tok.get_correct_dets(data)
    bad = _index(tok, ['G_005', 'J_011'])  # ADDRESS 256 (not connected), non-standard filter
    assert not ok[bad].any()
    assert ok.sum() == 206


def _surface_error(eq, tok):
    rho, magx, magy = tok.mag_equilibrium(np.array([T0]), return_mean=True, radial_coordinate='rho_pol')
    return rho, np.abs(eq.psin(magx, magy) - rho**2)


def test_sxr_flux_surfaces(aug_db, aug_sxr):
    # EQI PFM matrix used directly (core.equilibrium); was up to 0.03 at rho 0.85 and
    # 0.2-0.5 at the separatrix with the former Fourier-moment surface fit
    rho, err = _surface_error(aug_db[0], aug_sxr[1])
    assert err[:, rho < 0.98].max() < 0.01


def test_sxr_svd2_reconstruction(aug_db, aug_sxr):
    eq = aug_db[0]
    _, tok = aug_sxr
    _, out = reconstruct(tok, SXR, solver='svd2', regularization='mfi_aniso')
    P = phantom_grid(tok, eq, 'peaked', out['tvec'])
    assert out['g'].shape == (len(out['tvec']), tok.nx * tok.ny)
    err = rel(out['g'].T, P)
    print('phantom error %.3f' % err)
    assert err < 0.04  # 0.024 (was 0.09-0.125 with the former flux-surface fit)
    assert abs(out['g'].sum() / P.sum() - 1) < 0.02


# ------------------------------------------------------------------ bolometers

def test_bolo_setup(aug_db, aug_bolo):
    _, _, bolo = aug_db
    _, tok = aug_bolo
    assert tok.index == 11
    assert list(tok.detectors_dict) == ['FDC', 'FDI', 'FDO', 'FHC', 'FHS', 'FLH', 'FLX', 'FVC']  # FEC inactive
    assert tok.nl == 131 and tok.Tmat.shape == (131, tok.nx * tok.ny)


def test_bolo_data_calibrated(aug_db, aug_bolo):
    _, _, bolo = aug_db
    _, tok = aug_bolo
    data, error, tvec, dets, Tmat, normData = tok.prepare_data(T0, T0 + 0.05, 1, 1, 1.0, None, False)
    assert data.dtype == np.float32 and error.dtype == np.float32
    assert data.shape == error.shape == (131, len(tvec)) and len(tvec) == 51  # downsampled to 1 kHz
    b = bolo['bright']
    lit = b > 0.05 * b.max()
    ratio = np.median(data, 1)[lit] / b[lit]
    assert abs(np.median(ratio) - 1) < 0.005
    assert np.mean(abs(ratio - 1) < 0.02) > 0.95, ratio


def test_bolo_broken_channels_flagged(aug_bolo):
    _, tok = aug_bolo
    data = tok.prepare_data(T0, T0 + 0.05, 1, 1, 1.0, None, False)[0]
    ok = tok.get_correct_dets(data)
    bad = _index(tok, ['FDC_4', 'FVC_10'])  # known damaged channel (shot > 33800), NaN data
    assert not ok[bad].any()
    assert ok.sum() == 129


def test_bolo_svd2_positive_reconstruction(aug_db, aug_bolo):
    eq = aug_db[0]
    _, tok = aug_bolo
    _, out = reconstruct(tok, BOLO, solver='svd2', regularization='mfi_aniso', positive_constrain=True)
    P = phantom_grid(tok, eq, 'radiation', out['tvec'])
    err = rel(out['g'].T, P)
    print('phantom error %.3f' % err)
    assert err < 0.25      # 0.18 (0.31 with the former flux-surface fit): hollow profile, 131 LOS
    assert abs(out['g'].sum() / P.sum() - 1) < 0.05
