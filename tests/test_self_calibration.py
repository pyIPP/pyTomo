"""Camera self-calibration solved jointly with the emissivity (core.self_calibration).

1D 'tomography' with two cameras of overlapping chords and a profile that changes in
time; one camera is miscalibrated, the factor must be recovered from the data alone.
"""
import numpy as np
import pytest

from pytomo.core.self_calibration import (calibration_normal_matrix, camera_of_channel,
                                          solve_calibration)


def problem(seed, factor, nt=20, n=120, noise=0.01, eps=1e-3):
    rng = np.random.default_rng(seed)
    x = (np.arange(n) + 0.5) / n
    # camera 0: narrow chords over the core, camera 1: wider chords over everything
    c0, c1 = np.linspace(0.2, 0.8, 12), np.linspace(0.05, 0.95, 14)
    K = np.vstack([np.exp(-((x[None] - c0[:, None]) / 0.05)**2),
                   np.exp(-((x[None] - c1[:, None]) / 0.08)**2)])
    cam = np.r_[np.zeros(len(c0), int), np.ones(len(c1), int)]
    t = np.linspace(0, 1, nt)
    centre = 0.5 + 0.15 * np.sin(2 * np.pi * t)          # moving, breathing profile
    width = 0.1 + 0.05 * t
    G = np.exp(-((x[:, None] - centre[None]) / width[None])**2)
    data = K @ G
    data[cam == 1] /= factor                             # camera 1 reads too little
    err = noise * data.max() * np.ones(len(K))
    data = data + err[:, None] * rng.standard_normal(data.shape)

    C = np.diff(np.eye(n), 2, axis=0)
    R = np.linalg.cholesky(C.T @ C + eps * np.eye(n)).T
    Kw = K / err[:, None]
    U, D, _ = np.linalg.svd(np.linalg.solve(R.T, Kw.T).T, full_matrices=False)
    decomposition = {'U': U, 'D': D, 'wrong_dets': np.zeros(len(K), bool)}
    return decomposition, data / err[:, None], cam


def calibrate(decomposition, S, cam, lam, n_iter=3, prior=np.inf):
    s = np.ones(3)
    active = np.array([True, True, False])
    for _ in range(n_iter):
        stats = calibration_normal_matrix(decomposition, S * s[cam][:, None],
                                          np.log(lam) * np.ones(S.shape[1]), cam, 2)
        ds, sigma, _ = solve_calibration(stats['K'], active, s, prior, stats['ndata'])
        s *= ds
    return s, sigma


@pytest.mark.parametrize('seed', range(3))
@pytest.mark.parametrize('factor', [0.8, 1.3])
def test_recovers_camera_ratio(seed, factor):
    decomposition, S, cam = problem(seed, factor)
    s, sigma = calibrate(decomposition, S, cam, lam=1e-2)
    assert s[1] / s[0] == pytest.approx(factor, rel=0.02)
    assert np.mean(s[:2]) == pytest.approx(1, rel=1e-3)           # gauge: mean factor ~1
    assert 0 < sigma[1] < 0.02                                     # well constrained


def test_nominal_calibration_unchanged():
    decomposition, S, cam = problem(0, 1.0)
    s, _ = calibrate(decomposition, S, cam, lam=1e-2)
    assert s[1] / s[0] == pytest.approx(1, abs=0.01)


def test_prior_keeps_unconstrained_camera():
    """Cameras 0 and 1 agree, camera 2 shares no lines of sight (no data term): only the
    prior fixes it, and its uncertainty is the prior spread."""
    K = np.zeros((4, 4))
    K[:2, :2] = [[1e4, -1e4], [-1e4, 1e4]]
    ds, sigma, _ = solve_calibration(K, [True, True, True, False], prior_spread=0.3)
    assert ds[:3] == pytest.approx(1, abs=1e-6)
    assert sigma[2] == pytest.approx(0.3, rel=0.2)
    assert sigma[0] < 0.05


def test_camera_of_channel():
    cam = camera_of_channel([np.arange(0, 3), np.arange(3, 6)], np.array([1, 2, 4, 7]))
    assert list(cam) == [0, 0, 1, -1]


# ------------------------------------------------------- full pipeline, DIII-D SXR


def miscalibrated_data(tok, inputs, factor, cam=1):
    """Data as main.tomography prepares it, camera `cam` reading `factor` times too little."""
    data_all, error_all, tvec, dets, Tmat_all, normData = tok.prepare_data(
        inputs['tmin'], inputs['tmax'], inputs['data_smooth'], inputs['data_undersampling'],
        inputs['error_scale'], inputs['prune_dets'], False)
    data_all, error_all = data_all.copy(), error_all.copy()
    inputs['main_run'] = False                                       # as main.tomography
    tok.rgmin = inputs['rgmin']
    tok.prepare_emiss0((inputs['tmax'] + inputs['tmin']) / 2.)
    data_all[tok.dets_index[cam]] /= factor
    return data_all, error_all, tvec, dets, Tmat_all[dets], normData


@pytest.mark.parametrize('factor', [1.0, 1.3])
@pytest.mark.parametrize('method', ['joint', 'svd2'])
def test_pipeline_recovers_camera_ratio(d3d_sxr, method, factor):
    """The synthetic cameras disagree by ~2.5% already (analytic line integrals vs the pixel
    geometry matrix), hence the 5% tolerance. The old one-pass regression ('svd2') is
    run for comparison only: it recovers only a small part of the factor."""
    from conftest import default_inputs
    from pytomo.main import pre_calibrate
    inputs, tok = d3d_sxr
    inputs = default_inputs(shot=tok.shot, ratiosolver=method)
    cam = 1
    data_all, error_all, tvec, dets, Tmat, normData = miscalibrated_data(tok, inputs, factor, cam)
    calb0 = np.array(tok.get_calb(), float)
    calb = pre_calibrate(tok, inputs, method, inputs['ifishmax'], data_all[dets], error_all[dets],
                         data_all, error_all, tvec, dets, Tmat, normData)
    rel = np.asarray(calb, float) / calb0
    others = [k for k in range(len(rel)) if k != cam and np.isin(tok.dets_index[k], dets).any()]
    ratio = rel[cam] / np.exp(np.mean(np.log(rel[others])))
    print(method, 'recovered ratio %.3f (true %.3f)' % (ratio, factor), rel)
    if method == 'joint':
        assert ratio == pytest.approx(factor, rel=0.05)
