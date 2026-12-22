"""Relative calibration of the cameras, solved jointly with the emissivity.

Model: every camera k sees its data scaled by an unknown factor, T g_t = s_k d_t (rows of
camera k). For a fixed regularization (lambda and the minimum-Fisher weights of the
presolve) the best emissivity for given factors is linear in them, so it can be eliminated
exactly (variable projection). What remains is a quadratic form in the camera factors,

    J(s) = sum_t  y_t(s)' (I - A_t) y_t(s),    y_t(s) = sum_k s_k S_kt,

where S_kt is the whitened data of camera k (zero in the other rows) and A_t the hat matrix
of the regularized solve. J is the regularized misfit itself (data misfit + lambda g'Hg),
so it cannot be lowered by roughening the emissivity. It is summed over all time slices:
a plasma whose shape changes in time constrains the factors much better than one profile.

J(c s) = c^2 J(s), so the overall scale is not measurable: it is fixed by a constraint
(mean factor 1), and later normalized as before (geometric mean 1). A weak prior keeps a
camera whose factor the data hardly constrain (no shared lines of sight) near its nominal
calibration. The curvature of J gives the uncertainty of each factor, reported so that a
factor set by the regularization rather than by the data is visible.
"""

import numpy as np


def camera_of_channel(dets_index, dets):
    """Camera index of every row of the reduced data (data[dets]), -1 if in no camera."""
    dets = np.asarray(dets)
    cam = -np.ones(len(dets), dtype=int)
    for k, ind in enumerate(dets_index):
        cam[np.isin(dets, ind)] = k
    return cam


def calibration_normal_matrix(decomposition, S, log_lam, cam, ncam):
    """Contribution of one block of time slices to the calibration problem.

    :param dict decomposition: SVD2 (U, D) or QR (U, D, R) decomposition of the whitened
        geometry matrix, rows of U are the rows ~decomposition['wrong_dets'] of S
    :param array S: whitened data, (rows, time)
    :param array log_lam: log of the regularization parameter of each time slice
    :param array cam: camera of each row of S, -1 for rows in no camera
    :param int ncam: number of cameras
    :return dict: K ((ncam+1)x(ncam+1), last index: rows in no camera, factor fixed to 1),
        ndata (number of data in K)
    """
    wrong = np.asarray(decomposition['wrong_dets'], bool)
    U = np.asarray(decomposition['U'], dtype=float)
    D = np.asarray(decomposition['D'], dtype=float)
    R = decomposition.get('R')
    RtR = None
    if R is not None and not np.isscalar(R):
        R = R.toarray() if hasattr(R, 'toarray') else np.asarray(R, dtype=float)
        RtR = R.T @ R

    S = np.asarray(S, dtype=float)[~wrong]
    cam = np.where(np.asarray(cam)[~wrong] < 0, ncam, np.asarray(cam)[~wrong])
    nt = S.shape[1]
    W = 1. / (1. + np.exp(np.broadcast_to(log_lam, (nt,)))[:, None] / D**2)  # filter factors (t, j)

    # residual (I - A_t) S_kt of each camera separately
    r = np.zeros((ncam + 1,) + S.shape)
    for k in np.unique(cam):
        Sk = np.where((cam == k)[:, None], S, 0.)
        p = U.T @ Sk
        if RtR is not None:
            p = RtR @ p
        r[k] = Sk - U @ (W.T * p)

    S_cam = np.zeros_like(r)
    for k in np.unique(cam):
        S_cam[k] = np.where((cam == k)[:, None], S, 0.)
    K = np.einsum('kit,lit->kl', S_cam, r)
    K = (K + K.T) / 2                     # A_t is symmetric up to rounding (and for QR)

    return {'K': K, 'ndata': S.size}


def _minimize(H, h, anchored):
    """argmin x'Hx - 2h'x, subject to mean(x) = 1 unless the scale is anchored."""
    m = len(h)
    if anchored:
        return np.linalg.lstsq(H, h, rcond=None)[0]
    # x = 1 + Z z with Z an orthonormal basis of {z: sum(z) = 0}: keeps the constraint exact
    # whatever the scale of H
    Z = np.linalg.svd(np.ones((1, m)))[2][1:].T
    one = np.ones(m)
    z = np.linalg.lstsq(Z.T @ H @ Z, Z.T @ (h - H @ one), rcond=None)[0]
    return one + Z @ z


def solve_calibration(K, active, s_prev=None, prior_spread=0.3, ndata=None):
    """Update of the camera factors minimizing J(s) plus the prior.

    :param array K: summed normal matrix from calibration_normal_matrix, (n, n); indices
        not in `active` are kept at 1
    :param array active: bool mask, cameras whose factor is estimated
    :param array s_prev: factors already applied to the data, the prior pulls the total
        factor s_prev*ds toward 1
    :param float prior_spread: expected relative spread of the calibration (prior sigma),
        np.inf for none
    :param int ndata: number of (whitened) data in K. J is then normalized by its own
        minimum: J_min/ndata is the noise level of the regularized misfit (its expectation
        is ndata for the Gaussian prior that the regularization represents). None: K is
        used as it is (whitened data with correct errors)
    :return: ds (multiplicative update of every camera), sigma (relative 1-sigma
        uncertainty of each factor given the others), chi2 (J_min/ndata, 1 if ndata is None)
    """
    K = np.asarray(K, dtype=float)
    n = len(K)
    a = np.asarray(active, bool)
    s_prev = np.ones(n) if s_prev is None else np.asarray(s_prev, float)
    ds, sigma = np.ones(n), np.zeros(n)
    if not a.any():
        return ds, sigma, 1.

    Kaa = K[np.ix_(a, a)]
    Kaf = K[np.ix_(a, ~a)].sum(1)          # coupling to the fixed cameras (factor 1)
    Kff = K[np.ix_(~a, ~a)].sum()
    # the overall scale is anchored by the fixed cameras if they carry signal, else by
    # the constraint mean(ds) = 1
    anchored = np.abs(Kaf).max(initial=0) > 1e-6 * np.abs(Kaa).max()

    chi2 = 1.
    if ndata is not None:
        x = _minimize(Kaa, -Kaf, anchored)
        J_min = x @ Kaa @ x + 2 * Kaf @ x + Kff
        chi2 = max(J_min, 1e-12 * np.trace(Kaa)) / ndata
    Kaa, Kaf = Kaa / chi2, Kaf / chi2

    sp = s_prev[a]
    P = np.diag(sp**2 / prior_spread**2) if np.isfinite(prior_spread) else np.zeros_like(Kaa)
    H = Kaa + P
    x = _minimize(H, P @ (1. / sp) - Kaf, anchored)

    # uncertainty of each factor with the other cameras held fixed: gauge free, it says
    # how firmly the data (or only the prior) tie the camera to the others
    ds[a] = x
    sigma[a] = 1 / np.sqrt(np.maximum(np.diag(H), 1e-300)) / np.maximum(np.abs(x), 1e-10)
    return ds, sigma, chi2
