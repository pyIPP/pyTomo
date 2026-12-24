"""Positivity constraint (linear_methods.ForcePositivity).

Quadratic penalty on negative values inside the boundary, minimized by L-BFGS-B in the
subspace of the SVD2 basis V (g = V'y). Not exact: small negative values may remain, but
every slice keeps a reconstruction comparable to the unconstrained one.
"""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import sparse

from conftest import phantom_on_grid, reconstruct
from pytomo.core.linear_methods import ForcePositivity


def problem(seed, n=120, m=15, eps=1e-3):
    """1D 'tomography' in the SVD2 form: m smooth, overlapping chords over n pixels,
    second-difference smoothing H = R'R, K R^-1 = U diag(D) Vh, basis V = Vh R^-T.
    A hollow profile, so the unconstrained solution has negative ripples."""
    rng = np.random.default_rng(seed)
    x = (np.arange(n) + 0.5) / n
    centres = np.linspace(0.05, 0.95, m)
    K = np.exp(-((x[None] - centres[:, None]) / 0.06)**2)
    truth = np.exp(-((x - 0.5) / 0.04)**2) + 0.5 * np.exp(-((x - 0.8) / 0.03)**2)
    f = K @ truth + 0.01 * rng.standard_normal(m)
    C = sparse.diags([1., -2., 1.], [0, 1, 2], shape=(n - 2, n))
    R = np.linalg.cholesky((C.T @ C + eps * sparse.identity(n)).toarray()).T
    U, D, Vh = np.linalg.svd(np.linalg.solve(R.T, K.T).T, full_matrices=False)
    V = np.linalg.solve(R, Vh.T).T
    p = U.T @ f
    resid = np.sum(f**2) - np.sum(p**2)
    return V, D, p, resid


def solve(V, D, p, resid, lam, bd=None):
    n = V.shape[1]
    W = (D**2 / (D**2 + lam))[None]
    E = (V.T @ (W[0] * p / D))[None]
    chi2 = np.zeros(1)
    bd = np.zeros(n, bool) if bd is None else bd
    tok = SimpleNamespace(transform_index='none', Transform=sparse.identity(n, format='csr'))
    E, chi2 = ForcePositivity(E, W, np.log([lam]), V, D, p[None], [resid], len(D), bd, chi2, tok)
    return E[0], chi2[0]


@pytest.mark.parametrize('boundary', [False, True])
@pytest.mark.parametrize('seed', range(4))
@pytest.mark.parametrize('lam', [1e-4, 1e-2])
def test_reduces_negative_values(seed, lam, boundary):
    """Negative values inside the boundary shrink, the profile and the fit stay close."""
    V, D, p, resid = problem(seed)
    n = V.shape[1]
    bd = np.arange(n) < n // 4 if boundary else np.zeros(n, bool)
    g0 = V.T @ (D * p / (D**2 + lam))
    assert g0[~bd].min() < -1e-3 * g0.max()                 # the constraint matters
    chi2_0 = (np.sum((D**2 / (D**2 + lam) * p - p)**2) + resid) / len(D)
    g, chi2 = solve(V, D, p, resid, lam, bd)
    assert g[~bd].min() > 0.5 * g0[~bd].min()
    assert g.max() > 0.5 * g0.max()
    assert chi2 >= chi2_0 * (1 - 1e-6)


# ------------------------------------------------------------------ full reconstruction

def rel(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


@pytest.mark.parametrize('regularization', ['mfi_aniso', 'imgesson'])
def test_hollow_profile(d3d_server, d3d_sxr_hollow, regularization):
    """Unconstrained: minimum -4 % (MFI) / -23 % (imgesson) of the peak. The penalty
    shrinks the negative values and no time slice collapses towards zero."""
    _, eq = d3d_server
    _, tok = d3d_sxr_hollow
    _, free = reconstruct(tok, solver='svd2', regularization=regularization)
    _, pos = reconstruct(tok, solver='svd2', regularization=regularization, positive_constrain=True)
    ph = phantom_on_grid(tok, eq, pos['tvec'], 'hollow')
    g0, g1 = free['g'], pos['g']
    print(regularization, 'min/max free %.3f pos %.3f  error free %.3f pos %.3f'
          % (g0.min() / g0.max(), g1.min() / g1.max(), rel(g0.T, ph), rel(g1.T, ph)))
    assert g0.min() < -0.03 * g0.max()
    assert g1.min() / g1.max() > 0.6 * g0.min() / g0.max()
    assert np.all(g1.max(1) > 0.5 * g0.max(1))               # per time slice
    assert rel(g1.T, ph) < 1.1 * rel(g0.T, ph)
    assert np.all(pos['chi2'] >= free['chi2'] * (1 - 1e-6))
