"""Exact positivity constraint (linear_methods.ForcePositivity).

The constrained problem is the regularized least squares of the reconstruction,
    min |K g - f|^2 + lam g'H g   subject to  g >= 0 inside the boundary,
solved through its optimality conditions (positive_solution). Checked against an
independent bounded least-squares solver, then on a synthetic shot with a hollow
profile where the unconstrained inversion goes negative.
"""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy import sparse
from scipy.optimize import lsq_linear

from conftest import phantom_on_grid, reconstruct
from pytomo.core.linear_methods import ForcePositivity, RegularizedInverse, positive_solution

TOK = SimpleNamespace(transform_index=0)


def problem(seed, n=120, m=15, eps=1e-3):
    """1D 'tomography': m smooth, overlapping chords over n pixels, second-difference
    smoothing; a hollow profile, so the unconstrained solution has negative ripples."""
    rng = np.random.default_rng(seed)
    x = (np.arange(n) + 0.5) / n
    centres = np.linspace(0.05, 0.95, m)
    K = np.exp(-((x[None] - centres[:, None]) / 0.06)**2)
    truth = np.exp(-((x - 0.5) / 0.04)**2) + 0.5 * np.exp(-((x - 0.8) / 0.03)**2)
    f = K @ truth + 0.01 * rng.standard_normal(m)
    C = sparse.diags([1., -2., 1.], [0, 1, 2], shape=(n - 2, n))
    H = (C.T @ C + eps * sparse.identity(n)).tocsc()
    return sparse.csr_matrix(K), f, H, C


def unconstrained(K, f, H, lam):
    return np.linalg.solve((K.T @ K + lam * H).toarray(), K.T @ f)


@pytest.mark.parametrize('seed', range(4))
@pytest.mark.parametrize('lam', [1e-4, 1e-2])
def test_matches_bounded_least_squares(seed, lam):
    K, f, H, C = problem(seed)
    n = K.shape[1]
    g0 = unconstrained(K, f, H, lam)
    assert g0.min() < -1e-3 * g0.max()                     # the constraint matters
    g = positive_solution(RegularizedInverse(K, H).at(lam), g0, np.ones(n, bool))
    # reference: min |[K; sqrt(lam) R] g - [f; 0]|^2, g >= 0  with H = R'R
    R = np.linalg.cholesky(H.toarray()).T
    ref = lsq_linear(np.vstack([K.toarray(), np.sqrt(lam) * R]), np.r_[f, np.zeros(n)],
                     bounds=(0, np.inf), method='bvls', tol=1e-14).x
    cost = lambda g: np.sum((K @ g - f)**2) + lam * g @ (H @ g)
    assert g.min() >= -1e-9 * g.max()
    assert cost(g) <= cost(ref) * (1 + 1e-7)       # rounding level (conditioning of M)
    np.testing.assert_allclose(g, ref, atol=1e-6 * g.max())


def test_kkt_conditions():
    K, f, H, _ = problem(0)
    n, lam = K.shape[1], 1e-3
    g0 = unconstrained(K, f, H, lam)
    g = positive_solution(RegularizedInverse(K, H).at(lam), g0, np.ones(n, bool))
    grad = 2 * (K.T @ (K @ g - f) + lam * (H @ g))           # = multipliers >= 0
    free = g > 1e-9 * g.max()
    assert np.abs(grad[free]).max() < 1e-6 * np.abs(grad).max()   # stationary where g > 0
    assert grad[~free].min() > -1e-6 * np.abs(grad).max()          # mu >= 0 at the bound


def test_singular_regularization_uses_lu():
    """Without the identity term H is singular (constants, linear functions): the
    Woodbury form is not usable and the sparse LU fallback must give the same result."""
    K, f, H, C = problem(1, eps=0)
    Hs = (C.T @ C).tocsc()
    n, lam = K.shape[1], 1e-3
    g0 = unconstrained(K, f, Hs, lam)
    inv = RegularizedInverse(K, Hs)
    assert inv.F is None
    g = positive_solution(inv.at(lam), g0, np.ones(n, bool))
    R = np.linalg.cholesky((Hs + 1e-12 * sparse.identity(n)).toarray()).T
    ref = lsq_linear(np.vstack([K.toarray(), np.sqrt(lam) * R]), np.r_[f, np.zeros(n)],
                     bounds=(0, np.inf), method='bvls', tol=1e-14).x
    np.testing.assert_allclose(g, ref, atol=1e-5 * g.max())


def test_force_positivity_outside_boundary_free():
    """Pixels outside the boundary (BdMat) are not constrained; chi2 follows the new fit."""
    K, f, H, _ = problem(2)
    n, lam = K.shape[1], 1e-3
    g0 = unconstrained(K, f, H, lam)
    bd = np.zeros(n, bool)
    bd[np.argmin(g0)] = True                                   # most negative pixel outside
    E, chi2 = g0[None].copy(), np.zeros(1)
    E, chi2 = ForcePositivity(E, np.log([lam]), K, f[:, None], H, bd, chi2, len(f), TOK)
    g = E[0]
    assert g[~bd].min() >= -1e-9 * g.max()
    assert g[bd].min() < 0
    assert np.isclose(chi2[0], np.sum((K @ g - f)**2) / len(f))


# ------------------------------------------------------------------ full reconstruction

def rel(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


@pytest.mark.parametrize('regularization', ['mfi_aniso', 'imgesson'])
def test_hollow_profile_non_negative(d3d_server, d3d_sxr_hollow, regularization):
    """Unconstrained: minimum -4 % (MFI) / -23 % (imgesson) of the peak. Constrained: exactly
    non-negative and more accurate (error 0.326 -> 0.319, 0.644 -> 0.568). The former
    penalty method left -0.8 % / -1.9 %."""
    _, eq = d3d_server
    _, tok = d3d_sxr_hollow
    _, free = reconstruct(tok, solver='svd2', regularization=regularization)
    _, pos = reconstruct(tok, solver='svd2', regularization=regularization, positive_constrain=True)
    ph = phantom_on_grid(tok, eq, pos['tvec'], 'hollow')
    g0, g1 = free['g'], pos['g']
    assert g0.min() < -0.03 * g0.max()
    assert g1.min() >= -1e-9 * g1.max()
    assert rel(g1.T, ph) < rel(g0.T, ph)
    # the constrained solution fits the data slightly worse, never better
    assert np.all(pos['chi2'] >= free['chi2'] * (1 - 1e-6))
