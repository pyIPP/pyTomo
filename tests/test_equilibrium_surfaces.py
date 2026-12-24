"""Regression tests for flux-surface ray tracing."""
import numpy as np

from pytomo.core.equilibrium import FluxEquilibrium


def test_surfaces_follow_first_outward_crossing_after_a_dip(monkeypatch):
    eq = FluxEquilibrium([0], [0, 1], [0, 1], np.zeros((1, 2, 2)), [0], [0])
    r = np.tile(np.arange(6, dtype=float), (2, 1))
    psi = np.tile([0, -0.02, 0.1, 0.4, 0.3, 1.2], (2, 1))
    monkeypatch.setattr(eq, "rays", lambda *args: (0, 0, r, np.ones(2), np.zeros(2), psi))
    R, Z = eq.surfaces([0, 0.2, 0.8, 2], 0, n_theta=2, n_ray=6)
    np.testing.assert_allclose(R[0], [0, 2 + 1/3, 4 + 5/9, 5])
    np.testing.assert_allclose(R[1], R[0])
    np.testing.assert_allclose(Z, 0)


def test_elliptical_surfaces_on_a_grid():
    R = np.linspace(1, 3, 81)
    Z = np.linspace(-1, 1, 81)
    rr, zz = np.meshgrid(R, Z, indexing="ij")
    psin = ((rr - 2) / 0.7)**2 + (zz / 0.9)**2
    eq = FluxEquilibrium([0], R, Z, psin[None], [2], [0])
    rs, zs = eq.surfaces([0.04, 0.25, 0.81], 0, n_theta=101)
    actual = ((rs - 2) / 0.7)**2 + (zs / 0.9)**2
    np.testing.assert_allclose(actual, np.broadcast_to([0.04, 0.25, 0.81], actual.shape), atol=2e-4)
    np.testing.assert_allclose(rs[0], rs[-1], atol=1e-12)
    np.testing.assert_allclose(zs[0], zs[-1], atol=1e-12)


def test_surface_levels_use_absolute_normalized_flux(monkeypatch):
    eq = FluxEquilibrium([0], [0, 1], [0, 1], np.zeros((1, 2, 2)), [0], [0])
    r = np.array([[0., 1., 2.]])
    psi = np.array([[0.1, 0.5, 1.0]])
    monkeypatch.setattr(eq, "rays", lambda *args: (0, 0, r, np.ones(1), np.zeros(1), psi))
    R, _ = eq.surfaces([0, 0.3, 0.75], 0, n_theta=1, n_ray=3)
    np.testing.assert_allclose(R[0], [0, 0.5, 1.5])
