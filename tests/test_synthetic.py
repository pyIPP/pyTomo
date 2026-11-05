"""Checks of the analytic phantom used by the fake databases (tests/synthetic.py)."""
import numpy as np

import fake_aug


def test_diverted_equilibrium_has_xpoint():
    eq = fake_aug.aug_equilibrium(xpoint=(1.48, -0.78), filament_distance=0.2)
    X = eq.xpoint
    assert np.hypot(*(X - (1.48, -0.78))) < 0.05
    assert abs(eq.psin(*X, raw=True) - 1) < 1e-9
    assert np.linalg.norm(eq._grad(eq.psi, *X)) < 1e-6           # saddle point of psi
    b = eq.boundary()
    assert abs(b[:, 1].min() - X[1]) < 0.01                       # separatrix passes the X-point
    assert eq.psin(*eq.magnetic_axis) < 1e-9
    # private flux region below the X-point is outside the plasma for the phantoms
    assert eq.psin(X[0], X[1] - 0.1, raw=True) < 1 < eq.psin(X[0], X[1] - 0.1)
