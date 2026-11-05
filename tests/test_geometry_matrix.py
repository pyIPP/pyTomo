"""Line-of-sight geometry matrix generator (pytomo/core/geom_mat_numba.py) against analytic cases."""
import numpy as np
import pytest
from scipy import sparse

from pytomo.core.geom_mat_numba import geom_mat_gen


class Tok:
    xmin, xmax, ymin, ymax = 1.0, 2.5, -1.2, 1.3


NX, NY = 60, 100


def straight_chords(n=40, seed=0):
    """Chords through the grid with slit and end outside, both directions, slopes from flat to steep."""
    rng = np.random.default_rng(seed)
    r0, z0 = rng.uniform(1.3, 2.2, n), rng.uniform(-0.9, 1.0, n)   # point inside the grid
    tg = np.tan(rng.uniform(-1.3, 1.3, n))                        # slope
    r_slit = np.where(np.arange(n) % 2, 3.0, 0.5)                 # right and left of the grid
    r_end = np.where(r_slit > 2, 0.2, 3.3)
    z_slit, z_end = z0 + tg*(r_slit - r0), z0 + tg*(r_end - r0)
    return np.array([r_end, r_slit]), np.array([z_end, z_slit])


def length_in_box(xch, ych, tok):
    """Exact length of the segments end-slit inside the grid rectangle (Liang-Barsky clipping)."""
    L = np.zeros(xch.shape[1])
    for k in range(xch.shape[1]):
        p0 = np.array([xch[0, k], ych[0, k]]); d = np.array([xch[1, k], ych[1, k]]) - p0
        t0, t1 = 0., 1.
        for p, lo, hi in ((0, tok.xmin, tok.xmax), (1, tok.ymin, tok.ymax)):
            ta, tb = sorted(((lo - p0[p])/d[p], (hi - p0[p])/d[p]))
            t0, t1 = max(t0, ta), min(t1, tb)
        L[k] = max(t1 - t0, 0)*np.hypot(*d)
    return L


def test_shape_dtype_sparsity():
    xch, ych = straight_chords()
    T, X, Y = geom_mat_gen(xch, ych, np.zeros(xch.shape[1]), Tok, NX, NY, np.ones(1))
    assert sparse.issparse(T) and T.format == 'csr'
    assert T.shape == (xch.shape[1], NX*NY) and T.dtype == np.float32
    assert X.shape == Y.shape == (NX, xch.shape[1])
    assert T.has_sorted_indices and np.all(T.data > 0) and np.all(np.isfinite(T.data))
    # a straight chord crosses at most nx+ny pixels
    assert np.diff(T.indptr).max() <= NX + NY and T.nnz > 10*xch.shape[1]


def test_straight_chords_length():
    """T @ ones is the chord length inside the grid."""
    xch, ych = straight_chords()
    T = geom_mat_gen(xch, ych, np.zeros(xch.shape[1]), Tok, NX, NY, np.ones(1))[0]
    L = length_in_box(xch, ych, Tok)
    assert L.min() > 0.5
    np.testing.assert_allclose(T @ np.ones(NX*NY), L, rtol=1e-5)


def test_virtual_chords_weighted_length():
    """With virtual chords a row is the profile-weighted sum of the virtual chord lengths."""
    xch, ych = straight_chords(n=30, seed=1)
    nvirt = 3
    prof = np.array([0.25, 0.5, 0.25])
    T = geom_mat_gen(xch, ych, np.zeros(30), Tok, NX, NY, prof)[0]
    L = length_in_box(xch, ych, Tok).reshape(-1, nvirt) @ prof
    assert T.shape == (30//nvirt, NX*NY)
    np.testing.assert_allclose(T @ np.ones(NX*NY), L, rtol=1e-5)


def test_pixel_order_fortran():
    """Pixel index is ix*ny + iy, i.e. Fortran order of an (ny, nx) image."""
    dx = (Tok.xmax - Tok.xmin)/NX
    dy = (Tok.ymax - Tok.ymin)/NY
    xc, yc = Tok.xmin + 10.5*dx, Tok.ymin + 20.5*dy
    # horizontal chord through pixel row 20, (almost) vertical chord through pixel column 10
    xch = np.array([[0.2, xc], [3.0, xc + 1e-9]])
    ych = np.array([[yc, -2.0], [yc, 2.0]])
    T = geom_mat_gen(xch, ych, np.zeros(2), Tok, NX, NY, np.ones(1))[0].toarray()
    img = T.reshape(2, NY, NX, order='F')
    assert np.all(np.nonzero(img[0])[0] == 20) and np.count_nonzero(img[0]) == NX
    assert np.all(np.nonzero(img[1])[1] == 10) and np.count_nonzero(img[1]) == NY
    np.testing.assert_allclose(img[0][20], dx, rtol=1e-5)
    np.testing.assert_allclose(img[1][:, 10], dy, rtol=1e-4)


def test_linear_function_line_integral():
    """Line integral of f = 1 + R + 2 z (exact up to the pixel discretization)."""
    nx, ny = 300, 500
    xch, ych = straight_chords(seed=2)
    T = geom_mat_gen(xch, ych, np.zeros(xch.shape[1]), Tok, nx, ny, np.ones(1))[0]
    xc = np.linspace(Tok.xmin, Tok.xmax, nx, endpoint=False) + (Tok.xmax - Tok.xmin)/nx/2
    yc = np.linspace(Tok.ymin, Tok.ymax, ny, endpoint=False) + (Tok.ymax - Tok.ymin)/ny/2
    R, Z = np.meshgrid(xc, yc)
    f = (1 + R + 2*Z).ravel(order='F')
    # exact integral: length * f(midpoint of the clipped segment), f is linear
    exact = []
    for k in range(xch.shape[1]):
        t = np.linspace(0, 1, 200001)
        r = xch[0, k] + t*(xch[1, k] - xch[0, k]); z = ych[0, k] + t*(ych[1, k] - ych[0, k])
        inside = (r > Tok.xmin) & (r < Tok.xmax) & (z > Tok.ymin) & (z < Tok.ymax)
        exact.append(np.mean(1 + r[inside] + 2*z[inside]))
    exact = np.array(exact)*length_in_box(xch, ych, Tok)
    np.testing.assert_allclose(T @ f, exact, rtol=2e-3, atol=1e-3)


def test_blocks_and_curved_chords():
    """Curved chords (distance != 0) incl. the mirrored branch; blocked evaluation gives the same matrix."""
    rng = np.random.default_rng(3)
    n, nvirt = 20, 4
    r1 = np.repeat(rng.uniform(0.5, 2.9, n), nvirt)
    r2 = r1 + rng.choice([-1, 1], n*nvirt)*rng.uniform(0.5, 2.5, n*nvirt)
    z1 = np.repeat(rng.uniform(-1, 1, n), nvirt)
    z2 = z1 + rng.uniform(-2, 2, n*nvirt)
    dist = np.repeat(rng.uniform(0, 3, n), nvirt)
    args = (np.array([r2, r1]), np.array([z2, z1]), dist, Tok, 40, 50, np.ones(nvirt)/nvirt)
    T = geom_mat_gen(*args)[0]
    Tb = geom_mat_gen(*args, max_mem=1)[0]   # one LOS per block
    assert T.shape == (n, 2000) and np.all(np.isfinite(T.data)) and T.nnz > 0
    assert (T != Tb).nnz == 0
