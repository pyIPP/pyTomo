"""Line-of-sight geometry matrix generator (Numba, replaces the former Cython module).

Same algorithm and results as the original geom_mat_gen_cython.pyx: every LOS is a
bundle of virtual chords weighted by ``chord_profile``; a chord is a straight line
z = a*x + b in the "linear" coordinate x, mapped to R = hypot(x, d) with the toroidal
offset d = distance*(x - r_slit)/r_slit (curved chords for distance != 0).
Only the rows of each pixel column that the chord can cross are visited.
"""
import math
import numpy as np
from scipy import sparse
from numba import njit


def _jit(f):
    # error_model='numpy': x/0 gives inf/nan as in C (Cython cdivision) instead of raising
    try:
        return njit(cache=True, error_model='numpy')(f)
    except RuntimeError:  # no writable cache directory (read-only package and home)
        return njit(error_model='numpy')(f)


@_jit
def _los_rows(T, i0, a, b, distance, r1, direct, xgrid, ygrid, dx, dy, xmin, chord_profile):
    """Add the chord lengths of LOS i0, i0+1, ... into the dense float32 rows T (nlos, nx*ny)."""
    nx, ny = xgrid.size, ygrid.size
    nvirt = chord_profile.size
    ymin = ygrid[0]
    for k in range(T.shape[0]):
        for v in range(nvirt):
            i = (i0 + k)*nvirt + v
            for ix in range(nx):
                x = xgrid[ix]
                # do not propagate LOS backwards behind the slit
                if direct[i] > 0 and x > r1[i] + dx:
                    continue
                if direct[i] < 0 and x < r1[i] - dx:
                    continue
                d = distance[i]*(x - r1[i])/r1[i]
                jx = ix
                if x >= d:  # nonlinearity of the chords, NaN if |d| > x (pixel is skipped)
                    x1 = math.sqrt(x**2 - d**2)
                    x2 = math.sqrt((x + dx)**2 - d**2)
                    a_ = a[i]
                else:
                    x1 = math.sqrt(-x**2 + d**2)
                    x2 = math.sqrt(-(x + dx)**2 + d**2)
                    a_ = -a[i]
                    jx = abs(ix - 2*int((d - xmin)/dx))  # shift the x-axis
                    if jx > nx - 1:
                        continue
                b_ = b[i]
                l_1 = a_*x1 + b_
                l_2 = a_*x2 + b_
                if math.isnan(l_1) or math.isnan(l_2):
                    continue
                # candidate rows (+-1 for rounding), the exact test is below
                iy0 = int(min(max((min(l_1, l_2) - ymin)/dy - 1, 0.), ny))
                iy1 = int(min(max((max(l_1, l_2) - ymin)/dy + 1, -1.), ny - 1.))
                for iy in range(iy0, iy1 + 1):
                    y1 = ygrid[iy]
                    y2 = y1 + dy
                    if not ((l_1 < y2 and l_2 > y1) or (l_2 < y2 and l_1 > y1)):
                        continue
                    l_3 = (y1 - b_)/a_
                    l_4 = (y2 - b_)/a_
                    if l_1 > y2:            # enters through the top side
                        if l_2 > y1:        # leaves through the right side
                            dist = math.hypot(y2 - l_2, l_4 - x2)
                        else:               # leaves through the bottom side
                            dist = math.hypot(y2 - y1, l_4 - l_3)
                    elif l_1 < y1:          # enters through the bottom side
                        if l_2 < y2:        # leaves through the right side
                            dist = math.hypot(y1 - l_2, l_3 - x2)
                        else:               # leaves through the top side
                            dist = math.hypot(y1 - y2, l_3 - l_4)
                    else:                   # enters through the left side
                        if l_2 > y2:        # leaves through the top side
                            dist = math.hypot(l_1 - y2, x1 - l_4)
                        elif l_2 < y1:      # leaves through the bottom side
                            dist = math.hypot(l_1 - y1, x1 - l_3)
                        else:
                            dist = math.hypot(l_1 - l_2, x1 - x2)
                    dist32 = np.float32(dist)  # float32 as in the Cython version
                    if dist32 > 0:
                        T[k, jx*ny + iy] += dist32*chord_profile[v]


def geom_mat_gen(xchord, ychord, distance, Tok, nx, ny, chord_profile, max_mem=2**26):
    """
    Geometry matrix of line-of-sight detectors.

    :param array xchord, ychord: (2, nl*nvirt) R and z of chord end [0] and slit [1]
    :param array distance: (nl*nvirt) perpendicular distance of curved chords from the axis, usually 0
    :param Tok: object with xmin, xmax, ymin, ymax
    :param array chord_profile: (nvirt) weights of the virtual chords of one LOS
    :param int max_mem: size of the dense work array in bytes
    :return: T (csr float32, (nl, nx*ny), pixel index ix*ny+iy), X, Y (nx, nl*nvirt) chord coordinates
    """
    xchord = np.asarray(xchord, dtype=float)
    ychord = np.asarray(ychord, dtype=float)
    distance = np.ascontiguousarray(distance, dtype=float)
    chord_profile = np.ascontiguousarray(chord_profile, dtype=float)
    dx = (Tok.xmax - Tok.xmin)/nx
    dy = (Tok.ymax - Tok.ymin)/ny
    xgrid = np.linspace(Tok.xmin, Tok.xmax, nx, endpoint=False)
    ygrid = np.linspace(Tok.ymin, Tok.ymax, ny, endpoint=False)

    r1 = np.ascontiguousarray(xchord[1])  # slit
    a = (ychord[1] - ychord[0])/(xchord[1] - xchord[0] + 1e-6)  # slope
    b = ychord[1] - a*xchord[1]  # intercept
    direct = np.sign(xchord[1] - xchord[0])

    # chord coordinates for plotting, ordered from the slit
    X = np.hypot(xgrid[:, None], distance*(xgrid[:, None] - r1)/r1)
    Y = a*xgrid[:, None] + b
    rev = ~(xchord[1] < xchord[0])
    X[:, rev] = X[::-1, rev]
    Y[:, rev] = Y[::-1, rev]

    nlos = xchord.shape[1]//chord_profile.size
    nblock = max(1, min(nlos, max_mem//(4*nx*ny)))
    rows = []
    for i0 in range(0, nlos, nblock):
        T = np.zeros((min(nblock, nlos - i0), nx*ny), dtype=np.float32)
        _los_rows(T, i0, a, b, distance, r1, direct, xgrid, ygrid, dx, dy, Tok.xmin, chord_profile)
        rows.append(sparse.csr_matrix(T))
    return sparse.vstack(rows, format='csr'), X, Y
