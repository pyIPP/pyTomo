"""Small mathematical helpers shared across pyTomo."""

import numpy as np
from scipy.interpolate import interp1d


def min_fine(x, y):
    """Find the minimum of sampled data with a local quadratic fit.

    Returns the fitted minimum value and x coordinate. At either endpoint,
    returns the sampled value and coordinate because a three-point fit is
    unavailable.
    """
    i = np.argmin(y)
    if i == 0 or i == len(y) - 1:
        return y[i], x[i]

    coefficients = np.polyfit(x[i - 1:i + 2], y[i - 1:i + 2], 2)
    a, b, c = coefficients
    xmin = -b / (2 * a)
    ymin = c - b**2 / (4 * a)
    return ymin, xmin


def sigmoid(x):    return 1 / (1 + np.exp(-x))


def poly_min(x,dx,y): #find extrem of polynom 
    return x+(y[0]-y[2])*dx/(2*(y[0]+y[2]-2*y[1]))


def extrap1d(xs,ys):

    interpolator = interp1d(xs,ys,axis=0,assume_sorted=True, copy=False)
    def extrapol(xo):
        #just for 1D x and 0. axis of Y
        
        yo = np.empty(xo.shape+ys.shape[1:])

        # Values lower than the minimum "x" are extrapolated at the same time
        low = xo < xs[0]
        yo[low] =  np.squeeze(ys[0] + (xo[low,None]-xs[0])*(ys[1]-ys[0])/(xs[1]-xs[0]))

        # Values higher than the maximum "x" are extrapolated at same time
        high = xo > xs[-1]
        yo[high] = np.squeeze(ys[-1] + (xo[high,None]-xs[-1])*(ys[-1]-ys[-2])/(xs[-1]-xs[-2]))

        # Values inside the interpolation range are interpolated directly
        inside = (xo >= xs[0])&(xo <= xs[-1])
        yo[inside] = interpolator(xo[inside])
        return yo
  

    return  extrapol


def interp_rows_weights(xq, xp):
    """Gather indices and weights reproducing ``np.interp(xq, xp[r], .)`` for every row r.

    :param array xq: (n_q,) query points, shared by all rows
    :param array xp: (n_rows, n_p) sample points, increasing along each row
    :return: ``(k_lo, k_hi, w)``, each (n_q, n_rows)

    Interpolate values `fp` of shape (n_p, n_rows) with
    ``fp[k_lo, cols]*(1-w) + fp[k_hi, cols]*w``. Outside a row's range the two indices
    coincide and the weight is 0, which is the clamping `np.interp` does at the ends.

    The per-row searches run as a single `searchsorted`: shifting row `r` by ``r*width``
    puts each row in its own interval of one globally increasing array, so the global
    position minus ``r*n_p`` is the position within that row. Split out from
    `interp_rows` so a caller whose `xp` does not change can pay for it once.
    """
    n_rows, n_p = xp.shape
    lo, width = xp.min(), xp.max() - xp.min() + 1.
    shift = np.arange(n_rows)*width - lo
    k = np.searchsorted((xp + shift[:,None]).ravel(), np.add.outer(shift, xq).ravel())
    k = k.reshape(n_rows, -1) - (np.arange(n_rows)*n_p)[:,None]

    k_lo, k_hi = np.clip(k-1, 0, n_p-1).T, np.clip(k, 0, n_p-1).T
    cols = np.arange(n_rows)
    x0, x1 = xp.T[k_lo, cols], xp.T[k_hi, cols]
    with np.errstate(invalid='ignore', divide='ignore'):
        w = np.where(k_lo == k_hi, 0., (xq[:,None] - x0)/(x1 - x0))
    return k_lo, k_hi, w


def interp_rows(xq, xp, fp):
    """``np.interp(xq, xp[r], fp[:,r])`` for every row r at once.

    :param array xq: (n_q,) query points
    :param array xp: (n_rows, n_p) sample points, increasing along each row
    :param array fp: (n_p, n_rows) values
    :return: (n_q, n_rows)
    """
    k_lo, k_hi, w = interp_rows_weights(xq, xp)
    cols = np.arange(xp.shape[0])
    return fp[k_lo, cols]*(1-w) + fp[k_hi, cols]*w
