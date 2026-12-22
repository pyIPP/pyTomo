"""Small mathematical helpers shared across pyTomo."""

import numpy as np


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
