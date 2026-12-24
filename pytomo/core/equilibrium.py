"""Magnetic equilibrium given by the normalized poloidal flux psin(R, Z, t).

Machines provide the flux matrix as loaded from their database (`Tokamak.load_equilibrium`);
everything else (flux surfaces, radial coordinates, rho on the pixel grid) is computed
here from psin. Nothing is cached on disk; splines are kept in memory per time window.

psin = (psi - psi_axis) / (psi_sep - psi_axis): 0 on the magnetic axis, 1 on the separatrix.
"""
import numpy as np
from scipy.interpolate import RectBivariateSpline


class FluxEquilibrium:
    """psin(R, Z) for a sequence of time slices.

    tvec: (nt,) [s];  R: (nR,), Z: (nZ,) [m];  psin: (nt, nR, nZ);  Rmag, Zmag: (nt,) axis [m]
    """

    def __init__(self, tvec, R, Z, psin, Rmag, Zmag):
        order = np.argsort(tvec)
        self.tvec = np.asarray(tvec, dtype=np.float64)[order]
        self.R = np.asarray(R, dtype=np.float64)
        self.Z = np.asarray(Z, dtype=np.float64)
        self.psin = np.asarray(psin, dtype=np.float32)[order]
        self.Rmag = np.asarray(Rmag, dtype=np.float64)[order]
        self.Zmag = np.asarray(Zmag, dtype=np.float64)[order]
        assert self.psin.shape == (len(self.tvec), len(self.R), len(self.Z)), self.psin.shape
        self._splines = {}
        self._mappings = {}
        self._rays = {}

    # ------------------------------------------------------------- time selection
    # linear time interpolation in steps of 1/T_STEPS of the equilibrium time step: bounds the
    # number of distinct equilibria (splines, surfaces) to T_STEPS per interval, however many
    # time slices are reconstructed
    T_STEPS = 20

    def _weights(self, t0, t1=None):
        """Time-slice weights: linear interpolation at t0, or the mean over [t0, t1]."""
        t = self.tvec
        w = np.zeros(len(t))
        if t1 is not None and t1 > t0:
            inside = (t >= t0) & (t <= t1)
            if inside.any():
                w[inside] = 1.0 / inside.sum()
                return w
            t0 = (t0 + t1) / 2
        t0 = np.clip(t0, t[0], t[-1])
        i = min(np.searchsorted(t, t0, side='right'), len(t) - 1)
        if i == 0 or t[i] == t0 or len(t) == 1:
            w[i] = 1
        else:
            f = np.round((t0 - t[i - 1]) / (t[i] - t[i - 1]) * self.T_STEPS) / self.T_STEPS
            w[i - 1], w[i] = 1 - f, f
        return w

    def at(self, t0, t1=None):
        """(spline of psin, R axis, Z axis) at time t0 or averaged over [t0, t1]."""
        w = self._weights(t0, t1)
        key = tuple(np.round(w, 6))
        if key not in self._splines:
            ind = np.flatnonzero(w)
            psin = np.tensordot(w[ind], self.psin[ind], 1)
            spl = RectBivariateSpline(self.R, self.Z, psin)
            self._splines[key] = (spl, w[ind] @ self.Rmag[ind], w[ind] @ self.Zmag[ind])
            if len(self._splines) > 64:  # bound the memory
                self._splines.pop(next(iter(self._splines)))
        return self._splines[key]

    # ---------------------------------------------------------------- evaluation
    def psin_rz(self, R, Z, t0, t1=None):
        """psin at points (R, Z) (any matching shapes); outside the EFIT grid: nan."""
        spl = self.at(t0, t1)[0]
        R, Z = np.broadcast_arrays(R, Z)
        out = spl.ev(R, Z).astype(np.float32)
        outside = (R < self.R[0]) | (R > self.R[-1]) | (Z < self.Z[0]) | (Z > self.Z[-1])
        out[outside] = np.nan
        return out

    def mapping(self, coordinate, t0, t1=None):
        """(rho_pol, rho) of the radial coordinate on a rho_pol grid, memoized per time window."""
        key = (coordinate,) + tuple(np.round(self._weights(t0, t1), 6))
        if key not in self._mappings:
            self._mappings[key] = radial_mapping(self, coordinate, t0, t1)
            if len(self._mappings) > 64:
                self._mappings.pop(next(iter(self._mappings)))
        return self._mappings[key]

    def rays(self, t0, t1=None, n_theta=100, n_ray=400):
        """psin sampled along n_theta rays from the magnetic axis to the grid border,
        memoized per time window (the spline evaluation dominates `surfaces`)."""
        key = (n_theta, n_ray) + tuple(np.round(self._weights(t0, t1), 6))
        if key not in self._rays:
            spl, R0, Z0 = self.at(t0, t1)
            theta = np.linspace(-np.pi, np.pi, n_theta)
            c, s = np.cos(theta), np.sin(theta)
            with np.errstate(divide='ignore'):  # distance from the axis to the grid border
                rmax = np.min([np.where(c > 0, (self.R[-1] - R0) / c, np.inf),
                               np.where(c < 0, (self.R[0] - R0) / c, np.inf),
                               np.where(s > 0, (self.Z[-1] - Z0) / s, np.inf),
                               np.where(s < 0, (self.Z[0] - Z0) / s, np.inf)], 0)
            r = np.linspace(0, 1, n_ray)[None] * rmax[:, None]
            psi = spl.ev(R0 + r * c[:, None], Z0 + r * s[:, None])
            self._rays[key] = R0, Z0, r, c, s, psi
            if len(self._rays) > 64:
                self._rays.pop(next(iter(self._rays)))
        return self._rays[key]

    def surfaces(self, levels, t0, t1=None, n_theta=100, n_ray=400):
        """Contours psin = levels found along rays from the magnetic axis.

        Returns R, Z of shape (n_theta, n_levels), theta from -pi to pi (closed curve).
        Use the first outward crossing of each level. Small decreases near the
        axis or from interpolation noise must not terminate the entire ray.
        Levels not reached on a ray are placed at its maximum sampled flux.
        """
        R0, Z0, r, c, s, psi = self.rays(t0, t1, n_theta, n_ray)
        levels = np.atleast_1d(np.asarray(levels, dtype=np.float64))
        rl = np.empty((n_theta, levels.size))
        for k in range(n_theta):
            p = psi[k] - psi[k, 0]
            # The running maximum locates the first crossing even if the
            # sampled profile has small decreases. Interpolate on the original
            # adjacent samples so a dip cannot create a fictitious crossing.
            envelope = np.maximum.accumulate(p)
            target = levels - psi[k, 0]  # levels are absolute normalized flux
            hi = np.searchsorted(envelope, target, side='left')
            hi = np.clip(hi, 1, n_ray - 1)
            lo = hi - 1
            delta = p[hi] - p[lo]
            fraction = np.divide(target - p[lo], delta,
                                 out=np.zeros_like(levels), where=delta > 0)
            rl[k] = r[k, lo] + np.clip(fraction, 0, 1) * (r[k, hi] - r[k, lo])
            rl[k, levels <= 0] = 0
            rl[k, target > envelope[-1]] = r[k, np.argmax(p)]
        return R0 + rl * c[:, None], Z0 + rl * s[:, None]


def enclosed_volume(R, Z):
    """Volume of revolution enclosed by closed curves R, Z of shape (n_theta, n): sum pi R^2 dZ."""
    R, Z = R[1:], Z[1:]  # the first and the last point coincide
    return np.abs(np.sum(np.pi * ((R + np.roll(R, 1, 0)) / 2) ** 2 * (Z - np.roll(Z, 1, 0)), 0))


def radial_mapping(eq, coordinate, t0, t1=None, n=101):
    """rho_pol grid and the requested radial coordinate on it (rho_pol, r_V or r_a), 0..1."""
    rho_pol = np.linspace(0, 1, n)
    if coordinate == 'rho_pol':
        return rho_pol, rho_pol
    R, Z = eq.surfaces(rho_pol ** 2, t0, t1, n_theta=200)
    if coordinate == 'r_V':
        rho = np.sqrt(enclosed_volume(R, Z) / enclosed_volume(R, Z)[-1])
    elif coordinate == 'r_a':
        a = (R.max(0) - R.min(0)) / 2
        rho = a / a[-1]
    else:
        raise ValueError('unknown radial coordinate %r' % coordinate)
    rho[0] = 0
    return rho_pol, np.maximum.accumulate(rho)


def to_rho_pol(rho, mapping):
    """Convert the radial coordinate to rho_pol; linear continuation above 1."""
    rho_pol, rho_c = mapping
    rho = np.asarray(rho, dtype=np.float64)
    slope = (rho_pol[-1] - rho_pol[-2]) / (rho_c[-1] - rho_c[-2])
    return np.where(rho <= 1, np.interp(rho, rho_c, rho_pol), 1 + (rho - 1) * slope)


def from_rho_pol(rho_pol, mapping):
    """Inverse of to_rho_pol."""
    rp, rho_c = mapping
    rho_pol = np.asarray(rho_pol)
    slope = (rho_c[-1] - rho_c[-2]) / (rp[-1] - rp[-2])
    return np.where(rho_pol <= 1, np.interp(rho_pol, rp, rho_c), 1 + (rho_pol - 1) * slope)
