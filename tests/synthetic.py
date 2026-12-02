"""Analytic plasma used by the fake databases: equilibrium, emissivity phantoms, line integrals.

Machine independent; the fake database modules (fake_mds.py, fake_aug.py, fake_tcv.py)
publish it in the native format of each machine.
"""
import numpy as np


class Equilibrium:
    """Shifted elliptic flux surfaces: R = R0 + d*(1-rho^2) + a*rho*cos(t), Z = Z0 + k*a*rho*sin(t).

    psi = psi_axis + rho^2*(psi_sep-psi_axis) [Wb/rad]; defaults are DIII-D like.
    With `xpoint=(Rx, Zx)` a current filament outside the plasma is added (placed along
    grad(psi) behind the point), which makes (Rx, Zx) a saddle point of psi: a diverted
    equilibrium whose separatrix passes through the X-point.
    """
    R0, Z0, a, kappa, shift = 1.70, 0.02, 0.60, 1.6, 0.05
    psi_axis, psi_sep = -0.30, 0.10  # Wb/rad
    box = (0.9, 2.5, -1.2, 1.2)      # Rmin, Rmax, Zmin, Zmax of the vessel region

    def __init__(self, xpoint=None, filament_distance=0.3, **kw):
        for k, v in kw.items():
            setattr(self, k, v)
        self.xpoint = None
        if xpoint is not None:
            self._add_filament(np.asarray(xpoint, float), filament_distance)

    def _rho2(self, R, Z):
        R, Z = np.broadcast_arrays(np.asarray(R, float), np.asarray(Z, float))
        rho2 = np.zeros_like(R)
        y2 = ((Z - self.Z0) / (self.kappa * self.a))**2
        for _ in range(60):  # fixed point iteration, converges for small shift
            x = (R - self.R0 - self.shift * (1 - np.minimum(rho2, 1))) / self.a
            rho2, old = x**2 + y2, rho2
            if np.array_equal(rho2, old):
                break
        return rho2

    def _psi_core(self, R, Z):
        return self.psi_axis + self._rho2(R, Z) * (self.psi_sep - self.psi_axis)

    def _grad(self, f, R, Z, h=1e-5):
        return np.array([f(R + h, Z) - f(R - h, Z), f(R, Z + h) - f(R, Z - h)]) / (2 * h)

    def _add_filament(self, X, d):
        """Filament c*ln|r-P| on the ray centre->X, P = X + d*n, minus its field at the centre C
        (so the core is little perturbed); c is chosen to cancel grad(psi) at X along n."""
        from scipy.optimize import minimize
        C = np.array([self.R0 + self.shift, self.Z0])
        L = np.linalg.norm(X - C)
        n = (X - C) / L
        g = self._grad(self._psi_core, *X) @ n           # d psi_core/dn at X
        self.filament = X + d * n
        self.filament_v = -n / (L + d)                    # field of ln|r-P| at C
        self.filament_C = C
        self.filament_c = g / (1 / d - 1 / (L + d))
        self.xpoint = X
        # the exact saddle point is close to X (psi_core has a small tangential gradient there)
        gr = lambda p: np.sum(self._grad(self.psi, *p)**2)
        self.xpoint = minimize(gr, X, method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-20)).x
        sgn = np.sign(self.psi_sep - self.psi_axis)
        f = lambda p: float(self.psi(*p))
        self.axis = minimize(lambda p: sgn * f(p), C, method='Nelder-Mead',
                             options=dict(xatol=1e-9, fatol=1e-16)).x
        self.psi_ax_tot, self.psi_x_tot = f(self.axis), f(self.xpoint)

    def psi(self, R, Z):
        """Poloidal flux [Wb/rad] (without the private-flux masking of psin)."""
        psi = self._psi_core(R, Z)
        if self.xpoint is not None:
            R, Z = np.asarray(R, float), np.asarray(Z, float)
            r = np.hypot(R - self.filament[0], Z - self.filament[1])
            lin = (R - self.filament_C[0]) * self.filament_v[0] + (Z - self.filament_C[1]) * self.filament_v[1]
            psi = psi + self.filament_c * (np.log(np.maximum(r, 0.02)) - lin)
        return psi

    def psin(self, R, Z, raw=False):
        """Normalized flux, 0 on axis, 1 on the separatrix.

        For the diverted equilibrium the private flux region below the X-point is
        reflected to psin > 1 (unless raw=True), so profiles of psin are zero there."""
        if self.xpoint is None:
            return self._rho2(R, Z)
        R, Z = np.broadcast_arrays(np.asarray(R, float), np.asarray(Z, float))
        psin = (self.psi(R, Z) - self.psi_ax_tot) / (self.psi_x_tot - self.psi_ax_tot)
        if raw:
            return psin
        n = self.axis - self.xpoint
        private = ((R - self.xpoint[0]) * n[0] + (Z - self.xpoint[1]) * n[1] < 0) & (psin < 1)
        return np.where(private, 2 - psin, psin)

    @property
    def magnetic_axis(self):
        return tuple(self.axis) if self.xpoint is not None else (self.R0 + self.shift, self.Z0)

    @property
    def psi_lcfs(self):
        return self.psi_x_tot if self.xpoint is not None else self.psi_sep

    @property
    def psi_magaxis(self):
        return self.psi_ax_tot if self.xpoint is not None else self.psi_axis

    def boundary(self, n=101):
        """Closed separatrix contour (n points for the limited equilibrium)."""
        if self.xpoint is None:
            t = np.linspace(0, 2 * np.pi, n)
            return np.c_[self.R0 + self.a * np.cos(t), self.Z0 + self.kappa * self.a * np.sin(t)]
        import contourpy
        R = np.linspace(*self.box[:2], 400)
        Z = np.linspace(*self.box[2:], 600)
        lines = contourpy.contour_generator(R, Z, self.psin(*np.meshgrid(R, Z))).lines(1.0)
        line = min(lines, key=lambda l: np.hypot(*(l.mean(0) - self.axis)))
        return np.r_[line, line[:1]]


# ------------------------------------------------------------------ phantoms

def emissivity(psin, amp=1e5):
    """Peaked emissivity profile in W/m^3, zero outside separatrix."""
    return amp * np.maximum(0, 1 - psin) ** 1.5


def emissivity_pedestal(psin, amp=1e5):
    """Broad H-mode like profile with a steep edge gradient at psin ~ 0.95."""
    return amp * (1 - 0.5 * np.minimum(psin, 1)) * 0.5 * (1 - np.tanh((psin - 0.95) / 0.015))


def emissivity_radiation(psin, amp=1e5):
    """Bolometer-like profile: weak core, radiating mantle at psin ~ 0.6-0.9."""
    return amp * (0.3 + psin) * np.maximum(0, 1 - psin**2) ** 1.5 * np.exp(-((psin - 0.75) / 0.35)**2)


def emissivity_hollow(psin, amp=1e5):
    """Hollow profile: empty core, thin radiating shell at rho_pol ~ 0.7 (e.g. impurity
    screening). The smoothing cannot follow it and the unconstrained inversion goes negative."""
    rho = np.sqrt(np.clip(psin, 0, None))
    return amp * np.exp(-((rho - 0.7) / 0.08) ** 2) * (psin < 1)


PROFILES = {'peaked': emissivity, 'pedestal': emissivity_pedestal, 'radiation': emissivity_radiation,
            'hollow': emissivity_hollow}


def time_trace(t, t_on=0.2, t_off=5.0, ramp=0.3):
    """Plasma 'on' between t_on and t_off, linear ramps, used for all channels."""
    return np.clip((t - t_on) / ramp, 0, 1) * np.clip((t_off - t) / ramp, 0, 1)


def phantom(eq, R, Z, profile='peaked', amp=1e5):
    return PROFILES[profile](eq.psin(R, Z), amp)


# ------------------------------------------------------------------ line integrals

def line_integrals(eq, R1, Z1, R2, Z2, func, n=2000):
    """Brightness [W/m^2] = integral of func(psin) along straight chords."""
    s = np.linspace(0, 1, n)[:, None]
    R = R1 + s * (R2 - R1)
    Z = Z1 + s * (Z2 - Z1)
    L = np.hypot(R2 - R1, Z2 - Z1)
    return func(eq.psin(R, Z)).mean(0) * L


def fan_brightness(eq, func, geometry_path, cams, nvirt=15, n=800):
    """Brightness of the lines of sight as pyTomo models them from its geometry files.

    Reads detector_{cam}_x/y.txt (2 columns: start/end; 3 columns: two ends of the
    fan of virtual chords and the pinhole), the optional virt_chord_profile.txt
    weights and the dist_{cam}.txt toroidal offsets (curved chords, R = hypot(x, d*(x-r1)/r1)),
    and integrates func(psin) like geom_mat_setting.virt_chords + geom_mat_gen_cython.
    """
    import os
    prof = os.path.join(geometry_path, 'virt_chord_profile.txt')
    w = np.ones(nvirt)
    if os.path.isfile(prof):
        fk = np.atleast_1d(np.loadtxt(prof))
        w = np.interp(np.linspace(0, 1, nvirt), np.linspace(0, 1, len(fk)), fk)
    w /= w.sum()
    s = (np.arange(n) + 0.5) / n
    out = []
    for c in cams:
        x = np.atleast_2d(np.loadtxt(os.path.join(geometry_path, 'detector_%s_x.txt' % c)))
        y = np.atleast_2d(np.loadtxt(os.path.join(geometry_path, 'detector_%s_y.txt' % c)))
        dfile = os.path.join(geometry_path, 'dist_%s.txt' % c)
        dist = np.atleast_1d(np.loadtxt(dfile)) * np.ones(len(x)) if os.path.isfile(dfile) else np.zeros(len(x))
        for xi, yi, d in zip(x, y, dist):
            r1, z1 = xi[-1], yi[-1]
            if len(xi) == 2 and len(yi) == 2:
                r2, z2, ww = np.r_[xi[0]], np.r_[yi[0]], np.r_[1.0]
            else:
                swap = len(xi) == 3
                a, b = (yi, xi) if swap else (xi, yi)  # b has 3 columns: fan range and pinhole
                da = a[1] - a[0]
                a1, a2 = np.arctan2(b[0] - b[2], da), np.arctan2(b[1] - b[2], da)
                dal = (a1 - a2 + np.pi) % (2 * np.pi) - np.pi
                bv = np.tan(a2 + dal * np.linspace(0, 1, nvirt)) * da + b[2]
                r2, z2 = (bv, a[0] + 0 * bv) if swap else (a[0] + 0 * bv, bv)
                ww = w
            xs = r1 + s[:, None] * (r2 - r1)
            zs = z1 + s[:, None] * (z2 - z1)
            R = np.hypot(xs, d * (xs - r1) / r1)
            out.append(np.sum(ww * func(eq.psin(R, zs)).mean(0) * np.hypot(r2 - r1, z2 - z1)))
    return np.array(out)


def r_V(eq, psin, n=600, box=None):
    """Volume radial coordinate sqrt(V(psin)/V(1)) computed numerically on a fine grid."""
    Rmin, Rmax, Zmin, Zmax = eq.box if box is None else box
    R, Z = np.meshgrid(np.linspace(Rmin, Rmax, n), np.linspace(Zmin, Zmax, n))
    p = eq.psin(R, Z).ravel()
    w = R.ravel()[np.argsort(p)]
    V = np.cumsum(w)
    ps = np.sort(p)
    return np.sqrt(np.interp(psin, ps, V) / np.interp(1, ps, V))


def flux_profiles(eq, psin, n=600):
    """Volume [m^3] and area [m^2] enclosed by the surfaces psin (numerical, fine grid)."""
    Rmin, Rmax, Zmin, Zmax = eq.box
    R, Z = np.meshgrid(np.linspace(Rmin, Rmax, n), np.linspace(Zmin, Zmax, n))
    dA = (Rmax - Rmin) * (Zmax - Zmin) / (n - 1)**2
    p = eq.psin(R, Z).ravel()
    i = np.argsort(p)
    ps = np.sort(p)
    V = np.interp(psin, ps, np.cumsum(2 * np.pi * R.ravel()[i]) * dA)
    A = np.interp(psin, ps, np.arange(1, p.size + 1) * dA)
    return V, A
