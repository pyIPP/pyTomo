"""Offline stand-in for an MDSplus server, used by the test suite.

`FakeServer` answers `Connection.get(expr)` from a dict of TDI expression ->
array. The dict is either generated synthetically (`synthetic_d3d_shot`) or
recorded from a real server with `tests/record_mds.py`, so the same tests can
run against replayed real DIII-D data.

`install(server)` puts a fake `MDSplus` module into `sys.modules`, so code that
does `import MDSplus; MDSplus.Connection(host)` (including forked worker
processes) talks to the fake server.
"""
import re
import sys
import types

import numpy as np


class _Result:
    """Minimal MDSplus.Data: `.data()`, and numpy/int/float conversion as used by the TCV code."""
    def __init__(self, value):
        self._value = value

    def data(self):
        return self._value

    def __array__(self, dtype=None, copy=None):
        return np.asarray(self._value, dtype=dtype)

    def __int__(self):
        return int(np.asarray(self._value).item())

    def __float__(self):
        return float(np.asarray(self._value).item())


class FakeServer:
    def __init__(self, signals, rules=()):
        self.signals = dict(signals)
        self.rules = list(rules)  # (regex, callable(match) -> array)
        self.missing = []

    def lookup(self, expr):
        key = expr.strip()
        if key in self.signals:
            return self.signals[key]
        for pattern, func in self.rules:
            m = re.fullmatch(pattern, key)
            if m:
                return func(m)
        self.missing.append(key)
        raise KeyError('fake MDSplus: no data for %s' % key)


class Connection:
    server = None  # FakeServer shared by all connections

    def __init__(self, hostspec='fake', *args, **kwargs):
        self.hostspec = hostspec

    def openTree(self, tree, shot):
        pass

    def closeTree(self, tree, shot):
        pass

    def closeAllTrees(self):
        pass

    def get(self, expr, *args):
        return _Result(Connection.server.lookup(expr))


def install(server):
    mod = types.ModuleType('MDSplus')
    mod.Connection = Connection
    Connection.server = server
    sys.modules['MDSplus'] = mod
    return mod


# ---------------------------------------------------------------- synthetic DIII-D

sys.path.insert(0, __file__.rsplit('/', 1)[0]) if __file__.rsplit('/', 1)[0] not in sys.path else None  # also as tests.fake_mds
from synthetic import (Equilibrium, emissivity, emissivity_pedestal, PROFILES,  # noqa: E402,F401
                       time_trace, line_integrals, r_V)


def efit_signals(eq, shot, tree='EFIT01', t_eq=None, nR=65, nZ=129):
    """gEQDSK/aEQDSK nodes used by machines/DIIID/map_equ.py."""
    t_eq = np.arange(0.1, 6.0, 0.05) if t_eq is None else t_eq
    nt = len(t_eq)
    R = np.linspace(0.84, 2.54, nR)
    Z = np.linspace(-1.6, 1.6, nZ)
    psin = eq.psin(*np.meshgrid(R, Z))  # (nZ, nR)
    psi = eq.psi_axis + psin * (eq.psi_sep - eq.psi_axis)
    nrho = 65
    PSIN = np.linspace(0, 1, nrho)
    g = '\\%s::TOP.RESULTS.gEQDSK.' % tree
    a = '\\%s::TOP.RESULTS.aEQDSK' % tree
    A = '\\%s::TOP.RESULTS.AEQDSK' % tree
    ones = np.ones(nt)
    bdry = np.tile(eq.boundary(), (nt, 1, 1))
    lim = np.loadtxt(__file__.rsplit('/', 2)[0] + '/pytomo/machines/DIIID/SXR/border.txt')
    sig = {
        g + 'R': R, g + 'Z': Z,
        g + 'GTIME': t_eq * 1e3,
        g + 'PSIRZ': np.tile(psi, (nt, 1, 1)) / (2 * np.pi),
        g + 'RMAXIS': ones * (eq.R0 + eq.shift), g + 'ZMAXIS': ones * eq.Z0,
        g + 'BDRY': bdry,
        g + 'SSIMAG': ones * eq.psi_axis / (2 * np.pi),
        g + 'SSIBRY': ones * eq.psi_sep / (2 * np.pi),
        g + 'CPASMA': ones * 1e6, g + 'BCENTR': ones * -2.0, g + 'RZERO': ones * 1.6955,
        g + 'PSIN': PSIN,
        g + 'QPSI': np.tile(1 + 3 * PSIN**2, (nt, 1)),
        g + 'RHOVN': np.tile(np.sqrt(PSIN), (nt, 1)),
        g + 'FPOL': np.tile(-2.0 * 1.6955 * np.ones(nrho), (nt, 1)),
        g + 'LIM': lim,
        '\\%s::TOP.COMMENTS' % tree: 'synthetic',
        a + '.ATIME': t_eq * 1e3,
        a + '.CHISQ': ones * 10.0,
        A + ':CHISQ': ones * 10.0, A + ':CONDNO': ones, A + ':ERROR': ones * 1e-4,
        A + ':TERROR': ones * 1e-4,
    }
    return sig


def sxr_slow_signals(eq, shot, geometry_path, profile='peaked', dt=1e-4, noise=0.002, seed=0):
    """Raw slow poloidal SXR signals [V] PTDATA2("SX90R{P,M}1S{ch}"), inverse of the calibration."""
    from pytomo.machines.DIIID.SXR.load_SXR import xraypaths, get_calib_fact

    rng = np.random.default_rng(seed)
    tvec = np.arange(-0.2, 6.5, dt)
    trace = time_trace(tvec)
    r1, z1, r2, z2, _ = xraypaths(1e6, toroidal=False)
    bright = line_integrals(eq, r1, z1, r2, z2, PROFILES[profile])
    calib = get_calib_fact(shot, geometry_path, toroidal=False)
    # channel order of xraypaths: RP1 1-32, RM1 1-32
    cal = np.r_[calib['90RP1a'], calib['90RP1b'], calib['90RM1a'], calib['90RM1b']]
    volts = bright / cal
    sig = {}
    for icam, cam in enumerate(('90RP1', '90RM1')):
        for ch in range(32):
            i = 32 * icam + ch
            v = volts[i] * trace + noise * rng.standard_normal(tvec.size)
            name = 'PTDATA2("SX%sS%d",%d)' % (cam, ch + 1, shot)
            sig[name] = v.astype(np.float32)
            sig['dim_of(%s)' % name] = tvec * 1e3
    return sig, dict(tvec=tvec, bright=bright, calib=cal)


def sxr_brightness(eq, profile='peaked'):
    """Noise free poloidal SXR brightness [W/m^2] of the 64 channels at full plasma."""
    from pytomo.machines.DIIID.SXR.load_SXR import xraypaths
    r1, z1, r2, z2, _ = xraypaths(1e6, toroidal=False)
    return line_integrals(eq, r1, z1, r2, z2, PROFILES[profile])


def synthetic_d3d(shots, geometry_path):
    """Fake DIII-D database; `shots` maps shot number -> emissivity profile name.

    All shots share the same equilibrium (EFIT node names do not contain the shot)."""
    eq = Equilibrium()
    server = FakeServer({})
    install(server)  # load_SXR imports MDSplus at module level
    server.signals.update(efit_signals(eq, min(shots)))
    for shot, profile in shots.items():
        sxr, _ = sxr_slow_signals(eq, shot, geometry_path, profile)
        server.signals.update(sxr)
    return server, eq
