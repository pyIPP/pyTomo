"""Synthetic TCV shot served by the fake MDSplus server (fake_mds.FakeServer).

- LIUQE equilibrium nodes read by machines/TCV/get_psi.py: psi(R,Z,t) matrix
  (\\results::psi, zero on the LCFS) with its R, Z, t dimensions, psi_axis, axis and LCFS contour,
- XTOMO: raw int16 D-tAcq channels (\\atlas::dt196_xtomo_00N:channel_KKK) and amplifier gains,
  computed from line integrals of a known emissivity along the real chords
  (XTOMO/cat_defaults2008_2.mat with geom_corrections.txt) and the inverse of the calibration
  in get_xtomo.py; the cabling permutation and the reversed camera I are emulated,
- BOLO: \\base::bolo:source voltages, gains, calibration, etendue and tau (BOLO/get_bolo.py).

TCV writes caches and geometry files into its program directory, so the tests run
on a copy of machines/TCV (`program_copy`).
"""
import os
import re
import shutil
import tempfile
import types

import numpy as np

import fake_mds
from synthetic import Equilibrium, PROFILES, time_trace, fan_brightness, line_integrals

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TCV_PATH = os.path.join(ROOT, 'pytomo', 'machines', 'TCV')
CONVFACT = 2 * 10. / (2**16 - 2.)   # V per ADC count, as in mds_data.mds_load


def program_copy():
    """Program path with a private copy of machines/TCV (TCV writes into it)."""
    dst = tempfile.mkdtemp(prefix='pytomo_tcv_')
    shutil.copytree(TCV_PATH, os.path.join(dst, 'machines', 'TCV'),
                    ignore=shutil.ignore_patterns('*.pdf', 'DMPX', 'AXUV/geom_*'))
    return dst


def tcv_equilibrium(**kw):
    p = dict(R0=0.88, Z0=0.05, a=0.24, kappa=1.45, shift=0.02, psi_axis=-0.06, psi_sep=0.0,
             box=(0.62, 1.14, -0.75, 0.75))
    p.update(kw)
    return Equilibrium(**p)


def liuqe_signals(eq, t_eq):
    """\\results nodes of LIUQE; MDSplus returns arrays with reversed dimension order."""
    R = np.linspace(0.61, 1.14, 28)
    Z = np.linspace(-0.75, 0.75, 65)
    psi = eq.psi(*np.meshgrid(R, Z)) - eq.psi_lcfs   # (nZ, nR), zero on the LCFS
    nt = len(t_eq)
    bnd = eq.boundary(129)[::-1]   # clockwise, as GetRhoContours expects
    Rax, Zax = eq.magnetic_axis
    one = np.ones(nt, np.float32)
    return {r'dim_of(\results::psi,2)': np.asarray(t_eq, np.float32),
            r'dim_of(\results::psi,0)': R.astype(np.float32),
            r'dim_of(\results::psi,1)': Z.astype(np.float32),
            r'\results::psi': np.tile(psi.astype(np.float32), (nt, 1, 1)),
            r'\results::psi_axis': one * (eq.psi_magaxis - eq.psi_lcfs),
            r'\results::r_axis': one * Rax, r'\results::z_axis': one * Zax,
            r'\results::r_contour': np.tile(bnd[:, 0].astype(np.float32), (nt, 1)),
            r'\results::z_contour': np.tile(bnd[:, 1].astype(np.float32), (nt, 1))}


def _sliced(arrays):
    """Rule for '_x=raw_of(node:channel_KKK)[a:b:c]' (TDI range, inclusive end)."""
    def get(m):
        x = arrays[(int(m.group(1)), int(m.group(2)))]
        if m.group(3) is None:
            return x
        a, b, c = int(m.group(3)), int(m.group(4)), int(m.group(5))
        return x[a:b + 1:c]
    return get


def xtomo_signals(eq, shot, profile='peaked', t=(-0.05, 1.4), fs=5e3, t_on=0.2, t_off=1.6,
                  noise_counts=3, seed=3, dead=(47,)):
    """Raw XTOMO data, gains and the expected (true) brightness in pyTomo's channel order."""
    from scipy.io import loadmat
    from pytomo.machines.TCV.TCV import TCV
    from pytomo.machines.TCV.XTOMO import get_xtomo

    rng = np.random.default_rng(seed)
    path = os.path.join(TCV_PATH, 'XTOMO')
    geom = loadmat(os.path.join(path, 'cat_defaults2008_2.mat'))

    # chords as TCV.XTOMO/LOSextend build them (geom_corrections.txt angles)
    tmp = tempfile.mkdtemp(prefix='tcv_xtomo_geom_')
    for f in ('geom_corrections.txt', 'virt_chord_profile.txt'):
        shutil.copy(os.path.join(path, f), tmp)
    stub = types.SimpleNamespace(geometry_path=tmp, shot=shot, input_diagn='XTOMO')
    cams = [chr(ord('A') + i) for i in range(10)]
    for i, cam in enumerate(cams):
        ind = np.r_[20 * i:20 * (i + 1)]
        TCV.LOSextend(stub, cam, geom['xchord'][:, ind].T / 100, geom['ychord'][:, ind].T / 100)
    bright = fan_brightness(eq, PROFILES[profile], tmp, cams)

    # amplifier gains 10**k per camera, chosen for signals of a few volts
    sig = {}
    eta = get_xtomo.TOMOCal(shot)
    calib0 = geom['angfact'].flatten(order='F') / eta * 4 * np.pi * 3.63 / 2.2e5 / geom['corfact'].flatten(order='F')
    k = np.round(np.log10(3.0 / np.array([np.max(bright[20 * i:20 * (i + 1)] / calib0[20 * i:20 * (i + 1)])
                                          for i in range(10)])))
    for ic in range(10):
        for idd in range(20):
            sig[r'\vsystem::tcv_publicdb_i["XTOMO_AMP:%.3d_%.3d"]' % (ic + 1, idd + 1)] = np.int32(k[ic])
    calib = calib0 / np.repeat(10.0**k, 20)   # G is constant within a camera (cabling permutes within cameras)

    # what dget_xtomo must return so that TCV.XTOMO's corrections give `bright`
    loaded = bright.copy()
    edges = np.r_[np.arange(200)[::20], np.arange(200)[19::20]]
    loaded[edges] *= 1.1                       # TCV.XTOMO divides the edge diodes by 1.1
    loaded[160:180] = loaded[179:159:-1]       # camera I is wired in reverse order
    volts = loaded / calib

    tvec = np.arange(t[0], t[1], 1 / fs)
    trace = time_trace(tvec, t_on, t_off)
    INDEX = np.r_[0:20, 39:19:-1, 59:39:-1, 60:80, 80:100, 119:99:-1, 139:119:-1, 140:160, 179:159:-1, 199:179:-1]
    raw = {}
    for j in range(200):
        counts = 200 + volts[j] / CONVFACT * trace
        if j in dead:
            counts = 200 + 0 * trace           # no signal, no noise
        else:
            counts = counts + noise_counts * rng.standard_normal(tvec.size)
        ch = INDEX[j]                          # dget_xtomo: all_data = raw[:, INDEX]
        raw[(ch // 96 + 1, ch % 96 + 1)] = np.round(counts).astype(np.int16)
    sig[r'_t=dim_of(\atlas::dt196_xtomo_001:channel_001)'] = tvec
    rules = [(r'_x=raw_of\(\\atlas::dt196_xtomo_(\d{3}):channel_(\d{3})\)(?:\[(\d+):(\d+):(\d+)\])?', _sliced(raw))]
    return sig, rules, dict(bright=bright, tvec=tvec, calib=calib)


def bolo_signals(eq, shot, profile='radiation', t=(-0.05, 1.4), fs=2e3, t_on=0.2, t_off=1.6,
                 noise=1e-3, seed=4, dead=(5,)):
    """\\base::bolo nodes read by BOLO/get_bolo.py; brightness along its straight chords."""
    from pytomo.machines.TCV.AXUV.get_axuv import axuv_calc_los, axuv_detectorpos
    rng = np.random.default_rng(seed)
    g = axuv_calc_los(axuv_detectorpos('BOLO'))
    bright = line_integrals(eq, g.xchord[0], g.ychord[0], g.xchord[1], g.ychord[1], PROFILES[profile])
    nch = bright.size
    gains = np.full(nch, 10.0)
    calibration = 1 + 0.2 * rng.random(nch)
    etend = 1e-7 * (1 + rng.random(nch))
    calib = gains * calibration * etend * 9.4 * 0.0015 * 0.004     # get_bolo: raw.convfact
    tvec = np.arange(t[0], t[1], 1 / fs)
    volts = (bright * calib)[:, None] * time_trace(tvec, t_on, t_off)[None]   # get_bolo: data = V/calib
    volts += noise * volts.max() * rng.standard_normal(volts.shape) + 0.01      # + offset
    volts[list(dead)] = 0.0                  # disconnected channel
    sig = {r'\base::bolo:source': volts.astype(np.float32),     # (nch, nt), transposed by get_bolo
           r'\base::bolo:gains': gains, r'\base::bolo:calibration': calibration,
           r'\base::bolo:geom_fact': etend, r'\base::bolo:tau': np.full(nch, 0.05),
           r'dim_of(\base::bolo:signals)': tvec, 'timing("401")': -0.04}
    return sig, dict(bright=bright, tvec=tvec, geometry=g)


def timer_rule():
    # \vsystem::timers_diagdb_r["TIMER_86x:ABSOLUTE"], impurity injection timers: none fired
    return (r'\\vsystem::timers_diagdb_r\["TIMER_86.:ABSOLUTE"\]', lambda m: np.float32(-1))


def synthetic_tcv(shot, eq=None, t_eq=np.linspace(0.1, 1.3, 7), xtomo_profile='peaked',
                  bolo_profile='radiation'):
    """Fake TCV MDSplus server with one synthetic shot; returns (server, eq, xtomo info, bolo info)."""
    eq = tcv_equilibrium() if eq is None else eq
    server = fake_mds.FakeServer({'$shot': np.int32(shot)}, [timer_rule()])
    fake_mds.install(server)
    server.signals.update(liuqe_signals(eq, t_eq))
    sig, rules, xtomo = xtomo_signals(eq, shot, xtomo_profile)
    server.signals.update(sig)
    server.rules += rules
    sig, bolo = bolo_signals(eq, shot, bolo_profile)
    server.signals.update(sig)
    return server, eq, xtomo, bolo
