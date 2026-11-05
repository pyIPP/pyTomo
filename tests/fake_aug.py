"""Offline stand-in for the ASDEX Upgrade shotfile system and a synthetic AUG shot.

`shotfile` mimics the part of machines/ASDEX/dd.py (libddww via ctypes) used by the
ASDEX loaders and map_equ.py; the shotfiles live in the dict `DB`.
`install()` replaces `pytomo.machines.ASDEX.dd` (and `dd_20180130`, imported by
map_equ.py from the AFS python path) by this module.

`synthetic_aug(shot, eq)` fills DB with
- EQI: equilibrium in the native format: PFM psi(R,z,t) matrix on the Ri/Zj grid,
  PFxx, SSQ/SSQnam, PFL/TFLx/Vol/Area/... profiles, plus FPG (fast axis/shape signals),
- CSX/SSX: slow SXR calibration (geometry, ADC calibration, status) and raw int16 signals
  computed as line integrals of a known emissivity along the real camera geometry
  (machines/ASDEX/SXR/detector_*.txt), inverse of the MULTIA/SHIFTB calibration,
- BLC/BLB: foil bolometer geometry (machines/ASDEX/BOLO/detector_*.txt) and calibrated
  powers, divided by the ad hoc channel corrections that loader_BOLO applies.
"""
import os
import sys
import tempfile
import types
from collections import OrderedDict

import numpy as np

from synthetic import Equilibrium, PROFILES, time_trace, fan_brightness, flux_profiles

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASDEX_PATH = os.path.join(ROOT, 'pytomo', 'machines', 'ASDEX')


class Shotfile:
    def __init__(self, edition=1):
        self.objects = {}    # signals, signal groups, time and area bases
        self.timebase = {}   # object -> its time base
        self.areabase = {}
        self.params = {}     # parameter set -> {parameter: value}
        self.edition = edition


DB = {}  # (experiment, diagnostic, shot) -> Shotfile


def _cut(x, nbeg, nend):
    """1-based inclusive index range along the first axis, as in libddww."""
    if x is None:
        return None
    return x[max(1, int(nbeg)) - 1:int(min(len(x), nend))]


class shotfile:
    """API of machines/ASDEX/dd.shotfile, restricted to what pyTomo calls."""

    def __init__(self):
        self.sf = None
        self.edition = 0
        self.units = None

    def Open(self, diagname, shotnumber, experiment='AUGD', edition=0):
        self.sf = DB.get((experiment, diagname, int(shotnumber)))
        if self.sf is not None:
            self.edition = self.sf.edition
        return self.sf is not None

    def Close(self):
        self.sf = None

    def cShotNr(self, experiment, diagname, shotnumber):
        shots = [s for e, d, s in DB if e == experiment and d == diagname and s <= shotnumber]
        return max(shots) if shots else 0

    def GetNames(self):
        return list(self.sf.objects) + list(self.sf.params)

    def GetSignal(self, signame, cal=False, nbeg=0, nend=np.inf):
        return _cut(self.sf.objects.get(signame), nbeg, nend)

    def GetSignalCalibrated(self, name, nbeg=1, nend=np.inf):
        return self.GetSignal(name, True, nbeg, nend)

    def GetSignalGroup(self, name, nbeg=1, nend=np.inf):
        return self.GetSignal(name, False, nbeg, nend)

    def GetSignalGroupCalibrated(self, name, nbeg=1, nend=np.inf):
        return self.GetSignal(name, True, nbeg, nend)

    def GetTimebase(self, signame, nbeg=1, nend=np.inf):
        return _cut(self.sf.objects.get(self.sf.timebase.get(signame, signame)), nbeg, nend)

    def GetAreabase(self, signame, nbeg=1, nend=np.inf):
        return _cut(self.sf.objects.get(self.sf.areabase.get(signame, signame)), nbeg, nend)

    def GetParameter(self, set_name, par_name):
        p = self.sf.params.get(set_name, {}).get(par_name)
        return None if p is None else np.asarray(p)  # numpy types, as from ctypes buffers


def install():
    mod = types.ModuleType('dd')
    mod.shotfile = shotfile
    import pytomo.machines.ASDEX as pkg
    sys.modules['pytomo.machines.ASDEX.dd'] = mod
    sys.modules['dd_20180130'] = mod  # map_equ.py imports it from the AFS python path
    pkg.dd = mod
    return mod


def _add(diag, shot, exp='AUGD'):
    sf = DB[(exp, diag, shot)] = Shotfile()
    return sf


# ------------------------------------------------------------------ equilibrium

def aug_equilibrium(**kw):
    """AUG-like analytic equilibrium (psi decreasing outwards as in AUG EQI)."""
    p = dict(R0=1.65, Z0=0.07, a=0.48, kappa=1.65, shift=0.04, psi_axis=0.25, psi_sep=0.05,
             box=(1.0, 2.25, -1.25, 1.2))
    p.update(kw)
    return Equilibrium(**p)


def add_equilibrium(shot, eq, t_eq, diag='EQI', nrho=41):
    """EQI/EQH shotfile as read by map_equ.equ_map (and FPG, formerly used by mag_equ)."""
    sf = _add(diag, shot)
    nt = len(t_eq)
    Ri = np.linspace(0.75, 2.67, 65)
    Zj = np.linspace(-1.504, 1.504, 129)
    psi = eq.psi(*np.meshgrid(Ri, Zj, indexing='ij'))  # (nR, nZ)
    psi_ax, psi_x = eq.psi_magaxis, eq.psi_lcfs
    Rmag, Zmag = eq.magnetic_axis
    bnd = eq.boundary()
    tile = lambda x: np.tile(np.asarray(x, np.float32)[..., None], nt)
    sf.objects.update(time=np.asarray(t_eq, np.float32),
                      Ri=tile(Ri), Zj=tile(Zj), PFM=tile(psi),
                      IpiPSI=np.ones(nt, np.float32) * 1e6)
    # PFxx: axis, active X-point/limiter, other (inactive) X-points
    PFxx = [psi_ax, psi_x, psi_x + 0.5 * (psi_x - psi_ax), psi_x + 0.6 * (psi_x - psi_ax), 0]
    sf.objects['PFxx'] = tile(PFxx)
    ssq = OrderedDict(Rmag=Rmag, Zmag=Zmag, ahor=(np.ptp(bnd[:, 0])) / 2, bver=np.ptp(bnd[:, 1]) / 2,
                      Zunt=bnd[:, 1].min(), Zoben=bnd[:, 1].max(), Rin=bnd[:, 0].min(), Raus=bnd[:, 0].max())
    sf.objects['SSQ'] = tile(list(ssq.values()))
    sf.objects['SSQnam'] = np.array([list(k.ljust(8)) for k in ssq], dtype='S1').T  # (8, nssq)
    psin = np.linspace(0, 1, nrho)
    V, A = flux_profiles(eq, psin)
    V[0] = A[0] = 0
    dpsi = psi_x - psi_ax
    pairs = lambda f, df: tile(np.c_[f, df].ravel())  # (prof, dprof/dpsi) interleaved
    sf.objects.update(
        PFL=tile(psi_ax + psin * dpsi), TFLx=tile(0.5 * psin * (1 + psin)),
        Qpsi=tile(1 + 3 * psin**2), FFP=tile(0.1 * (1 - psin)),
        Vol=pairs(V, np.gradient(V, psin) / dpsi), Area=pairs(A, np.gradient(A, psin) / dpsi),
        Pres=pairs(1e5 * (1 - psin), -1e5 / dpsi * np.ones(nrho)), Jpol=pairs(np.ones(nrho), np.zeros(nrho)))
    # FPG: fast magnetic axis and shape (used to renormalize the flux surfaces)
    fpg = _add('FPG', shot)
    tf = np.arange(0, t_eq[-1] + 1e-6, 1e-3)
    one = np.ones_like(tf, dtype=np.float32)
    fpg.objects.update(TIMEF=tf, Rmag=Rmag * one, Zmag=Zmag * one, ahor=ssq['ahor'] * one, bver=ssq['bver'] * one)
    for k in ('Rmag', 'Zmag', 'ahor', 'bver'):
        fpg.timebase[k] = 'TIMEF'


# ------------------------------------------------------------------ SXR

def _repo_cams(path):
    """Pinhole, central end point and half opening angle of each (sub)camera's LOS from repo files."""
    cams = OrderedDict()
    for f in sorted(os.listdir(path)):
        if f.startswith('detector_') and f.endswith('_x.txt'):
            c = f[9:-6]
            x = np.atleast_2d(np.loadtxt(os.path.join(path, f)))
            y = np.atleast_2d(np.loadtxt(os.path.join(path, f.replace('_x', '_y'))))
            p = np.c_[x[:, -1], y[:, -1]]
            e = np.c_[x[:, :-1].mean(1), y[:, :-1].mean(1)]
            # half angle between the two edge rays of the fan
            e1 = np.c_[x[:, 0], y[:, 0]] - p
            e2 = np.c_[x[:, -2], y[:, -2]] - p
            th = np.abs(np.arctan2(e1[:, 1], e1[:, 0]) - np.arctan2(e2[:, 1], e2[:, 0])) / 2
            cams[c] = p, e, np.median(th)
    return cams


def add_sxr(shot, eq, profile='peaked', t=(-0.05, 2.6), fs=5e3, t_on=0.2, t_off=5.0,
            noise_counts=2.0, seed=1, broken=('G_005',), other_filter=('J_011',)):
    """CSX (calibration/geometry) and SSX (slow, 5 kHz, int16) shotfiles of the SXR cameras."""
    from pytomo.machines.ASDEX.SXR.get_sxr import loader_SXR
    rng = np.random.default_rng(seed)
    geom_path = os.path.join(ASDEX_PATH, 'SXR')
    pos_corr = dict(np.loadtxt(os.path.join(geom_path, 'det_pos_corr_2019_1.txt'),
                               dtype={'names': ('det', 'angle'), 'formats': ('U2', 'f4')}))
    csx = _add('CSX', shot)
    Dx, Delta, Dy = 0.96, 14.0, 4.6  # mm, detector width, focal length, detector length
    n_cam = {}
    for isub, (sub, (p, e, th)) in enumerate(_repo_cams(geom_path).items()):
        cam = sub[0]
        alpha = np.arctan2(e[:, 1] - p[:, 1], e[:, 0] - p[:, 0]) - np.deg2rad(pos_corr.get(sub, 0))
        L = np.hypot(*(e - p).T)
        # loader_SXR.load_geom: tan(theta) = (Dx+Px)/(2*Delta)
        Px = max(0.05, 2 * Delta * np.tan(th) - Dx)
        camangle = 10.0 * isub + 5  # identical within a subcamera, splits H -> H1, H2, H3
        for j in range(len(p)):
            n_cam[cam] = n_cam.get(cam, 0) + 1
            los = '%s_%03d' % (cam, n_cam[cam])
            m0 = 30 * (1 + 0.5 * rng.random())  # W/m^2 per ADC count
            csx.params['C' + los] = {
                'SX_DIAG': np.array(list('SXA' if cam < 'J' else 'SXB'), dtype='S1'),
                'Tor_Pos': 0.0, 'RPINHOLE': p[j, 0], 'ZPINHOLE': p[j, 1],
                'REND': p[j, 0] + L[j] * np.cos(alpha[j]), 'ZEND': p[j, 1] + L[j] * np.sin(alpha[j]),
                'D_Width': Dx, 'D_Length': Dy, 'THETA': camangle, 'CAMANGLE': camangle, 'D_Gap': 0.1,
                'P_Width': Px, 'P_Length': 5.0, 'Foc_Len': Delta,
                'ADDRESS': 256 if los in broken else 1, 'SampFreq': 2e6,
                'FILT-MAT': np.array(b'Be'), 'THICKNES': 1e-4 if los in other_filter else 75e-6,
                'ADCrange': 4095, 'NCALSTEP': 4,
                'MULTIA00': m0, 'MULTIA01': 1.0, 'MULTIA02': 1.0, 'MULTIA03': 1.0,
                'SHIFTB00': -100 * m0, 'SHIFTB01': 0.0, 'SHIFTB02': 0.0, 'SHIFTB03': 0.0}
    csx.params['CT_001'] = dict(csx.params['C' + los], SX_DIAG=np.array(list('OOO'), dtype='S1'))

    ssx = _add('SSX', shot)
    tvec = np.arange(t[0], t[1], 1 / fs)
    tvec2 = tvec[::5]
    ssx.objects.update(time=tvec, time2=tvec2)

    # geometry exactly as pyTomo builds it from the CSX parameters
    tmp = tempfile.mkdtemp(prefix='aug_sxr_geom_')
    sxr = loader_SXR(shot, tmp, shotfile())
    sxr.load_geom(geom_path)
    os.symlink(os.path.join(geom_path, 'virt_chord_profile.txt'), os.path.join(tmp, 'virt_chord_profile.txt'))
    bright = fan_brightness(eq, PROFILES[profile], tmp, sxr.detectors_dict)
    true_bright = bright.copy()
    # fake detector defect undone by loader_SXR.hardcoded_corrections (shot > 34000)
    bright[sxr.cam_ind['L'][-3:]] *= np.r_[1.1, 1.2, 1.4]

    trace = time_trace(tvec, t_on, t_off)
    for i, los in enumerate(sxr.all_los):
        par = csx.params['C' + los]
        counts = bright[i] * trace / par['MULTIA00'] + 100 + noise_counts * rng.standard_normal(tvec.size)
        ssx.objects[los] = np.clip(np.round(counts), 1, 4094).astype(np.int16)
        ssx.objects[los + '_Sn'] = np.full(tvec2.size, noise_counts, dtype=np.int16)
        ssx.timebase[los], ssx.timebase[los + '_Sn'] = 'time', 'time2'
    return dict(bright=true_bright, all_los=sxr.all_los, detectors_dict=sxr.detectors_dict)


# ------------------------------------------------------------------ bolometers

BOLO_FAN_START = {'FLX': (1.899, -0.945), 'FDO': (1.473, -1.173), 'FDI': (1.313, -1.148)}


def add_bolo(shot, eq, profile='radiation', t=(-0.05, 2.6), fs=2.5e3, t_on=0.2, t_off=5.0,
             noise=0.002, seed=2, nan_channel=('FVC', 10)):
    """BLC (geometry) and BLB (calibrated powers 'powF..' [W/m^2]) shotfiles of the foil bolometers."""
    from pytomo.machines.ASDEX.BOLO.get_bolo import loader_BOLO
    rng = np.random.default_rng(seed)
    geom_path = os.path.join(ASDEX_PATH, 'BOLO')
    blc = _add('BLC', shot)
    for cam, (p, e, _) in _repo_cams(geom_path).items():
        n = len(p)
        if cam in BOLO_FAN_START:  # loader_BOLO.load_geom moves the LOS start to the fan centre
            p = e
        blc.params[cam] = {'active': np.ones(n, bool), 'P_Blende': np.zeros(n), 'delta': np.zeros(n),
                           'R_Blende': p[:, 0], 'z_Blende': p[:, 1], 'R_end': e[:, 0], 'z_end': e[:, 1],
                           'N_chan': n, 'RAW': np.array([b'raw'] * n)}
    blc.params['FEC'] = dict(blc.params['FVC'], active=np.zeros(29, bool))  # inactive camera

    blb = _add('BLB', shot)
    tvec = np.arange(t[0], t[1], 1 / fs)
    cams = [c for c in blc.params if c != 'FEC']
    for c in cams:
        blb.objects['tim' + c] = tvec
        blb.objects['pow' + c] = np.ones((tvec.size, blc.params[c]['N_chan']), np.float32)
        blb.timebase['pow' + c] = 'tim' + c
    # channel factors of the ad hoc corrections in loader_BOLO.get_data (fake detector defects)
    bolo = loader_BOLO(shot, tempfile.mkdtemp(prefix='aug_bolo_geom_'), shotfile())
    corr = bolo.get_data(1.0, 1.01)[1].mean(0)
    bolo.load_geom(geom_path)
    for f in ('virt_chord_profile.txt',):
        os.symlink(os.path.join(geom_path, f), os.path.join(bolo.geometry_path, f))
    bright = fan_brightness(eq, PROFILES[profile], bolo.geometry_path, bolo.activ_cam)

    trace = time_trace(tvec, t_on, t_off)
    for c in cams:
        ind = bolo.cam_ind[c]
        sig = (bright[ind] / corr[ind])[None] * trace[:, None]
        sig += noise * bright.max() * rng.standard_normal(sig.shape)
        if c == nan_channel[0]:
            sig[:, nan_channel[1]] = np.nan  # broken channel
        blb.objects['pow' + c] = sig.astype(np.float32)
    return dict(bright=bright, all_los=bolo.all_los, detectors_dict=bolo.detectors_dict, corr=corr)


def synthetic_aug(shot, eq=None, t_eq=np.linspace(0.1, 2.9, 6), sxr_profile='peaked',
                  bolo_profile='radiation'):
    """Fake AUG database with one synthetic shot; returns (equilibrium, sxr info, bolo info)."""
    install()
    eq = aug_equilibrium() if eq is None else eq
    add_equilibrium(shot, eq, t_eq)
    sxr = add_sxr(shot, eq, sxr_profile)
    bolo = add_bolo(shot, eq, bolo_profile)
    return eq, sxr, bolo
