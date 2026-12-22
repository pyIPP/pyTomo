"""Shared fixtures.

All tests run against an isolated HOME (pyTomo writes ~/tomography) and the
offline MDSplus replacement from fake_mds.py, so no database access is needed.
"""
import os
import shutil
import sys
import tempfile

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TESTS = os.path.join(ROOT, 'tests')
for p in (ROOT, TESTS):
    if p not in sys.path:
        sys.path.insert(0, p)

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
os.environ.setdefault('MPLBACKEND', 'Agg')
# pytest-qt must use the same binding as pytomo.gui.qt (PYTOMO_QT=PyQt5 tests the PyQt5 fallback)
os.environ.setdefault('PYTEST_QT_API', os.environ.get('PYTOMO_QT', 'PyQt6').lower())

# isolated home, must be set before pytomo resolves '~'
_HOME = tempfile.mkdtemp(prefix='pytomo_home_')
os.environ['HOME'] = _HOME

import fake_mds  # noqa: E402

D3D_SHOT = 163303           # peaked SXR profile
D3D_SHOT_PEDESTAL = 163304  # pedestal-like SXR profile
D3D_SHOT_HOLLOW = 163305    # hollow SXR profile (negative values without positivity constraint)
SXR_GEOM = os.path.join(ROOT, 'pytomo', 'machines', 'DIIID', 'SXR')
BASELINE = os.path.join(TESTS, 'baseline')


def _prepare_local_files():
    # SXR calibration settings are read from the *local* geometry path (see report)
    dst = os.path.join(_HOME, 'tomography', 'geometry', 'DIIID', 'SXR')
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir(SXR_GEOM):
        if f.endswith('.dat'):
            shutil.copy(os.path.join(SXR_GEOM, f), dst)


@pytest.fixture(scope='session')
def d3d_server():
    _prepare_local_files()
    server, eq = fake_mds.synthetic_d3d({D3D_SHOT: 'peaked', D3D_SHOT_PEDESTAL: 'pedestal',
                                         D3D_SHOT_HOLLOW: 'hollow'},
                                        SXR_GEOM + os.sep)
    return server, eq


def default_inputs(**kw):
    from pytomo import pytomo; from pytomo import config
    inputs = pytomo.loadSetting()
    inputs.update(diagnostic='D3D_SXR', shot=D3D_SHOT, tmin=2.0, tmax=2.05, n_cpu=2,
                  enable_output=False, save_profiles=True)
    inputs.update(kw)
    config.normalize_options(inputs)  # validate solver/ratiosolver/regularization names
    for d in ('tmp_folder', 'output_path'):
        os.makedirs(inputs[d], exist_ok=True)
    config.useCache = False
    config.wrong_dets_pref = np.array([], dtype=int)
    config.wrong_dets_defined = []
    return inputs


def load_d3d_sxr(shot):
    from pytomo.prepare_data import loaddata
    np.random.seed(0)
    inputs = default_inputs(shot=shot)
    tok = loaddata(inputs)
    tok.prepare_tokamak()
    return inputs, tok


_loaded = {}


def _get_d3d_sxr(shot):
    # DIIID keeps its data loader in a module global, so only the most recently
    # created DIIID object returns correct data; reload when switching shots.
    if _loaded.get('shot') != shot:
        _loaded.update(shot=shot, value=load_d3d_sxr(shot))
    return _loaded['value']


@pytest.fixture
def d3d_sxr(d3d_server):
    """DIII-D slow SXR tokamak object with geometry matrix (shared, do not modify)."""
    return _get_d3d_sxr(D3D_SHOT)


@pytest.fixture
def d3d_sxr_pedestal(d3d_server):
    return _get_d3d_sxr(D3D_SHOT_PEDESTAL)


@pytest.fixture
def d3d_sxr_hollow(d3d_server):
    return _get_d3d_sxr(D3D_SHOT_HOLLOW)


def reconstruct(tok, inputs=None, **kw):
    """Run the main reconstruction workflow (as in the CLI) and return its output dict.

    `inputs`: settings used to load `tok` (default: the DIII-D defaults)."""
    from pytomo.main import tomography
    from pytomo import config
    inputs = default_inputs(**dict(dict(shot=tok.shot) if inputs is None else inputs, **kw))
    inputs['tokamak_tmp'] = tok
    config.wrong_dets_pref = np.array([], dtype=int)
    np.random.seed(0)
    output = tomography(inputs, tok)['results']
    return inputs, output


def phantom_on_grid(tok, eq, tvec, profile='peaked'):
    """True emissivity (npix, nt) on the pixel centres, Fortran pixel order as in pyTomo."""
    xc = tok.xgrid + tok.dx / 2
    yc = tok.ygrid + tok.dy / 2
    X, Y = np.meshgrid(xc, yc)
    E = fake_mds.PROFILES[profile](eq.psin(X, Y)).ravel(order='F')
    return E[:, None] * fake_mds.time_trace(np.asarray(tvec))[None, :]


# ---------------------------------------------------------------- AUG and TCV

import fake_aug  # noqa: E402
import fake_tcv  # noqa: E402

AUG_SHOT = 36000   # > 34200: current SXR geometry corrections
TCV_SHOT = 45000   # > 34800: XTOMO 2008 diodes, no stored calibration/geometry corrections
AUG_INPUTS = dict(shot=AUG_SHOT, mag_diag='EQI', mag_exp='AUGD', mag_ed=0, nx=50, ny=84)
TCV_INPUTS = dict(shot=TCV_SHOT, nx=40, ny=80)


@pytest.fixture(scope='session')
def aug_db():
    """(equilibrium, SXR info, BOLO info) of the synthetic AUG shot in the fake shotfile system."""
    return fake_aug.synthetic_aug(AUG_SHOT)


@pytest.fixture(scope='session')
def tcv_db(d3d_server):
    """(equilibrium, XTOMO info, BOLO info); the TCV nodes are added to the fake MDSplus server."""
    server = d3d_server[0]
    tcv_server, eq, xtomo, bolo = fake_tcv.synthetic_tcv(TCV_SHOT)
    server.signals.update(tcv_server.signals)
    server.rules += tcv_server.rules
    fake_mds.install(server)
    TCV_INPUTS['program_path'] = fake_tcv.program_copy()
    return eq, xtomo, bolo


def load_tokamak(**kw):
    """Load data and geometry matrix like the CLI; returns (inputs, tok)."""
    from pytomo.prepare_data import loaddata
    np.random.seed(0)
    inputs = default_inputs(**kw)
    tok = loaddata(inputs)
    tok.prepare_tokamak()
    return inputs, tok


def get_tokamak(**kw):
    # ASDEX (like DIIID) keeps its loader in a module global: keep one object per machine
    key = tuple(sorted(kw.items()))
    name = kw['diagnostic'].split('_')[0]
    if _loaded.get(name, (None,))[0] != key:
        _loaded[name] = key, load_tokamak(**kw)
    return _loaded[name][1]


def phantom_grid(tok, eq, profile, tvec, **trace):
    """True emissivity (npix, nt) on the pixel centres (Fortran order)."""
    import synthetic
    X, Y = np.meshgrid(tok.xgrid + tok.dx / 2, tok.ygrid + tok.dy / 2)
    E = synthetic.PROFILES[profile](eq.psin(X, Y)).ravel(order='F')
    return E[:, None] * synthetic.time_trace(np.asarray(tvec), **trace)[None, :]
