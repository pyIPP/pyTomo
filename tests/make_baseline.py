"""Record reference reconstructions of the synthetic DIII-D SXR shot.

Run once with the unmodified code in the oldest supported environment:
    python -m pytest tests/make_baseline.py -s
"""
import hashlib
import json
import os
import platform
import subprocess
import time

import numpy as np
import scipy

from cases import CASES
from conftest import BASELINE, ROOT, reconstruct, phantom_on_grid


def _provenance():
    """What the baseline was computed from, so a mismatch can be traced to its cause."""
    cfg = os.path.join(ROOT, 'pytomo', 'tomography_D3D.cfg')   # copied into the test home
    git = lambda *a: subprocess.run(['git', '-C', ROOT, *a], capture_output=True, text=True).stdout.strip()
    return dict(settings_sha256=hashlib.sha256(open(cfg, 'rb').read()).hexdigest(),
                git_head=git('rev-parse', '--short', 'HEAD'),
                tree_dirty=bool(git('status', '--porcelain', '--', 'pytomo')),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def test_make_baseline(d3d_server, d3d_sxr):
    _, eq = d3d_server
    _, tok = d3d_sxr
    os.makedirs(BASELINE, exist_ok=True)
    meta = {'_provenance': _provenance()}
    for name, kw in CASES.items():
        t = time.time()
        _, out = reconstruct(tok, **kw)
        dt = time.time() - t
        P = phantom_on_grid(tok, eq, out['tvec'])
        err = np.linalg.norm(out['g'].T - P) / np.linalg.norm(P)
        np.savez_compressed(os.path.join(BASELINE, 'd3d_sxr_%s.npz' % name),
                            g=out['g'].astype(np.float32), retro=out['retro'].astype(np.float32),
                            chi2=out['chi2'], lam0=out['lam0'], tvec=out['tvec'],
                            data=out['data'], error=out['error'], dets=out['dets'])
        meta[name] = dict(phantom_err=float(err), runtime_s=round(dt, 2))
        print(name, meta[name])
    with open(os.path.join(BASELINE, 'meta.json'), 'w') as f:
        json.dump(meta, f, indent=1)
