# Building pyTomo

pyTomo is pure Python, there is no compilation step. The line-of-sight geometry
matrix generator (`pytomo/core/geom_mat_numba.py`) is compiled by Numba on first
use (about 1 s) and cached in `pytomo/core/__pycache__`, or in the user cache
directory (`~/.cache/numba`, or `NUMBA_CACHE_DIR`) if the package is read-only.
If no cache directory is writable it is recompiled in every new process.

### Installation for Development

```bash
cd /path/to/pyTomo
pip install -e .
```

### Requirements

See `requirements-min.txt` (oldest supported versions), `requirements-current.txt`
and `environment.yaml` (conda).

### Cleaning

```bash
./clean_build.sh   # build/, dist/, *.egg-info, __pycache__ incl. the Numba cache
```

### For Conda-forge Feedstock

```yaml
build:
  noarch: python
  script: {{ PYTHON }} -m pip install . -vv
```
