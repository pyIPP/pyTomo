# pyTomo

Tomographic reconstruction of line-integrated plasma diagnostics (soft X-ray cameras,
bolometers) on tokamaks. The emissivity on a rectangular pixel grid is found by
Tikhonov-regularized inversion with smoothing along the magnetic flux surfaces
(minimum Fisher information and related methods), with the regularization parameter
chosen automatically (GCV) for every time slice.

DIII-D is the reference implementation; ASDEX Upgrade and TCV are supported as well.

| machine | diagnostics (`-t` / `diagnostic =`) |
|---|---|
| DIII-D | `D3D_SXR`, `D3D_SXR_fast`, `D3D_BOLO`, `D3D_DISRAD` |
| ASDEX Upgrade | `AUG_SXR`, `AUG_SXR_fast`, `AUG_BOLO`, `AUG_AXUV` |
| TCV | `TCV_XTOMO`, `TCV_AXUV`, `TCV_BOLO`, `TCV_DMPX`, `TCV_FIR`, `TCV_XTEPRO` |

Golem, COMPASS, JET and Tore Supra are kept in `pytomo/machines/` but are unmaintained and untested.

## Installation

Requires Python >= 3.12 and the SuiteSparse library (CHOLMOD, used through scikit-sparse).

```bash
# Debian/Ubuntu: sudo apt install libsuitesparse-dev     (conda: suitesparse)
pip install -e ".[gui,test]"          # add "mds" for MDSplus database access
```

`environment.yaml` creates a conda environment. Tested versions are pinned in
`requirements-min.txt` (oldest supported: NumPy 1.26, SciPy 1.13, Matplotlib 3.8) and
`requirements-current.txt` (NumPy 2.x). The GUI uses PyQt6, or PyQt5 when it is already
loaded by the host application (override with `PYTOMO_QT=PyQt5`).

There is no compilation step. The geometry matrix generator is compiled by Numba on first use
and cached (`__pycache__`, or `NUMBA_CACHE_DIR`).

## Usage

```bash
pytomo                                    # GUI with the last settings
pytomo 163303 -t D3D_SXR -G               # GUI for a shot
pytomo 163303 -t D3D_SXR --tmin 2 --tmax 2.1 -R 1    # reconstruct from the command line
pytomo 163303 -t D3D_BOLO                 # bolometers with their default options
pytomo --help
```

The command line writes `Emissivity_<tmin>-<tmax>_<shot>.npz` to the output path
(`-o`, disable with `--no_export`). It contains the emissivity `gres` (ny, nx, nt) as float16
with the scale `gres_norm` (emissivity = `gres * gres_norm`), `tvec`, the pixel centres
`rvec`, `zvec`, the boundary mask and the settings used:

```python
d = np.load('Emissivity_2.000-2.100_163303.npz', allow_pickle=True)
emiss = d['gres'].astype(np.float32) * d['gres_norm']
```

In the GUI the **Main** tab shows the measured and retrofitted brightness and the emissivity;
the slider scrolls through the time slices. The **Output** tab exports the data (.npz),
a PDF of the current frame (all frames as pages with "Separated plots") and a movie.
Postprocessing, asymmetry, sawtooth (with an interactive detection threshold) and impurity
analyses have their own tabs; their plots are interactive Matplotlib figures (zoom, pan,
save). The impurity analysis needs radiation models (`Bremsstrahlung_<shot>.npz` in the
geometry folder or its `radiation/` subfolder; example for DIII-D shot 174079). **Configuration...** on the Input tab opens all
entries of the configuration file (Apply for this session, Save to write the file).

## Configuration

Settings are read from `~/tomography/tomography.cfg`, created on first start from
`pytomo/tomography_<machine>.cfg`. Precedence: configuration file < diagnostic defaults
(`config.DIAGNOSTIC_DEFAULTS`, e.g. the bolometer options for `D3D_BOLO`) < command line.

Main algorithm options (names; the old numeric codes are still accepted):

| option | values |
|---|---|
| `solver` | `svd2` (default; decomposition shared by all regularization levels), `qr` |
| `regularization` | `mfi_aniso` (default), `mfi_iso`, `mdiff_aniso`, `mdiff_iso`, `mngr_aniso`, `mngr_iso`, `max_entropy`, `imgesson` |
| `danis` | anisotropy: smoothing along vs. across the flux surfaces (default 4) |
| `lambda_solver` | `gcv` (default), `chi2`, `press`, or a fixed value 0-1 |
| `pedestal` | pedestal-aware regularization: radial position of the pedestal top (e.g. `0.93`), `0` = off |
| `solver_precision` | `float64` (default) or `float32` for the decomposition |
| `positive_constrain` | exact non-negative solution (constrained regularized least squares) |

The magnetic equilibrium is the poloidal flux matrix psi(R, Z, t) of the machine database
(EFIT, EQI/EQH, LIUQE). Flux surfaces and radial coordinates (`rho_pol`, `r_V`, `r_a`) are
computed from it in memory (`pytomo/core/equilibrium.py`); nothing is cached on disk.

## Package layout

```
pytomo/
  pytomo.py         command line, settings      main.py        reconstruction workflow
  tokamak.py        base class of machines      prepare_data.py   diagnostic selection, data loading
  config.py         option names, diagnostics   make_graphs.py    plots and result export
  core/             solvers (linear_methods), regularization matrices (mat_deriv_B),
                    equilibrium, geometry matrix (Numba), sparse Cholesky adapter, phantoms
  machines/         DIIID, ASDEX, TCV (+ unmaintained JET, COMPASS, golem, toresupra)
  gui/              main window, embedded plots, data preprocessing window, Qt binding selection
  analysis/         sawtooth detection, asymmetries, impurity analysis
  utils/            Zernike polynomials, progress bars, ASCII export
tests/              offline test suite (synthetic shots, fake databases)
tools/              benchmark, refactoring tools used during the modernization
```

## Tests

```bash
python -m pytest            # ~3 min, fully offline
```

The tests use synthetic shots served by fake MDSplus / AUG shotfile back ends with known
phantom emissivities, so the reconstructions are checked against the truth, not only
against earlier results. See `tests/README.md`. GitHub Actions runs the suite on every pull
request with the oldest and the current supported libraries, plus the downstream
`pyspecview/roto_tomo` tests.

## Development

- Keep changes small and the numerics recognizable; many routines follow the original
  MATLAB code and papers (variable names included).
- Add a test with a synthetic case for every fix or feature; regenerate `tests/baseline/`
  only for intended changes of results (`python -m pytest tests/make_baseline.py -s`).
- `tools/benchmark.py` times the main stages; `MODERNIZATION.md` records the refactoring
  and the open items.
- `git clean -fdX` removes build artefacts and caches.

## License

See `LICENSE`.
