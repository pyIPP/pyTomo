# Modernization log

Record of the refactoring requested in "Pytomo Modernization and Refactoring", for the
reviewer. Branch `modernization`, based on upstream `0792ce5`; the matching pyspecview
branch (roto_tomo) is based on `ff0e684`. Every stage is a commit (or a merge) with tests.

## Environments tested

| | Python | NumPy | SciPy | Matplotlib | scikit-sparse | Qt | Numba |
|---|---|---|---|---|---|---|---|
| oldest | 3.12.3 | 1.26.4 | 1.13.1 | 3.8.4 | 0.4.16 | PyQt6 6.12 / PyQt5 5.15 | 0.68 |
| current | 3.13 | 2.5.4 | 1.18.1 | 3.11.2 | 0.5.0 | PyQt6 6.12 | 0.68 |

scikit-sparse 0.5 requires SciPy >= 1.14, so the oldest environment uses 0.4 (both are
supported through `core/sparse_cholesky.py`, identical results to 1e-14).

Not tested: real database access (DIII-D data are confidential; all tests use synthetic
shots with fake MDSplus / AUG shotfile back ends), DIII-D bolometers with real geometry
data, Python 3.14, PySide6, the unmaintained machines (JET, COMPASS, Golem, Tore Supra).

## Test suite

The repository had no tests. `tests/` now has 97 tests (~2 min, offline, see `tests/README.md`):
synthetic DIII-D, AUG and TCV shots whose raw signals are line integrals of a known
phantom through the real diagnostic geometry and inverse calibration, so the whole chain
(loading, calibration, equilibrium, geometry, inversion, export) is checked against the truth.
GUI tests run offscreen (pytest-qt). GitHub Actions (`.github/workflows/tests.yml`) runs the
suite on every pull request in both environments and the pyspecview/roto_tomo tests.

## Stages

| commit | stage |
|---|---|
| 34a3f77 | Test harness. Fix: `DIIID/ASDEX.get_data` inflated the cached errors in place (~8 % per call, so a second START gave different results). |
| c8b51b2 | NumPy 2 / Matplotlib 3.9+: `from numpy import *` shadows `max, min, abs, round` with NumPy 2; `tools/dewildcard.py` rewrites star imports to `np.` names preserving behaviour. |
| 3e6722d, 85d90ce | Requirements, benchmark, MDS recorder; scikit-sparse 0.5 adapter; removed NumPy aliases (`np.int`, `np.bool`, `np.mat`, ...), SciPy sparse `.H`. |
| af8d3e6 | PyQt6 (PyQt5 still works, chosen automatically inside pyspecview). Fix: STOP never interrupted the worker. |
| ff7762a, 9df6608 | Package structure `core/ machines/ gui/ analysis/ utils/`; explicit imports everywhere; no `exec`/`eval` (index lists parsed by `parse_index_list`). |
| 02e2c70 | Solvers reduced to SVD2 and QR (MFI loop kept); descriptive option names (`svd2`, `mfi_aniso`, ...; old numbers accepted); float32 data and results, float64 (or float32) solver precision. |
| 8f6caab | Numba geometry matrix generator instead of Cython: bitwise identical matrices, no build step, 8x faster warm. DIII-D bolometer matrix still the provided file. |
| e1a5928, fc1cfe2 | Equilibrium from the poloidal flux matrix psi(R, Z, t) for DIII-D, AUG and TCV (`core/equilibrium.py`); removed the DESCUR surface fit, its caches and the TCV contour cache. |
| 4fa077a, 1c97aa0 | AUG/TCV synthetic fixtures; Python 3 / NumPy 2 bugs in their loaders. |
| d47bb6b, 0c2d0b4 | `pyproject.toml`, CI; debugging traps (`IPython.embed`, `pdb`) and Czech comments removed; invalid escape sequences fixed (one gave a wrong DMPX node path). |
| eb0ad70 | GUI: embedded Matplotlib reconstruction view (set_data + blitting, ~10 ms/frame, slider for every run), resizable image panels, export of data/PDF/movie, busy cursor. |
| 63bbff5 | Sawtooth detection split into testable functions; interactive threshold slider. |
| f52ff71, d90424b | Diagnostics by name (`-t D3D_SXR_fast`), per-diagnostic defaults (`D3D_BOLO` = former `pytomo_bolo.sh`), precedence config < defaults < CLI; CLI exports the result by default. |
| 9a4aa94 | Pedestal-aware regularization (anisotropic MFI/MDIFF/MNGR and imgesson). |
| e7faaa0 | Equilibrium speed-up (memoized ray profiles, quantized time interpolation). |

## Results

Relative L2 error of the reconstruction against the phantom (synthetic shots, SVD2, GCV):

| case | before | now |
|---|---|---|
| DIII-D SXR peaked, anisotropic MFI | 8.1 % | 7.2 % (4.9 % with `pedestal=0.93`) |
| DIII-D SXR pedestal profile, anisotropic MFI | 28 % | 27 % (16 % with `pedestal=0.93`) |
| DIII-D SXR peaked, imgesson | 24.5 % | 30 % (17 % with `pedestal=0.93`) |
| AUG SXR | 9-12.5 % (NumPy dependent) | 2.4 % |
| AUG bolometers (positivity) | 31 % | 18 % |
| edge rho error of the rho matrix (DIII-D) | 0.07 | 0.001 |

The old DIII-D/AUG flux surfaces were an order-20 polynomial fit in float32 that moved by up
to 2 cm between NumPy versions and by up to 9 cm on a real equilibrium (shot 207490); the
direct psi matrix removes that. imgesson's error went up on the peaked phantom with the exact
surfaces, but it no longer produces negative values (-13 % of the peak before).

Timing (oldest environment, 80x120 pixels, 51 time slices, 2 CPUs, `tools/benchmark.py`):

| stage | before | now |
|---|---|---|
| geometry matrix | 0.24 s (Cython) | 0.47 s in a new process incl. Numba cache load, 0.03 s warm |
| reconstruction SVD2 / QR | 1.8 / 2.1 s | 2.5 / 2.6 s |
| plots + export | 0.42 s | 0.64 s |
| peak memory | 432 MB | 527 MB |

The reconstruction is slower because each block evaluates the equilibrium from psi instead
of reading one cached, time-averaged surface fit; the memoization in e7faaa0 recovered half
of the difference. Possible further step: compute the regularization matrices once per
equilibrium time slice instead of once per block.

## Behaviour changes to review

- Options are names in config files and on the command line (`solver = svd2`,
  `regularization = mfi_aniso`, `diagnostic = D3D_SXR`); old numbers are still accepted.
  Removed solvers (SVD, GEV, GSVD, sparse variants, minfisher, low-resolution presolver)
  are rejected with a message.
- The command line copies `Emissivity_*.npz` to the output path (`--no_export` to disable).
- **TCV XTOMO calibration**: the loader now converts ADC counts to volts (factor 3.05e-4),
  which was missing in the Python 3 version; this changes the absolute XTOMO calibration
  and needs confirmation by a TCV user.
- Sawtooths: background removal used `max()` for the window end (each chunk ran to the end
  of the signal), and the plotted threshold line was not the threshold used for the detection.
- The equilibrium is interpolated in time in steps of 1/20 of the EFIT time step.
- `pytomo.sh`/`pytomo_bolo.sh` keep the site-specific environment setup; the bolometer
  options moved to `config.DIAGNOSTIC_DEFAULTS`.

## Open items

Not done, in suggested order:

1. **True positivity constraint.** `positive_constrain` is still a quadratic penalty
   (L-BFGS-B); a constrained solver (e.g. active set / NNLS on the SVD2 basis) needs a
   phantom that actually produces negative values to benchmark against (with the exact
   equilibrium none of the current phantoms does).
2. **Pedestal target.** The spec target (< 15 % on the pedestal phantom) is not reached
   (16 %, `xfail` test); the ~1 cm edge is below the chord and pixel resolution.
3. **SVD filter for fast SXR** in the data window: the existing `SVDFilter` is disabled code
   that reads AUG raw files with hard-coded channel errors; integrating it for DIII-D/AUG fast
   SXR needs real fast data to validate.
4. **GUI**: configuration window generated from the config file; the remaining PNG panels
   (position, emissivity, convergence, asymmetry, impurities, SVD analysis, mode spectrum)
   are resizable but not yet embedded canvases; simplification of the asymmetry analysis.
5. **Loaders**: `DIIID` and `ASDEX` keep their data loader in a module global (only the most
   recently created object returns correct data); TCV writes caches into its program
   directory; DIII-D SXR calibration files are read from the local `~/tomography` copy.
6. **roto_tomo**: remove its obsolete `use_pfm` attribute.
7. `detector_optimisation` (named in the spec) does not exist in this repository.

Needs user input or data: real DIII-D data for regression tests (`tests/record_mds.py`
records a run for offline replay), confirmation of the XTOMO calibration.
