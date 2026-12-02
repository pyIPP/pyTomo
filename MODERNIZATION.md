# Modernization log

Record of the refactoring requested in "Pytomo Modernization and Refactoring", for the
reviewer. Branch `modernization`, based on upstream `0792ce5`; the matching pyspecview
branch (roto_tomo) is based on `ff0e684`. Every stage is a commit (or a merge) with tests.

## Environments tested

| | Python | NumPy | SciPy | Matplotlib | scikit-sparse | Qt | Numba |
|---|---|---|---|---|---|---|---|
| oldest | 3.12.3 | 1.26.4 | 1.13.1 | 3.8.4 | 0.4.16 | PyQt6 6.12 / PyQt5 5.15 | 0.68 |
| current | 3.13 | 2.5.5 | 1.18.1 | 3.11.2 | 0.5.1 | PyQt6 6.12 | 0.68 |

scikit-sparse 0.5 requires SciPy >= 1.14, so the oldest environment uses 0.4 (both are
supported through `core/sparse_cholesky.py`, identical results to 1e-14).

Not tested: real database access (DIII-D data are confidential; all tests use synthetic
shots with fake MDSplus / AUG shotfile back ends), DIII-D bolometers with real geometry
data, Python 3.14, PySide6, the unmaintained machines (JET, COMPASS, Golem, Tore Supra).

## Test suite

The repository had no tests. `tests/` now has 124 tests (~3 min, offline, see `tests/README.md`):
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
| 8f7bf40 | Exact positivity constraint (constrained regularized least squares, see below). Fix: TCV reset `allow_negative` in `Tokamak.__init__`, so positivity was always off for TCV. |
| 5404d4b | GUI: postprocessing and mode-spectrum tabs show the live Matplotlib figures (zoom, pan, save; follow the panel size). |
| f6e94d5 | Asymmetry analysis split into computation and plotting; live GUI tab with slider for every run; radial coordinate from the flux matrix. |
| c92415c | GUI: configuration window generated from the configuration file (Apply / Save). |
| 1bc5c32 | GUI: live Impurities and SVD analysis tabs; impurity analysis split into computation and plotting. Fixes: GUI SVD option always failed (QObject not initialised); `make_graphs` modified the shared results in place; impurity HFS/LFS emissivity sampled half a pixel off; flux-surface averages weighted with the last slice's volume elements. |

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

Positivity constraint (`positive_constrain`), new synthetic DIII-D shot with a hollow
profile (163305), where the unconstrained inversion goes negative. Minimum / maximum of the
emissivity, error against the phantom, run time (51 slices, 2 CPUs):

| regularization | unconstrained | former penalty | exact constraint |
|---|---|---|---|
| anisotropic MFI | -4.0 %, 0.326, 1.8 s | -0.8 %, 0.333, 3.0 s | 0, 0.319, 3.6 s |
| isotropic MFI | -4.2 %, 0.655, 1.2 s | -1.6 %, 0.661, 2.4 s | 0, 0.654, 2.2 s |
| imgesson | -23 %, 0.644, 2.1 s | -1.9 %, 0.658, 4.9 s | 0, 0.568, 9.9 s |
| AUG bolometers (MFI) | -0.6 %, 0.176 | -0.5 %, 0.176 | 0, 0.176 |
| TCV bolometers (MFI) | -2.0 %, 0.255 | (was disabled) | 0, 0.254 |

It solves min |K g - f|^2 + lam g'Hg with g >= 0 inside the boundary, the problem whose
unconstrained solution the SVD2 decomposition gives, through its optimality conditions:
g = g0 + M mu with M = (K'K + lam H)^-1 and multipliers mu >= 0 on a working set of
negative pixels (primal-dual active set, NNLS fallback). M comes from the Woodbury identity
with H factorized once per block (sparse LU fallback for a singular H). Checked against
bounded least squares (BVLS) and the KKT conditions in `tests/test_positivity.py`. A first
version constrained the solution within the subspace of the SVD2 basis: exact as well, but
on TCV (64 lines of sight) it changed the emissivity everywhere (chi2 0.1 -> 2.0, error
0.255 -> 0.383); the full problem changes only the neighbourhood of the negative pixels.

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
- `positive_constrain` gives the exact constrained solution (slower for profiles with many
  negative pixels, see above); it now also works for TCV.
- Asymmetry analysis: the overlays read from working-directory-relative files
  (`./asymmetry/*.npz`, `sin`/`cos` model files, `Emiss0.npz`, all marked `#BUG`) and from
  `Bremsstrahlung_<shot>.npz` (used by the impurity analysis, not needed here) were removed; the pixel radius
  comes from the flux matrix instead of nearest-neighbour contours with random jitter.
  An imposed in/out asymmetry of 0.2 is recovered as 0.178 = 0.2 x 0.90, the average of
  cos(theta) over the 90-degree sectors of the method.
- Impurity analysis: the HFS/LFS emissivity is sampled at pixel centres (was half a pixel
  off: Zeff 2.63 instead of 2.5 on the synthetic case); c_W is masked where Bremsstrahlung
  explains most of the emissivity in every run (before only when the per-slice plots were
  made, so the saved c_W depended on "Separated plots").
  The model file is also found in the `radiation/` folder of the geometry and may be stored
  as (rho, time): the shipped DIII-D example `Bremsstrahlung_174079.npz` could not be used
  before. The model files come from an external workflow; the `radiation/Bremsstrahlung.py`
  scripts compute the radiation but do not write them.
- Flux-surface averaged emissivity (`fsa_emiss`): each slice now uses its own volume
  elements (all slices used those of the last one) and pixel centres. On the synthetic shot
  the profiles change by up to 2 % (rms 0.7 %); the agreement with the true profile is the
  same within the reconstruction error (rms 8.6 % before, 8.9 % after).

## Open items

Not done, in suggested order:

1. **Pedestal target.** The spec target (< 15 % on the pedestal phantom) is not reached
   (16 %, `xfail` test); the ~1 cm edge is below the chord and pixel resolution.
2. **SVD filter for fast SXR** in the data window: the existing `SVDFilter` is disabled code
   that reads AUG raw files with hard-coded channel errors; integrating it for DIII-D/AUG fast
   SXR needs real fast data to validate.
3. **Flux-surface average weights**: `make_postprocessing` weights the emissivity on a flux
   surface with `2 pi dS R dS` (area element squared); for poloidally symmetric profiles the
   weights do not matter, for asymmetric ones this looks wrong (should be `R dS`?). Needs a
   decision by the author before changing results.
4. **Loaders**: `DIIID` and `ASDEX` keep their data loader in a module global (only the most
   recently created object returns correct data); TCV writes caches into its program
   directory; DIII-D SXR calibration files are read from the local `~/tomography` copy.
5. **Speed of the positivity constraint** for strongly negative solutions (imgesson, hollow
   profile: 9.9 s vs 2.1 s): the H^-1 columns could reuse the Cholesky factor of the SVD2
   decomposition instead of a second factorization.
6. `detector_optimisation` (named in the spec) does not exist in this repository.

Needs user input or data: real DIII-D data for regression tests (`tests/record_mds.py`
records a run for offline replay), confirmation of the XTOMO calibration.
