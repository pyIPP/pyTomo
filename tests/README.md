# pyTomo test suite

The tests run fully offline. `tests/fake_mds.py` provides a fake `MDSplus`
module that serves a synthetic DIII-D shot:

- an analytic equilibrium (shifted elliptic flux surfaces) as EFIT01 gEQDSK/aEQDSK nodes,
- raw slow poloidal SXR signals (`PTDATA2("SX90R{P,M}1S{ch}")`) computed as line
  integrals of a known emissivity along the real DIII-D chords and divided by the
  calibration, so the full loader chain (filtering, offsets, calibration) is exercised.

Shot 163303 has a peaked SXR profile, shot 163304 a pedestal-like profile with a
steep edge gradient, shot 163305 a hollow profile (thin radiating shell, empty core) for
which the unconstrained inversion goes negative. The known phantom gives an absolute
accuracy reference.

Shared analytic parts (equilibrium, phantoms, line integrals over pyTomo's fan/curved
chord model) are in `tests/synthetic.py`. `Equilibrium(xpoint=(R, Z))` adds a current
filament that makes a diverted equilibrium with an X-point (not yet used by a machine test).

### ASDEX Upgrade (`fake_aug.py`, `test_aug.py`, shot 36000)

`fake_aug.install()` replaces `machines/ASDEX/dd.py` (libddww shotfile reader) and
`dd_20180130` (imported by `map_equ.py`) by an in-memory shotfile system with the
calls the loaders use (`Open`, `GetSignal`, `GetTimebase`, `GetParameter`, `cShotNr`, ...).
The shot has: EQI with the PFM psi(R,z,t) matrix on the Ri/Zj grid, PFxx, SSQ, PFL/TFLx/Vol/...
profiles and FPG; CSX/SSX slow SXR (208 LOS with the camera geometry of
`machines/ASDEX/SXR/detector_*.txt`, int16 counts inverting the MULTIA/SHIFTB calibration,
error signals `_Sn`, one disconnected and one non-Be-filter channel); BLC/BLB foil
bolometers (131 LOS from `BOLO/detector_*.txt`, data divided by the ad hoc channel factors of
`loader_BOLO`, one NaN channel). Brightness is integrated over the cones written by the real
`load_geom` (virtual chords, `virt_chord_profile.txt`, curved `dist_*` chords). Phantom
errors (SVD2, anisotropic MFI): SXR 0.024, BOLO with positivity 0.18.

### TCV (`fake_tcv.py`, `test_tcv.py`, shot 45000)

Served by the fake MDSplus server: LIUQE `\results::psi` (psi(R,Z,t), zero on the LCFS),
`psi_axis`, axis and clockwise LCFS contour; XTOMO raw D-tAcq channels (int16) with
amplifier gains, inverting the calibration of `get_xtomo.py` (etendue, `TOMOCal` efficiency)
and emulating the cabling permutation and the reversed camera I; BOLO `\base::bolo:*`
voltages and calibration. TCV writes caches and geometry into its program directory, so the
tests run on a temporary copy of `machines/TCV` (`fake_tcv.program_copy()`). Phantom errors:
XTOMO 0.017, BOLO (64 LOS, positivity) 0.26.

## Running

```bash
export PYSPECVIEW_PATH=/path/to/pyspecview   # optional, enables the roto_tomo tests
python -m pytest                              # ~3 min
```

GUI tests use `QT_QPA_PLATFORM=offscreen` (set automatically).
Environments: `requirements-min.txt` (Python 3.12, oldest supported libraries,
strict baseline tolerances) and `requirements-current.txt`.

## Files

| file | content |
|---|---|
| `test_geometry_matrix.py` | line-of-sight geometry matrix generator (Numba) against analytic chord lengths and line integrals |
| `test_d3d_sxr.py` | DIII-D SXR loading, calibration, equilibrium, geometry matrix, reconstruction vs. baseline and phantom, saved profile format, known limitations (xfail) |
| `test_downstream_api.py` | functions used by `pyspecview/roto_tomo`, including the real `roto_tomo` module |
| `test_gui.py` | main window, resizing, reconstruction in the worker thread, GUI stall time, embedded plot and slider, exports (npz/PDF/movie), sawtooth threshold slider, live postprocessing figures, asymmetry, SVD and impurity tabs, configuration window Apply/Save |
| `test_positivity.py` | exact positivity constraint against bounded least squares (BVLS) and the KKT conditions, singular regularization, hollow-profile shot |
| `test_asymmetry.py` | asymmetry analysis on an emissivity with an imposed in/out and up/down asymmetry |
| `test_impurities.py` | impurity analysis with model radiation profiles of known c_W and Zeff |
| `test_config_window.py` | configuration file parsing/writing (comments and order kept), widget types |
| `test_cli.py` | `pytomo SHOT -t D3D_SXR -R 1 ...` writes and exports the `Emissivity_*.npz` file; diagnostic names, defaults and option precedence |
| `test_sawtooths.py` | sawtooth crash detection and inversion radius on synthetic crashes |
| `test_synthetic.py` | the analytic equilibrium and phantoms themselves |
| `test_utils.py`, `test_sparse_cholesky.py` | option names, pedestal weight, index parsing, Zernike; LDL' adapter (scikit-sparse 0.4/0.5) |
| `baseline/` | reference reconstructions (`make_baseline.py`) and timings (`tools/benchmark.py`) |
| `test_aug.py`, `test_tcv.py` | AUG SXR/BOLO and TCV XTOMO/BOLO: loading, calibration, flagged channels, equilibrium, reconstruction vs. phantom |
| `record_mds.py` | records the MDSplus data of a real run for offline replay |

Baselines were recorded with Python 3.12 / NumPy 1.26 / SciPy 1.13 / Matplotlib 3.8.
Regenerate them only for an intended change of results:
`python -m pytest tests/make_baseline.py -s`.

## Real data

At DIII-D, record a shot once and replay it in tests:

```bash
python tests/record_mds.py rec_180000 -- 180000 -t D3D_SXR --tmin 2 --tmax 2.1 -R 1
```

`record_mds.load_recording('rec_180000')` returns a server for `fake_mds.install()`.
