# Remaining cleanups: the ones that need judgement

The safe part of the cleanup is applied (see the commit / diff). What follows
needs either a physics decision, a numerical check against a baseline
reconstruction, or a port of code nobody can currently run. Roughly in order of
value per unit of risk.

---

## A. Needs a decision, not much work

### A1. `MAD()` computes the wrong statistic

`pytomo/utils/signal.py`:

```python
def MAD(x):
    return np.mean(abs(x - np.mean(x)))
```

That is the **mean** absolute deviation. `analysis/sawtooths.py:20` defines its
own, different `MAD` right next to it:

```python
def MAD(x):  return np.median(abs(x-np.median(x)))*1.3
```

— the real median absolute deviation, scaled to a Gaussian sigma. Two functions
with one name and a 25 % difference on Gaussian noise, and the result feeds
error bars.

**Decision needed:** which one does each caller want? If the median version is
the intent everywhere, `scipy.stats.median_abs_deviation(x, scale='normal')`
replaces both and the local copy in `sawtooths.py` goes away.

### A2. The nine Python-2 modules

Still unparseable, ~4600 lines. Left alone as instructed. When JET comes up:

* `JET/mds_load_sxr.py` and `JET/mds_load_bolo.py` are imported lazily from the
  live `JET/JET.py:223,456`, so JET SXR/bolo loading raises `SyntaxError` today.
  These two are small (~220 lines each) and are the only ones worth porting.
* `JET/prepare_data_JET.py`, `JET/JET_tmp.py`, `JET/LoadClass.py`,
  `JET/mds_load_sxr_tmp.py`, `compass/prepare_data_compass.py`,
  `golem/prepare_data_golem.py`, `toresupra/prepare_data_ToreSupra.py` —
  unreferenced. Delete when you are sure no local workflow calls them directly.
* `JET/load_mag_surfaces.py` and `JET/load_mag_surfaces_.py` are byte-identical
  40-line files, neither referenced.

### A3. `plot_projection_space` is reachable but unexercised

Its bare `figure()`, `colorbar()`, `errorbar()`, `xticks()`, `xlim()`, `ylim()`
and `axhline()` — leftovers from a `from pylab import *` that is long gone — are
fixed: they now go through the `plt` the function already imports, so it no
longer dies with `NameError` on its first drawing call.

Worth knowing: this is **not** dead code, as I first wrote. `pytomo.py:544`
calls it. Nothing exercises that path in the tests, and the function still reads
a hard-coded `./tmp/data_%d.npz`, so run it once by hand before trusting it.

`utils/zernike.py:190` has the same problem (`pcolor`, `show`) and is untouched.

### A4. 107 bare `except:`

Several hide real problems — the two `delaunay` branches did exactly that for a
decade. 28 of them are in `core/`, `utils/` and the top-level modules and are
worth narrowing to the exception actually expected; the rest are mostly wrapped
around MDSplus calls in `machines/` and are probably fine as they are.

(The three bare `xxx` crash-markers that used to be item A4 are gone: all of
them were inside `generate_3D_matrix`.)

---

## ~~B. Needs a numerical check against a baseline~~ — done

All three applied. Each was checked against the code it replaces on randomised
inputs; the agreement is at float64 round-off, so the reconstructions do not
move.

### B1. Both moving averages now use `uniform_filter1d`

`_running_mean` in `utils/signal.py` is the shared body. What the old cumsum form
computed turned out to be exactly a running mean over however many samples are
inside the window, with the window leaning one sample right for even `n` —
`uniform_filter1d(mode='constant', cval=0)` divided by the valid-sample count,
with `origin = -(1 - n % 2)`, reproduces it to 5e-15 over 400 cases.

**This one is a correctness fix, not a speed one, and it is slower.** The old
comment `# can failure due to rounding errors!!` was accurate. On 10^5 single
precision samples riding on an offset of 1e5 — an ordinary raw SXR record — the
cumsum form was off by **352**; the filter form by 0.005:

| nt | offset | old error | new error |
|---|---|---|---|
| 10^4 | 0 | 1.0e-06 | 1.5e-08 |
| 10^4 | 1e5 | 1.2e+01 | 4.8e-03 |
| 10^5 | 1e5 | 3.5e+02 | 5.4e-03 |

Taken alone the new form costs about 1.5x the time (two passes rather than one).
That is more than paid back by smoothing every channel in one call in
`get_data_fast` — 1.7-2.4x against the old per-channel loop — so the branch as a
whole is faster. The error bars still go channel by channel: each is averaged
only over the samples that have one, so the number of samples differs per
channel.

Two side effects worth knowing. `MovingAveradge` no longer overwrites its
argument, so the `np.copy(...)` at several call sites is now redundant (harmless,
left in place). And it now honours `axis` — the discarded `swapaxes` fixed
earlier in this cleanup meant it never had.

`MovingAveradgeFast` got the same treatment for consistency. It has no caller
outside the unported JET loader and could simply be deleted.

### B2. `smooth()` convolves every row in one call

The mirrored padding is one `np.concatenate` on the last axis and the
convolution one `fftconvolve(..., axes=-1)`. Agreement 9e-16 over 300 cases,
including `window_len <= 20` where the old code used direct `convolve` instead
of the FFT.

Two things found on the way:

* The default `window='hanning'` **raised** `ValueError: Unknown window type` —
  SciPy renamed it `hann`. Calling `smooth(x)` with its own defaults could not
  work on any recent SciPy. Fixed.
* Nothing in pyTomo calls this function. `BOLO.py` has its own copy (with the
  same dead 'hanning' default), and the `y=smooth(x)` at `BOLO.py:116` is inside
  a docstring example. Worth deleting both; left in place because that is a
  wider call than this item.

Speed is a wash (1.2x at 20 channels, 0.7x at 100 — one big FFT allocates more
than many small ones). `oaconvolve` was tried and is worse at 100 channels.

### B3. `medfilt` per channel -> `ndimage.median_filter`

`median_filter(data[dets], size=(1,width), mode='constant', cval=0.)`. The
`cval=0` matches `signal.medfilt`'s zero padding exactly — bit-identical over
300 cases, including the non-contiguous `dets` and the skip for channels whose
error bar is not finite. **2.8-3.2x faster**, the largest speed win of the three.

---

## C. Vectorisation, biggest first

All of these are behaviour-preserving in exact arithmetic but reorder floating
point, so they want the same baseline check as section B.

### ~~C1. `prune_geo_matrix`~~ and ~~C2. `get_bd_mat`~~ — done

Both are applied. `prune_geo_matrix` is one masked multiply over the CSR arrays
(60-70x); `get_bd_mat` finds the crossings with a boolean `np.nonzero` and bins
them with `np.bincount` (4-11x, the smaller factor at 400x400). Both were
checked against the old code: 200 and 400 randomised cases respectively,
bit-identical, the second including duplicate vertices, NaN vertices and
boundaries running off both sides of the grid.

### ~~C3, C4, C5~~ — done, and the 3D camera path removed

C5 (`virt_chords`, the virtual-chord fan) is vectorised and checked
bit-identical on 500 randomised cases including the `da == 0` degenerate.

C3 and C4 no longer exist: both loops lived inside `generate_3D_matrix`, which
has been deleted along with `smooth_3D_mat` and `load_geom_3D` (~1500 lines).
Its first statement was `from geom_mat_gen_3D import ...`, a module that is
nowhere in the package, so it raised `ModuleNotFoundError` on entry and could
never have run. `geom_mat_setting`'s `tokamak.camera` branch now raises
`NotImplementedError` naming the machine and the directory a precomputed matrix
would have to live in.

Removed with it, because nothing else read them:

* `Tok.correction_matrix` and `Tok.allow_reflections`, plus the
  `if Tok.camera and Tok.allow_reflections: g_tmp_inv *= Tok.correction_matrix`
  in `prepare_inputs`. `correction_matrix` was only ever `np.ones(npix)` — the
  reflection model that would have filled it was inside `generate_3D_matrix` —
  so that multiply was a no-op on every call.
* `self.pixel_zoom` in ToreSupra, JET and COMPASS.

Still there on purpose: the `camera` flag itself (it selects camera behaviour in
`prepare_inputs` and `get_correct_dets`), and `cam_zoom` / `cam_coord` /
`camera_res`, which the machines use inside their own geometry-writing methods.
Those methods write the geometry files the deleted loader would have read, so
they are now a dead end — worth a look when COMPASS or ToreSupra next comes up,
but removing them is a bigger call than this cleanup.

### ~~C6, C7, C8, C9~~ — done

All four are applied and each was checked against the code it replaces on
randomised inputs, not only through the test suite.

| | what changed | agreement | speed |
|---|---|---|---|
| C6 | `interp_rows_weights` / `interp_rows` in `utils/math.py` | 1.3e-15 abs, 400+400 cases | x4-5 per time step |
| C7 | `_interp_per_slice` in `tokamak.py` | 1.3e-10 rel, 300 cases | x1.4-2.3 |
| C8 | two 1-D spline operators, built once | bit-identical, 60 cases | x2-2.7 |
| C9 | one factor per line of sight | bit-identical, 200 cases | readability only |

Notes worth keeping:

* C6 appears twice. In the poloidal-mode loop theta* does not depend on the time
  step, so the gather indices and weights are computed **once** outside it, which
  is where the gain comes from; in `theta_star_contours` theta* changes per slice,
  so only the inner loop over flux surfaces collapses. `interp_rows` reproduces
  `np.interp`'s clamping outside the sample range, which the theta* grids do hit.
* C7's helper extrapolates from the end interval where `interp1d` would have
  raised (`bounds_error` defaults to True). Both grids start at the magnetic axis
  with the radial coordinate 0, so that case does not arise; it is in the
  docstring.
* C8 was first written as two sequential `make_interp_spline` calls over the
  stack. That is bit-identical but **5x slower** than the loop it replaced at
  tsteps=100 — `make_interp_spline` handles a large trailing dimension badly.
  The version that landed exploits the fact that an interpolating spline is
  linear in the data: spline the identity once per axis to get the two
  resampling matrices, then apply them with `tensordot`.
* C9 is a readability change, not a speed one (`Ndets` is small). Both branches
  now build one factor per line of sight, which is what the second branch
  already did; previously they looked unrelated.

---

## ~~D. Structural, larger~~ — D1, D2, D5 done; D3 part-done; D4 declined

### ~~D1. `linear_methods.SolveLinearMetods` — eight copies of one `if`~~ — done

The eight blocks are now a `CRITERIA` dict plus a nested `chi2_lambda(ts)`
helper. Adding a criterion is one dict entry.

Two claims in the original write-up were wrong. `plotting` did *not* run all
eight: it was set `True` and then unconditionally back to `False` two lines
later, so the branch had never run, and all six `f*` values it collected were
unused. Both were deleted rather than preserved. Control flow was checked
against the old code over all 22 combinations of (`lam_method`, `LastCycle`),
including `lam_method` given as a plain number: 0 mismatches.

### ~~D2. `SolveLinearMetods` is ~400 lines~~ — partly done

It was never ~400. D1 lifted the parameter selection out and deleted the dead
`plotting` branch, and it still measures 679 lines — so that item bought
clarity, not length. Breaking up the rest (presolve / time loop / output assembly) is still
open, and is the natural next step if this function is touched again.

### D3. Three near-identical `map_equ` copies — dead duplicate removed, merge still open

`machines/DIIID/map_equ.py` (1090 lines), `machines/ASDEX/map_equ.py` (987) and
`machines/DIIID/map_equ_eqdsk.py` (1050) share 18 methods by name: `Open`,
`Close`, `_read_pfm`, `_read_profiles`, `_read_scalars`, `read_ssq`,
`getQuantity`, `get_gc`, `cross_surf`, `rho2rho`, `rho2rz`, `rhoTheta2rz`,
`rz2brzt`, `rz2rho`, `mag_theta_star`, `_get_nearest_index`, `__init__`.

Done here, because it needs no machine data:

* `map_equ_eqdsk.py` defined `rho2rz` twice. The first (88 lines) was shadowed
  by the second and never ran; it also ended on `for j in jt:f`, a typo that
  would have raised `NameError` had it been reachable. The two bodies differed
  only in `self.pfm[:nr, :nz, i]` (the ASDEX array layout) versus `self.pfm[i]`
  (the eqdsk one) — i.e. the dead copy was a stale paste from a sibling file,
  which is exactly the failure mode this triplication invites. Removed.
* `getQuantity` called a bare `array(...)`; the module only imports `numpy as
  np`, so that method raised `NameError` on every call. Now `np.array`.

Still open, and still the biggest single maintenance win: a common base class
with per-machine loaders. Not attempted — the shared methods have genuinely
diverged in their array layouts and shot-number special cases, and validating a
merge needs real machine data this checkout does not have.

Two pre-existing problems left in place deliberately, both in
`map_equ_eqdsk.py`: `get_gc` calls an undefined `loadtxt` (harmless only
because `d3d_elev_030_parseModified.dat` is not in the repo, so the bare
`except:` swallows it either way and the hardcoded vessel shape is used), and
four unused locals (`Rseparatrix`, three `nt`/`nr`/`nz`).

### D4. Two copies of `radiation/Bremsstrahlung.py` — do NOT merge mechanically

The earlier claim here, that they "differ only in the atomic-data path", is
wrong. ASDEX (307 lines) and DIII-D/SXR (342) have diverged *physically*:

| | ASDEX | DIII-D |
|---|---|---|
| table scaling | `np.array(plsx)` | `np.array(plsx) - 6` (log10, W·cm3 → W·m3) |
| `ne` floor | `np.maximum(ne_data, 1)` | `np.maximum(ne_data, 50)` |
| impurity | hardcoded `'B'` | `impurity` argument |
| `Te_label` | parsed differently | parsed differently |
| table lookup | `_radiation_table_path` helper, falls back to the DIII-D directory | direct path |

The `-6` is a factor of 1e6 in the emissivity and the `ne` floors differ 50×.
Which is right is a physics question about the two table sets, not a refactor,
so merging them would need someone who knows those tables to decide. Left as
two files.

### ~~D5. `make_postprocessing` and `prepare_inputs`~~ — done

`shared_modules.py` no longer exists. `make_postprocessing` is now in
`analysis/postprocessing.py`, `prepare_inputs` in `core/inversion_inputs.py`
and `create_derivation_matrix` in `core/mat_deriv_B.py`. No module outside the
unported Python-2 machine files refers to `shared_modules` any more.
