"""Sawtooth crash detection on a synthetic emissivity: a peaked core profile that
rises linearly and collapses (flattens inside the inversion radius) every period."""
import numpy as np
import pytest
from matplotlib.figure import Figure

from pytomo.analysis.sawtooths import detect_crashes, plot_sawtooths, sawtooth_signal

PERIOD, RHO_INV, DT = 4e-3, 0.3, 2e-5


def synthetic(n_crash=8, seed=0):
    tvec = np.arange(0, PERIOD * (n_crash + 0.5), DT)
    rho = np.linspace(0, 1, 60)
    phase = (tvec + PERIOD / 2) % PERIOD / PERIOD            # ramp 0 -> 1, crash at the reset
    core = np.clip(1 - (rho / RHO_INV) ** 2, 0, None)          # peaking inside rho_inv
    ring = np.exp(-((rho - 1.3 * RHO_INV) / 0.05) ** 2)       # heat expelled just outside
    base = np.exp(-rho ** 2 / 0.3)
    emiss = base + 0.15 * phase[:, None] * (core - 0.5 * ring)
    emiss += 1e-3 * np.random.default_rng(seed).standard_normal(emiss.shape)
    crashes = np.arange(PERIOD / 2, tvec[-1], PERIOD)
    return tvec, rho, emiss, crashes


@pytest.fixture(scope='module')
def case():
    tvec, rho, emiss, crashes = synthetic()
    sig = sawtooth_signal(tvec, emiss, rho, crash_time=3e-4, max_dt=3e-2)
    return tvec, rho, emiss, crashes, sig


def test_all_crashes_found(case):
    tvec, rho, emiss, crashes, sig = case
    _, found = detect_crashes(tvec, sig, threshold=5, crash_time=3e-4)
    assert len(found) == len(crashes)
    # the one-sided difference filter places the crash up to `crash_time` early
    assert np.all((crashes - found > -3 * DT) & (crashes - found < 3e-4))


def test_threshold_controls_detection(case):
    tvec, rho, emiss, crashes, sig = case
    n = [len(detect_crashes(tvec, sig, thr, 3e-4)[1]) for thr in (2, 5, 1e3)]
    assert n[0] >= n[1] == len(crashes) and n[2] == 0


def test_plot_and_inversion_radius(case):
    tvec, rho, emiss, crashes, sig = case
    state = dict(tvec=tvec, emiss=emiss, rho=rho, sig=sig, crash_time=3e-4, threshold=5, rho_label='rho')
    times, (t_inv, rho_inv) = plot_sawtooths(state, Figure())
    assert len(times) > 0
    # every crash yields the true inversion radius; inverse_radius also reports
    # further local minima of the crash variance outside the mixing region
    near = np.abs(rho_inv - RHO_INV) < 0.02
    assert len(np.unique(t_inv[near])) == len(np.unique(t_inv))
