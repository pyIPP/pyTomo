"""Small utilities that replaced eval/exec."""
import numpy as np
import pytest

from pytomo.utils.config_io import parse_index_list


@pytest.mark.parametrize('text,expected', [
    ('1:4, 7', [1, 2, 3, 7]),
    ('10:12;3', [10, 11, 3]),
    ('5', [5]),
    ('', []),
    ('0:10:3', [0, 3, 6, 9]),
])
def test_parse_index_list(text, expected):
    """Same result as the former eval('r_[' + text + ']')."""
    assert parse_index_list(text).tolist() == expected
    if text:
        assert np.r_[eval('np.r_[%s]' % text.replace(';', ','))].tolist() == expected


def test_parse_index_list_rejects_code():
    with pytest.raises(ValueError):
        parse_index_list('__import__("os")')


def test_phantom_profiles_by_name():
    from pytomo.core import phantom_generator as pg
    x = np.linspace(0, 1, 11)
    for name in ('Hamming', 'Hollow', 'Gaussian', 'Emiss', 'Peaked', 'Flat'):
        assert np.all(np.isfinite(getattr(pg, name)(x, 0.3, 0.99)))


def test_option_names():
    from pytomo import config
    inp = dict(solver='svd2', ratiosolver='qr', regularization='imgesson', tok_index=23)
    config.normalize_options(inp)
    assert inp == dict(solver='svd2', ratiosolver='qr', regularization='imgesson',
                       diagnostic='D3D_BOLO', tok_index=23)
    for bad in (3, '3', 'gev'):
        with pytest.raises(ValueError):
            config.option_name(bad, config.SOLVERS, 'solver')


def test_option_names_reject_numeric_codes():
    from pytomo import config
    # The old positional numeric codes (solver=3, regularization=7, ...) are no longer
    # accepted; only the descriptive names are.
    for bad in (dict(solver=3, ratiosolver='qr', regularization='imgesson'),
               dict(solver='svd2', ratiosolver=0, regularization='imgesson'),
               dict(solver='svd2', ratiosolver='qr', regularization='7')):
        with pytest.raises(ValueError):
            config.normalize_options(dict(bad))


def test_pedestal_weight():
    from pytomo.core.mat_deriv_B import pedestal_weight
    rho = np.array([0., 0.5, 0.85, 0.97, 1.0, 1.1])
    w = pedestal_weight(rho, 0.93, factor=0.03)
    assert np.allclose(w[[0, 1, 2, -1]], 1, atol=0.01)
    assert np.all(w[3:5] < 0.2)
    assert np.all(pedestal_weight(rho, 0) == 1)


def test_noise_std_follows_noise_not_signal():
    """Sawteeth and a slow ramp are signal; the white noise level, which steps in time and
    grows with the signal, is what noise_std has to return."""
    from pytomo.utils.signal import noise_std
    rng = np.random.default_rng(0)
    nt = 40000
    t = np.arange(nt)
    signal = 1 + t / nt + 0.3 * ((t % 700) / 700.)  # ramp with sawtooth crashes every 700 samples
    sigma = np.where(t < nt // 2, 0.01, 0.03) + 0.01 * signal
    data = (signal + sigma * rng.standard_normal(nt))[:, None]
    estimate = noise_std(data)[:, 0]
    inside = (np.abs(t - nt // 2) > 2000) & (t > 1000) & (t < nt - 1000)  # away from the step and the ends
    ratio = estimate[inside] / sigma[inside]
    assert abs(np.median(ratio) - 1) < 0.03
    assert np.all(np.abs(ratio - 1) < 0.2)  # ~6% statistical error of each 1000-sample segment
    # the scatter of the data is dominated by the signal, so it would be far too large
    assert data[:, 0].std() > 5 * sigma.max()


def test_noise_std_dead_channel_is_inf():
    from pytomo.utils.signal import noise_std
    data = np.c_[np.ones(1000), np.random.default_rng(1).standard_normal(1000)]
    estimate = noise_std(data)
    assert np.all(np.isinf(estimate[:, 0])) and np.all(np.isfinite(estimate[:, 1]))


def test_mean_noise_factor_matches_averaged_noise():
    """White noise plus 50-150 Hz pickup, as in the DIII-D SXR, the pickup only in the second half:
    the std of means of n samples, computed directly, against noise_std * mean_noise_factor."""
    from scipy import signal
    from pytomo.utils.signal import noise_std, mean_noise_factor
    rng = np.random.default_rng(2)
    fs, nt = 1e4, 200000
    t = np.arange(nt)
    b, a = signal.butter(4, [50 / (fs / 2), 150 / (fs / 2)], 'band')
    pickup = signal.filtfilt(b, a, rng.standard_normal(nt))
    pickup *= 0.6 / pickup.std()
    data = (rng.standard_normal(nt) + pickup * (t >= nt // 2))[:, None]
    white = noise_std(data)[:, 0]
    assert np.all(np.abs(white - 1) < 0.2)  # the pickup does not enter the per-sample estimate
    for n in [1, 3, 10, 30, 100]:
        factor = mean_noise_factor(data, n, block=50)[:, 0]
        for half in (slice(0, nt // 2), slice(nt // 2, nt)):
            x = data[half, 0]
            means = x[:len(x) // n * n].reshape(-1, n).mean(1)
            expected = np.median((white * factor)[half])
            if n <= 30:  # up to the 5 ms block
                assert means.std() == pytest.approx(expected, rel=0.15), (n, half.start)
            else:  # the pickup averages out faster than the conservative block/n assumed
                assert means.std() * 0.95 < expected < 2.5 * means.std(), (n, half.start)


def test_noise_std_single_segment_is_constant():
    from pytomo.utils.signal import noise_std

    rng = np.random.default_rng(42)
    data = rng.normal(size=(512, 3)).astype(np.float32)
    data[:, 0] = 0
    estimate = noise_std(data)
    assert estimate.shape == data.shape and estimate.dtype == np.float32
    assert np.isinf(estimate[:, 0]).all()
    np.testing.assert_array_equal(estimate, np.broadcast_to(estimate[0], data.shape))
    estimate[0, 1] = 0  # output remains writable
    assert estimate[1, 1] != 0
