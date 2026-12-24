import numpy as np

from pytomo.tokamak import _time_slice


def test_single_time_uses_nearest_sample():
    times = np.array([0.13665, 0.14065, 0.14465])
    np.testing.assert_allclose(times[_time_slice(times, 0.1407, 0.1407, 5)], [0.14065])


def test_time_range_preserves_undersampling():
    times = np.arange(10.)
    np.testing.assert_array_equal(times[_time_slice(times, 2, 8, 3)], [2, 5, 8])
