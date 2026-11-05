"""Small utilities that replaced eval/exec."""
import numpy as np
import pytest

from pytomo.shared_modules import parse_index_list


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
