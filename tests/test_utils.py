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


def test_option_names():
    from pytomo import config
    inp = dict(solver=3, presolver=0, ratiosolver='qr', regularization='7', tok_index=23)
    config.normalize_options(inp)
    assert inp == dict(solver='svd2', presolver='none', ratiosolver='qr', regularization='imgesson',
                       diagnostic='D3D_BOLO', tok_index=23)
    for bad in (dict(solver=2), dict(solver='gev')):
        with pytest.raises(ValueError):
            config.option_name(bad['solver'], config.SOLVERS, config.LEGACY_SOLVERS, 'solver')


def test_pedestal_weight():
    from pytomo.core.mat_deriv_B import pedestal_weight
    rho = np.array([0., 0.5, 0.85, 0.97, 1.0, 1.1])
    w = pedestal_weight(rho, 0.93, factor=0.03)
    assert np.allclose(w[[0, 1, 2, -1]], 1, atol=0.01)
    assert np.all(w[3:5] < 0.2)
    assert np.all(pedestal_weight(rho, 0) == 1)
