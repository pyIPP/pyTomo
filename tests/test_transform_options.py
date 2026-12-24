import pytest

from pytomo import config


@pytest.mark.parametrize('name', config.TRANSFORMS)
def test_transform_names(name):
    options = dict(solver='svd2', ratiosolver='none', regularization='mfi_iso',
                   transform_index=name)
    assert config.normalize_options(options)['transform_index'] == name


@pytest.mark.parametrize('value', [0, 1, '0', '1', 'unknown'])
def test_invalid_transform_names(value):
    options = dict(solver='svd2', ratiosolver='none', regularization='mfi_iso',
                   transform_index=value)
    with pytest.raises(ValueError, match='transform_index'):
        config.normalize_options(options)
