"""Settings window generated from the configuration file (gui/config_window.py)."""
import os
import shutil

import pytest

from pytomo.gui.config_window import ConfigWindow, parse_config_file, write_config_file
from pytomo.gui.qt import QCheckBox, QComboBox, QLineEdit, QSpinBox
from pytomo.utils.config_io import parse_value, read_config

CFG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'pytomo', 'tomography_D3D.cfg')


@pytest.fixture
def cfg(tmp_path):
    path = str(tmp_path / 'tomography.cfg')
    shutil.copy(CFG, path)
    return path


def test_parse_all_entries_with_comments(cfg):
    sections = dict(parse_config_file(cfg))
    entries = {k: (t, c) for e in sections.values() for k, t, c in e}
    assert set(entries) == set(read_config(cfg))        # every entry, as configparser sees them
    assert 'basic_parameters' in sections
    assert 'pedestal top' in entries['pedestal'][1]     # comment above the entry
    assert entries['solver'][0] == 'svd2'


def test_write_keeps_comments_and_order(cfg):
    before = open(cfg).read().splitlines()
    write_config_file(cfg, {'nx': '60', 'regularization': 'imgesson'})
    after = open(cfg).read().splitlines()
    changed = [(a, b) for a, b in zip(before, after) if a != b]
    assert len(before) == len(after) and len(changed) == 2
    assert read_config(cfg)['nx'] == 60 and read_config(cfg)['regularization'] == 'imgesson'


def test_widgets_follow_value_types(qapp, cfg):
    setting = read_config(cfg)
    w = ConfigWindow(cfg, setting, lambda v: None)
    assert isinstance(w.widgets['regularization'], QComboBox)
    assert isinstance(w.widgets['positive_constrain'], QCheckBox)
    assert isinstance(w.widgets['nx'], QSpinBox)
    assert isinstance(w.widgets['pedestal_factor'], QLineEdit)
    assert w.widgets['danis'].toolTip() == '' or isinstance(w.widgets['danis'].toolTip(), str)
    assert w.changed() == {}                                  # unchanged file -> no changes
    assert {k: parse_value(t) for k, t in w.texts().items()} == w.values()
    w.close()
