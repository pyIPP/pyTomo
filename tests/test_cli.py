"""Command line workflow: `python -m pytomo.pytomo SHOT [options]` (run in-process)."""
import glob
import os
import sys

import numpy as np

from conftest import D3D_SHOT, default_inputs


def test_cli_reconstruction_writes_profiles(d3d_server, monkeypatch):
    from pytomo import pytomo
    import conftest
    conftest._loaded.clear()  # main() creates its own DIIID object (resets the global loader)
    inputs = default_inputs()
    for f in glob.glob(os.path.join(inputs['tmp_folder'], 'Emissivity_*.npz')) + \
            glob.glob(os.path.join(inputs['output_path'], 'Emissivity_*.npz')):
        os.remove(f)
    argv = ['pytomo', str(D3D_SHOT), '-t', 'D3D_SXR', '--tmin', '2.0', '--tmax', '2.02',
            '-R', '1', '-S', 'mfi_aniso', '--solver', 'svd2', '-x', '80', '-y', '120']
    monkeypatch.setattr(sys, 'argv', argv)
    pytomo.main()
    files = glob.glob(os.path.join(inputs['tmp_folder'], 'Emissivity_*%d.npz' % D3D_SHOT))
    assert len(files) == 1
    d = np.load(files[0], allow_pickle=True)
    assert d['gres'].dtype == np.float16
    assert d['gres'].shape[:2] == (120, 80)
    assert np.isclose(d['tvec'][0], 2.0, atol=1e-3)
    # exported to the output path by default
    assert glob.glob(os.path.join(inputs['output_path'], os.path.basename(files[0])))


def test_cli_rejects_unknown_solver(d3d_server, monkeypatch, capsys):
    import pytest
    from pytomo import pytomo
    monkeypatch.setattr(sys, 'argv', ['pytomo', str(D3D_SHOT), '-t', '21', '--solver', 'gev'])
    with pytest.raises(SystemExit):
        pytomo.main()
    assert 'unknown solver' in capsys.readouterr().err


def _parse(argv):
    from pytomo import pytomo
    inputs = default_inputs()
    pytomo.parse_command_line(inputs, [str(D3D_SHOT)] + argv)
    return inputs


def test_export_flag(d3d_server):
    assert _parse([])['export_results'] and not _parse(['--no_export'])['export_results']


def test_diagnostic_by_name_or_legacy_index(d3d_server):
    for arg in ('D3D_SXR_fast', '22'):
        inputs = _parse(['-t', arg])
        assert inputs['diagnostic'] == 'D3D_SXR_fast' and inputs['tok_index'] == 22


def test_diagnostic_defaults_and_precedence(d3d_server):
    """D3D_BOLO takes the options of the former pytomo_bolo.sh; the command line still wins."""
    bolo = _parse(['-t', 'D3D_BOLO'])
    assert (bolo['lambda_solver'], bolo['data_undersampling'], bolo['regularization'],
            bolo['boundary'], bolo['rapid_blocks']) == ('0.2', 5, 'imgesson', 0, 16)
    override = _parse(['-t', 'D3D_BOLO', '-S', 'mfi_iso', '-u', '2'])
    assert override['regularization'] == 'mfi_iso' and override['data_undersampling'] == 2
    sxr = _parse(['-t', 'D3D_SXR'])        # no defaults: configuration file values
    assert sxr['regularization'] == default_inputs()['regularization']


def test_cli_rejects_unknown_diagnostic(d3d_server, capsys):
    import pytest
    with pytest.raises(SystemExit):
        _parse(['-t', 'D3D_HXR'])
    assert 'unknown diagnostic' in capsys.readouterr().err


def test_gui_requires_explicit_flag():
    from pytomo import pytomo

    for argv, expected in (([], False), (['-v'], False), (['123'], False),
                           (['-G'], True), (['123', '--gui'], True)):
        inputs = default_inputs(gui=True)
        args = pytomo.parse_command_line(inputs, argv)
        assert inputs['gui'] is expected
        assert args.shot == (123 if '123' in argv else D3D_SHOT)


def test_wrong_dets_option_removes_channels(d3d_server):
    """-w 49:60 must reach the detector mask, also when the loader finds its own bad ones."""
    from pytomo import config, pytomo
    inputs = _parse(['-w', '49:60'])
    config.wrong_dets_pref = np.array([], dtype=int)
    config.wrong_dets_defined = []
    assert list(pytomo.apply_wrong_dets(inputs['wrong_dets'])) == list(range(49, 60))
    assert list(config.wrong_dets_pref) == list(range(49, 60))

    # a diagnostic that overwrites wrong_dets_pref must not resurrect the channels
    config.wrong_dets_pref = np.array([3], dtype=int)
    from pytomo.tokamak import Tokamak
    tok = Tokamak.__new__(Tokamak)
    tok.dets = np.arange(64)
    tok.wrong_dets_damaged = []
    assert not np.any(np.isin(np.arange(49, 60), tok.dets[tok.get_correct_dets()]))
    assert 3 not in tok.dets[tok.get_correct_dets()]
    config.wrong_dets_defined = []
    config.wrong_dets_pref = np.array([], dtype=int)


def test_stored_wrong_channels_are_reused(d3d_server, tmp_path):
    """The per-shot selection saved by the GUI is restored and survives the loader."""
    from pytomo import config
    from pytomo.tokamak import Tokamak

    wch = tmp_path / 'wrong_channels'
    wch.mkdir()
    (wch / str(D3D_SHOT)).write_text('49\n50\n51\n')

    tok = Tokamak.__new__(Tokamak)
    tok.geometry_path = str(tmp_path) + os.sep
    tok.shot = D3D_SHOT
    tok.dets = np.arange(64)
    tok.dets_index = [np.arange(64)]
    tok.wrong_dets_damaged = []
    config.wrong_dets_pref = np.array([], dtype=int)
    config.wrong_dets_defined = []
    tok._post_init()
    assert list(config.wrong_dets_defined) == [49, 50, 51]

    # a loader that overwrites the automatically detected channels must not lose them
    config.wrong_dets_pref = np.array([7], dtype=int)
    correct = tok.dets[tok.get_correct_dets()]
    assert not np.any(np.isin([49, 50, 51, 7], correct))

    config.wrong_dets_defined = []
    config.wrong_dets_pref = np.array([], dtype=int)
