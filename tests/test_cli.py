"""Command line workflow: `python -m pytomo.pytomo SHOT [options]` (run in-process)."""
import glob
import os
import sys

import numpy as np

from conftest import D3D_SHOT, default_inputs


def test_cli_reconstruction_writes_profiles(d3d_server, monkeypatch):
    # old numeric option codes (-S 1 = mfi_aniso, --solver 3 = svd2) are still accepted
    from pytomo import pytomo
    import conftest
    conftest._loaded.clear()  # main() creates its own DIIID object (resets the global loader)
    inputs = default_inputs()
    for f in glob.glob(os.path.join(inputs['tmp_folder'], 'Emissivity_*.npz')) + \
            glob.glob(os.path.join(inputs['output_path'], 'Emissivity_*.npz')):
        os.remove(f)
    argv = ['pytomo', str(D3D_SHOT), '-t', 'D3D_SXR', '--tmin', '2.0', '--tmax', '2.02',
            '-R', '1', '-S', '1', '--solver', '3', '-x', '80', '-y', '120']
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
