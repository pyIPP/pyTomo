import numpy as np

from pytomo import config, prepare_data


def test_reuse_selected_diagnostic(monkeypatch, capsys):
    created = []

    class FakeTokamak:
        def __init__(self, diagnostic, inputs, only_prepare):
            self.index = -1  # A machine-specific index need not match the selection.
            self.shot = inputs['shot']
            self.nx, self.ny = inputs['nx'], inputs['ny']
            self.wrong_dets = []
            self.Tmat = np.zeros((1, 1))
            self.prepared = 0
            created.append(self)

        def prepare_tokamak(self):
            self.prepared += 1

    monkeypatch.setattr(prepare_data, 'DIIID', FakeTokamak)
    monkeypatch.setattr(config, 'wrong_dets_defined', [])
    monkeypatch.setattr(config, 'wrong_dets_pref', [], raising=False)
    inputs = dict(tok_index=21, shot=123, nx=10, ny=12, wrong_dets=[])

    first = prepare_data.loaddata(inputs)
    capsys.readouterr()
    assert prepare_data.loaddata(inputs) is first
    assert prepare_data.loaddata(inputs, prepare_tokamak=True) is first
    assert first.prepared == 1
    assert len(created) == 1
    assert 'Tokamak/Diagnotics changed' not in capsys.readouterr().out

    inputs['tok_index'] = 22
    second = prepare_data.loaddata(inputs)
    assert second is not first
    assert len(created) == 2
    assert 'Tokamak/Diagnotics changed' in capsys.readouterr().out
    assert prepare_data.loaddata(inputs) is second

    inputs['shot'] = 456
    third = prepare_data.loaddata(inputs)
    assert third is not second
    assert second.shot == 123
    assert 'Shot changed' in capsys.readouterr().out
    inputs['nx'] = 20
    assert prepare_data.loaddata(inputs) is not third
