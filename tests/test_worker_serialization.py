"""Live diagnostic handles must stay in the parent process."""

import pickle
import threading

from pytomo.utils.parallel import run_parallel


def _worker_info(tokamak):
    return tokamak.shot, hasattr(tokamak, "_loader")


def test_tokamak_with_live_loader_can_run_in_pool(d3d_sxr, monkeypatch):
    _, tokamak = d3d_sxr
    loader = tokamak._loader
    monkeypatch.setattr(loader, "_thread_state", threading.local(), raising=False)

    restored = pickle.loads(pickle.dumps(tokamak))
    assert not hasattr(restored, "_loader")
    assert tokamak._loader is loader
    assert run_parallel(_worker_info, [tokamak, tokamak], n_workers=2) == [
        (tokamak.shot, False), (tokamak.shot, False)
    ]
    assert tokamak._loader is loader


def test_reconstruction_uses_pool_with_live_loader(d3d_sxr, monkeypatch):
    import pytomo.main as main
    from pytomo import config

    inputs, tokamak = d3d_sxr
    monkeypatch.setattr(tokamak._loader, "_thread_state", threading.local(), raising=False)
    inputs = dict(inputs, n_cpu=2, tokamak_tmp=tokamak, mds_server=threading.local())
    monkeypatch.setattr(config, "no_multiprocessing", False)
    monkeypatch.setattr(config, "DEBUG", False)
    calls = []
    run_parallel_original = main.run_parallel

    def tracked_run(func, tasks, n_workers, *args, **kwargs):
        calls.append(n_workers)
        return run_parallel_original(func, tasks, n_workers, *args, **kwargs)

    monkeypatch.setattr(main, "run_parallel", tracked_run)
    result = main.tomography(inputs, tokamak)
    assert result["results"]["g"].size
    assert calls and all(n == 2 for n in calls)
    assert hasattr(tokamak, "_loader")
    assert isinstance(inputs["mds_server"], threading.local)
