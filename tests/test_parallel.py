"""Progress reporting remains scoped to each parallel run."""

from pytomo.utils import parallel


def test_nested_serial_runs_restore_reporter(monkeypatch):
    updates = []

    class Meter:
        def __init__(self, n_tasks, progress, weight, desc):
            self.desc = desc

        def update(self, done):
            updates.append((self.desc, done))

        def close(self):
            pass

    monkeypatch.setattr(parallel, "_ProgressMeter", Meter)
    monkeypatch.setattr(parallel, "interruption_requested", lambda: False)

    def inner(task):
        parallel.report_progress(0.25)
        return task

    def outer(task):
        parallel.report_progress(0.25)
        parallel.run_parallel(inner, [task], desc="inner")
        parallel.report_progress(0.25)
        return task

    assert parallel.run_parallel(outer, [1], desc="outer") == [1]
    assert ("outer", 0.5) in updates
    assert ("inner", 0.25) in updates
    assert parallel._report.get() is None
    parallel.report_progress(1)
