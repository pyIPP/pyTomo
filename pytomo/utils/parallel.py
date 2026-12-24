"""Running the main cycle over a process pool, with progress reporting and interruption."""

from contextvars import ContextVar

import gc
import multiprocessing
import sys
import time



def cpu_count():
    import os
    if "SLURM_CPUS_PER_TASK" in os.environ:
        n_cpu = int(os.environ["SLURM_CPUS_PER_TASK"])
    elif "SLURM_NTASKS" in os.environ:
        n_cpu = int(os.environ["SLURM_NTASKS"])
    elif "SLURM_NTASKS_PER_NODE" in os.environ:
        n_cpu = int(os.environ["SLURM_NTASKS_PER_NODE"])
    else:
        n_cpu = os.cpu_count()   # non-SLURM fallback
    return n_cpu


def interruption_requested():
    """True if the GUI asked the worker thread to stop (the CLI does not import Qt)."""
    for mod in ('PyQt6.QtCore', 'PyQt5.QtCore'):
        if mod in sys.modules:
            return sys.modules[mod].QThread.currentThread().isInterruptionRequested()
    return False




_report = ContextVar('progress_reporter', default=None)

# Set inside every task's process by run_parallel: called with the fraction of the current
# task just completed. In a pool worker it adds to a counter shared with the parent; in the


def _init_worker(counter):
    """Pool initializer: route report_progress() in this worker to the shared counter."""
    def report(fraction):
        with counter.get_lock():
            counter.value += fraction
    _report.set(report)


def report_progress(fraction):
    """Called from inside a task run by `run_parallel`: `fraction` (0..1) more of this task is
    done. Outside run_parallel it does nothing. When the task runs in this process (no pool),
    this is also where a GUI Stop request takes effect.

    :raises InterruptedError: the task runs in this process and Stop was requested
    """
    report = _report.get()
    if report is not None:
        report(fraction)


class _ProgressMeter:
    """Command-line meter (pytomo.utils.tqdm's format) and the GUI progress bar, fed with the
    number of tasks done so far (a float: running tasks report fractions of themselves)."""

    def __init__(self, n_tasks, progress, weight, desc):
        from pytomo.utils.tqdm import StatusPrinter, format_meter
        self._format = format_meter
        self._printer = StatusPrinter(sys.stderr)
        self.n_tasks, self.progress, self.weight = n_tasks, progress, weight
        self.prefix = desc
        self.t0 = time.time()
        self.done = 0.0
        self.update(0.0)

    def update(self, done):
        done = min(max(done, self.done), self.n_tasks)
        self.done = done
        self._printer.print_status(self.prefix + self._format(int(done), self.n_tasks, time.time() - self.t0))
        if self.progress is not None:
            self.progress.setStageFraction(done / self.n_tasks, self.weight)

    def close(self):
        self._printer.print_status('')
        sys.stderr.write('\r')


def _terminate_pool(pool, timeout=10.):
    """pool.terminate(), but never blocking the caller for more than `timeout` seconds.
    Terminating can hang inside CPython's Pool (it joins a task-feeder thread that may be
    blocked writing into a pipe no worker reads any more); a GUI Stop must still return.
    terminate() kills the workers before that join, so a pool given up on here has no
    process left running, only a stuck thread. terminate() is also the pool's exit
    finalizer, which runs only once, so interpreter shutdown does not hang on it again."""
    import threading
    t = threading.Thread(target=pool.terminate, name='pool-terminate', daemon=True)
    t.start()
    t.join(timeout)
    if t.is_alive():
        print('Warning: the worker pool did not shut down cleanly within %gs; '
              'its worker processes were killed, continuing' % timeout)


def run_parallel(func, tasks, n_workers=1, progress=None, desc='', weight=1):
    """Apply `func` to every task, in a pool of `n_workers` processes (in this process if
    `n_workers` <= 1), with a progress meter that moves while the tasks run.

    Every task is dispatched on its own, at most one per worker at a time, and completed tasks
    are collected as they finish; a task reports progress from inside itself with
    `report_progress` (linear_methods does so after every minimum-Fisher iteration). So
    progress advances gradually, not only once all of the tasks are done. Both the
    command-line meter and the GUI's progress bar (`progress.setStageFraction`) show it.

    A GUI Stop request (`interruption_requested`) is checked every 0.1 s while a pool runs,
    and the pool is then terminated, so the worker processes stop at once; without a pool
    it is checked in every `report_progress` call and between tasks.

    :param callable func: picklable function applied to one task
    :param tasks: sequence of tasks, each passed to `func` on its own
    :param int n_workers: number of worker processes; <= 1 runs everything in this process
    :param progress: optional GUI ``IterateProgress``
    :param str desc: description for the command-line meter
    :param float weight: how many of `progress`'s steps this stage counts for

    :raises InterruptedError: Stop was requested; the pool, if any, is already terminated
    :returns list: `func`'s result for every task, in task order
    """
    tasks = list(tasks)
    n_tasks = len(tasks)
    results = [None] * n_tasks
    meter = _ProgressMeter(n_tasks, progress, weight, desc)
    try:
        if n_workers <= 1 or n_tasks <= 1:
            n_done = 0.0

            def report(fraction):
                nonlocal n_done
                if interruption_requested():
                    raise InterruptedError('Externally interrupted!')
                n_done += fraction
                meter.update(n_done)

            token = _report.set(report)
            try:
                for i, task in enumerate(tasks):
                    if interruption_requested():
                        raise InterruptedError('Externally interrupted!')
                    results[i] = func(task)
                    n_done = i + 1.0
                    meter.update(n_done)
                    gc.collect()
            finally:
                _report.reset(token)
            return results

        counter = multiprocessing.Value('d', 0.0)
        n_workers = min(n_workers, n_tasks)
        pool = multiprocessing.Pool(n_workers, initializer=_init_worker, initargs=(counter,))
        terminated = False
        try:
            todo = iter(range(n_tasks))
            pending = {}
            # At most one task per worker: a task is handed over only when a worker is free
            # to read it. A task carries the whole geometry matrix, so any extra queued one
            # filled the pipe and blocked the pool's task-feeder thread mid-write; once Stop
            # killed the workers nothing read that pipe again, and Pool.terminate(), which
            # joins the feeder, hung forever (GUI stuck at STOPPING...).
            for i in todo:
                pending[i] = pool.apply_async(func, (tasks[i],))
                if len(pending) >= n_workers:
                    break
            n_done = 0
            while pending:
                if interruption_requested():
                    raise InterruptedError('Externally interrupted!')
                next(iter(pending.values())).wait(0.1)
                for i in [i for i, r in pending.items() if r.ready()]:
                    results[i] = pending.pop(i).get()      # re-raises a task's exception here
                    tasks[i] = None                        # let its data be freed
                    n_done += 1
                    j = next(todo, None)
                    if j is not None:
                        pending[j] = pool.apply_async(func, (tasks[j],))
                # a finished task may not have reported all of itself: never show less than that
                meter.update(max(counter.value, n_done))
            pool.close()
        except BaseException:
            _terminate_pool(pool)   # Stop or a failed task: do not leave workers running
            terminated = True
            raise
        finally:
            if not terminated:
                pool.join()
        return results
    finally:
        meter.close()
