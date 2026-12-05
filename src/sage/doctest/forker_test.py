"""Tests for doctest workers."""

import os
import subprocess
import sys
import textwrap

import pytest


@pytest.mark.skipif(not hasattr(os, "fork"), reason="doctest workers require fork")
@pytest.mark.parametrize("interrupt", [False, True], ids=["large-traceback", "partial-result"])
def test_worker_result(tmp_path, interrupt):
    """The parent can wait for the worker to exit and then retrieve a complete result."""
    code = textwrap.dedent("""\
        import atexit
        import multiprocessing
        import os
        import sys
        import threading
        from pathlib import Path

        from sage.doctest.control import DocTestDefaults
        from sage.doctest.forker import DocTestWorker

        interrupt = sys.argv[1] == "True"
        payload = "x" * (1 << 20)
        marker = Path(os.environ["TMPDIR"]) / "cleanup"

        def record_threads():
            marker.write_text(" ".join(t.name for t in threading.enumerate()))

        class Interrupt:
            def __reduce__(self):
                os._exit(7)

        class Source:
            basename = path = "test"

            def create_doctests(self, namespace):
                if interrupt:
                    # Stop serialization after writing the first large item.
                    return [], dict(tab=False, line_number=False, optionals=[payload, Interrupt()])
                atexit.register(record_threads)
                raise ValueError(payload)

        worker = DocTestWorker(Source(), DocTestDefaults(environment="sage.doctest"))
        worker.start()
        try:
            worker.join(timeout=15)
            assert worker.exitcode is not None, "worker hung before the parent read its result"
            assert worker.exitcode == (7 if interrupt else 0), worker.exitcode
            worker.save_result_output()
        finally:
            if worker.is_alive():
                multiprocessing.Process.kill(worker)
                worker.join()

        _, result = worker.result
        if interrupt:
            assert result.err == "noresult"
        else:
            assert result.err is ValueError
            assert result.tb.endswith("ValueError: " + payload + "\\n")
            assert "QueueFeederThread" not in marker.read_text()
        """)
    result = subprocess.run([sys.executable, "-c", code, str(interrupt)],
                            env={**os.environ, "TMPDIR": str(tmp_path)},
                            capture_output=True, text=True, timeout=60, check=False)
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.skipif(sys.platform != "darwin", reason="macOS psutil initialization")
def test_cpu_time_after_fork():
    """The timer can use psutil in a worker forked from a threaded parent."""
    pytest.importorskip("psutil")
    # Start a fresh interpreter: pytest or its plugins may already have
    # imported psutil, which would hide the initialization problem.
    code = textwrap.dedent("""\
        import os
        import resource
        import threading

        from sage.doctest.forker import init_sage
        from sage.doctest.util import Timer

        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        init_sage()

        class RunningInterface:
            def __call__(self):
                return self

            def is_running(self):
                return True

            def pid(self):
                return os.getpid()

        # Make macOS enforce its Objective-C initialization checks after fork.
        threading.Thread(target=threading.Event().wait, daemon=True).start()
        pid = os.fork()
        if pid == 0:
            assert Timer()._quick_cputime([RunningInterface()]) >= 0
            os._exit(0)
        _, status = os.waitpid(pid, 0)
        assert os.waitstatus_to_exitcode(status) == 0, status
        """)
    result = subprocess.run([sys.executable, "-c", code], capture_output=True,
                            text=True, timeout=60, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
