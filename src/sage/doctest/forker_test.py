"""Tests for doctest workers."""

import os
import subprocess
import sys
import textwrap
import xml.etree.ElementTree as ET

import pytest


@pytest.mark.skipif(not hasattr(os, "fork"), reason="doctest workers require fork")
def test_junit_xml(tmp_path):
    """Combine parallel doctests and pytest results without changing the exit status."""
    (tmp_path / "example.rst").write_text("::\n\n    sage: print('<&>' + chr(1))\n    expected\n")
    (tmp_path / "other.rst").write_text("::\n\n    sage: 2 + 2\n    4\n")
    (tmp_path / "sample_test.py").write_text("def test_sample():\n    pass\n")
    report = tmp_path / "results.xml"
    report.touch()
    result = subprocess.run(
        [sys.executable, "-m", "sage.doctest", "-p2", "--optional=sage", "--junitxml", str(report),
         "example.rst", "other.rst", "sample_test.py"],
        cwd=tmp_path, capture_output=True, text=True, timeout=120, check=False)
    assert result.returncode == 1, result.stdout + result.stderr
    root = ET.parse(report).getroot()
    suite = root.find("testsuite[@name='sage.doctest']")
    assert suite.get("failures") == "1"
    assert "<&>\ufffd" in suite.find("testcase/failure").text
    assert root.find("testsuite/testcase[@name='test_sample']") is not None


@pytest.mark.skipif(not hasattr(os, "fork"), reason="doctest workers require fork")
@pytest.mark.parametrize("case", ["large-traceback", "interrupted-write", "pickling-error"])
def test_worker_result(tmp_path, case):
    """The worker can exit before the parent reads, and only complete results are visible."""
    code = textwrap.dedent("""\
        import atexit
        import multiprocessing
        import os
        import sys
        import threading
        from pathlib import Path

        from sage.doctest.control import DocTestDefaults
        from sage.doctest.forker import DocTestWorker

        case = sys.argv[1]
        payload = "x" * (1 << 20)
        marker = Path(os.environ["TMPDIR"]) / "cleanup"

        def record_threads():
            marker.write_text(" ".join(t.name for t in threading.enumerate()))

        class BrokenItem:
            def __reduce__(self):
                if case == "interrupted-write":
                    os._exit(7)
                raise ValueError("cannot pickle this item")

        class Source:
            basename = path = "test"

            def create_doctests(self, namespace):
                atexit.register(record_threads)
                if case == "large-traceback":
                    raise ValueError(payload)
                # Interrupt serialization after writing the first large item.
                return [], dict(tab=False, line_number=False, optionals=[payload, BrokenItem()])

        worker = DocTestWorker(Source(), DocTestDefaults(environment="sage.doctest"))
        worker.start()
        try:
            worker.join(timeout=15)
            assert worker.exitcode is not None, "worker hung before the parent read its result"
            assert worker.exitcode == (7 if case == "interrupted-write" else 0), worker.exitcode
            worker.save_result_output()
        finally:
            if worker.is_alive():
                multiprocessing.Process.kill(worker)
                worker.join()

        _, result = worker.result
        if case == "large-traceback":
            assert result.err is ValueError
            assert result.tb.endswith("ValueError: " + payload + "\\n")
        else:
            assert result.err == "noresult"
        if case != "interrupted-write":
            assert "QueueFeederThread" not in marker.read_text()
        """)
    result = subprocess.run([sys.executable, "-c", code, case],
                            env={**os.environ, "TMPDIR": str(tmp_path)},
                            capture_output=True, text=True, timeout=60, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    if case == "pickling-error":
        assert "ValueError: cannot pickle this item" in result.stderr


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
