#!/usr/bin/env python3
"""Exercise the real solver's mandatory fort.23 delivery contract."""
import pathlib
import resource
import shutil
import signal
import subprocess
import sys
import tempfile

solver = pathlib.Path(sys.argv[1]).resolve()
fixtures = pathlib.Path(sys.argv[2]).resolve()


def file_limit():
    signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGXFSZ})
    resource.setrlimit(resource.RLIMIT_FSIZE, (1048576, 1048576))


with tempfile.TemporaryDirectory(prefix="solver-delivery-", dir=sys.argv[3]) as temporary:
    root = pathlib.Path(temporary)

    def run(name, setup=None, trace=False, injection=None):
        directory = root / name
        directory.mkdir()
        (directory / "fort.18").symlink_to(fixtures / "fort.18")
        if name == "full":
            (directory / "fort.23").symlink_to("/dev/full")
        command = [str(solver)]
        if trace:
            command = ["strace", "-yy", "-e", "trace=write,fsync", "-o", "trace"] + command
        if injection is not None:
            command[1:1] = ["-e", injection]
        with (fixtures / "axisym_wall.data").open() as deck:
            result = subprocess.run(command, cwd=directory, stdin=deck,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                    preexec_fn=setup, timeout=180)
        combined = result.stdout + result.stderr
        if name == "control":
            assert result.returncode == 0, combined.decode(errors="replace")
            assert b"EIGENVALUE FROM WP / WK =" in combined
            assert (directory / "fort.23").stat().st_size > 1048576
        else:
            assert result.returncode != 0, f"{name}: truncated output reported success"
            assert b"output write" in combined, combined.decode(errors="replace")
        print(f"solver output {name}: PASS (exit {result.returncode})", flush=True)
        return directory

    traced = shutil.which("strace") is not None
    control = run("control", trace=traced)
    run("full")
    run("limited-regular-file", setup=file_limit)
    if traced:
        # Target a real fort.23 write using its ordinal in the unchanged
        # production control path.  Successful short-return injection drops
        # bytes without setting errno; fsync on the ordinary file still works.
        writes = [line for line in (control / "trace").read_text().splitlines()
                  if line.startswith("write(")]
        ordinal = next(index for index, line in enumerate(writes, 1)
                       if "/fort.23>" in line)
        failed = run("short-write", trace=True,
                     injection=f"inject=write:retval=1:when={ordinal}")
        trace = (failed / "trace").read_text()
        assert any("/fort.23>" in line and "(INJECTED)" in line
                   for line in trace.splitlines()), trace
        assert any("fsync(" in line and "/fort.23>" in line and "= 0" in line
                   for line in trace.splitlines()), trace
    else:
        print("solver short-write injection: SKIP (strace unavailable)", flush=True)
