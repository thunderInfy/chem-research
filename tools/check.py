#!/usr/bin/env python3
"""Merge check, run locally and on CI: the test suite, in the environment pinned by uv.lock.

Usage: python3 -I tools/check.py
Needs uv, and PyPI for packages that are not cached. Tests of downloaded files are skipped, and listed as skipped, when
cache/ lacks the file (see tools/fetch.py).

The tests run in 2 pytest processes. The environment variable CHECK_PROCESSES sets another number, or "auto" for one
per core. A test may start processes of its own: the largest certificate of experiments/band1 uses 3. The slowest tests and
fixtures ("setup") are listed at the end, so that a jump in the time shows in the log of the run that caused it."""
import os
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent


def main():
    # Tests with the same xdist_group mark share a process. The order is the one set in tests/conftest.py.
    parallel = ["-n", os.environ.get("CHECK_PROCESSES") or "2", "--dist", "loadgroup", "--no-loadscope-reorder"]
    try:
        code = subprocess.run(["uv", "run", "--locked", "pytest", "-q", "-rs", "--no-fold-skipped", "--durations=12", *parallel,
                               "tests"], cwd=ROOT).returncode
    except FileNotFoundError:
        print("check FAILED: uv is not installed")
        return 1
    if code:
        print(f"check FAILED: pytest exit code {code}")
        return 1
    print("check ok: no test failed; any skipped tests are listed above")
    return 0


if __name__ == "__main__":
    sys.exit(main())
