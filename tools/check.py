#!/usr/bin/env python3
"""Merge check, run locally and on CI: the test suite, in the environment pinned by uv.lock.

Usage: python3 -I tools/check.py
Needs uv, and PyPI for packages that are not cached. Tests of downloaded files are skipped, and listed as skipped, when
cache/ lacks the file (see tools/fetch.py)."""
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent


def main():
    try:
        code = subprocess.run(["uv", "run", "--locked", "pytest", "-q", "-rs", "--no-fold-skipped", "tests"],
                              cwd=ROOT).returncode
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
