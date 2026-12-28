"""Runs the checker and the tests of experiments/band1, unchanged and in full, as subprocesses.

check.py uses 3 processes per certificate. The most expensive certificate takes most of the time of the whole suite, so
it is a test of its own, which a parallel run starts first (see conftest.py).
"""
import subprocess
import sys
from pathlib import Path

BAND1 = Path(__file__).parents[1] / "experiments" / "band1"
SLOWEST = BAND1 / "certificates" / "si-ecut100.json"


def run(*command):
    result = subprocess.run([sys.executable, *map(str, command)], capture_output=True, text=True)
    assert result.returncode == 0, f"{command} exited with {result.returncode}\n{result.stdout}\n{result.stderr}"


def test_slowest_certificate():
    run(BAND1 / "check.py", SLOWEST)


def test_other_certificates():
    certificates = sorted((BAND1 / "certificates").glob("*.json"))
    assert SLOWEST in certificates
    run(BAND1 / "check.py", *[c for c in certificates if c != SLOWEST])


def test_rejections():
    run(BAND1 / "test_band1.py")
