"""Runs the checker on the two small certificates of experiments/rhf3, and its tests, as subprocesses.

Each test starts one subprocess at a time, so that a parallel run can put them side by side. check.py uses 2 processes
per certificate. The large certificates take minutes and are not checked here:
    uv run experiments/rhf3/check.py experiments/rhf3/certificates/*.json
"""
import subprocess
import sys
from pathlib import Path

RHF3 = Path(__file__).parents[1] / "experiments" / "rhf3"


def run(*command):
    result = subprocess.run([sys.executable, *map(str, command)], capture_output=True, text=True)
    assert result.returncode == 0, f"{command} exited with {result.returncode}\n{result.stdout}\n{result.stderr}"


def test_small_certificates():
    run(RHF3 / "check.py", *[RHF3 / "certificates" / f"{name}.json" for name in ("tiny", "small")])


def test_accepts_identity_malformed():
    run(RHF3 / "test_rhf3.py", "Accepts", "Identity", "Malformed")


def test_rejects():
    run(RHF3 / "test_rhf3.py", "Rejects")
