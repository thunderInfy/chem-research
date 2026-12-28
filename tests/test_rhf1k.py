"""Runs the checker and the tests of experiments/rhf1k, unchanged and in full, as subprocesses."""
import subprocess
import sys
from pathlib import Path

RHF1K = Path(__file__).parents[1] / "experiments" / "rhf1k"


def run(*command):
    result = subprocess.run([sys.executable, *map(str, command)], capture_output=True, text=True)
    assert result.returncode == 0, f"{command} exited with {result.returncode}\n{result.stdout}\n{result.stderr}"


def test_certificates():
    certificates = sorted((RHF1K / "certificates").glob("*.json"))
    assert len(certificates) == 7
    run(RHF1K / "check.py", *certificates)


def test_accepts_and_constants():
    run(RHF1K / "test_rhf1k.py", "Accepts", "Constants")


def test_rejections():
    run(RHF1K / "test_rhf1k.py", "Rejects")
