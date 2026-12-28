"""Runs the tests of experiments/rhf3k as a subprocess, except the class Slow. They check deep.json in full, and of
ionic.json the fields, the orbits and two k-points: the complete check of ionic.json takes minutes and is not run here."""
import subprocess
import sys
from pathlib import Path

RHF3K = Path(__file__).parents[1] / "experiments" / "rhf3k"


def test_checker():
    assert sorted(p.name for p in (RHF3K / "certificates").glob("*.json")) == ["deep.json", "ionic.json"]
    command = [sys.executable, RHF3K / "test_rhf3k.py", "Accepts", "Constants", "Rejects"]       # one process shares results
    result = subprocess.run([*map(str, command)], capture_output=True, text=True)
    assert result.returncode == 0, f"{command} exited with {result.returncode}\n{result.stdout}\n{result.stderr}"
