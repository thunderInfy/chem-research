"""Checks the two small certificates of experiments/rhf3, then runs its tests, never more than two processes at once.

The large certificates take minutes and are not checked here:
    uv run experiments/rhf3/check.py experiments/rhf3/certificates/*.json
"""
import subprocess
import sys
from pathlib import Path

RHF3 = Path(__file__).parents[1] / "experiments" / "rhf3"


def run_together(*commands):
    runs = [subprocess.Popen([sys.executable, *map(str, c)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for c in commands]
    output = [run.communicate()[0] for run in runs]
    assert [run.returncode for run in runs] == [0] * len(runs), "\n".join(output)


def test_rhf3():
    certificates = [RHF3 / "certificates" / f"{name}.json" for name in ("tiny", "small")]
    run_together([RHF3 / "check.py", *certificates])        # uses two processes itself
    run_together([RHF3 / "test_rhf3.py", "Accepts", "Identity", "Malformed"], [RHF3 / "test_rhf3.py", "Rejects"])
