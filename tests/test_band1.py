"""Runs the checker and the tests of experiments/band1, unchanged and in full, as subprocesses.

check.py uses 3 processes per certificate. So one lane checks the most expensive certificate, and a second lane, with
about one process at a time, runs the rejection tests and then every other certificate: at most about 4 busy cores.
"""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BAND1 = Path(__file__).parents[1] / "experiments" / "band1"
SLOWEST = BAND1 / "certificates" / "si-ecut100.json"


def lane(*commands):
    """Run commands one after another; return those that failed, with their output."""
    failed = []
    for command in commands:
        run = subprocess.run([sys.executable, *map(str, command)], capture_output=True, text=True)
        if run.returncode:
            failed.append(f"{command} exited with {run.returncode}\n{run.stdout}\n{run.stderr}")
    return failed


def test_band1():
    certificates = sorted((BAND1 / "certificates").glob("*.json"))
    assert SLOWEST in certificates
    rest = [c for c in certificates if c != SLOWEST]
    with ThreadPoolExecutor(2) as pool:
        slow = pool.submit(lane, [BAND1 / "check.py", SLOWEST])
        others = pool.submit(lane, [BAND1 / "test_band1.py"], [BAND1 / "check.py", *rest])
        failed = slow.result() + others.result()
    assert not failed, "\n".join(failed)
