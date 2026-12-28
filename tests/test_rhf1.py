"""Runs the checker on every certificate and the tests of experiments/rhf1, as two concurrent subprocesses."""
import subprocess
import sys
from pathlib import Path

RHF1 = Path(__file__).parents[1] / "experiments" / "rhf1"


def test_rhf1():
    certificates = sorted((RHF1 / "certificates").glob("*.json"))
    assert len(certificates) >= 4
    commands = [[RHF1 / "check.py", *certificates], [RHF1 / "test_rhf1.py"]]
    runs = [subprocess.Popen([sys.executable, *map(str, c)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for c in commands]
    output = [run.communicate()[0] for run in runs]
    assert [run.returncode for run in runs] == [0, 0], "\n".join(output)
