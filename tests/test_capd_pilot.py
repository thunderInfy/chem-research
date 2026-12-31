"""The table of the CAPD pilot and the script of the counted runs, on made-up logs and a made-up program."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = "tolerances 1e-07 1e-13 order 10 target 400 budget 60 abs=1e-7 set=pped2\n"
STEP = "step {} t {} h {} cpu {} T 1500.5 width 2e-9 relative 1e-8 HCO absolute 0.1 CO\n"


def table(mode, *paths):
    return subprocess.run([sys.executable, "-I", ROOT / "experiments/vign1/capd_pilot.py", mode, *map(str, paths)], capture_output=True, text=True, check=True).stdout


def test_table(tmp_path):
    (tmp_path / "gri30-r10.gri30-r10-45.o10.log").write_text(SETTINGS + STEP.format(50, 0.4, 0.008, 10) + STEP.format(100, 0.8, 0.004, 20) + "LIMIT cpu budget\n")
    (tmp_path / "gri30-c2-ss.0.long.log").write_text(SETTINGS + STEP.format(1000, 4, 0.004, 90))
    (tmp_path / "notes.log").write_text("no run\n")
    full = table("full", tmp_path)
    assert "| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-07, rel 1e-13, set=pped2 | 100 | 0.8 | 0.008, 0.004 | 0.2 | 50 | 2e-09 | budget used |" in full
    assert "| 29 | maximum | 0 % | 10 |" in full and "stopped by us" in full and full.endswith("2 configurations, 0.03 CPU hours\n")
    short = table("short", tmp_path)
    assert "| 48 | maximum/2^10, T - T0 | 45 % | 1 | 10 |" in short and "| 29 | maximum | 0 % | 10 |" in short


def test_of_two_copies_the_longer_counts_and_two_runs_both_count(tmp_path):
    first = SETTINGS + STEP.format(50, 0.2, 0.004, 5)
    for folder, text in ("a", first), ("b", first + STEP.format(100, 0.4, 0.004, 30)), ("c", SETTINGS + STEP.format(50, 0.2, 0.004, 6)):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / "gri30-ss.0.x.log").write_text(text)
    for order in ("a", "b"), ("b", "a"):
        assert "| 0.3 |" in (text := table("full", *(tmp_path / f for f in order))) and "1 configurations" in text
    assert "2 configurations, 0.01 CPU hours" in table("full", *(tmp_path / f for f in "abc"))


def test_the_script_runs_both_cases_and_keeps_the_ends(tmp_path):
    for name, code in ("one", 3), ("two", 0):
        program = tmp_path / name
        program.write_text(f'#!/bin/bash\necho "settings $@"\necho "{STEP.format(100, 0.4, 0.004, 9).strip()}"\necho "LIMIT cpu budget"\nexit {code}\n')
        program.chmod(0o755)
    command = ["bash", ROOT / "experiments/vign1/capd_long.sh", tmp_path / "one", tmp_path / "two", tmp_path / "logs"]
    out = subprocess.run(command, capture_output=True, text=True).stdout
    first, second = ((tmp_path / f"logs/{case}.log").read_text() for case in ("gri30", "gri30-c2"))
    assert "settings cross 0 10 abs=1e-7 rel=1e-13" in first and "budget=86400" in first and "# exit code 3" in first
    assert "settings cross 0 12 abs=1e-9 rel=1e-13" in second and "budget=43200" in second and "# exit code 0" in second
    assert out.count("LIMIT cpu budget") == 2 and out.endswith("both runs are over\n")
    assert "not overwritten" in subprocess.run(command, capture_output=True, text=True).stdout
    assert (tmp_path / "logs/gri30.log").read_text() == first
