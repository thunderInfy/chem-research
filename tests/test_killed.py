"""A process that is killed gives no verdict. FLINT ends the process with abort() when it gets no memory, and the system may kill it.
No code of ours runs after that, so whoever started it must see it in the exit code and in what is missing."""
import json
import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest
from made_up import mechanism_text, thermo_text

ROOT = Path(__file__).resolve().parents[1]
TRANSPORT = "".join(f"{name:8} 1 100.0 3.0 0.0 0.0 0.0\n" for name in ("A", "B", "C", "D2"))
REACTIONS = """
    A=B 2E9 0E0 0E0
    REV/1E9 0E0 0E0/
    A+B=>D2 1E13 0E0 0E0"""
RANGE = "--range", 900, 1100
SIGNALS = signal.SIGABRT, signal.SIGKILL
# main() of a module, with the function that does the arithmetic replaced by the end of the process
KILLED = """
import importlib, os, sys
main, module, name, number, *arguments = sys.argv[1:]
module = importlib.import_module(module)
assert callable(getattr(module, name))
setattr(module, name, lambda *a, **k: os.kill(os.getpid(), int(number)))
sys.argv[1:] = arguments
sys.exit(importlib.import_module(main).main())
"""
SEARCHES = {  # module, its function for the arithmetic, options, checker
    "balance": ("balance", "certify", (*RANGE, "--factor", 2, "--nodes", 2), "balance_check"),
    "count": ("balance_count", "certify_counts", ("--temperatures", 1000, "--factors", 2), "balance_count_check"),
    "collision": ("collision", "certificate", (*RANGE, "--factor", 1), "collision_check"),
    "total": ("collision_total", "certificate", (*RANGE, "--factor", 1, "--total"), "collision_total_check")}


def python(*arguments):
    return subprocess.run([sys.executable, *map(str, arguments)], capture_output=True, text=True, timeout=120)


def assert_no_verdict(main, module, function, number, *arguments):
    """Run main() of a command where this function kills the process: it must fail and print nothing like a verdict."""
    process = python("-c", KILLED, f"chemcert.{main}", f"chemcert.{module}", function, int(number), *arguments)
    assert process.returncode == -number, process.stderr
    assert not any(word in process.stdout for word in ("VERIFIED", "REFUTED", "UNKNOWN", "OK", "accepted", "written"))


@pytest.fixture
def files(tmp_path):
    paths = [tmp_path / name for name in ("mech.txt", "thermo.txt", "transport.txt")]
    for path, text in zip(paths, (mechanism_text(REACTIONS), thermo_text(), TRANSPORT)):
        path.write_text(text)
    return paths


@pytest.mark.parametrize("number", SIGNALS)
@pytest.mark.parametrize("name", SEARCHES)
def test_a_killed_command_prints_no_verdict(tmp_path, files, name, number):
    module, function, options, checker = SEARCHES[name]
    search = "collision" if name == "total" else module
    files = files if search == "collision" else files[:2]
    certificate = tmp_path / "certificate.json"
    command = *files, *options, "--out", certificate
    assert_no_verdict(search, module, function, number, *command)
    assert not certificate.exists()
    missing = python("-m", f"chemcert.{checker}", certificate, *files)
    assert (missing.returncode, missing.stdout) == (2, "") and str(certificate) in missing.stderr
    assert python("-m", f"chemcert.{search}", *command).returncode == 0  # the same command, not killed
    assert python("-m", f"chemcert.{checker}", certificate, *files).returncode == 0
    assert_no_verdict(checker, checker, "verify", number, certificate, *files)


@pytest.mark.parametrize("number", SIGNALS)
def test_a_killed_thermo_check_prints_no_verdict(tmp_path, files, number):
    thermo, certificate = files[1], tmp_path / "certificate.json"
    assert_no_verdict("__main__", "search", "certify", number, thermo, "--out", certificate)
    assert not certificate.exists()
    assert python("-m", "chemcert", thermo, "--out", certificate).returncode == 0
    assert python("-m", "chemcert.check", certificate, thermo).returncode == 0
    assert_no_verdict("check", "check", "verify", number, certificate, thermo)


# tools/recheck.py with three made-up cases in place of the real ones. "good" and "later" come out as published. In "killed" a command that
# the case runs is killed ("child"), or the process of the case itself ("itself").
DRIVER = """
import os, sys
from pathlib import Path
HERE = Path(__file__).parent
TOOLS, function, number, jobs = sys.argv[1:]
sys.path.insert(0, TOOLS)
import recheck

recheck.OUT, recheck.PUBLISHED = HERE, HERE / "published.json"

def good(out):
    return dict(a="1")

def child(out):
    recheck.run("ends_itself", number)
    return dict(a="1")

def itself(out):
    os.kill(os.getpid(), int(number))
    return dict(a="1")

recheck.cases = lambda: dict(good=recheck.Case(good, (), ()), killed=recheck.Case(globals()[function], (), ()),
                             later=recheck.Case(good, (), ()))
if __name__ == "__main__":
    sys.exit(recheck.main(["--all", "--jobs", jobs]))
"""


@pytest.mark.parametrize("number", SIGNALS)
@pytest.mark.parametrize("function", ("good", "child", "itself"))
@pytest.mark.parametrize("jobs", (1, 2))
def test_a_killed_case_is_not_the_same(tmp_path, monkeypatch, function, number, jobs):
    group = {"source": "made up", "values": {"a": "1"}}
    (tmp_path / "published.json").write_text(json.dumps(dict.fromkeys(("good", "killed", "later"), [group])))
    (tmp_path / "ends_itself.py").write_text("import os, sys\nos.kill(os.getpid(), int(sys.argv[1]))\n")
    monkeypatch.setenv("PYTHONPATH", str(tmp_path), prepend=os.pathsep)
    state = tmp_path / "killed" / "same.json"
    state.parent.mkdir()
    state.write_text('{"hash": "that of an earlier run"}')
    driver = tmp_path / "driver.py"
    driver.write_text(DRIVER)
    process = python(driver, ROOT / "tools", function, int(number), jobs)
    lines = [line.split()[:2] for line in process.stdout.splitlines()]
    if function == "good":  # nothing is killed
        assert process.returncode == 0 and ["killed", "same"] in lines and state.exists(), process.stderr
        return
    assert process.returncode == 1, process.stderr
    assert ["killed", "same"] not in lines and not state.exists()
    assert ["killed", "FAILED"] in lines and "Traceback" not in process.stderr
    # one line each, in the order in which the cases finish, which is not fixed with 2 jobs
    assert sorted(line for line in lines if line[0] in ("good", "later")) == [["good", "same"], ["later", "same"]]
