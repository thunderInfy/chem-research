"""An error of a checker is not an answer: every checker, started as a real process, ends with 3 when it breaks, and keeps its old code
when it says no.

The programs run on a copy of the code, so that an error can be planted in the text of one function. Child processes then have it too."""
import ast
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest
from made_up import mechanism_text, thermo_text

ROOT = Path(__file__).resolve().parents[1]
FOLDERS = ("src/chemcert", "src/chemcert/twoel", *(f"experiments/{x}" for x in ("vign1", "band1", "rhf1", "rhf1k", "rhfnband", "rhfblock", "rhfhcp", "rhfpsp", "rhfscreen", "rhflih")))
DATA = "src/chemcert/crystals/helium-fcc.json", "src/chemcert/crystals/helium-hcp.json", "experiments/rhfpsp/rho.json", "experiments/rhfhcp/rho.json", \
    "src/chemcert/twoel/certificates/he-2.json"
WORDS = re.compile(r"VERIFIED|REFUTED|UNKNOWN|REJECTED|PROVEN|MALFORMED|ACCEPTED|\bproven\b|\bOK\b|FAILED")
BUG = 'raise RuntimeError("planted")'
REFUSAL = 'raise NotProven("planted")'
LAST = "INTERNAL ERROR, nothing proven: "
# What these programs compute before the first decision takes 4 to 10 s in every process. The tests put something empty in its place.
QUICK = {
    "experiments/rhfnband/check.py": ("__init__\\(self, certificate, rho", """read_json(Path(certificate).read_bytes()); self.key = "0"; \\
            self.cert = New(tasks=lambda: [["k", 0], ["k", 1]]); self.model = New(about="", unit=New(mid=lambda: 1)); return"""),
    "experiments/rhfhcp/kpoint.py": ("main", """globals().update(Potential=lambda rho: New(G=(), orbits=(), delta=Fr(1), modulus=Fr(1), unit=arb(1), tau=arb(1), tau_direct=arb(1)), \\
                                             Solver=lambda pot: None)""")}

REACTIONS = "A=B 2E9 0E0 0E0\nREV/1E9 0E0 0E0/\nA+M=B+M 1E13 0E0 0E0\nREV/1E13 0E0 0E0/\nA+B=>D2 1E13 0E0 0E0"
FALLOFF = "A+B(+M)=>D2(+M) 1E16 0E0 0E0\nLOW/1E22 0E0 0E0/\nTROE/.6 100 1000/"  # far above the collision limit
TRANSPORT = "".join(f"{name:8} 1 100.0 3.0 0.0 0.0 0.0\n" for name in ("A", "B", "C", "D2"))
RANGE = "--range", "900", "1100", "--factor"
SEARCHES = {  # certificate: how it is made
    "thermo.json": ("__main__", "synthetic.inp", "--reactions", "synthetic.inp"),
    "balance.json": ("balance", "mech.txt", "thermo.txt", *RANGE, "2", "--nodes", "2"),
    "count.json": ("balance_count", "mech.txt", "thermo.txt", "--temperatures", "1000", "--factors", "2"),
    "collision.json": ("collision", "mech.txt", "thermo.txt", "transport.txt", *RANGE, "1"),
    "total.json": ("collision", "mech.txt", "thermo.txt", "transport.txt", *RANGE, "1", "--total"),
    "witness.json": ("collision", "falloff.txt", "thermo.txt", "transport.txt", *RANGE, "1", "--bath", "C", "--pressures", "1"),
    "bound.json": ("collision", "falloff.txt", "thermo.txt", "transport.txt", *RANGE, "1", "--total")}

CHEMCERT, TWOEL, FILES = "src/chemcert/{}.py", "src/chemcert/twoel/{}.py", ("mech.txt", "thermo.txt", "transport.txt")
HCP = "hcp.json", "--rho", str(ROOT / DATA[3]), "--log", "log.txt", "--jobs", "2", "--only", "k:0", "k:1"
# program: file, arguments, function in its decision, and an ordinary "no": other arguments or a refusal planted in that function; its code; its text
CASES = {
    "check": (CHEMCERT, ("thermo.json", "synthetic.inp", "--reactions", "synthetic.inp"), "verify", "bad-", 1, "REJECTED"),
    "balance_check": (CHEMCERT, ("balance.json", *FILES[:2]), "verify", "bad-", 1, "REJECTED"),
    "balance_count_check": (CHEMCERT, ("count.json", *FILES[:2]), "verify", "bad-", 1, "REJECTED"),
    "collision_check": (CHEMCERT, ("collision.json", *FILES), "verify", "bad-", 1, "REJECTED"),
    "collision_total_check": (CHEMCERT, ("total.json", *FILES), "verify", "bad-", 1, "REJECTED"),
    "energy_claim": (CHEMCERT, ("claim.json",), "judge", ("empty.json",), 2, "malformed claim"),
    "molecule_claim": (CHEMCERT, ("molecule.json",), "judge", ("empty.json",), 2, "malformed claim"),
    "he_check": (TWOEL, ("he-2.json",), "interval", ("empty.json",), 2, "REFUSED: "),
    "h2plus_check": (TWOEL, ("h2plus-R1.4.json",), "intervals", ("empty.json",), 2, "REFUSED: "),
    "h2_check": (TWOEL, ("h2-R1.4.json",), "interval", ("empty.json",), 2, "REFUSED: "),
    "h2_depth_check": (TWOEL, ("depth.json", "2"), "bounds", ("empty.json",), 2, "REFUSED: "),
    "vign1": ("experiments/vign1/check.py", ("empty.json", *FILES[:2]), "_check", (), 1, "UNKNOWN: rejected"),
    "vign1 frame": ("experiments/vign1/check_frame.py", ("empty.json", *FILES[:2]), "check", (), 1, "UNKNOWN: rejected"),
    "vign1 family": ("experiments/vign1/check_family.py", ("empty.json", *FILES[:2]), "_check", (), 1, "UNKNOWN: rejected"),
    "rhf1": ("experiments/rhf1/check.py", ("pinned.json",), "lower_bound", ("wrong.json",), 1, "NOT VERIFIED"),
    "rhf1k": ("experiments/rhf1k/check.py", ("insulator-8.json",), "bounds", ("wrong-k.json",), 1, "NOT VERIFIED"),
    "rhfnband": ("experiments/rhfnband/check.py", HCP, "do", REFUSAL, 1, "UNKNOWN: 2 of 2 failed"),
    "rhfblock": ("experiments/rhfblock/kpoint.py", ("check", "40", "0,0,0", "1,0,0"), "run", REFUSAL, 1, "NOT PROVEN: planted"),
    "rhfhcp": ("experiments/rhfhcp/kpoint.py", ("kinetic", "0.3", "0.7"), "run_kinetic", REFUSAL, 1, "NOT PROVEN: planted")}
MOLECULE = {"system": "He", "quantity": "total energy", "energy": "-2.90372", "tolerance": "0.0001", "unit": "Ha",
            "model": "exact nonrelativistic energy, fixed point nuclei"}
TWO_ELECTRONS = "he_check", "h2plus_check", "h2_check"
DEPTH = {"format": "h2-depth-1", "helium": "he-2.json", "upper": "h2-R1.4.json", "left": "1/2", "points": [["7/5", "h2plus", "h2plus-R1.4.json"]], "right": "33"}
PROGRAMS = pytest.mark.parametrize("name", CASES)


@pytest.fixture(scope="module")
def tree(tmp_path_factory):
    """A copy of the code, and beside it a folder `in` with the input files."""
    root = tmp_path_factory.mktemp("exit")
    for file in (*DATA, *(str(path.relative_to(ROOT)) for folder in FOLDERS for path in (ROOT / folder).glob("*.py"))):
        (root / file).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / file, root / file)
    for file, (function, statement) in QUICK.items():
        text = planted((root / file).read_text(), function, statement)
        (root / file).write_text(text.replace("\nimport json\n", "\nimport json\nfrom types import SimpleNamespace as New\n", 1))
    here = root / "in"
    here.mkdir()
    for file, text in zip(FILES, (mechanism_text(REACTIONS), thermo_text(), TRANSPORT)):
        (here / file).write_text(text)
    (here / "falloff.txt").write_text(mechanism_text(FALLOFF))
    for file in ("tests/data/synthetic.inp", "experiments/rhf1/certificates/pinned.json", "experiments/rhf1k/certificates/insulator-8.json",
                 "experiments/rhfnband/runs/hcp-21-21-13/hcp.json",
                 *(f"src/chemcert/twoel/certificates/{CASES[name][1][0]}" for name in TWO_ELECTRONS)):
        shutil.copy(ROOT / file, here)
    for file, wrong in (("pinned.json", "wrong.json"), ("insulator-8.json", "wrong-k.json")):
        certificate = json.loads((here / file).read_text())
        certificate["E_low"] = certificate["E_high"]
        (here / wrong).write_text(json.dumps(certificate))
    claim, = (x for x in re.findall(r"```json\n(.*?)```", (ROOT / "README.md").read_text(), re.S) if '"tolerance"' in x)
    (here / "claim.json").write_text(claim)
    (here / "molecule.json").write_text(json.dumps(MOLECULE))
    (here / "depth.json").write_text(json.dumps(DEPTH))
    (here / "empty.json").write_text("{}")
    (here / "deep.json").write_text("[" * 100000)
    for file, (search, *arguments) in SEARCHES.items():
        run = start(root, CHEMCERT.format(search), *arguments, "--out", file)
        assert run.returncode == 0, run.stderr
        text = (here / file).read_text()
        digest = re.search(r'"([0-9a-f]{64})"', text)[1]
        (here / f"bad-{file}").write_text(text.replace(digest, digest[::-1]))
    return root


def planted(text, function, statement):
    """The statement first in the function, which is given by a pattern for its name and perhaps the start of its arguments."""
    new, count = re.subn(rf"^( *)def {function}\b.*\):\n", lambda m: f"{m[0]}{m[1]}    {statement}\n", text, flags=re.M)
    assert count == 1, function
    return new


def start(root, file, *arguments, path=(), stdout=subprocess.PIPE, limit=600):
    """Run the program. At the time limit it is stopped with its worker processes, which are in the same process group."""
    environment = {**os.environ, "PYTHONPATH": os.pathsep.join(map(str, (*path, root / "src"))), "OPENBLAS_NUM_THREADS": "1"}
    with subprocess.Popen([sys.executable, str(root / file), *arguments], cwd=root / "in", env=environment, stdout=stdout, stderr=subprocess.PIPE,
                          text=True, start_new_session=True) as process:
        try:
            output, errors = process.communicate(timeout=limit)
        except BaseException:                                         # also Ctrl-C, which does not reach another session by itself
            os.killpg(process.pid, signal.SIGKILL)
            raise
    return subprocess.CompletedProcess(process.args, process.returncode, output, errors)


@pytest.fixture
def plant(tree):
    """plant(file, function, statement) puts the statement first in the function. Undone after the test."""
    before = {}

    def put(file, function, statement):
        text = (tree / file).read_text()
        before.setdefault(file, text)
        (tree / file).write_text(planted(text, function, statement))
    yield put
    for file, text in before.items():
        (tree / file).write_text(text)
    (tree / "in" / "log.txt").unlink(missing_ok=True)


def case(name):
    file, arguments, *rest = CASES[name]
    return file.format(name), arguments, *rest


def is_internal(run, error):
    assert run.returncode == 3, (run.stdout, run.stderr)
    assert not WORDS.search(without_assumptions(run.stdout)), run.stdout
    assert "Traceback (most recent call last)" in run.stderr
    last = run.stderr.splitlines()[-1]
    assert last.startswith(LAST) and error in last, run.stderr


def without_assumptions(text):
    """Some programs first print what they assume, under a heading `... not proven`; in rhfnband that ends with the line of the key."""
    text = re.sub(r"\AWhat is computed:.*?\nkey ", "", text, flags=re.S)
    return re.sub(r"^Assumed, not proven: |^ASSUMED: .*", "", text, flags=re.M)


@PROGRAMS
def test_an_error_in_the_decision(tree, plant, name):
    file, arguments, function, *_ = case(name)
    plant(file, function, BUG)
    is_internal(start(tree, file, *arguments), "planted")


@PROGRAMS
def test_an_answer_that_cannot_be_written(tree, plant, name):
    """Standard output on a full disk. Nobody has read an answer then, so the code may not be that of one."""
    file, arguments, *_ = case(name)
    with open("/dev/full", "w") as full:
        run = start(tree, file, *arguments, stdout=full)
    assert run.returncode == 3, run.stderr
    last = run.stderr.splitlines()[-1]
    assert last.startswith(LAST) and "No space left on device" in last, run.stderr


@pytest.mark.parametrize("name", [name for name in CASES if name != "h2plus_check"])  # that one does not use it
def test_flint_cannot_be_imported(tree, tmp_path, name):
    file, arguments, *_ = case(name)
    (tmp_path / "flint.py").write_text('raise ImportError("no flint here")\n')
    run = start(tree, file, *arguments, path=[tmp_path])
    is_internal(run, "no flint here")
    assert run.stdout == ""


@PROGRAMS
def test_an_ordinary_no_keeps_its_code(tree, plant, name):
    file, arguments, function, no, code, text = case(name)
    if no == "bad-":
        arguments = no + arguments[0], *arguments[1:]
    elif isinstance(no, tuple):
        arguments = no or arguments
    else:
        plant(file, function, no)
    run = start(tree, file, *arguments)
    assert run.returncode == code and text in run.stdout + run.stderr, (run.stdout, run.stderr)
    assert "INTERNAL" not in run.stderr


@pytest.mark.parametrize("name, module, constant", [
    ("he_check", "he_check", "W"), ("h2plus_check", "h2plus_check", "D"), ("h2_check", "h2plus_check", "D"), ("h2_check", "h2_check", "V"),
    ("h2_depth_check", "h2_check", "V")])
def test_an_error_while_a_two_electron_module_is_loaded(tree, name, module, constant):
    """These compute constants before `main`; h2_check loads h2plus_check. Python ends with 1 there, which would read as UNKNOWN."""
    path = tree / TWOEL.format(module)
    text = path.read_text()
    broken, count = re.subn(rf"^( +){constant} = ", rf"\1{BUG}\n\g<0>", text, flags=re.M)
    assert count == 1
    path.write_text(broken)
    try:
        run = start(tree, TWOEL.format(name), *CASES[name][1])
    finally:
        path.write_text(text)
    is_internal(run, "planted")
    assert run.stdout == ""


FORGED = "\nPROVEN, Z = 2\n"


@pytest.mark.parametrize("name", [*TWO_ELECTRONS, "h2_depth_check"])
def test_a_line_feed_in_a_name_or_a_key_adds_no_line(tree, name):
    """The name of a file that is absent, and a key of a certificate, as an unknown key and twice."""
    here = tree / "in"
    good = (here / CASES[name][1][0]).read_text().strip()
    key = json.dumps(FORGED)
    (here / "key.json").write_text(f"{good[:-1]}, {key}: 1}}")
    (here / "twice.json").write_text(f"{good[:-1]}, {key}: 1, {key}: 1}}")
    for file in (f"absent{FORGED}.json", "key.json", "twice.json"):
        run = start(tree, TWOEL.format(name), file)
        assert (run.returncode, run.stderr) == (2, "")
        assert run.stdout.startswith("REFUSED: ") and len(run.stdout.splitlines()) == 1 and run.stdout.endswith("\n"), run.stdout
        assert ("PROVEN" in run.stdout) == (file[:6] == "absent")                    # escaped, in that one line


OF_FALLOFF = {"collision_check": "witness.json", "collision_total_check": "bound.json"}  # a certificate that needs chemcert.falloff


def check_falloff(tree, name):
    return start(tree, CHEMCERT.format(name), OF_FALLOFF[name], "falloff.txt", *FILES[1:])


@pytest.mark.parametrize("name, file, function", [
    ("collision_check", "falloff", "share"), ("collision_check", "collision_check", "verify_witness"),
    ("collision_total_check", "falloff", "ceiling"), ("collision_total_check", "collision_total_check", "verify_bounded")])
def test_an_error_in_the_falloff_code(tree, plant, name, file, function):
    run = check_falloff(tree, name)
    assert run.returncode == 0 and "OK: every certificate checks" in run.stdout, (run.stdout, run.stderr)
    plant(CHEMCERT.format(file), function, BUG)
    is_internal(check_falloff(tree, name), "planted")


@pytest.mark.parametrize("name", OF_FALLOFF)
@pytest.mark.parametrize("first", ["from flint import arb", "from fractions import Fraction"])
def test_the_falloff_module_cannot_be_imported(tree, name, first):
    """At its import of flint, and at its first statement."""
    module = tree / CHEMCERT.format("falloff")
    text = module.read_text()
    assert text.count(f"{first}\n") == 1
    module.write_text(text.replace(f"{first}\n", 'raise ImportError("no falloff here")\n', 1))
    try:
        run = check_falloff(tree, name)
    finally:
        module.write_text(text)
    is_internal(run, "no falloff here")
    assert run.stdout == ""


@pytest.mark.parametrize("name, field", [("collision_check", "witnesses"), ("collision_total_check", "bounded")])
def test_a_false_or_malformed_falloff_item_is_rejected(tree, name, field):
    certificate = json.loads((tree / "in" / OF_FALLOFF[name]).read_text())
    item = certificate[field][0]
    false = {"at": {"1": {**item["at"]["1"], "low": "1000000"}}} if field == "witnesses" else {"high": "1/1000000"}
    for changes in (false, {"verdicts": None}, {next(iter(false)): 5}):
        certificate[field][0] = {**item, **changes}
        (tree / "in" / "forged.json").write_text(json.dumps(certificate))
        run = start(tree, CHEMCERT.format(name), "forged.json", "falloff.txt", *FILES[1:])
        assert run.returncode == 1 and "REJECTED" in run.stdout and "OK" not in run.stdout and "INTERNAL" not in run.stderr, run


@pytest.mark.parametrize("package, name", [("numpy", "vign1 frame"), ("numpy", "rhfnband"), ("numpy", "rhfhcp"), ("ruamel/yaml", "check")])
def test_another_package_cannot_be_imported(tree, tmp_path, package, name):
    file, arguments, *_ = case(name)
    (tmp_path / package).mkdir(parents=True)
    (tmp_path / package / "__init__.py").write_text('raise ImportError("not here")\n')
    if name == "check":  # it needs this package only for a YAML file
        (tmp_path / "ruamel" / "__init__.py").touch()
        (tmp_path / "thermo.yaml").write_text("species: []\n")
        arguments = "thermo.json", str(tmp_path / "thermo.yaml")
    is_internal(start(tree, file, *arguments, path=[tmp_path]), "not here")


@pytest.mark.parametrize("statement, error", [(BUG, "planted"), ("os._exit(1)", "a process died")])
def test_an_error_in_a_worker_of_the_frame_checker(tree, plant, statement, error):
    file = "experiments/vign1/check_frame.py"
    plant(file, "check", "list(in_order(lambda k: local(None, None, k), 2, 2))")
    plant(file, "local", statement)
    is_internal(start(tree, file, "empty.json", *FILES[:2], "--jobs", "2"), error)


def test_a_worker_of_the_depth_checker_dies(tree, plant):
    """A distance without a bound may not be left out."""
    file, arguments, function, *_ = case("h2_depth_check")
    plant(file, function, "if job[0] == 'h2plus': os._exit(1)")
    is_internal(start(tree, file, *arguments), "terminated abruptly")


def alive(pid):
    state = subprocess.run(["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
    return state != "" and state[0] != "Z"                            # Z: dead, only not yet collected


def test_no_worker_survives_the_time_limit(tree, plant):
    """The workers of the depth checker sleep. Each first leaves a file with its number."""
    file, arguments, function, *_ = case("h2_depth_check")
    plant(file, function, "import time; open(f'worker-{os.getpid()}', 'w').close(); time.sleep(3600)")
    for limit in (5, 20, 80, 320):                                    # on a busy machine the workers may start late
        with pytest.raises(subprocess.TimeoutExpired):
            start(tree, file, *arguments, limit=limit)
        workers = [int(path.name.split("-")[1]) for path in (tree / "in").glob("worker-*")]
        if workers:
            break
    assert workers
    end = time.monotonic() + 30
    while any(map(alive, workers)) and time.monotonic() < end:
        time.sleep(0.1)
    assert not any(map(alive, workers))


def test_a_worker_of_the_band_checker_dies(tree, plant):
    plant("experiments/rhfnband/check.py", "do", "os._exit(1)")
    is_internal(start(tree, "experiments/rhfnband/check.py", *HCP), "the process ended")


@pytest.mark.parametrize("name, code", [("vign1", 2), ("vign1 frame", 2), ("vign1 family", 2), ("rhf1", 1), ("rhf1k", 1), ("rhfnband", 1), ("check", 2),
                                        ("energy_claim", 2), ("molecule_claim", 2)])
def test_a_missing_file_is_not_an_internal_error(tree, name, code):
    file, arguments, *_ = case(name)
    run = start(tree, file, "absent.json", *arguments[1:])
    assert (run.returncode, run.stderr) == (code, "absent.json: No such file or directory\n")
    assert not re.search(r"(?<!NOT )VERIFIED", run.stdout)


@pytest.mark.parametrize("name, code", [("check", 1), ("balance_check", 1), ("collision_check", 1), ("energy_claim", 2), ("vign1", 1), ("vign1 family", 1), ("rhf1", 1),
                                        ("rhf1k", 1), ("rhfnband", 1), ("molecule_claim", 2)])
def test_a_file_nested_too_deeply_is_not_an_internal_error(tree, name, code):
    file, arguments, *_ = case(name)
    run = start(tree, file, "deep.json", *arguments[1:])
    assert run.returncode == code and "Traceback" not in run.stderr, run.stderr


@pytest.mark.parametrize("name, arguments", [("rhfhcp", x) for x in ((), ("chekc",), ("check",), ("check", "1,2"), ("kinetic", "0.5"), ("control", "8"))]
                         + [("rhfblock", x) for x in ((), ("chekc",), ("check",), ("check", "40"), ("check", "40", "1,2"), ("check", "0", "0,0,0"))])
def test_wrong_usage(tree, name, arguments):
    run = start(tree, case(name)[0], *arguments)
    assert (run.returncode, run.stdout) == (2, "") and run.stderr.startswith("usage: ")
    assert name == "rhfblock" or run.stderr.count("\n") == 1


@pytest.mark.parametrize("name", ["vign1", "vign1 frame", "vign1 family"])
def test_wrong_usage_of_the_ignition_checkers(tree, name):
    file, arguments, *_ = case(name)
    for wrong in ((), arguments[:-1], (*arguments, "more")):
        run = start(tree, file, *wrong)
        assert (run.returncode, run.stdout) == (2, "") and run.stderr.startswith("usage: ")


@pytest.mark.parametrize("name, file", [("energy_claim", DATA[1]), ("molecule_claim", DATA[4])])
def test_a_broken_record_of_ours(tree, name, file):
    record = tree / file
    text = record.read_text()
    record.write_text("{}")
    try:
        is_internal(start(tree, CHEMCERT.format(name), *CASES[name][1]), record.name)
    finally:
        record.write_text(text)


def test_the_copies_of_the_helper_agree():
    """These programs load nothing from chemcert.source, so that no file is added to what one has to trust. Each has the function itself."""
    copies = set()
    for name in ("rhf1", "rhf1k", "rhfnband", "rhfblock", "rhfhcp"):
        tree = ast.parse((ROOT / case(name)[0]).read_text())
        function, = (x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == "internal_error")
        copies.add(ast.dump(function))
    assert len(copies) == 1
