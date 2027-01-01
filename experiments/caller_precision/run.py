"""Does a checker depend on the precisions that its caller has set? flint (ctx.prec) and decimal (getcontext().prec) keep them for the whole process.

Usage: uv run python experiments/caller_precision/run.py FOLDER [CASE ...]

Each case is one checker and one small certificate. It is run in new processes, one at a time, by calling the function that the command calls:
  reference    import the checker, call it
  after A      import the checker, set the precisions A, call it
  before A     set the precisions A, import the checker, call it
  again A      import the checker, set A, call it, set the precisions back to what they were after the import, call it again: the second answer
               (different only if the first call leaves something behind, such as a cached ball)
A is given in SETTINGS as (bits of flint, digits of decimal). (53, 28) and (512, 200) are the question. (10, 5) is a probe: it shows a dependence
that 53 bits hide behind the rounding of the printed ends.

Compared: the exit code, all printed text and the log file if there is one, without times and memory. FOLDER gets the inputs, and one line per run in
results.jsonl; a run that is there is not repeated. A checker that takes more than SLOW seconds is run only after the import and only at the two
settings in question. mpmath is not in the locked dependencies, and no checker loads it."""
import contextlib
import decimal
import importlib
import io
import json
import re
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SETTINGS = (53, 28), (512, 200), (10, 5)
ORDERS = "after", "before", "again"
LIMIT = 1500                                     # seconds for one process
SLOW = 20                                        # seconds: a checker that takes longer is run only as QUESTION says
QUESTION = ("after", 53, 28), ("after", 512, 200)
HE, HCP_RHO = str(ROOT / "experiments/rhfpsp/certificates/helium-40.json"), str(ROOT / "experiments/rhfhcp/rho.json")
TWOEL = ROOT / "src/chemcert/twoel/certificates"
MECH = "mech.txt", "thermo.txt"
H2 = str(ROOT / "cache/h2_v1b_mech.txt"), str(ROOT / "cache/h2_v1a_therm.txt")


def own(folder, name):
    return str(ROOT / "experiments" / folder / "certificates" / name)


# case: folder of the program in experiments/ (None: it is in chemcert), module, arguments. "LOG" is a new file for each run.
CASES = {
    "chemcert.check": (None, "chemcert.check", ["thermo.json", "synthetic.inp", "--reactions", "synthetic.inp"]),
    "chemcert.balance_check": (None, "chemcert.balance_check", ["balance.json", *MECH]),
    "chemcert.balance_count_check": (None, "chemcert.balance_count_check", ["count.json", *MECH]),
    "chemcert.collision_check": (None, "chemcert.collision_check", ["collision.json", *MECH, "transport.txt"]),
    "chemcert.collision_check, falloff": (None, "chemcert.collision_check", ["witness.json", "falloff.txt", "thermo.txt", "transport.txt"]),
    "chemcert.collision_total_check": (None, "chemcert.collision_total_check", ["total.json", *MECH, "transport.txt"]),
    "chemcert.collision_total_check, falloff": (None, "chemcert.collision_total_check", ["bound.json", "falloff.txt", "thermo.txt", "transport.txt"]),
    "chemcert.energy_claim": (None, "chemcert.energy_claim", ["claim.json"]),
    "chemcert.molecule_claim": (None, "chemcert.molecule_claim", ["molecule.json"]),
    "twoel.he_check": (None, "chemcert.twoel.he_check", [str(TWOEL / "he-2.json")]),
    "twoel.h2plus_check": (None, "chemcert.twoel.h2plus_check", [str(TWOEL / "h2plus-R1.4.json")]),
    "twoel.h2_check": (None, "chemcert.twoel.h2_check", [str(TWOEL / "h2-R1.4.json")]),
    "twoel.heh2plus_check": (None, "chemcert.twoel.heh2plus_check", [str(TWOEL / "heh2plus-R1.46.json")]),
    "twoel.h2_depth_check": (None, "chemcert.twoel.h2_depth_check", ["depth.json", "1"]),
    "twoel.hehp_check": (None, "chemcert.twoel.hehp_check", [str(TWOEL / "hehp-R1.46.json")]),
    "count1/tree_check": ("count1", "tree_check", ["tree.json", "tree.inp", "tree.dat"]),
    "band1": ("band1", "check", [own("band1", "mathieu-q1-ecut.json"), own("band1", "mathieu-q100.json")]),
    "rhf1": ("rhf1", "check", [own("rhf1", "pinned.json")]),
    "rhf1k": ("rhf1k", "check", [own("rhf1k", "insulator-8.json")]),
    "rhf3": ("rhf3", "check", [own("rhf3", "tiny.json")]),
    "rhf3k": ("rhf3k", "check", [own("rhf3k", "deep.json")]),
    "rhfpsp/check": ("rhfpsp", "check", ["trial", own("rhfpsp", "helium-40.json"), "LOG", "0,0,0"]),
    "rhfpsp/kpoint": ("rhfpsp", "kpoint", ["check", "40", "0,0,0"]),
    "rhfhcp/kpoint": ("rhfhcp", "kpoint", ["kinetic", "0.3", "0.7"]),
    "rhfblock/kpoint": ("rhfblock", "kpoint", ["check", "40", "0,0,0"]),
    "rhfnband": ("rhfnband", "check", [str(ROOT / "experiments/rhfnband/runs/hcp-21-21-13/hcp.json"), "--rho", HCP_RHO, "--log", "LOG", "--jobs", "1", "--only", "k:0"]),
    "explicit, fcc": ("explicit", "check", ["explicit-fcc/certificate.json", "--rho", HE, "--log", "LOG"]),
    "explicit, hcp": ("explicit", "check", ["explicit-hcp/certificate.json", "--rho", HCP_RHO, "--log", "LOG"]),
    "fcclower": ("fcclower", "check", ["pilot", own("fcclower", "helium-26.json"), "LOG", "0"]),
    "gaproute, fcc without the gap": ("gaproute", "check", [str(ROOT / "tests/data/gaproute-fcc-small.xz")]),
    "gaproute, hcp without the gap": ("gaproute", "check", [str(ROOT / "tests/data/gaproute-hcp-small.xz")]),
    "vign1/check": ("vign1", "check", ["ignition.json", *H2]),
    "vign1/check_family": ("vign1", "check_family", ["family.json", *H2]),
    "vign1/check_frame": ("vign1", "check_frame", [own("vign1", "hydrogen-1100K.json"), *H2, "--jobs", "1"]),
}


# --- The inputs. The made-up ones are those of tests/test_exit_codes.py, test_count1.py and test_explicit_check.py. ---

def command(*arguments, folder):
    done = subprocess.run([sys.executable, *arguments], cwd=folder, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(f"{arguments}: {done.returncode}\n{done.stdout}{done.stderr}")


def small_inputs(folder):
    """Those of the cases in chemcert, but depth.json, and of count1."""
    sys.path.insert(0, str(ROOT / "tests"))
    import test_count1
    import test_exit_codes as made
    from made_up import mechanism_text, thermo_text

    from chemcert.source import Source
    (folder / "mech.txt").write_text(mechanism_text(made.REACTIONS))
    (folder / "falloff.txt").write_text(mechanism_text(made.FALLOFF))
    (folder / "thermo.txt").write_text(thermo_text())
    (folder / "transport.txt").write_text(made.TRANSPORT)
    shutil.copy(ROOT / "tests/data/synthetic.inp", folder)
    claim, = (x for x in re.findall(r"```json\n(.*?)```", (ROOT / "README.md").read_text(), re.S) if '"tolerance"' in x)
    (folder / "claim.json").write_text(claim)
    (folder / "molecule.json").write_text(json.dumps(made.MOLECULE))
    (folder / "depth.json").write_text(json.dumps(made.DEPTH))
    for name in ("he-2.json", "h2-R1.4.json", "h2plus-R1.4.json"):
        shutil.copy(TWOEL / name, folder)
    for name, (search, *arguments) in made.SEARCHES.items():
        command("-m", f"chemcert.{search}", *arguments, "--out", name, folder=folder)
    (folder / "tree.inp").write_text(mechanism_text(test_count1.text(*test_count1.THREE_WAYS, ("B=C", 0))))
    (folder / "tree.dat").write_text(thermo_text())
    reactions, thermo = Source.read(folder / "tree.inp"), Source.read(folder / "tree.dat")
    reading = {"duplicates": "first", "repair_columns": True, "leave_out": [14]}
    tree = test_count1.tree_search.certify(test_count1.balance_check.load(reactions, thermo, **reading), test_count1.PRINTED, test_count1.F(2),
                                           test_count1.F(1000), seconds=20)
    (folder / "tree.json").write_text(json.dumps([tree | {"reactions_sha256": reactions.sha256, "input_sha256": thermo.sha256, "reading": reading}]))


def slow_inputs(folder):
    explicit = str(ROOT / "experiments/explicit/make.py")
    command(explicit, "fcc-helium", "2", "2", "2", "60", "3/2", HE, "explicit-fcc", folder=folder)
    command(explicit, "hcp-helium", "2", "2", "2", "40", "3/4", HCP_RHO, "explicit-hcp", folder=folder)
    command(str(ROOT / "experiments/vign1/search.py"), str(folder / "ignition.json"), folder=folder)
    command(str(ROOT / "experiments/vign1/search_family.py"), str(folder / "family.json"), folder=folder)


# --- One run, in its own process ---

def set_to(bits, digits):
    from flint import ctx
    ctx.prec, decimal.getcontext().prec = bits, digits


def now():
    from flint import ctx
    return ctx.prec, decimal.getcontext().prec


def call(name, module, arguments):
    """(exit code, printed text) of what the command does with these arguments."""
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed), contextlib.redirect_stderr(printed):
        try:
            if name.startswith("gaproute"):      # the gap takes hours; without it the function gives the ends under other names
                out = module.check(module.load(arguments[0])[0], skip_gap=True)
                print(json.dumps(out, default=str, sort_keys=True))
                code = 0
            elif module.main.__code__.co_argcount and "description" not in module.main.__code__.co_varnames:
                code = module.main(arguments)
            else:
                sys.argv = [module.__file__, *arguments]
                code = module.main()
        except SystemExit as end:
            code = end.code
        except Exception:
            traceback.print_exc()
            code = "exception"
    return code, printed.getvalue()


def loaded_by_its_loader(place, file):
    """These two checkers refuse a plain import: rhfnband/load.py compiles them from the bytes it hashes. As at the top of each of them."""
    sys.path.insert(0, str(ROOT / "experiments/rhfnband"))
    import load
    files = load.FILES
    if place == "explicit":
        files = *(x for x in files if x not in ("rhfnband/strip.py", "rhfnband/check.py")), "explicit/bound.py", "explicit/check.py"
    return load.Loader(files=files).get(f"{place}/{file}.py")


def one(name, order, bits, digits, target):
    place, file, arguments = CASES[name]
    log = Path(target).with_suffix(".log")
    log.unlink(missing_ok=True)
    arguments = [str(log) if x == "LOG" else x for x in arguments]
    if place:
        sys.path.insert(0, str(ROOT / "experiments" / place))
    if order == "before":
        set_to(bits, digits)
    module = loaded_by_its_loader(place, file) if place in ("explicit", "rhfnband") else importlib.import_module(file)
    loaded = now()
    if order in ("after", "again"):
        set_to(bits, digits)
    given = now()
    code, text = call(name, module, arguments)
    left = now()
    if order == "again":
        set_to(*loaded)
        log.unlink(missing_ok=True)
        code, text = call(name, module, arguments)
    text += plain_log(log.read_text()) if log.exists() else ""
    Path(target).write_text(json.dumps({"loaded": loaded, "given": given, "left": left, "code": code, "text": text}))


def plain_log(text):
    """The results in the log, without the seal, which covers the times."""
    rows = [json.loads(line) for line in text.splitlines()]
    return "".join(json.dumps({k: v for k, v in row.items() if k not in ("cpu_s", "cpu_ms", "memory_gb", "memory_mb", "seal")}) + "\n" for row in rows)


TIMES = re.compile(r"(?:\b\d+(?:\.\d+)?|\.\d+) ?(?:CPU s|s CPU|CPU seconds|seconds|s|min|GB|MB)\b|\d+\.\d+ GB|(?<=CPU )\d+(?:\.\d+)?"
                   r"|mean \d+\.\d+, largest \d+\.\d+(?=; peak memory)"
                   r"|(?<=CPU s: )solve \d[^;]*(?=; peak memory)|(?<=per k-point, )\d+\.\d+ to \d+\.\d+|(?<=GB; load )\d+\.\d+"  # kpoint.py
                   r"|(?<= MB, )\{'solver, not trusted': [^}]*\}")  # the seconds of each part in rhfnband


def comparable(text):
    return re.sub(r" +", " ", TIMES.sub("#", text))


def answer(folder, name, order="reference", bits=0, digits=0):
    """What the checker says in a new process."""
    target, begin = folder / "one.json", time.perf_counter()
    target.unlink(missing_ok=True)
    try:
        run = subprocess.run([sys.executable, __file__, "--one", name, order, str(bits), str(digits), str(target)], cwd=folder,
                             capture_output=True, text=True, timeout=LIMIT)
        row = json.loads(target.read_text()) if target.exists() else {"code": "no answer", "text": run.stdout + run.stderr}
    except subprocess.TimeoutExpired:
        row = {"code": f"stopped after {LIMIT} s", "text": ""}
    return {"case": name, "order": order, "set": [bits, digits], "seconds": round(time.perf_counter() - begin, 1), **row}


# --- All runs ---

def runs():
    yield "reference", 0, 0
    for bits, digits in SETTINGS:
        for order in ORDERS:
            yield order, bits, digits


def main():
    folder = Path(sys.argv[1]).resolve()
    names = sys.argv[2:] or list(CASES)
    if unknown := [x for x in names if x not in CASES]:
        raise SystemExit(f"no such case: {unknown}; there are {list(CASES)}")
    folder.mkdir(parents=True, exist_ok=True)
    if not (folder / "inputs-done").exists():
        small_inputs(folder)
        slow_inputs(folder)
        (folder / "inputs-done").touch()
    results = folder / "results.jsonl"
    done = {}
    if results.exists():
        done = {(x["case"], x["order"], *x["set"]): x for x in map(json.loads, results.read_text().splitlines())
                if x["code"] != "no answer"}
    for name in names:
        reference = None
        for order, bits, digits in runs():
            if reference and reference["seconds"] > SLOW and (order, bits, digits) not in QUESTION:
                continue
            row = done.get((name, order, bits, digits))
            if row is None:
                row = answer(folder, name, order, bits, digits)
                with open(results, "a") as file:
                    file.write(json.dumps(row) + "\n")
            reference = reference or row
            if row["code"] == "no answer":
                print(f"{name} | {order} {bits}/{digits} | NO ANSWER, nothing compared: {row['text'].splitlines()[-1:]}", flush=True)
                continue
            same = "code same" if row["code"] == reference["code"] else "CODE DIFFERS"
            same += ", text same" if comparable(row["text"]) == comparable(reference["text"]) else ", TEXT DIFFERS"
            print(f"{name} | {order} {bits}/{digits} | code {row['code']} | {same} | left {row.get('left')} | {row['seconds']} s", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--one"]:
        one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
    else:
        main()
