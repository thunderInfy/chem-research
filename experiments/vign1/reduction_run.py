"""All runs for notes/reduction-error.md, one process at a time. Needs `python3 -I tools/fetch.py` first.

    .venv/bin/python experiments/vign1/reduction_run.py [--not-before 2026-12-31T03:15]    from the root of the repository, UTC
    .venv/bin/python experiments/vign1/reduction_run.py --rule N [--floats]                section 6 of the note

--rule N runs the three cases without nitrogen chemistry and nothing else: all three full delays are read from records/. --floats stops
before the certificates.
Order: the delays in floats (collocation.py, whose path certify.py uses again, and compare.py with Cantera), then for each certificate the
search and the check, then the three verdicts. The full delays at 1500 K are read from records/. The output of step S goes to out/S.log.part, which becomes out/S.log when S has
ended with exit code 0 or 1. Exit code 1 is UNKNOWN: a result, so it is not tried again. Python also ends a crash with 1, so an output
with a traceback is no result. A step with out/S.log is skipped, unless a traceback is in it. After
an interruption or another exit code start the script again. A failed step does not stop the steps that do not need it."""
import argparse
import hashlib
import os
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

OUT, HERE = Path("out"), "experiments/vign1"
GRI30 = ["cache/grimech30.dat", "cache/thermo30.dat"]
TRUSTED = [*(f"{HERE}/{n}.py" for n in ("check", "check_frame", "reactor")),
           *(f"src/chemcert/{n}.py" for n in ("source", "reader", "mechanism", "check", "balance_check", "outward", "precision", "yaml_reader",
                                              "__init__"))]  # all that check_frame.py loads
PAIRS = {"gri30-c2": "gri30", "gri30-c2-10atm": "gri30-10atm", "gri30-c2-1800K": "gri30-1800K"}
KNOWN = {"gri30": "1.10020155838986887224866e-03", "gri30-10atm": "1.72156346870215747409084e-04"}  # inside the intervals of the note
RECORDS = {"gri30": "methane-1atm", "gri30-10atm": "methane-10atm"}  # their certificates are checked, and the outputs are in records/
OPEN = [*PAIRS, "gri30-1800K"]  # to be certified, the cheapest first
NO_N = {"gri30-no-n": "methane-1atm", "gri30-no-n-10atm": "methane-10atm", "gri30-no-n-1800K": "methane-1800K"}  # the full delay in records/


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def say(text):
    print(datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"), text, flush=True)


def state():
    say("commit " + subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip())
    for name in [*TRUSTED, *GRI30]:
        say(f"sha256 {sha(name)} {name}")


def is_result(code, text):
    return code == 0 or code == 1 and "Traceback (most recent call last)" not in text


def step(name, command, made=None):
    """The output of the step, or None if there is no result. made: the file that the step writes, first under a temporary name."""
    log, part = OUT / f"{name}.log", OUT / f"{name}.log.part"
    if log.exists() and is_result(1, log.read_text()):
        say(f"skip {name}: {log} exists")
        return log.read_text()
    say(f"start {name}: {' '.join(command)}")
    before, begin = os.times(), time.time()
    with part.open("w") as out:
        code = subprocess.run(["nice", "-n", "10", ".venv/bin/python", "-u", *command], stdout=out, stderr=subprocess.STDOUT,
                              env={**os.environ, "VIGN1_JOBS": "1", "OPENBLAS_NUM_THREADS": "1"}).returncode
    after, text = os.times(), part.read_text()
    cpu = after.children_user + after.children_system - before.children_user - before.children_system
    say(f"end {name}: exit {code}, CPU {cpu / 60:.1f} min, wall {(time.time() - begin) / 60:.1f} min\n{text[-3000:]}")
    if not is_result(code, text):
        return None
    if made and code == 0:
        Path(f"{made}.tmp").rename(made)
        say(f"sha256 {sha(made)} {made}, {made.stat().st_size} bytes")
    part.rename(log)
    return text


def plan(rule):
    """The delays known before, the cases to certify, and for each reduced case the output of the checker for its full delay."""
    if rule == "N":
        return {}, [*NO_N], {case: Path(f"{HERE}/records/{name}.log") for case, name in NO_N.items()}
    return dict(KNOWN), OPEN, {reduced: Path(f"{HERE}/records/{RECORDS[full]}.log") if full in RECORDS else OUT / f"check-{full}.log"
                               for reduced, full in PAIRS.items()}


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--rule", choices=["N,C3", "N"], default="N,C3", help="which reactions the reduced mechanism leaves out")
    parser.add_argument("--floats", action="store_true", help="only the delays in floats")
    parser.add_argument("--not-before", type=lambda t: datetime.fromisoformat(t).replace(tzinfo=timezone.utc), help="of the certificates")
    args = parser.parse_args(argv)
    OUT.mkdir(exist_ok=True)
    state()
    delays, cases, full_outputs = plan(args.rule)
    for case in cases:
        text = step(f"float-{case}", [f"{HERE}/collocation.py", case, "--degree", "20", "--tolerance", "1e-26"])
        found = re.search(r"delay \(not proven\) (\S+) s", text or "")
        if found:
            delays[case] = found[1]
    for case, delay in delays.items():
        step(f"cantera-{case}", [f"{HERE}/compare.py", case, delay])
    if args.floats:
        return say("the floats are done")
    while args.not_before and (wait := (args.not_before - datetime.now(timezone.utc)).total_seconds()) > 0:
        say(f"wait {wait:.0f} s")
        time.sleep(min(wait, 600) + 1)
    for case in cases:
        made = OUT / f"{case}.json"
        state()
        step(f"certify-{case}", [f"{HERE}/certify.py", case, f"{made}.tmp"], made)
        if made.exists():
            state()
            step(f"check-{case}", [f"{HERE}/check_frame.py", str(made), *GRI30])
            state()  # the same files as before the check?
    for reduced, full_output in full_outputs.items():
        texts = [OUT / f"check-{reduced}.log", full_output]
        if all(t.exists() for t in texts):
            step(f"d-{reduced}", [f"{HERE}/reduction_error.py", *map(str, texts)])
    say("all steps done")


if __name__ == "__main__":
    main()
