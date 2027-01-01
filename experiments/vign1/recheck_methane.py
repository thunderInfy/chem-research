"""Checks the recorded certificates again with the programs as they are now: the nine methane ones, about 6.5 CPU hours, or with --hydrogen
the four hydrogen families, about 2 minutes. Needs `python3 -I tools/fetch.py` first.

    .venv/bin/python experiments/vign1/recheck_methane.py FOLDER [--hydrogen] [--jobs N]        from the root of the repository

FOLDER has the certificates, also in folders below it. Each one is found by its size and SHA-256 in records/records.json, so its file name
does not matter. They are checked one after another, in the order of records.json. For run NAME there are two files in out/recheck/:

    NAME.log   the output of the checker, unchanged
    NAME.json  what records.json says of a run: command, start, end, exit code, CPU time, and the SHA-256 of the certificate, of the log and
               of every trusted file and input, taken before the check and again after it. The trusted files are all files of ours that the
               checker loads, not only those that records.json names

A case is skipped if its log is complete and was made by the same versions of these files. Else its old log is kept as NAME.log.old. So
after a stop start the script again. If a file changed during a check, that check is no result: its log becomes NAME.log.old.
At the end of each case its output is compared with the one in records/: the verdict and every digit of the interval have to be the same.
The exit code is 0 if that is so for every case, and 1 otherwise."""
import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import reduction_run
from reduction_run import HERE, is_result, say, sha, step

RECORDS = Path(HERE) / "records"


CHECKERS = f"{HERE}/check_frame.py", f"{HERE}/check_family.py"  # no run has both among its files; check.py is among those of every run

# Runs in a new process: python -c LISTER PROGRAM. It loads the program without starting it, and then what the files of ours import only
# inside a function, as reader.py does with yaml_reader.py. It prints the files of ours that are loaded.
LISTER = """
import importlib, importlib.util, ast, json, sys
from pathlib import Path
root, program = Path.cwd().resolve(), Path(sys.argv[1]).resolve()

def is_ours(file):
    return bool(file) and any(Path(file).resolve().is_relative_to(root / folder) for folder in ("src", "experiments"))

def loaded():
    return {Path(file).resolve() for module in list(sys.modules.values()) if is_ours(file := vars(module).get("__file__"))}

sys.path[0] = str(program.parent)
importlib.import_module(program.stem)
seen = set()
while new := loaded() - seen:
    seen |= new
    for node in [node for path in new for node in ast.walk(ast.parse(path.read_text()))]:
        names = [x.name for x in node.names] if isinstance(node, ast.Import) else [node.module] if isinstance(node, ast.ImportFrom) else []
        for name in names:
            if (spec := importlib.util.find_spec(name)) and is_ours(spec.origin):
                importlib.import_module(name)
print(json.dumps(sorted(path.relative_to(root).as_posix() for path in seen)))
"""


def trusted(program):
    """The files under src/ and experiments/ that this checker loads, itself included. The current folder is the root of the repository."""
    return json.loads(subprocess.run([sys.executable, "-c", LISTER, program], capture_output=True, text=True, check=True).stdout)


def cases(hydrogen):
    """The recorded runs of check_family.py, or else those of check_frame.py. The outputs of reduction_error.py are not among them."""
    program = CHECKERS[hydrogen]
    runs = json.loads((RECORDS / "records.json").read_text())
    return {name: run for name, run in runs.items() if program in run.get("files", {})}


def certificates(folder, runs):
    """{name of the run: path}, by size and SHA-256. A run without its certificate is missing."""
    wanted = {(run["certificate"]["bytes"], run["certificate"]["sha256"]): name for name, run in runs.items()}
    sizes, found = {size for size, _ in wanted}, {}
    for path in sorted(Path(folder).rglob("*.json")):
        if path.is_file() and path.stat().st_size in sizes:
            name = wanted.get((path.stat().st_size, sha(path)))
            if name:
                found.setdefault(name, path)
    return found


def outputs(name):
    return reduction_run.OUT / f"{name}.log", reduction_run.OUT / f"{name}.json"


def made_by(name, files, certificate):
    """Is there a complete output of this run, made by these versions of the files from this certificate?"""
    log, note = outputs(name)
    if not (log.exists() and note.exists()) or not is_result(1, log.read_text()):
        return False
    said = json.loads(note.read_text())
    return said["files"] == files and said["certificate"] == certificate and said["log_sha256"] == sha(log)


def set_aside(log):
    log.replace(f"{log}.old")


def recheck(name, run, path, jobs):
    """Runs the checker, or skips it. True if there is an output of the files as they are now."""
    log, note = outputs(name)
    (program,), (*_, mechanism, thermo) = [file for file in CHECKERS if file in run["files"]], run["files"]
    before = {file: sha(file) for file in [*trusted(program), mechanism, thermo]}
    for file, digest in before.items():
        recorded = run["files"].get(file)
        say(f"sha256 {digest} {file}" + (", not named in the recorded run" if recorded is None else
                                         "" if digest == recorded else ", not the version of the recorded run"))
    if made_by(name, before, run["certificate"]):
        say(f"skip {name}: {log} is complete and of the same versions")
        return True
    note.unlink(missing_ok=True)
    if log.exists():
        set_aside(log)
    options = ["--jobs", str(jobs)] if jobs > 1 else []
    start, cpu = time.gmtime(), sum(os.times()[2:4])
    text = step(name, [program, str(path), mechanism, thermo, *options])
    end, cpu = time.gmtime(), sum(os.times()[2:4]) - cpu
    if text is None:
        return False
    if {file: sha(file) for file in before} != before or sha(path) != run["certificate"]["sha256"]:
        set_aside(log)
        say(f"{name}: a file changed during the check, so this is no result")
        return False
    say(f"{name}: all files are the same as before the check")
    form = "%Y-%m-%d %H:%M:%S UTC"
    said = {"command": " ".join(["python", program, path.name, mechanism, thermo, *options]), "start": time.strftime(form, start),
            "end": time.strftime(form, end), "exit": 0 if text.startswith("VERIFIED: ") else 1, "cpu_s": round(cpu, 1),
            "certificate": run["certificate"], "files": before, "log_sha256": sha(log)}
    part = Path(f"{note}.part")
    part.write_text(json.dumps(said, indent=1) + "\n")
    part.rename(note)
    return True


def lines(path):
    """The lines of an output without the times and without the file name of the certificate."""
    text = re.sub(r"(?m)^  Certificate \S+,", "  Certificate", path.read_text())
    return re.sub(r"(?m), \d[\d.]* s(, \d+ CPU s)?$", "", text).splitlines()


def compared(name):
    """Is the result the recorded one? That is in the first three lines: the verdict, and the interval in fractions and in decimals. Any other
    line that differs is shown."""
    old, new = lines(RECORDS / f"{name}.log"), lines(outputs(name)[0])
    same = old[:3] == new[:3] and old[0].startswith("VERIFIED: ")
    if same:
        say(f"{name}: the same verdict and interval, every digit: {new[2].strip()}")
    else:
        say("\n".join([f"{name}: NOT THE RECORDED RESULT", *new[:3]]))
    if old[3:] != new[3:]:
        say("\n".join([f"{name}: other lines differ", *(f"  - {x}" for x in old[3:] if x not in new), *(f"  + {x}" for x in new[3:] if x not in old)]))
    return same


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--hydrogen", action="store_true", help="the four hydrogen families, not the methane certificates")
    parser.add_argument("--jobs", type=int, default=1, help="processes of check_frame.py")
    args = parser.parse_args(argv)
    if args.hydrogen and args.jobs > 1:
        parser.error("check_family.py has no --jobs")
    reduction_run.OUT = Path("out/recheck")
    reduction_run.OUT.mkdir(parents=True, exist_ok=True)
    runs = cases(args.hydrogen)
    found, good = certificates(args.folder, runs), 0
    for name, run in runs.items():
        if name not in found:
            say(f"{name}: no file in the folder has the SHA-256 {run['certificate']['sha256']}")
        elif recheck(name, run, found[name], args.jobs):
            good += compared(name)
    say(f"{good} of {len(runs)} have the recorded result")
    return 0 if good == len(runs) else 1


if __name__ == "__main__":
    sys.exit(main())
