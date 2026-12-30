"""uv run python experiments/count_all/collect.py [--keep]

Check every certificate that run.py and rest.py wrote and write results.json from the accepted ones. One rejected or missing certificate stops it.
--keep: a run that is not in OUT/runs.json keeps the bounds and times that results.json has. They are copied, not checked again."""
import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rest  # noqa: E402
from overlap import overlap, suspect  # noqa: E402
from run import FACTORS, KEYS, OUT, ROOT, RUNS, WITHOUT, paths  # noqa: E402

from chemcert.balance_check import PRINTED  # noqa: E402
from chemcert.balance_count_check import COUNT_CLAIMS, check_file  # noqa: E402

HERE = Path(__file__).resolve().parent
NOTE = ROOT / "notes" / "detailed-balance.md"
MODES = "as printed", "within digits"
APART = {WITHOUT: "heptane_without", rest.REST: "isooctane_rest"}  # runs on a part of a file, and their place in results.json
EARLIER_ROW = re.compile(r"^\| (\d+) \| (\d+) \| \[(\d+), (\d+)\] \| \[(\d+), (\d+)\] \| \[(\d+), (\d+)\] \|$", re.M)


def mode_of(certificate):
    return MODES[0] if COUNT_CLAIMS[certificate["claim"]] == PRINTED else MODES[1]


def checked(name):
    """The bounds of one run, {mode: {"T F": [lower, upper]}}, with what the checker says about the lines, or None if the run left none."""
    key, temperatures, left_out = RUNS[name]
    file = OUT / f"{name}.json"
    certificates = json.loads(file.read_text(encoding="utf-8"))
    start = time.monotonic()
    accepted, problems, problem = check_file(file, *paths(key)[:2])
    seconds = time.monotonic() - start
    if problems or len(accepted) != len(certificates):
        raise SystemExit(f"{name}: not all certificates are accepted: {problems}")
    bounds = {mode: {} for mode in MODES}
    for certificate in certificates:
        bounds[mode_of(certificate)][f"{certificate['T']} {certificate['factor']}"] = [certificate["lower"], certificate["upper"]]
    wanted = {f"{T} {F}" for T in temperatures for F in FACTORS}
    if any(certificate["reading"].get("leave_out", []) != left_out for certificate in certificates):
        raise SystemExit(f"{name}: the certificates leave out other lines")
    if any(set(found) != wanted for found in bounds.values()) or len(certificates) != len(MODES) * len(wanted):
        raise SystemExit(f"{name}: the certificates are not those of README.md")
    excluded = Counter(reason for _, _, reason in problem.excluded)
    lines = len(problem.mechanism.reactions)
    facts = {"lines": lines, "lines_tested": lines - len(problem.excluded), "entries": len(problem.entries),
             "not_tested": dict(excluded.most_common())}
    return bounds, facts, {"certificates": len(certificates), "certificates_MB": round(file.stat().st_size / 1e6, 2),
                           "check_s": round(seconds)}


def earlier():
    """The bounds of n-heptane and hydrogen, copied from the table of detailed-balance.md."""
    found = {key: {mode: {} for mode in MODES} for key in ("heptane", "llnl-h2")}
    for row in EARLIER_ROW.findall(NOTE.read_text(encoding="utf-8")):
        T, F, *ends = map(int, row)
        found["heptane"][MODES[0]][f"{T} {F}"], found["heptane"][MODES[1]][f"{T} {F}"] = ends[:2], ends[2:4]
        for mode in MODES:
            found["llnl-h2"][mode][f"{T} {F}"] = ends[4:]
    if any(len(bounds) != 12 for modes in found.values() for bounds in modes.values()):
        raise SystemExit("the table of detailed-balance.md is not as expected")
    return found


def kept(name, old):
    """The bounds and facts of one run as the old results.json has them."""
    key, temperatures, _ = RUNS[name]
    row = old[APART[name]] if name in APART else old["mechanisms"][key]
    cases = [f"{T} {F}" for T in temperatures for F in FACTORS]
    return ({mode: {case: row["bounds"][mode][case] for case in cases} for mode in MODES},
            {fact: row[fact] for fact in ("lines", "lines_tested", "entries", "not_tested") if fact in row})


def main():
    rest.add()
    record = OUT / "runs.json"
    old = json.loads((HERE / "results.json").read_text(encoding="utf-8")) if "--keep" in sys.argv[1:] else None
    here = json.loads(record.read_text(encoding="utf-8")) if record.exists() else {}
    if old:
        print("copied from results.json, not checked again:", ", ".join(name for name in RUNS if name not in here))
    times = {name: here[name] if name in here else old["runs"][name] for name in RUNS if old or name in here}
    if set(times) != set(RUNS):
        raise SystemExit("run.py or rest.py has not finished")
    mechanisms = {key: {"source": "this experiment", "bounds": {mode: {} for mode in MODES}} for key in KEYS}
    apart = {}
    for name, (key, temperatures, _) in RUNS.items():
        if name not in here:
            bounds, facts = kept(name, old)
        elif times[name]["end"] == "ended":
            bounds, facts, size = checked(name)
            times[name] |= size
        else:
            bounds, facts = {mode: {f"{T} {F}": None for T in temperatures for F in FACTORS} for mode in MODES}, {}
        if name in APART:
            apart[APART[name]] = {"bounds": bounds, **facts}
            continue
        mechanisms[key] |= facts
        for mode in MODES:
            mechanisms[key]["bounds"][mode] |= bounds[mode]
    survey = json.loads((ROOT / "experiments/survey1/results/balance.json").read_text(encoding="utf-8"))
    for key, bounds in earlier().items():
        row = survey[key]
        mechanisms[key] = {"source": "notes/detailed-balance.md", "bounds": bounds, "lines": row["lines"],
                           "lines_tested": row["lines tested"], "entries": row["entries"], "not_tested": row["excluded"]}
    suspects = suspect()
    d = len(suspects["lines"])
    if suspects["entries_of_one_line"] != d:
        raise SystemExit("a suspect line is not an entry of its own")
    before = mechanisms["heptane"]["bounds"]
    without, left = apart["heptane_without"], apart["isooctane_rest"]
    without["lower_by_subtraction"] = {mode: {f"1000 {F}": max(0, before[mode][f"1000 {F}"][0] - d) for F in FACTORS} for mode in MODES}
    # The two sets of entries have no reaction in common, so the lower bounds add (README.md, "Added later").
    left["lower_with_heptane"] = {mode: {case: bounds[0] + before[mode][case][0] for case, bounds in left["bounds"][mode].items() if bounds}
                                  for mode in MODES}
    results = {"mechanisms": mechanisms, "heptane_without": without | {"left_out": suspects["lines"]}, "isooctane_rest": left,
               "overlap": overlap(), "runs": times}
    (HERE / "results.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
