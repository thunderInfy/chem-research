"""Re-check the published numbers of the checkers: python tools/recheck.py [--quick | --all | NAME ...] [--jobs N]

Run it after any change to a checker or reader in src/chemcert, before the merge. Without arguments it lists the cases.
A case runs a search, runs the separate checker on the certificate and compares with tools/published.json. That file was
filled from the notes, never from fresh output. If a case differs, find the cause; do not edit the published value to match.

One line per case: "same", or what was published against what comes out now. Exit code 1 if anything differs, a
certificate is rejected, a command fails, the process of a case is killed, or a case could not run because an input file is missing (tools/fetch.py).
Certificates, logs and results go to out/recheck/NAME/. A case that came out the same is not run again until its input
files, src/chemcert, the survey scripts, uv.lock, this script or its published values change.

Rounding. Lower bounds are rounded down and upper bounds up, in the notes as in the reports and the survey tables; only
numbers that are not bounds are rounded to nearest. Each group of numbers in published.json says which ("nearest", "down",
"up"), and the comparison is at the digits given there. A group without "round" is compared as text: counts, verdicts,
and whole table rows of the survey, which experiments/survey1/table.py rounds outward itself. If we have two bounds on a
number, both must round to the published one. Largest ratios appear with their lower bound ("low") and, where one was
published, the upper ("high").

Not certified, but compared: the factor "box" of the continuity check, the resolution and the least-squares distance of
the balance check, and everything in the residuals cases. They are floats that no checker verifies.

--duplicates last: the notes only say that the checker accepts both runs and that one verdict on 500-2000 K changes. That
is what the cases last-aramco and last-jetsurf compare. No table of their pair sums was published, so for those a case
shows that the certificates are accepted, not that the counts are unchanged.

Left out:
- the PLOG rows marked "before" in notes/collision-limit.md: they need the version of the code without PLOG;
- the variant with digits from Cantera's YAML file in notes/gri30-thermo.md: no checker was run on it;
- one-off scripts: the patterns among the residuals, the comparison with an earlier prototype, the ranges of T in which a
  ratio exceeds k_lim, recomputations from typed-in numbers;
- values from Cantera, also those in the survey: they do not come from our checkers;
- everything in experiments/ that has its own checker;
- what a sample of temperatures would miss, the reactions in a worst cycle and the single channels of a pair sum at its
  maximum: they explain a result, and the result itself is compared."""
import argparse
import contextlib
import hashlib
import json
import multiprocessing
import subprocess
import sys
import time
import traceback
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from decimal import Decimal
from fractions import Fraction
from itertools import zip_longest
from math import ceil, floor
from pathlib import Path
from statistics import median
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
SURVEY = ROOT / "experiments" / "survey1"
sys.path.insert(0, str(SURVEY))
import balance as survey_balance  # noqa: E402
import survey  # noqa: E402
import table  # noqa: E402
from mechanisms import CACHE, FACTORS, MECHANISMS, RANGES, options, paths  # noqa: E402

from chemcert import balance_check, balance_count_check, balance_residuals, check, collision, collision_check  # noqa: E402
from chemcert import collision_total_check  # noqa: E402

PUBLISHED = ROOT / "tools" / "published.json"
OUT = ROOT / "out" / "recheck"
SAME, DIFFERENT, FAILED, NOT_RUN = "same", "DIFFERENT", "FAILED", "NOT RUN"


# The comparison

def rounds_to(value, text, mode):
    """Is text the value, rounded in this mode to the digits of text? On a tie, nearest accepts both neighbours."""
    unit = Fraction(10) ** Decimal(text).as_tuple().exponent
    steps, wanted = Fraction(value) / unit, Fraction(text) / unit
    return {"nearest": abs(steps - wanted) <= Fraction(1, 2), "down": floor(steps) == wanted,
            "up": ceil(steps) == wanted}[mode]


def shown(value):
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(map(shown, value)) + "]"
    return f"{float(value):.8g}" if isinstance(value, (Fraction, float)) else str(value)


def differences(published, now):
    """[what differs], published: the groups of one case in published.json, now: {name: number, [low, high] or text}."""
    found = []
    for group in published:
        mode = group.get("round")
        for name, text in group["values"].items():
            if now.get(name) is None:
                found.append(f"{name}: published {shown(text)}, now nothing")
            elif isinstance(text, list):  # rows of a table
                found += [f"{name}, row {i}: published {a}, now {b}"
                          for i, (a, b) in enumerate(zip_longest(text, now[name]), 1) if a != b]
            elif mode:
                ends = now[name] if isinstance(now[name], (list, tuple)) else [now[name]]
                if not all(rounds_to(end, text, mode) for end in ends):
                    found.append(f"{name}: published {text} (rounded {mode}), now {shown(now[name])}")
            elif text != str(now[name]):
                found.append(f"{name}: published {text}, now {now[name]}")
    return found


# The runs. Each function gets the output directory of the case and returns {name: number, [low, high] or text}.

def run(module, *arguments):
    subprocess.run([sys.executable, "-m", module, *map(str, arguments)], stdout=sys.stdout, stderr=sys.stdout, check=True)


def accepted_only(accepted, problems, *rest):
    check.require(accepted and not problems, "; ".join(problems) or "no certificate")
    return accepted, *rest


def tally(values):
    counts = Counter(values)
    return ", ".join(f"{counts[v]} {v}" for v in ("VERIFIED", "REFUTED", "UNKNOWN") if counts[v])


def nearest_zero(ends):
    low, high = map(Fraction, ends)
    return Fraction(0) if low <= 0 <= high else min(low, high, key=abs)


def thermo(out, thermo_file, reactions_file, *flags):
    files = CACHE / thermo_file, "--reactions", CACHE / reactions_file
    run("chemcert", *files, *flags, "--out", out / "certificates.json")
    accepted, _ = accepted_only(*check.check_certificates(out / "certificates.json", files[0], files[2]))
    now, by_claim, jumps = {"certificates": len(accepted)}, {}, {}
    for c in accepted:
        name, claim = c["species"], c["claim"]
        if claim == check.G_JUMP:
            jumps[name] = [Fraction(x) for x in c["witness"]["enclosure"]]
            now[f"g/RT jump of {name}"] = jumps[name]
        elif claim == check.LN_KC:
            kc = c["witness"]["jumps"]
            top = max(kc, key=lambda j: abs(nearest_zero(j["enclosure"])))
            now |= {"reactions with ln Kc": len({j["line"] for j in kc}), "largest ln Kc jump": [Fraction(x) for x in top["enclosure"]],
                    "largest ln Kc jump, reaction": top["equation"]}
        else:
            by_claim.setdefault(claim, {})[name] = c
    for claim, found in by_claim.items():
        now[claim] = tally(c["verdict"] for c in found.values())
        now[f"{claim}: not verified"] = ", ".join(sorted(n for n, c in found.items() if c["verdict"] != "VERIFIED"))
    largest = max(jumps, key=lambda n: abs(nearest_zero(jumps[n])))
    now |= {"largest g/RT jump": sorted(map(abs, jumps[largest])), "largest g/RT jump, species": largest}
    for name, c in by_claim[check.CONTINUITY].items():
        now[f"continuity of {name}"] = c["verdict"]
        now[f"box of {name}"] = c.get("informational", {}).get("box_growth_needed")
    now["continuity, REFUTED also with wide zeros"] = sum(
        c.get("wide_zeros", {}).get("verdict") == "REFUTED" for c in by_claim[check.CONTINUITY].values())
    for name, c in by_claim[check.CP_PRINTED].items():
        if c["verdict"] == "REFUTED":
            now[f"cp/R of {name} below 5/2 by"] = Fraction(c["witness"]["below_bound_by"])
            now[f"cp/R of {name} below 5/2 at"] = Fraction(c["witness"]["T"])
    return now


def balance_values(certificates, problem):
    lines = len(problem.mechanism.reactions)
    now = {"certificates": len(certificates), "verdicts": tally(c["verdict"] for c in certificates), "lines": lines,
           "lines tested": lines - len(problem.excluded), "entries": len(problem.entries),
           "lines excluded, by reason": ", ".join(map(str, sorted(Counter(r for *_, r in problem.excluded).values(),
                                                                  reverse=True)))}
    own = {}
    for c in certificates:
        kind, mode = balance_check.CLAIMS[c["claim"]]
        size = [Fraction(c["lower"]), Fraction(c["upper"])]
        exact = 0 if size == [0, 0] else size
        if kind in (balance_check.EVERY, balance_check.SOME):
            name = f"{'largest' if kind == balance_check.EVERY else 'smallest'} size, {mode}"
            now |= {name: exact, f"{name}, low": size[0], f"{name}, high": size[1]}
            continue
        at = f"{float(Fraction(c['T'])):.0f} K"
        now[f"{at}, {'size' if kind == balance_check.AT else 'own thermo'}, {mode}"] = exact
        if kind == balance_check.OWN:
            for entry, ends in c["witness"]["ln(kf/kr) - ln Kc"].items():
                own.setdefault(mode, {}).setdefault(entry.split(":")[0], []).append((nearest_zero(ends), Fraction(c["T"])))
        elif mode == balance_check.PRINTED:
            now[f"{at}, resolution"] = c["informational"]["resolution"]
            now[f"{at}, least squares"] = c["informational"]["least_squares_distance"]
    for mode, entries in own.items():
        top = {entry: max(found, key=lambda pair: abs(pair[0])) for entry, found in entries.items()}
        for entry, (value, t) in top.items():
            # Within the digits the sign is not published, and at 0 there is no temperature to name.
            now[f"{entry}, own thermo, {mode}"] = value if mode == balance_check.PRINTED else abs(value)
            now[f"{entry}, own thermo, {mode}, T"] = t if value else None
        now[f"ten largest, own thermo, {mode}"] = ", ".join(sorted(top, key=lambda e: -abs(top[e][0]))[:10])
    return now


def balance(out, key, *flags):
    files = paths(key)[:2]
    run("chemcert.balance", *files, "--factor", 2, *flags, "--out", out / "certificates.json")
    accepted_only(*balance_check.check_file(out / "certificates.json", *files))
    certificates, _, problem, _ = balance_check.open_files(out / "certificates.json", *files)
    return balance_values(certificates, problem)


def balance_of_survey(out, key):
    survey_balance.OUT = out
    survey_balance.run_search(key)
    summary = survey_balance.run_check(key)
    certificates, _, problem, _ = balance_check.open_files(out / f"{key}-balance.json", *paths(key)[:2])
    return balance_values(certificates, problem) | {  # all accepted, or run_check stops
        "balance": rows(table.balance_table({key: {"name": MECHANISMS[key][0]}}, {key: summary}))}


def count(out, key, *flags):
    files = paths(key)[:2]
    run("chemcert.balance_count", *files, *flags, "--out", out / "certificates.json")
    accepted, problem = accepted_only(*balance_count_check.check_file(out / "certificates.json", *files))
    return {"entries": len(problem.entries)} | {
        f"{c['T']} K, F = {c['factor']}, {balance_count_check.COUNT_CLAIMS[c['claim']]}": f"[{c['lower']}, {c['upper']}]"
        for c in accepted}


def residuals(out, duplicates):
    problem = balance_check.load(*paths("heptane")[:2], duplicates, True)
    now = {"entries": len(problem.entries)}
    for t in (500, 1000, 1500, 2000):
        values = [v for v in balance_residuals.residuals(problem, Fraction(t)) if v is not None]
        now |= {f"{t} K, within {f}": balance_residuals.within(values, f) for f in balance_residuals.FACTORS}
        now |= {f"{t} K, off by more than 10": len(values) - balance_residuals.within(values, 10),
                f"{t} K, by signed residual": " ".join(map(str, balance_residuals.histogram(values))),
                f"{t} K, median": median(values)}
    return now


def rows(markdown):
    """The rows of a table, without its head and without the name of the mechanism."""
    return [line.split(" | ", 1)[1].removesuffix(" |") for line in markdown.splitlines()[2:]]


def survey_tables(result):
    """{table of notes/survey.md: its rows for this mechanism}"""
    results = {"": result}
    return {name: rows(text) for name, text in {
        "thermo": table.thermo_table(results), "elements": table.element_table(results),
        "findings": table.findings_table(results, "500-2000"), "PLOG": table.plog_table(results),
        "total PLOG": table.total_plog_table(results), "only in total": table.only_total_table(results),
        **{f"{title} {r}": function(results, r) for r in RANGES for title, function in (
            ("collision", table.collision_table), ("not tested", table.not_tested_table),
            ("total", table.total_table), ("findings PLOG", table.plog_findings_table))}}.items()}


def refuted(items, verdict="REFUTED"):
    """The number REFUTED at each F, as the notes write it."""
    counts = [sum(i["verdicts"][str(f)] == verdict for i in items) for f in FACTORS]
    return f"{'/'.join(map(str, counts)) if any(counts) else 0} of {len(items)}"


def ratios(certificate, prefix, kinds, limit_kind):
    """Counts by kind, and the bounds on each largest ratio, of one collision certificate."""
    items = certificate["items"]
    now = {f"{prefix}{kind}": refuted(found) if (found := [i for i in items if i["class"] == kind]) else "-"
           for kind in kinds}
    now[f"{prefix}UNKNOWN"] = sum(v == "UNKNOWN" for i in items for v in i["verdicts"].values())
    for i in items:
        name = "+".join(i["channels"])
        if limit_kind == collision_total_check.AT_HIGH_PRESSURE:  # a pair can be here twice, once with kinf
            name = i["direction"].replace(" ", "") + (" with kinf" if i["class"] == limit_kind else "")
        now |= {f"{prefix}{name}, low": Fraction(i["low"]), f"{prefix}{name}, T": Fraction(i["T"]),
                f"{prefix}{name}, high": Fraction(i["high"]) if i["high"] else None}
        if "P" in i:
            now[f"{prefix}{name}, P"] = Fraction(i["P"])
    ranked = sorted((i for i in items if i["class"] != limit_kind), key=lambda i: -Fraction(i["low"]))
    now[f"{prefix}ten largest"] = ", ".join("+".join(i["channels"]) for i in ranked[:10])
    now[f"{prefix}largest, high"] = max((Fraction(i["high"]) for i in ranked if i["high"]), default=None)
    return now


def not_for_the_total(items):
    """The REFUTED sums that are certified for the listed channels only, also at the T of the item, by name. A sum with high-pressure
    limits is no total."""
    return ", ".join(sorted(i["direction"].replace(" ", "") for i in items if "REFUTED" in i["verdicts"].values()
                            and not i["refuted_extends"] and i["class"] != collision_total_check.AT_HIGH_PRESSURE)) or "none"


def falloff_lines(name, single, total):
    """The two claims about falloff lines at a finite pressure, of the certificates for one range."""
    now = {f"{name}, at a pressure": refuted(single["witnesses"]),
           f"{name}, every pressure, VERIFIED": refuted(total["bounded"], "VERIFIED"),
           f"{name}, every pressure, without a bound": len(total["apart"]["not_bounded"])}
    for item in single["witnesses"]:
        if point := item["at"]["1"]:
            line = f"{name}, at a pressure, {'+'.join(item['channels'])}"
            now |= {f"{line}, P": point["P"], f"{line}, T": Fraction(point["T"]), f"{line}, low": Fraction(point["low"])}
    return now


def survey_case(out, key):
    survey.OUT = out
    survey.run_search(key)
    files = survey.sources(key)
    result = {"name": MECHANISMS[key][0], "thermo": survey.check_thermo(key, files), "elements": survey.balance(key, files),
              "collision": {name: survey.check_collisions(key, name, files) for name in RANGES}}
    now = survey_tables(json.loads(json.dumps(result)))
    now |= {f"g/RT jump of {species}": jump for species, jump in result["thermo"]["largest g/RT jumps"]}
    for name in RANGES:  # the certificates have been accepted above
        both = []
        for ending, prefix, checker, limit in (("", f"{name}, ", collision_check, collision_check.HIGH_PRESSURE), (
                "-total", f"{name}, sums, ", collision_total_check, collision_total_check.AT_HIGH_PRESSURE)):
            certificate = json.loads((out / f"{key}-{name}{ending}.json").read_text(encoding="utf-8"))
            now |= ratios(certificate, prefix, checker.CLASSES, limit)
            both.append(certificate)
        now |= falloff_lines(name, *both)
        now[f"{name}, sums, REFUTED, not for the total"] = not_for_the_total(certificate["items"])
        now[f"{name}, sums of several channels"] = sum(
            len(i["channels"]) > 1 for i in certificate["items"] if i["class"] != collision_total_check.AT_HIGH_PRESSURE)
    return now


def singles(path, key, name, *flags):
    """{direction: its accepted verdicts} of one collision run."""
    arguments = [*paths(key), "--range", *RANGES[name], "--factor", *FACTORS, *flags, "--out", path]
    check.require(not collision.main(list(map(str, arguments))), "no certificate")
    module = collision_total_check if "--total" in flags else collision_check
    accepted, _ = accepted_only(*module.check_file(path, *paths(key)))
    return {"+".join(i["channels"]): i["verdicts"] for i in accepted}


def changes(old, new):
    found = [f"{name} at F = {f}: {v} -> {new.get(name, {}).get(f)}" for name in old for f, v in old[name].items()
             if new.get(name, {}).get(f) != v]
    return found + [f"{name} is new" for name in new if name not in old]


def reading_flags(key, **other):
    flags = []
    for name, value in {**options(key), **other}.items():
        flags += [f"--{name.replace('_', '-')}"] + ([value] if isinstance(value, str) else [])
    return flags


def definition(out, key):
    """What the two other definitions of k_lim change in the verdicts on single directions."""
    now = {}
    for name in RANGES:
        base = singles(out / f"{name}.json", key, name, *reading_flags(key))
        for title, flags in (("--no-half", ["--no-half"]), ("(1,1)*", ["--integral", "(1,1)*"])):
            path = out / f"{name}{title.replace('*', '')}.json"
            changed = changes(base, singles(path, key, name, *reading_flags(key), *flags))
            now[f"{name}, {title}, verdicts changed"] = len(changed)
            now[f"{name}, {title}, not VERIFIED -> REFUTED"] = sum("VERIFIED -> REFUTED" not in c for c in changed)
            for i in json.loads(path.read_text(encoding="utf-8"))["items"]:
                now[f"{name}, {title}, {'+'.join(i['channels'])}, low"] = Fraction(i["low"])
    return now


def last(out, key):
    """--duplicates last against first, on single directions; the sums over a pair must be accepted by the checker."""
    now = {}
    for name in RANGES:
        flags = reading_flags(key, duplicates="last")
        new = singles(out / f"{name}.json", key, name, *flags)
        sums = singles(out / f"{name}-total.json", key, name, *flags, "--total")
        print(f"{name}: {len(new)} directions and {len(sums)} sums accepted")
        if name == "500-2000":
            old = singles(out / f"{name}-first.json", key, name, *reading_flags(key))
            now[f"{name}, verdicts changed"] = "; ".join(changes(old, new)) or "none"
    return now


# The cases

class Case(NamedTuple):
    function: callable
    arguments: tuple
    files: tuple
    quick: bool = False


NINETEEN = ("1151 1163 1229 1339 1693 1695 1697 2867 3550 3552 3554 3556 3558 4413 4415 4417 4419 4421 4423").split()
HEPTANE = "--duplicates", "first", "--repair-columns"
FAST = "llnl-h2", "galway-h2", "sandiego", "ffcm1", "gri30", "galway-nox"


def cases():
    def in_cache(*names):
        return tuple(CACHE / name for name in names)

    h2, heptane = tuple(paths("llnl-h2")[:2]), tuple(paths("heptane")[:2])
    gri = "thermo30.dat", "grimech30.dat"
    found = {
        "thermo-gri30": Case(thermo, gri, in_cache(*gri), True),
        "thermo-gri30-truncated": Case(thermo, (*gri, "--rounding", "truncate"), in_cache(*gri), True),
        "thermo-h2o2": Case(thermo, ("h2o2.inp", "h2o2.inp"), in_cache("h2o2.inp"), True),
        "balance-hydrogen": Case(balance, ("llnl-h2", "--range", 300, 3500), h2, True),
        "balance-heptane-without-19": Case(
            balance, ("heptane", "--range", 500, 2000, *HEPTANE, "--leave-out", *NINETEEN), heptane),
        "balance-heptane-placeholders": Case(
            balance, ("heptane", "--range", 500, 2000, *HEPTANE, "--leave-out-placeholders"), heptane),
        "count-hydrogen": Case(
            count, ("llnl-h2", "--temperatures", 500, 1000, 1500, 2000, "--factors", 2, 10, 1000), h2, True),
        "count-heptane-placeholders": Case(
            count, ("heptane", "--temperatures", 1000, "--factors", 1000, *HEPTANE, "--leave-out-placeholders"), heptane),
        "residuals-heptane": Case(residuals, ("first",), heptane, True),
        "residuals-heptane-last": Case(residuals, ("last",), heptane, True)}
    for low, high in ((500, 1000), (1500, 2000)):
        found[f"count-heptane-{low}-{high}"] = Case(
            count, ("heptane", "--temperatures", low, high, "--factors", 2, 10, 1000, *HEPTANE), heptane)
    for key in ("llnl-h2", "dlr", "heptane", "isooctane", "creck"):
        found[f"balance-survey-{key}"] = Case(balance_of_survey, (key,), tuple(paths(key)[:2]), key == "llnl-h2")
    for key in MECHANISMS:
        found[f"survey-{key}"] = Case(survey_case, (key,), tuple(paths(key)), key in FAST)
    for key in ("gri30", "llnl-h2", "heptane", "jetsurf"):
        found[f"definition-{key}"] = Case(definition, (key,), tuple(paths(key)), key in FAST)
    for key in ("aramco", "jetsurf"):
        found[f"last-{key}"] = Case(last, (key,), tuple(paths(key)))
    return found


def fingerprint(case, published):
    """Hash of all that decides the result of a case."""
    found = hashlib.sha256(json.dumps([list(map(str, case.arguments)), published], sort_keys=True).encode())
    code = [*(ROOT / "src" / "chemcert").glob("*.py"), *SURVEY.glob("*.py"), Path(__file__).resolve(), ROOT / "uv.lock"]
    for path in [*case.files, *sorted(code)]:
        found.update(f"{path.name} {check.sha256(path)}\n".encode())
    return found.hexdigest()


def recheck(name, case, published, out):
    """(outcome, details) of one case. A case that came out the same with the same hash is not run again."""
    if missing := [path.name for path in case.files if not path.exists()]:
        return NOT_RUN, [f"no {', '.join(missing)}; run tools/fetch.py"]
    out.mkdir(parents=True, exist_ok=True)
    state, key = out / "same.json", fingerprint(case, published)
    if state.exists() and json.loads(state.read_text(encoding="utf-8"))["hash"] == key:
        return SAME, ["finished earlier"]
    state.unlink(missing_ok=True)
    start = time.monotonic()
    with open(out / "log.txt", "w", encoding="utf-8") as log, contextlib.redirect_stdout(log):
        try:
            now = case.function(out, *case.arguments)
            found = differences(published, now)
        except (Exception, SystemExit) as err:  # a rejected certificate, a failed command, an error of ours
            traceback.print_exc(file=log)
            return FAILED, [f"{type(err).__name__}: {err}; see {out / 'log.txt'}"]
    if found:
        return DIFFERENT, found
    state.write_text(json.dumps({"hash": key}), encoding="utf-8")
    values = sum(len(v) if isinstance(v, list) else 1 for group in published for v in group["values"].values())
    return SAME, [f"{values} published values, {time.monotonic() - start:.0f} s"]


def in_own_process(*case):
    """recheck(*case) in a fresh process, since the survey scripts keep their settings in module variables. Each case has a pool of its
    own: a process that is killed breaks its whole pool, and must not take the other cases with it."""
    with ProcessPoolExecutor(1, multiprocessing.get_context("spawn")) as pool:
        try:
            return pool.submit(recheck, *case).result()
        except BrokenProcessPool:
            return FAILED, ["its process ended without a result: killed, perhaps for lack of memory"]


def report(outcomes):
    """Print one line for each (name, outcome, details) as it comes; the exit code."""
    counts = Counter()
    for name, outcome, details in outcomes:
        counts[outcome] += 1
        print(f"{name:30} {outcome:9}  {'; '.join(details)}", flush=True)
    print(", ".join(f"{n} {outcome}" for outcome, n in counts.items()))
    return 0 if set(counts) == {SAME} else 1


def main(argv=None):
    found = cases()
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("names", nargs="*", metavar="NAME")
    parser.add_argument("--quick", action="store_true", help="the cases that take a few seconds each")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--jobs", type=int, default=1, metavar="N", help="cases at the same time (default 1)")
    args = parser.parse_args(argv)
    if unknown := [name for name in args.names if name not in found]:
        parser.error(f"no case {', '.join(unknown)}")
    chosen = [name for name, case in found.items() if args.all or name in args.names or args.quick and case.quick]
    if not chosen:
        print("\n".join(f"{name}{'  (quick)' if case.quick else ''}" for name, case in found.items()))
        return 0
    published = json.loads(PUBLISHED.read_text(encoding="utf-8"))
    with ThreadPoolExecutor(args.jobs) as threads:  # each waits for the process of one case
        futures = {threads.submit(in_own_process, name, found[name], published[name], OUT / name): name for name in chosen}
        try:
            return report((futures[f], *f.result()) for f in as_completed(futures))
        except BaseException:  # Ctrl-C, or an error of ours: start no further case
            threads.shutdown(wait=False, cancel_futures=True)
            raise


if __name__ == "__main__":
    sys.exit(main())
