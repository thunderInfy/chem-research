"""python experiments/survey1/compare_results.py REVISION    the stored results against those of an older commit, without PLOG

For every mechanism and range: the verdict counts of every class, every row above the limit with its bounds, T and
within_digits, the sums over a pair, the thermo and element results, and the number of directions. Prints what differs, and
exits with 1 if anything does. Three things are set aside:
- The two claims about falloff lines at a finite pressure, if the older results do not have them.
- PLOG. If the older results have no single PLOG directions, ours are taken out; only their number must fit. The sums of a
  mechanism with PLOG lines are made again without these lines, as they were before, and must then be the older ones.
- "largest g/RT jumps" may differ by one unit in the last of 4 digits: they were once rounded to nearest, now outward.

Then, for the mechanisms with PLOG lines, every pair whose sum is another one than without them: its class, its verdicts and
its bounds. One without a PLOG line in its sum counts as a difference. This reads the certificates of survey.py search."""
import copy
import json
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import FACTORS, MECHANISMS, OUT, RANGES, ROOT, options, paths  # noqa: E402
from survey import row, verdict_table  # noqa: E402

from chemcert import collision_check  # noqa: E402
from chemcert.collision_search import certify  # noqa: E402
from chemcert.collision_total_check import AT_HIGH_PRESSURE, Totals  # noqa: E402

FOLDER = "experiments/survey1/results"
OLD_PLOG = "PLOG, Chebyshev or another pressure dependence without a printed high-pressure limit"
IRREVERSIBLE = "irreversible: no reverse rate"


def without_plog(result):
    """The result with everything about PLOG taken out: ({...}, {range: PLOG lines' directions, tested or not})."""
    result, directions = json.loads(json.dumps(result)), {}
    for name, c in result["collision"].items():
        plog, left = c.pop("PLOG", None), c["not tested"]
        if plog is None:  # before PLOG was tested: all of them had one reason
            directions[name] = left.pop(OLD_PLOG, 0)
        else:
            others = dict(plog["not tested"])
            others.pop(IRREVERSIBLE, None)  # the older results have these under the same reason already
            directions[name] = plog["single directions"] + sum(others.values())
            for reason, number in others.items():
                left[reason] -= number
            c["directions tested"] -= plog["tested"]
        c["verdicts"].pop("PLOG", None)
        c["not tested"] = {reason: n for reason, n in left.items() if n}
        c["exceeding"] = [row for row in c["exceeding"] if row["class"] != "PLOG"]
    return result, directions


def jumps_agree(old, new):
    """Takes the largest g/RT jumps out of both and says whether they agree to one unit in the fourth digit."""
    old, new = (dict(result["thermo"].pop("largest g/RT jumps")) for result in (old, new))
    return old.keys() == new.keys() and all(abs(old[name] - new[name]) <= 1.001e-3 * old[name] for name in old)


def sums_without_plog(problem):
    """(Totals, items) with every PLOG direction that has a rate left out."""
    before = copy.copy(problem)
    kept = collision_check.NO_REVERSE, collision_check.RATE_FORM  # these were no left-out channels before either
    reasons = {(line, way): reason for line, way, _, reason in problem.excluded}
    before.excluded = [*problem.excluded, *(
        (r.line, way, r.equation, "PLOG") for r in problem.mechanism.reactions if collision_check.is_plog(r)
        for way in "fr" if reasons.get((r.line, way)) not in kept)]
    totals = Totals(before)
    return totals, [certify(pair, problem, FACTORS) for pair in totals.sums.values()]


def summary(totals, items):
    """What the results had about the sums before PLOG was in them."""
    return json.loads(json.dumps({
        "tested": len(items), "verdicts": verdict_table(items), "no limit": len(totals.no_limit),
        "only left out": len(totals.only_left_out), "exceeding": [
            row(i) for i in sorted(items, key=lambda i: -Fraction(i["low"])) if i["verdicts"]["1"] != "VERIFIED"]}))


def by_pair(items):
    return {(item["direction"], item["class"] == AT_HIGH_PRESSURE): item for item in items}


def explain(key, name, old, problem):
    """Prints how the sums changed with the PLOG lines and returns the changed pairs without one."""
    pairs = {(p.label, p.kind == AT_HIGH_PRESSURE): p for p in Totals(problem).sums.values()}
    new = by_pair(json.loads((OUT / f"{key}-{name}-total.json").read_text(encoding="utf-8"))["items"])
    old, classes, verdicts, bounds, unexplained = by_pair(old), Counter(), [], 0, []
    for pair in old | new:
        a, b = old.get(pair), new.get(pair)
        if a and b and all(a[x] == b[x] for x in ("class", "channels", "T", "low", "high", "verdicts", "within_digits")):
            continue
        if not b or not pairs[pair].plog():
            unexplained.append(f"{name}: {pair[0]} changed without a PLOG line")
            continue
        bounds += bool(a) and (a["low"], a["high"]) != (b["low"], b["high"])
        if not a or a["class"] != b["class"]:
            classes[(a["class"] if a else "no sum") + " -> " + b["class"]] += 1
        refuted = [[f for f, v in x["verdicts"].items() if v == "REFUTED"] if x else [] for x in (a, b)]
        if refuted[0] != refuted[1]:
            plog = " + ".join(c.name for c in pairs[pair].plog())
            verdicts.append(f"{pair[0]} [{b['class']}]: REFUTED at F = {', '.join(refuted[0]) or 'none'} -> "
                            f"{', '.join(refuted[1]) or 'none'}; PLOG lines {plog}")
    print(f"  {name}: with PLOG, {bounds} sums have other bounds; classes {dict(classes)}; {len(verdicts)} other verdicts:",
          *verdicts, sep="\n    ")
    return unexplained


def differences(old, new, where=""):
    if isinstance(old, dict) and isinstance(new, dict):
        for key in old | new:
            if old.get(key) != new.get(key):
                yield from differences(old.get(key), new.get(key), f"{where}/{key}")
    elif old != new:
        yield f"{where}: {str(old)[:200]} -> {str(new)[:200]}"


if __name__ == "__main__":
    failed = False
    for mechanism_key in MECHANISMS:
        text = subprocess.run(["git", "show", f"{sys.argv[1]}:{FOLDER}/{mechanism_key}.json"], cwd=ROOT, check=True,
                              capture_output=True, text=True).stdout
        latest = json.loads((ROOT / FOLDER / f"{mechanism_key}.json").read_text(encoding="utf-8"))
        old, found, notes = json.loads(text), [], []
        new = json.loads(json.dumps(latest))
        if not jumps_agree(old, new):
            found.append("largest g/RT jumps")
        for name, c in new["collision"].items():
            for claim in {"falloff at a pressure", "total at every pressure"} - old["collision"][name].keys():
                del c[claim]
            if c["PLOG"]["lines"]:
                problem = collision_check.load(*paths(mechanism_key), *map(Fraction, RANGES[name]), **options(mechanism_key))
                totals, items = sums_without_plog(problem)
                c["total"] = summary(totals, items)
                notes.append((name, items, problem))
            else:  # the older results have fewer entries about the sums
                c["total"] = {k: v for k, v in c["total"].items() if k in old["collision"][name]["total"]}
        if not all("PLOG" in c for c in old["collision"].values()):
            plog_range = {name: c["PLOG"]["not tested"].get("the thermo data do not cover the range", 0)
                          for name, c in latest["collision"].items()}
            (old, before), (new, after) = without_plog(old), without_plog(new)
            for name, c in new["collision"].items():  # these lists have the PLOG directions too: only that many may be added
                listed, earlier = c["thermo range"], old["collision"][name]["thermo range"]
                c["thermo range"] = [x for x in listed if x in earlier]
                if len(listed) - len(earlier) != plog_range[name]:
                    found.append(f"{name}: {len(earlier)} -> {len(listed)} directions left out for the thermo range")
            found += [f"PLOG directions: {before} -> {after}"] if before != after else []
        found += differences(old, new)
        rows = sum(len(c["exceeding"]) + len(c["total"]["exceeding"]) for c in new["collision"].values())
        tested = sum(c["directions tested"] + c["total"]["tested"] for c in new["collision"].values())
        print(f"{mechanism_key}: {tested} verdicts at each F and {rows} rows above the limit: "
              + ("the same" if not found else "DIFFERENT"), *found, sep="\n    ", flush=True)
        for name, items, problem in notes:
            unexplained = explain(mechanism_key, name, items, problem)
            print(f"    {len(unexplained)} changed without a PLOG line", *unexplained, sep="\n    ", flush=True)
            found += unexplained
        failed |= bool(found)
    sys.exit(failed)
