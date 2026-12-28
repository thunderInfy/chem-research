"""python experiments/survey1/compare_results.py REVISION    the stored results against those of an older commit, without PLOG

For every mechanism and range: the verdict counts of every class but PLOG, every row above the limit with its bounds, T and
within_digits, the sums over a pair, the thermo and element results, and the number of directions, which must be the same
when the PLOG directions that are now tested are counted. Prints what differs, and exits with 1 if anything does."""
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import MECHANISMS, ROOT  # noqa: E402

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
        plog_range = {name: c["PLOG"]["not tested"].get("the thermo data do not cover the range", 0)
                      for name, c in latest["collision"].items()}
        (old, before), (new, after) = without_plog(json.loads(text)), without_plog(latest)
        found = []
        for name, c in new["collision"].items():  # these lists have the PLOG directions too: only that many may be added
            listed, earlier = c["thermo range"], old["collision"][name]["thermo range"]
            c["thermo range"] = [x for x in listed if x in earlier]
            if len(listed) - len(earlier) != plog_range[name]:
                found.append(f"{name}: {len(earlier)} -> {len(listed)} directions left out for the thermo range")
        found += differences(old, new)
        found += [f"PLOG directions: {before} -> {after}"] if before != after else []
        rows = sum(len(c["exceeding"]) + len(c["total"]["exceeding"]) for c in new["collision"].values())
        tested = sum(c["directions tested"] + c["total"]["tested"] for c in new["collision"].values())
        print(f"{mechanism_key}: {tested} verdicts at each F and {rows} rows above the limit: "
              + ("the same" if not found else "DIFFERENT"), *found, sep="\n    ")
        failed |= bool(found)
    sys.exit(failed)
