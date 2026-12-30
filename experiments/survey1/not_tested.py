"""python experiments/survey1/not_tested.py [--write]

For each mechanism, on 500-2000 K: how many directions are not compared with k_lim, and to how many reaction lines they belong, by reason.
Read from the mechanism files in cache/ by the checker, not from a certificate. The directions are the "not tested" of results/KEY.json,
which has no lines. A line whose two directions have different reasons counts once under each, and once in the sum.

--write: results/not_tested.json, and the table in notes/survey.md, which can also be made from that file alone."""
import json
import re
import sys
from collections import Counter
from fractions import Fraction

import table
from mechanisms import MECHANISMS, RANGES, options
from survey import sources

from chemcert import collision_check

RANGE = "500-2000"
STORED, MARK = table.RESULTS / "not_tested.json", f"lines not tested {RANGE}"


def facts(problem):
    """The counts of one mechanism. problem: with `excluded`, a list of (line, f or r, equation, reason)."""
    ways, reasons = {}, {}
    for line, way, _, reason in problem.excluded:
        if way in ways.setdefault(line, set()):
            raise ValueError(f"line {line}{way} is there twice")
        ways[line].add(way)
        reasons.setdefault(reason, []).append(line)
    return {"reaction lines": len(problem.mechanism.reactions), "directions": sum(map(len, ways.values())), "lines": len(ways),
            "lines with neither direction": sum(len(w) == 2 for w in ways.values()),
            "reasons": {reason: {"directions": len(lines), "lines": len(set(lines))} for reason, lines in sorted(reasons.items())}}


def compute(key):
    found = facts(collision_check.load(*sources(key), *map(Fraction, RANGES[RANGE]), **options(key)))
    stored = json.loads((table.RESULTS / f"{key}.json").read_text(encoding="utf-8"))["collision"][RANGE]
    differ = differences(found, stored)
    if differ:
        raise SystemExit(f"{key}: not the counts of results/{key}.json: {differ}")
    return found


def differences(found, stored):
    """Reasons whose number of directions is not that of the survey's result, and "lines" if the number of reaction lines is not."""
    mine, theirs = Counter({r: n["directions"] for r, n in found["reasons"].items()}), Counter(stored["not tested"])
    return sorted(r for r in mine | theirs if mine[r] != theirs[r]) + (["lines"] if found["reaction lines"] != stored["lines"] else [])


def markdown(stored):
    used = [r for r in table.HEADINGS if any(r in m["reasons"] for m in stored.values())]
    if unknown := {r for m in stored.values() for r in m["reasons"]} - set(used):
        raise ValueError(f"no heading for {unknown}")
    rows = [[MECHANISMS[key][0], m["reaction lines"], m["directions"], m["lines"], m["lines with neither direction"],
             *(f"{n['directions']} ({n['lines']})" if (n := m["reasons"].get(r)) else 0 for r in used)] for key, m in stored.items()]
    return table.markdown(["Mechanism", "reaction lines in the file", "directions not compared", "lines they belong to",
                           "of these, neither direction compared", *(table.HEADINGS[r] for r in used)], rows)


def filled(text, stored):
    """The note with the table in it."""
    new, number = re.subn(rf"(<!-- table {MARK} -->\n).*?(<!-- end -->)", lambda m: m[1] + markdown(stored) + m[2], text, flags=re.S)
    if number != 1:
        raise ValueError(f"{number} places for the table")
    return new


def main():
    stored = {key: compute(key) for key in MECHANISMS}
    print(markdown(stored))
    if "--write" in sys.argv:
        STORED.write_text(json.dumps(stored, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        table.NOTE.write_text(filled(table.NOTE.read_text(encoding="utf-8"), stored), encoding="utf-8")


if __name__ == "__main__":
    main()
