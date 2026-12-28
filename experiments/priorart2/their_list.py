"""python experiments/priorart2/their_list.py KEY FILE            compare, and write KEY into results/printed.json

The list that Yalamanchi, Tingas, Im and Sarathy printed in the Supporting Information of Int. J. Chem. Kinet. 52 (2020)
599-610, doi 10.1002/kin.21373, against their method as we implemented it (their_method.py) and against our certified
findings. FILE is Violations_Aramco_3_300_2000K.txt (KEY aramco) or Violations_FFCM_v1_300_2000K.txt (KEY ffcm1). These
files are the publisher's and are not in this repository. We store which directions agree or differ, counts of directions and
the size of the differences. None of the numbers they printed is stored; for a direction that only they list, the two rates
go to the screen.

A file has a summary (reaction number, equation, for PLOG the pressure in Pa, temperatures) and then, for each temperature,
k and k_coll with 3 significant digits in SI units (m3, kmol, s). Both parts have six sections: elementary, falloff and
plog, forward and reverse. The reaction number counts the reactions of the mechanism file from 0."""
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

import their_method as method

PRINTED = method.RESULTS / "printed.json"
SECTION = re.compile(r"(elementary|falloff|plog) and (forward|reverse)$")
ROW = re.compile(r"(\d+)\s*\[(['\"])(.*?)\2\]\s*(.*)$")


def read(text):
    """-> ({(number, equation, way): {(T, P in Pa or None): (k, k_coll)}}, {section: (screened, above the limit)}).
    For PLOG they count a direction above the limit once for each pressure. The summary has to name the same points as the
    rows for each temperature."""
    summary, rows, counts, t, section, count_next = set(), {}, {}, None, None, False
    for line in filter(None, map(str.strip, text.splitlines())):
        if m := re.match(r"Info for reactions violating at temperature ([\d.]+)", line):
            t = float(m[1])
        elif m := SECTION.match(line):
            section = m[0]
        elif line.startswith("rxn no"):
            continue
        elif line.startswith("# of"):
            count_next = True
        elif count_next:
            if t is None:
                counts[section] = tuple(map(int, line.split()))
            count_next = False
        elif m := ROW.match(line):
            key, numbers = (int(m[1]), m[3], section.split()[2][0]), list(map(float, m[4].split()))
            p = numbers.pop(0) if section.startswith("plog") else None
            if t is None:
                summary |= {(key, x, p) for x in numbers}
            else:
                rows.setdefault(key, {})[t, p] = numbers[0], numbers[1]
        else:
            raise ValueError(f"not understood: {line}")
    if summary != {(key, *point) for key, points in rows.items() for point in points}:
        raise ValueError("the two parts of the list differ")
    return rows, counts


def sides(equation):
    """Both sides as {species: number}, without M."""
    found = []
    for side in re.split(r"<=>|=>", re.sub(r"\(\s*\+\s*M\s*\)", "", equation)):
        found.append(Counter())
        for term in side.split(" + "):
            number, name = re.match(r"\s*(?:([\d.]+) )?\s*(\S+)\s*$", term).groups()
            found[-1][name.upper()] += float(number or 1)
        del found[-1]["M"]
    return found


def match(rows, reactions):
    """{our line and direction: points}. The number finds the reaction, and the equation has to be the same."""
    found = {}
    for (number, equation, way), points in rows.items():
        r = reactions[number]
        if sides(equation) != [{s.upper(): float(n) for s, n in side.items() if s != "M"} for side in (r.left, r.right)]:
            raise ValueError(f"reaction {number} is {equation} in the list and another one in line {r.line} of our file")
        found[f"{r.line}{way}"] = points
    return found


def against_the_implementation(printed, ways):
    """Direction by direction and point by point, with the largest relative differences of the numbers."""
    ours, sizes, other_points = method.screen(ways), {"k": 0.0, "k_coll": 0.0, "k/k_coll": 0.0}, []
    for name in printed.keys() & ours.keys():
        way, points = ways[name], {}
        for (t, p), numbers in printed[name].items():
            points[t, None if p is None else min(way.pressures(), key=lambda q: abs(q * method.ATM - p))] = numbers
        if set(points) != {(float(t), p) for t in method.GRID for p in way.pressures() if way.ratio(float(t), p) > 1}:
            other_points.append(name)
        for (t, p), (k, k_coll) in points.items():
            limit = method.limit(way.sigma, way.eps, way.mass, t) / 1000  # cm3/(mol s) -> m3/(kmol s)
            ratio = way.ratio(t, p)
            for what, theirs, own in (("k", k, ratio * limit), ("k_coll", k_coll, limit), ("k/k_coll", k / k_coll, ratio)):
                sizes[what] = max(sizes[what], abs(theirs / own - 1))
    for name in sorted(printed.keys() - ours.keys()):
        print("only in their list:", name, "{(T, P in Pa): (k, k_coll)} =", printed[name])
    only = [{"line": name, "direction": ways[name].equation,
             "ours, largest": round(max(way.ratio(float(t), p) for way in [ways[name]] for t in method.GRID
                                        for p in way.pressures()), 2)} for name in sorted(printed.keys() - ours.keys())]
    return {"in both": len(printed.keys() & ours.keys()), "only in their list": only,
            "only in our implementation": sorted(ours.keys() - printed.keys()), "in both, at other points": other_points,
            "largest relative difference": {what: float(f"{x:.2g}") for what, x in sizes.items()}}


def run(key, path):
    data = Path(path).read_bytes()
    rows, counts = read(data.decode("utf-8"))
    certified = json.loads((method.CERTIFIED / f"{key}.json").read_text(encoding="utf-8"))["collision"]
    problems = {name: method.load(key, ends) for name, ends in method.RANGES.items()}
    first = next(iter(problems.values()))
    ways = method.directions(first)
    printed = match(rows, first.mechanism.reactions)
    result = {"file": Path(path).name, "sha256": hashlib.sha256(data).hexdigest(),
              "directions": len(printed),
              "screened, by their count": sum(n for n, _ in counts.values()), "screened by our implementation": len(ways),
              "their method as we implemented it": against_the_implementation(printed, ways)}
    largest = {name: {t: max((k / limit, p and p / method.ATM) for (x, p), (k, limit) in points.items() if x == t)
                      for t in sorted({t for t, _ in points})} for name, points in printed.items()}
    for name, problem in problems.items():
        refuted = [item for item in certified[name]["exceeding"] if item["verdicts"]["1"] == "REFUTED"]
        found = method.compare(largest, ways, refuted, problem)
        result[name] = {"certified": len(refuted), "in both": len(found["both"]),
                        "only in their list": dict(Counter(row["reason"] for row in found["only theirs"])),
                        "only ours": [row["channels"] for row in found["only ours"]]}
    print(key, json.dumps(result, indent=1))
    stored = json.loads(PRINTED.read_text(encoding="utf-8")) if PRINTED.exists() else {}
    PRINTED.write_text(json.dumps(dict(sorted((stored | {key: result}).items())), indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    run(*sys.argv[1:])
