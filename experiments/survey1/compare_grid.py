"""python experiments/survey1/compare_grid.py [KEY ...] | --write

What does a plain grid of temperatures find of the directions above F k_lim, and what does it miss? In floats, not certified. Writes
results/compare_grid.json (only with no KEY). --write runs nothing: it makes the tables of notes/survey.md from that file.

Everything but the search over T is that of the survey: the files and options of mechanisms.py, the directions, the sums of DUPLICATE
lines and the numbers come from chemcert.collision_check, a falloff line counts with its printed kinf(T), a PLOG line at its printed
pressures, and k_lim is halved for A + A. The ratio k/k_lim is computed in floats at the temperatures of the grid, at a Tmid with
the data below it, and the largest value of a direction is compared with F. The verdicts are read from results/KEY.json.

The directions with a reactant whose transport entries differ are compared in a part of their own, as in the survey: with the largest
k_lim of any choice of entries.

The grids were fixed before the first run. "missed": REFUTED by the certificate, but not above F at any temperature of the grid.
"only the grid": above F on the grid, but not REFUTED."""
import json
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import survey  # noqa: E402
from mechanisms import FACTORS, MECHANISMS, RANGES, ROOT, options  # noqa: E402

from chemcert import collision_check as single  # noqa: E402
from chemcert.collision_search import Floats, segments  # noqa: E402
from chemcert.outward import below  # noqa: E402

RESULTS, NOTE = Path(__file__).resolve().parent / "results", ROOT / "notes" / "survey.md"
GRIDS = {"three temperatures": {"500-2000": (500, 1000, 2000), "300-2500": (300, 1000, 2500)},
         "every 50 K": {name: tuple(range(low, high + 1, 50)) for name, (low, high) in RANGES.items()}}
PARTS = {"base set": "directions", "transport entries differ": "one_sided"}


def largest(direction, problem, grid):
    """(ln of the largest k/k_lim on these temperatures and the printed pressures, T, pressure or None). -inf: k is nowhere positive."""
    grid, pressures, best = sorted(grid), direction.pressures(), (-np.inf, None, None)
    for text, (at, exact) in direction.slices().items():
        if not exact:  # only an upper bound of k is known there, see Direction.at_pressure
            continue
        ratio, start = single.Ratio(at, problem), 0
        for a, b in segments(ratio, problem.first, problem.last):
            stop = sum(t <= b for t in grid)  # b itself, a Tmid, counts with the data below it
            part, start = grid[start:stop], stop
            if not part:
                continue
            values = Floats(ratio, a, b)(np.array(part, dtype=float))
            if direction.doubtful():
                values = np.where([direction.defined_at(pressures[text], Fraction(t), problem.kelvin) for t in part], values, -np.inf)
            k = int(np.argmax(values))
            best = max(best, (float(values[k]), part[k], text), key=lambda found: found[0])
    return best


def compared(directions, refuted, problem, grid):
    """{F: found, missed, only the grid}. refuted: {name: row of results/KEY.json}, with a certified low at a T."""
    out = {str(f): {"certified": 0, "found": 0, "missed": [], "only the grid": []} for f in FACTORS}
    for name, direction in directions.items():
        value, t, pressure = largest(direction, problem, grid)
        row = refuted.get(name)
        for f in FACTORS:
            certified, seen = bool(row) and row["verdicts"][str(f)] == "REFUTED", bool(value > np.log(f))
            out[str(f)]["certified"] += certified
            out[str(f)]["found"] += certified and seen
            if certified != seen:
                entry = {"channels": name, "direction": direction.label, "class": direction.kind, "largest on the grid": float(np.exp(value)),
                         "at T": t, "at P": pressure, "certified": row and {"low": row["low"], "T": row["T"], "P": row.get("P")}}
                out[str(f)]["missed" if certified else "only the grid"].append(entry)
    return out


def one(key):
    """One mechanism, both ranges, both grids."""
    began, out = time.monotonic(), {}
    published = json.loads((RESULTS / f"{key}.json").read_text(encoding="utf-8"))["collision"]
    for name, (low, high) in RANGES.items():
        problem = single.load(*survey.sources(key), Fraction(low), Fraction(high), **options(key))
        stored = {"base set": published[name], "transport entries differ": published[name]["transport entries differ"]}
        out[name] = {}
        for part, attribute in PARTS.items():
            directions = getattr(problem, attribute)
            refuted = {"+".join(row["channels"]): row for row in stored[part]["exceeding"]}
            assert set(refuted) <= set(directions), f"{key} {name}: the results are about other directions"
            out[name][part] = {"directions": len(directions),
                               "with a pressure left out": sum(not all(exact for _, exact in d.slices().values()) for d in directions.values()),
                               **{grid: compared(directions, refuted, problem, ranges[name]) for grid, ranges in GRIDS.items()}}
    return key, out, time.monotonic() - began


# --- The tables of the note ---

def load():
    return json.loads((RESULTS / "compare_grid.json").read_text(encoding="utf-8"))["mechanisms"]


def markdown(head, rows):
    return "".join(f"| {' | '.join(map(str, row))} |\n" for row in (head, ["---"] * len(head), *rows))


def counts_table(found, name):
    """certified / missed by grid (a) / missed by grid (b) at each F."""
    def cells(counted):
        return [" / ".join(str(sum(n[i] for n in counted[str(f)])) for i in range(3)) for f in FACTORS]

    def count(result, part):
        a, b = (result[name][part][grid] for grid in GRIDS)
        return {f: (a[f]["certified"], len(a[f]["missed"]), len(b[f]["missed"])) for f in a}

    rows, total = [], {str(f): [] for f in FACTORS}
    for part in PARTS:
        summed = {str(f): [] for f in FACTORS}
        for key, result in found.items():
            counted = {f: [n] for f, n in count(result, part).items()}
            for f in counted:
                summed[f] += counted[f]
                total[f] += counted[f]
            if part == "base set":
                rows.append([MECHANISMS[key][0], *cells(counted)])
        rows.append([f"**{'all 13' if part == 'base set' else 'all 13, transport entries differ'}**", *cells(summed)])
    rows.append(["**both together**", *cells(total)])
    return markdown(["Mechanism", *(f"F = {f}" for f in FACTORS)], rows)


def missed_table(found):
    """Every direction that a grid misses, with the F."""
    rows = []
    for key, result in found.items():
        for name, parts in result.items():
            for part, grids in parts.items():
                of = {}
                for grid in GRIDS:
                    for f, counted in grids[grid].items():
                        for e in counted["missed"]:
                            of.setdefault(e["channels"], {}).setdefault(grid, []).append((f, e))
                for channels, misses in of.items():
                    e = next(iter(misses.values()))[0][1]
                    low = e["certified"]
                    cells = [f"F = {', '.join(f for f, _ in misses[g])}: {misses[g][0][1]['largest on the grid']:.5g} at "
                             f"{misses[g][0][1]['at T']} K" if g in misses else "finds it" for g in GRIDS]
                    rows.append([MECHANISMS[key][0], name, f"`{e['direction']}`" + (" [transport entries differ]" if part != "base set" else ""),
                                 channels.replace("+", " + "), f"{below(Fraction(low['low']), '.4g')} at {round(Fraction(low['T']))} K", *cells])
    return markdown(["Mechanism", "Range, K", "Direction", "Lines", "Certified, at least", "Three temperatures", "Every 50 K"], rows)


def tables():
    found = load()
    return {**{f"grid {name}": counts_table(found, name) for name in RANGES}, "grid missed": missed_table(found)}


def filled(text):
    for name, table in tables().items():
        text = re.sub(rf"(<!-- table {re.escape(name)} -->\n).*?(<!-- end -->)", lambda m: m[1] + table + m[2], text, flags=re.S)
    return text


def main(keys):
    if keys == ["--write"]:
        NOTE.write_text(filled(NOTE.read_text(encoding="utf-8")), encoding="utf-8")
        return
    found = {}
    with ProcessPoolExecutor(2) as pool:
        for key, out, seconds in pool.map(one, keys or MECHANISMS):
            found[key] = out
            print(f"{key}: {seconds:.0f} s", flush=True)
            for name, parts in out.items():
                for part, grids in parts.items():
                    for grid in GRIDS:
                        print(f"  {name}, {part}, {grid}: " + "; ".join(
                            f"F = {f}: {n['certified']} certified, {n['found']} found, {len(n['missed'])} missed, {len(n['only the grid'])} only the grid"
                            for f, n in grids[grid].items()))
    if not keys:
        text = json.dumps({"what": "floats on two grids of temperatures, not certified", "grids": GRIDS, "mechanisms": found}, indent=1, ensure_ascii=False)
        (RESULTS / "compare_grid.json").write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
