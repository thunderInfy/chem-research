"""The blind energy of the argon model against our proved interval, by the rule fixed before the blind result was seen.

The rule (1 January 2027, 08:07 UTC): it agrees if its E with its own stated uncertainty overlaps our fine interval. An
uncertainty above 1e-6 Ry would make the comparison weak. Its levels belong to the self-consistent operator and ours to a
trial density, so they are no exact test; expected was a fifth level of at least our bound, about 0.642345 Ry.

Its numbers are read from reading.md, ours from the record of the fine run; neither is typed here. Its numbers are floats
with an empirical allowance, so agreement tests our reading of the model and the value, and proves nothing.

    uv run python experiments/argon_blind/compare.py [LOG]      LOG: output of rerun/rerun.py, compared with reading.md as well

Exit code 1 if E misses, if the comparison is weak, if the fifth level is below our bound, or if the rerun differs.
"""
import json
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORD = HERE.parent / "gaproute_bands/results/ar-fine-join.json"
WEAK = Fr("1e-6")
N = r"(-?\d+(?:\.\d+)?(?:e[-+]?\d+)?)"
SAME = Fr("2e-12")          # Ry: room for the rerun on top of half a unit of the last digit in the text


def only(pattern, text, flags=re.M):
    """The one match of the pattern; an error if there is none or more than one."""
    found = re.findall(pattern, text, flags)
    if len(found) != 1:
        raise ValueError(f"{len(found)} matches of {pattern!r}")
    return found[0]


def plain(text):
    return text.replace("−", "-").replace("**", "")


def blind(text):
    """Its table: E, the two levels, each with its allowance, and its one-sided results."""
    text = plain(text)
    rows = {"E": r"Minimum energy, Ry per primitive cell", "fourth": "Largest fourth level, Ry", "fifth": "Smallest fifth level, Ry"}
    out = {key: tuple(map(Fr, only(rf"^\|{label}\|{N}\|±{N} Ry\|", text))) for key, label in rows.items()}
    out["grid 16"] = tuple(map(Fr, only(rf"^\|Grid-16 infimum, Ry per cell\|\[{N}, {N}\]\|", text)))
    out["all k"] = tuple(map(Fr, only(rf"^\|Continuum one-sided results, Ry per cell\|\[{N}, {N}\]\|", text)))
    return out


def ours(record):
    """Our interval of E, and the bounds of the levels of the operator of our trial density, as fractions."""
    if not record["verdict"].startswith("PROVED"):
        raise ValueError("the record is not a proved one")
    gap = record["trial_gap"]["v"]
    return {"E": (Fr(record["lower"]), Fr(record["upper"])), "fourth": Fr(gap["lambda_4_at_most"]), "fifth": Fr(gap["lambda_5_at_least"])}


def misses(its, our):
    """What goes against the rule or against what was expected; empty if nothing does."""
    bad = []
    (value, room), (low, high) = its["E"], our["E"]
    if not room > 0:
        bad.append("E has no positive uncertainty")
    if value + room < low or value - room > high:
        bad.append(f"MISS: E = {float(value):.10f} +- {float(room):.1e} Ry does not overlap [{float(low):.14f}, {float(high):.14f}]")
    if room > WEAK:
        bad.append(f"WEAK: the uncertainty {float(room):.1e} Ry is above {float(WEAK):.0e}")
    if its["fifth"][0] + its["fifth"][1] < our["fifth"]:
        bad.append(f"the fifth level {float(its['fifth'][0])} is below {float(our['fifth'])}, which was not expected")
    return bad


def in_text(text):
    """Energies of reading.md that the rerun prints again: {what: the digits shown}."""
    text = plain(text)
    out = {f"grid 3, {c} Ry": only(rf"^\|{c}\|{N}\|$", text) for c in (25, 45, 80, 125, 180)}
    for n in (4, 6, 8, 10, 12, 14, 16):
        out[f"380 Ry, grid {n}"] = only(rf"^\|{n}\|\d+\|{N}\|[^|]*\|$", text)
    for c in (125, 180, 225, 280, 330, 380, 500):
        out[f"grid 10, {c} Ry"] = only(rf"^\|{c}\|{N}\|\d[^|]*\|$", text)
    out["final self-consistent"] = only(rf"^\|4\|5\.91e-12\|{N}\|", text)
    out["(b) wedge"] = only(rf"The 8-point wedge gave {N} Ry", text)
    out["(b) full"] = only(rf"including shared boundaries gave {N} Ry", text)
    for i, order in enumerate((4, 6, 8, 10)):
        out[f"(c) order {order}"] = only(rf"orders 4, 6, 8, 10 gave {N}, {N}, {N}, {N} Ry", text)[i]
    out["(c) route 1"], out["(c) route 2"] = only(rf"At order 10 the two values were {N} and {N} Ry", text)
    out["(d) direct"] = only(rf"\$Q\(r\)=7\.[\d]+\$ give {N} Ry", text)
    out["(d) bands"] = only(rf"Subtracting \$Q\(t\)\$ gave {N}\. Adding", text)
    return out


def in_log(log):
    """The same energies from the output of the programs."""
    def last(block):
        """Energy of the last iteration printed in a block."""
        return re.findall(rf"^ *\d+ +\S+ +(?:\d+ +)?\S+ +(?:\S+ +)?{N} +-\d\.\d{{10,}} ", block, re.M)[-1]

    steps = {int(k): body for k, body in re.findall(r"^== (\d+)\. (?!exit)[^\n]*\n(.*?)^== \1\. exit 0,", log, re.M | re.S)}
    out = {}
    for block in re.split(r"^params ", steps[1] + steps[2], flags=re.M)[1:]:
        out[f"grid 3, {block.split()[0]} Ry"] = last(block)
    for n, e in re.findall(rf"^(\d+) \d+ {N} \S+ \S+ \S+ \S+$", steps[9], re.M):
        out[f"380 Ry, grid {n}"] = e
    for c, e in re.findall(rf"^series (\d+) [^\n]*\n10 48 {N} ", steps[11], re.M):
        out[f"grid 10, {c} Ry"] = e
    out["grid 10, 500 Ry"] = re.findall(rf"^\d \d+ {N} ", steps[11].split("grow 500", 1)[1], re.M)[-1]
    out["final self-consistent"] = last(steps[10])
    out["(b) wedge"] = only(rf"^sym False 8 \d+ \S+ {N} ", steps[13])
    out["(b) full"] = only(rf"^sym True 89 \d+ \S+ {N} ", steps[13])
    simple = {int(n): (a, b) for n, a, b in re.findall(rf"^(\d+) {N} {N} ", steps[14], re.M)}
    out.update({f"(c) order {n}": a for n, (a, _) in simple.items()})
    out["(c) route 1"], out["(c) route 2"] = simple[10]
    out["(d) direct"], out["(d) bands"] = only(rf"^E0 V H S E B delta diff {N} {N} {N} {N} {N} {N} ", steps[9])[4:]
    return out


def rerun(log, text):
    """Per energy: text, log, difference, and whether it is within half a unit of the last digit shown plus SAME."""
    shown, again = in_text(text), in_log(log)
    if set(shown) != set(again):
        raise ValueError(f"not in both: {sorted(set(shown) ^ set(again))}")
    rows = []
    for what, digits in shown.items():
        off = abs(Fr(again[what]) - Fr(digits))
        rows.append((what, digits, again[what], off, off <= Fr(1, 2 * 10**len(digits.partition(".")[2])) + SAME))
    return rows


def main():
    text = (HERE / "reading.md").read_text()
    record = json.loads(RECORD.read_text())
    our, shown = ours(record), (record["lower_decimal"], record["upper_decimal"], record["trial_gap"]["v"]["lambda_4_decimal"])
    its = blind(text)
    (value, room), (low, high) = its["E"], our["E"]
    print(f"E, Ry per cell: blind {float(value):.9f} +- {float(room):.0e}; ours, proved, [{shown[0]}, {shown[1]}]")
    print(f"  blind value minus our lower end {float(value - low):+.2e}, minus our upper end {float(value - high):+.2e}")
    print("its one-sided results, floats, no certificates: " + "; ".join(f"{k} [{float(its[k][0])}, {float(its[k][1])}]" for k in ("grid 16", "all k")))
    print(f"fourth level, largest: blind {float(its['fourth'][0]):.8f} (self-consistent, search); ours <= {shown[2]} (trial operator)")
    print(f"fifth level, smallest: blind {float(its['fifth'][0]):.8f} (self-consistent, search); ours >= {float(our['fifth']):.6f} (trial operator)")
    bad = misses(its, our)
    if len(sys.argv) > 1:
        rows = rerun(Path(sys.argv[1]).read_text(), text)
        for what, digits, again, off, fine in rows:
            print(f"rerun, {what}: {again} (text {digits})" + ("" if fine else "  DIFFERS"))
        print(f"rerun: {sum(r[4] for r in rows)} of {len(rows)} energies as in the text; largest difference {float(max(r[3] for r in rows)):.1e} Ry, rounding of the text included")
        bad += [f"rerun differs: {r[0]}" for r in rows if not r[4]]
    print("\n".join(bad) or "AGREES by the rule: its E with its own uncertainty overlaps our interval")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
