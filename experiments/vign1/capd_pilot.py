"""Tables of the CAPD pilot on methane, from the logs of `run cross` (capd_run.cpp). Standard library only.

    python3 -I experiments/vign1/capd_pilot.py full LOG_OR_DIRECTORY...      every configuration, one line each
    python3 -I experiments/vign1/capd_pilot.py short LOG_OR_DIRECTORY...     runs of at least 60 CPU s one by one, shorter ones grouped

A log is named MODEL.START.LABEL.log and may start with a comment line. Two logs with the same name and
the same first step line are copies of one run; the one with more CPU time counts.
CPU s per time unit is the CPU time per step over the last step length; a time unit is 2^-20 s.
"""

import pathlib
import re
import sys

UNITS = {"ss": "maximum", "ss2": "maximum", "ss-native": "maximum, -march=native", "f10": "maximum/2^10", "r10": "maximum/2^10, T - T0"}
LONG = 60.0


def read(path):
    """One log as a dict, or None if it has no settings line."""
    text = path.read_text(errors="replace")
    settings = re.search(r"^tolerances (\S+) (\S+) order (\d+)(.*)$", text, re.M)
    if not settings:
        return None
    options = dict(word.split("=", 1) for word in settings[4].split() if "=" in word)
    model, start, label = path.name[:-4].split(".", 2)
    case, units = re.match(r"(gri30-c2|gri30)-(.*)$", model.removesuffix("-frame")).groups()
    row = {
        "name": path.name[:-4], "variables": 29 if case == "gri30-c2" else 48, "units": UNITS[units], "start": int(start.split("-")[-1]),
        "abs": float(settings[1]), "rel": float(settings[2]), "order": int(settings[3]),
        "other": " ".join(f"{k}={v}" for k, v in sorted(options.items()) if k in ("set", "terms", "factor", "smallest")),
        "steps": 0, "cpu": 0.0, "label": label, "key": (re.findall(r"^step .*$", text, re.M) or [""])[0]}
    lines = re.findall(r"^step (\d+) t (\S+) h (\S+) cpu (\S+) T (\S+) width (\S+) relative (\S+) (\S+)", text, re.M)
    if lines:
        steps, t, h, cpu, _, width, relative, species = lines[-1]
        row.update(steps=int(steps), t=float(t), h=float(h), first=float(lines[0][2]), cpu=float(cpu), width=float(width),
                   relative=float(relative), species=species)
    row["cpu"] += sum(float(x) for x in re.findall(r"^Poincare map cpu (\S+)", text, re.M))
    end = re.search(r"^(LIMIT|STOP width|STOP smallest|END|EXCEPTION|CROSSING)", text, re.M)
    row["end"] = {"LIMIT": "budget used", "STOP width": "T wider than 10 K", "STOP smallest": "smallest step", "END": "as asked",
                  "EXCEPTION": "exception", "CROSSING": "crossed"}[end[1]] if end else "stopped by us"
    return row


def rows_of(arguments):
    best = {}
    for argument in map(pathlib.Path, arguments):
        for path in sorted(argument.glob("*.log")) if argument.is_dir() else [argument]:
            row = read(path)
            if row and row["cpu"] >= best.get((row["name"], row["key"]), {"cpu": -1})["cpu"]:
                best[row["name"], row["key"]] = row
    return sorted(best.values(), key=lambda r: (-r["variables"], r["units"], r["start"], r["order"], r["abs"], r["name"]))


def number(x, digits=3):
    return f"{x:.{digits}g}"


def span(values, digits=2):
    low, high = number(min(values), digits), number(max(values), digits)
    return low if low == high else f"{low} to {high}"


def rate(row):
    return row["cpu"] / row["steps"] / row["h"]


def tolerances(row):
    text = number(row["abs"], 2) if row["abs"] == row["rel"] else f"{number(row['abs'], 2)}, rel {number(row['rel'], 2)}"
    return text + (", " + row["other"].replace("smallest=9.094947017729282e-13", "").strip() if row["other"].replace(
        "smallest=9.094947017729282e-13", "").strip() else "")


def one(row):
    head = f"| {row['variables']} | {row['units']} | {row['start']} % | {row['order']} | {tolerances(row)} |"
    if not row["steps"]:
        return head + " no step logged | | | | | | stopped by us |"
    return head + (f" {row['steps']} | {number(row['t'])} | {number(row['first'], 2)}, {number(row['h'], 2)} | {number(row['cpu'] / row['steps'], 2)}"
                   f" | {number(rate(row), 2)} | {number(row['width'], 2)} | {row['end']} |")


HEAD = ("| Variables | Unit of a species | Start | Order | Tolerance | Steps | Time units done | Step, first and last | CPU s per step | CPU s per time unit"
        " | Width of T, K | End |\n" + "|---" * 12 + "|")


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in ("full", "short"):
        sys.exit(__doc__)
    rows = rows_of(sys.argv[2:])
    print(HEAD)
    if sys.argv[1] == "full":
        print("\n".join(map(one, rows)))
    else:
        print("\n".join(one(r) for r in rows if r["cpu"] >= LONG))
        print("\n| Variables | Unit of a species | Start | Trials | Orders | Tolerances | Other settings | CPU s per step | CPU s per time unit | Cheapest per time unit |\n" + "|---" * 10 + "|")
        groups = {}
        for r in rows:
            if r["cpu"] < LONG and r["steps"]:
                groups.setdefault((r["variables"], r["units"], r["start"]), []).append(r)
        for (variables, units, start), group in groups.items():
            others = sorted({w for r in group for w in r["other"].split() if not w.startswith("smallest")})
            cheap = min(group, key=rate)
            print(f"| {variables} | {units} | {start} % | {len(group)} | {span([r['order'] for r in group])} | {span([r['abs'] for r in group])} | {', '.join(others)}"
                  f" | {span([r['cpu'] / r['steps'] for r in group])} | {span([rate(r) for r in group])} | order {cheap['order']}, {tolerances(cheap)}, width of T {number(cheap['width'], 2)} |")
    print(f"\n{len(rows)} configurations, {sum(r['cpu'] for r in rows) / 3600:.2f} CPU hours")


if __name__ == "__main__":
    main()
