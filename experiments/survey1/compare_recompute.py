"""python experiments/survey1/compare_recompute.py            from the committed files alone
python experiments/survey1/compare_recompute.py --rerun    also runs the programs in recompute/ again; needs cache/

The rows of notes/author-table.md above 10 k_lim against the ratios that another model computed from the raw files without
seeing ours (recompute/README.md). Rows are joined by mechanism, line and direction, never by row number. The comparison is
in exact fractions of the printed decimals:

- at the T of the witness: the other value rounded down to the digits of the table is the printed bound;
- above 10 at 1000 K: the same answer;
- k/k_lim at 1000 K: the other value, give or take half a unit of its last digit, meets the stored pair of bounds. The printed
  cell is compared too, but only counted: a value can be right and round to the cell next to it.

Rows with transport entries that differ were not in that run. Two later ones have them (recompute2.csv, recompute3.csv), with the
smallest and the largest ratio over every choice of entries. They are compared with stored bounds, which are rounded outward: the other
value, give or take half a unit of its last digit, must meet the bound or lie at most one unit of the bound's last digit inside it.

- recompute2: the smallest ratio at 300 and 500 K with `low` of the certificate in results/creck.json. A direction that the file does not
  list was not refuted at F = 1; then the other smallest ratio must be at most 1.
- recompute3: both ends at 1000 K and at the T of the witness with those of the author table, and its 500 K numbers with recompute2.

It exits with 1 if one of these fails (the printed cell apart), or if --rerun gives another file."""
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import CACHE, MECHANISMS  # noqa: E402

from chemcert.outward import above, below  # noqa: E402

FOLDER = Path(__file__).resolve().parent / "recompute"
ROWS, RESULT, MANIFEST = FOLDER / "recompute_rows.csv", FOLDER / "recompute.csv", FOLDER / "recompute.csv.clean.json"
LATER_KEY = "creck"  # the mechanism of both later runs
LATER_RANGES = {300: "300-2500", 500: "500-2000"}  # K: the range whose lower end this T is
F, HOT = 10, 1000
CHECKS = {"witness": "at the T of the witness, rounded down, equal to the printed bound",
          "answer": "above 10 at 1000 K, the same answer",
          "pair": "at 1000 K, within its rounding, inside the stored bounds"}


def table(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def blind():
    """{(mechanism, line, f/r): the row that was given and the numbers that came back}."""
    key_of = {files[1]: key for key, files in MECHANISMS.items()}
    given, back = table(ROWS), {r["id"]: r for r in table(RESULT)}
    found = {(key_of[r["reactions"]], r["line"], r["f/r"]): {**r, **back[r["id"]]} for r in given}
    if not len(found) == len(given) == len(back):
        raise ValueError("a row is missing, or there twice")
    return found


def half_unit(text):
    """Half a unit in the last digit of a decimal number as printed."""
    return Fraction(10)**Decimal(text).as_tuple().exponent / 2


def judge(row, other):
    """One row of the table (author_table.build) against the numbers for it."""
    from author_table import answer  # noqa: PLC0415
    quantity = "kinf" if row["part"] == 2 else "falloff" if "gas" in row else "plog" if "P" in row else "k"
    pressure = row["P"] if quantity in ("falloff", "plog") else None
    same = (Fraction(other["T1"]) == Fraction(row["T"]) and Fraction(other["T2"]) == HOT and other["quantity"] == quantity
            and (Fraction(other["P atm"]) if other["P atm"] else None) == (pressure and Fraction(pressure)))
    if not same:
        raise ValueError(f"{other}: not the condition of the row in the table")
    first, hot = other["ratio_T1"], other["ratio_T2"]
    shown, (low, high) = answer(row["hot"]), row["hot"]
    value, half = Fraction(hot), half_unit(hot)
    cell = below(low, ".4g") if shown == "yes" else above(high, ".4g")
    return {"witness": below(first, ".4g") == below(row["value"], ".4g"),
            "answer": shown == ("yes" if value > F else "no"),
            "pair": value - half <= Fraction(high) and Fraction(low) <= value + half,
            "cell": (below if shown == "yes" else above)(hot, ".4g") == cell,
            "at 1000 K": f"{hot} against {low} to {high}, printed {'>=' if shown == 'yes' else '<='} {cell}",
            "at the witness": f"{first} against >= {below(row['value'], '.4g')}"}


def compare(rows, others):
    """{(mechanism, line, f/r): verdicts} for the rows above F k_lim, without those that have several transport entries. Both sides must
    have the same rows."""
    from author_table import lines_of, ways_of  # noqa: PLC0415
    mine = {(r["key"], lines_of(r), ways_of(r)): r for r in rows if r["above"] == F and "entries" not in r}
    if mine.keys() != others.keys():
        raise ValueError(f"only on one side: {sorted(mine.keys() ^ others.keys())}")
    return {key: judge(row, others[key]) for key, row in mine.items()}


def later(run):
    """{(line and direction, T): the numbers that came back} of recompute2 or recompute3."""
    given = {r["id"]: r for r in table(FOLDER / f"{run}_rows.csv")}
    found = {}
    for back in table(FOLDER / f"{run}.csv"):
        row, t = given[back["id"]], Fraction(back["T"])
        if row["reactions"] != MECHANISMS[LATER_KEY][1] or row["quantity"] != "k" or t not in (Fraction(row["T1"]), Fraction(row["T2"])):
            raise ValueError(f"{back}: not what was given")
        if found.setdefault((row["line"] + row["f/r"], t), back) is not back:
            raise ValueError(f"{back}: there twice")
    if len(found) != 2 * len(given):
        raise ValueError("a row is missing")
    return found


def meets(text, bound, upper=False):
    """Is the number `text`, within its rounding, one that is rounded outward to `bound`? Such a number is at most one unit of the last
    digit of the bound away, above a lower bound and below an upper one."""
    value, half, end, unit = Fraction(text), half_unit(text), Fraction(bound), 2 * half_unit(bound)
    first, last = (end - unit, end) if upper else (end, end + unit)
    return value - half <= last and first <= value + half


def compare_entries(collision, others):
    """{(direction, T): verdict} of recompute2 against the certified lower bounds. collision: that part of results/KEY.json."""
    found = {}
    for (name, t), other in others.items():
        part = collision[LATER_RANGES[int(t)]]["transport entries differ"]
        listed = {"+".join(item["channels"]): item for item in part["exceeding"]}
        if (refuted := part["verdicts"]["1"].get("REFUTED", 0)) != len(listed):
            raise ValueError(f"{refuted} refuted, {len(listed)} listed")
        value = other["ratio_min"]
        if name in listed:
            if Fraction(listed[name]["T"]) != t:
                raise ValueError(f"{name}: the witness is at {listed[name]['T']} K, not at {t}")
            low = listed[name]["low"]
            found[name, t] = {"listed": True, "agrees": meets(value, low), "values": f"{value} against >= {low}"}
        else:
            found[name, t] = {"listed": False, "agrees": Fraction(value) + half_unit(value) <= 1, "values": f"{value}; ours is not refuted at F = 1"}
    return found


def compare_ends(rows, others, earlier):
    """{what: (agrees, the numbers)} of recompute3 against the rows of the table with several transport entries, and against recompute2."""
    from author_table import answer, lines_of, ways_of  # noqa: PLC0415
    mine = {lines_of(r) + ways_of(r): r for r in rows if r["above"] == F and "entries" in r}
    if {r["key"] for r in mine.values()} != {LATER_KEY} or mine.keys() != {name for name, _ in others}:
        raise ValueError(f"not the same rows: {sorted(mine)} and {sorted({name for name, _ in others})}")
    found = {}
    for name, row in mine.items():
        witness, hot = Fraction(row["T"]), Fraction(HOT)
        for t, (low, high) in ((witness, row["at the witness"]), (hot, row["hot"])):
            other = others[name, t]
            found[f"{name} at {t} K, lower end"] = meets(other["ratio_min"], low), f"{other['ratio_min']} against >= {low}"
            found[f"{name} at {t} K, upper end"] = meets(other["ratio_max"], high, upper=True), f"{other['ratio_max']} against <= {high}"
        first, second = others[name, witness], earlier[name, witness]
        found[f"{name} at {witness} K, the bound of the certificate"] = (
            meets(first["ratio_min"], row["value"]), f"{first['ratio_min']} against >= {row['value']}")
        numbers = [x for x in first if re.match("k|ratio|entries", x)]
        found[f"{name} at {witness} K, all numbers of recompute2"] = all(first[x] == second[x] for x in numbers), "digit for digit"
        low, high = (Fraction(others[name, hot][x]) for x in ("ratio_min", "ratio_max"))
        theirs, ours = "yes" if low > F else "no" if high <= F else "not shown", answer(row["hot"])
        found[f"{name}, above {F} at {HOT} K for every entry"] = theirs == ours, f"{theirs} against {ours}"
    return found


def failing(found, check):
    return [key for key, verdict in found.items() if not verdict[check]]


def values(verdict, check):
    """The numbers behind one check, as text."""
    return verdict["at the witness" if check == "witness" else "at 1000 K"]


def rerun():
    """The text of recompute.csv that the committed programs make, in a new folder with the files of the first run."""
    with tempfile.TemporaryDirectory() as name:
        for entry in json.loads(MANIFEST.read_text(encoding="utf-8"))["files"]:
            file = Path(entry["path"]).name
            source = ROWS if file == ROWS.name else CACHE / file
            if hashlib.sha256(source.read_bytes()).hexdigest() != entry["sha256"]:
                raise SystemExit(f"{file}: not the file of the first run")
            shutil.copy(source, name)
        for program in ("compute.py", "manual_checks.py"):  # they read and write the current folder
            subprocess.run([sys.executable, "-B", str(FOLDER / program)], cwd=name, check=True, timeout=600)
        return (Path(name) / RESULT.name).read_bytes()


def main():
    import author_table  # noqa: PLC0415
    stored = json.loads(author_table.STORED.read_text(encoding="utf-8"))
    rows = author_table.build(stored, {})
    found = compare(rows, blind())
    bad = False
    for check, text in {**CHECKS, "cell": "at 1000 K, rounded like the printed cell, equal to it (counted only)"}.items():
        differ = failing(found, check)
        bad |= check in CHECKS and bool(differ)
        print(f"{len(found) - len(differ)} of {len(found)}: {text}")
        for key in differ:
            print(f"    differs: {key[0]} {key[1]}{key[2]}: {values(found[key], check)}")
    result = json.loads((author_table.RESULTS / f"{LATER_KEY}.json").read_text(encoding="utf-8"))
    print(f"{LATER_KEY}, transport entries that differ. recompute2, the smallest ratio over every choice of entries:")
    for (name, t), verdict in compare_entries(result["collision"], later("recompute2")).items():
        bad |= not verdict["agrees"]
        print(f"    {'agrees' if verdict['agrees'] else 'DIFFERS'}: {name} at {t} K: {verdict['values']}")
    print("recompute3, the row of the author table:")
    for what, (agrees, numbers) in compare_ends(rows, later("recompute3"), later("recompute2")).items():
        bad |= not agrees
        print(f"    {'agrees' if agrees else 'DIFFERS'}: {what}: {numbers}")
    if "--rerun" in sys.argv:
        same = rerun() == RESULT.read_bytes()
        bad |= not same
        print(f"rerun: {'the same file, byte for byte' if same else 'ANOTHER FILE'}")
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
