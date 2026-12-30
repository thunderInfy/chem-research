"""python experiments/survey1/compare_recompute.py            from the committed files alone
python experiments/survey1/compare_recompute.py --rerun    also runs the programs in recompute/ again; needs cache/

The rows of notes/author-table.md above 10 k_lim against the ratios that another model computed from the raw files without
seeing ours (recompute/README.md). Rows are joined by mechanism, line and direction, never by row number. The comparison is
in exact fractions of the printed decimals:

- at the T of the witness: the other value rounded down to the digits of the table is the printed bound;
- above 10 at 1000 K: the same answer;
- k/k_lim at 1000 K: the other value, give or take half a unit of its last digit, meets the stored pair of bounds. The printed
  cell is compared too, but only counted: a value can be right and round to the cell next to it.

It exits with 1 if one of the first three fails, or if --rerun gives another file."""
import csv
import hashlib
import json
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
    """{(mechanism, line, f/r): verdicts} for the rows above F k_lim. Both sides must have the same rows."""
    from author_table import lines_of, ways_of  # noqa: PLC0415
    mine = {(r["key"], lines_of(r), ways_of(r)): r for r in rows if r["above"] == F}
    if mine.keys() != others.keys():
        raise ValueError(f"only on one side: {sorted(mine.keys() ^ others.keys())}")
    return {key: judge(row, others[key]) for key, row in mine.items()}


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
    found = compare(author_table.build(stored, {}), blind())
    bad = False
    for check, text in {**CHECKS, "cell": "at 1000 K, rounded like the printed cell, equal to it (counted only)"}.items():
        differ = failing(found, check)
        bad |= check in CHECKS and bool(differ)
        print(f"{len(found) - len(differ)} of {len(found)}: {text}")
        for key in differ:
            print(f"    differs: {key[0]} {key[1]}{key[2]}: {values(found[key], check)}")
    if "--rerun" in sys.argv:
        same = rerun() == RESULT.read_bytes()
        bad |= not same
        print(f"rerun: {'the same file, byte for byte' if same else 'ANOTHER FILE'}")
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
