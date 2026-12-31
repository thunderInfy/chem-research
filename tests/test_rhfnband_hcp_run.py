"""The certified energy of hcp helium (notes/nband-zone.md, section 11): do the committed table, the printed output and
the numbers in the note and the README agree? It needs no log and takes about a second. It does not run the checker."""

import csv
import hashlib
import json
import math
import re
import tomllib
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RUN = ROOT / "experiments" / "rhfnband" / "runs" / "hcp-21-21-13"
ONE_RUN = RUN.parent / "hcp-21-21-13-one-run"  # the same tasks again, all in one run, by the repaired checker
NOTE = (ROOT / "notes" / "nband-zone.md").read_text()
README = (ROOT / "README.md").read_text()
OUTPUT = (RUN / "output.txt").read_text()
CERT = json.loads((RUN / "hcp.json").read_text())
UNIT = 4 * math.pi**2 / 27.38  # Ry in one scaled unit, a^2 = 27.38 bohr^2
N, ATOMS = 2, 2

with open(RUN / "rows.csv", newline="") as file:
    ROWS = list(csv.DictReader(file))
K_ROWS = [row for row in ROWS if row["task"].startswith("k ")]


def column(row, name):
    return next(value for key, value in row.items() if key.split(" [")[0] == name)


def printed():
    return {name: float(value) for name, value in re.findall(r"^  (\S+)\s+([-+]\d\.\d+e[-+]\d+)  \(scaled\)$", OUTPUT, re.M)}


def ends():
    found = re.findall(r"exactly: \[(-?\d+/\d+), (-?\d+/\d+)\]", OUTPUT)
    assert len(found) == 1
    return tuple(Fr(x) for x in found[0])


def outward(low, high, digits=8):
    scale = 10**digits
    return Fr(math.floor(low * scale), scale), Fr(math.ceil(high * scale), scale)


def parts():
    """The four parts of the width of (Z27) in Ry."""
    p = printed()
    return (
        2 * (p["ubar"] - p["l"]) * UNIT,
        4 * p["A_f"] * UNIT,
        (p["error"] + p["alpha"] + 2 * p["B"]) ** 2 / 2 * UNIT,
        4 * N * p["tau"] * UNIT,
    )


def test_certificate_is_the_one_of_the_run():
    digest = hashlib.sha256((RUN / "hcp.json").read_bytes()).hexdigest()
    assert f"certificate {digest}" in (RUN / "provenance.txt").read_text() and f"certificate {digest}" in OUTPUT


def test_one_row_for_each_task():
    orbits = CERT["orbits"]
    assert [row["task"] for row in ROWS] == ["pair low", "pair high"] + [f"k {i}" for i in range(len(orbits))]
    assert len(ROWS) == 338
    assert sum(int(row["weight"]) for row in K_ROWS) == math.prod(CERT["grid"]["m"]) == 5733
    done = re.findall(r"^\['(k|pair)', '?(\w+)'?\]: proven, ([\d.]+) CPU s", OUTPUT, re.M)
    assert sorted((f"{kind} {name}", seconds) for kind, name, seconds in done) == sorted((row["task"], row["CPU s"]) for row in ROWS)
    assert abs(sum(float(row["CPU s"]) for row in ROWS) - 15724.055) < 1e-6


def test_rows_give_the_printed_means():
    # 12 decimals in Ry in the table, 11 significant digits in the output
    for name in ("l", "ubar"):
        mean = sum(int(row["weight"]) * float(column(row, name)) for row in K_ROWS) / 5733 / UNIT
        assert abs(mean - printed()[name]) < 1.1e-11
    gaps = {row["task"]: float(column(row, "ubar")) - float(column(row, "l")) for row in K_ROWS}
    assert min(gaps.values()) > 0
    assert max(gaps, key=gaps.get) == "k 318" and round(gaps["k 318"] * 1e7, 2) == 2.10


def test_decimals_are_the_exact_ends_rounded_outward():
    low, high = ends()
    down, up = outward(low, high)
    assert down <= low < high <= up
    texts = [f"{float(x):.8f}".replace("-", "−") for x in (down, up)]
    assert texts == ["−2.81189987", "−2.81131410"]
    assert re.search(rf"{texts[0]}  ≤  E  ≤  {texts[1]} Ry", NOTE)
    assert f"{texts[0]} ≤ E ≤ {texts[1]} Ry per cell of two atoms" in README
    assert f"{float(down):.8f} <= E <= {float(up):.8f} Ry per cell" in OUTPUT
    for end in ends():
        assert f"−{-end.numerator}/{end.denominator}" in NOTE


def test_parts_add_up_to_the_width():
    low, high = ends()
    width = float(high - low)
    # l and ubar are printed to 5e-12 scaled units, so 2(ubar - l) is known to 2 * 2 * 5e-12 * UNIT = 2.9e-11 Ry;
    # the rounding of the other printed numbers adds less than 1e-12
    assert abs(sum(parts()) - width) < 3e-11
    # the table of the note, in mRy
    cells = re.findall(r"^\| (?:2\(|4A_f|½\(|4Nτ|\*\*sum).*?\| \**([\d.]+)\** \|", NOTE.split("### 11.3")[1].split("### 11.4")[0], re.M)
    assert cells == [f"{1e3 * x:.4f}" for x in (*parts(), width)]
    assert abs(sum(map(float, cells[:4])) - float(cells[4])) < 1e-9
    assert (f"{1e3 * width / ATOMS:.3f}", f"{13605.693 * width / ATOMS:.1f}") == ("0.293", "4.0")
    assert "0.293 mRy = 4.0 meV per atom" in NOTE


def test_the_run_in_one_go_gives_the_same():
    """All 338 results computed in the run; the interval, the parts of the sum and every row of the table are those of the older run."""
    output, provenance = (ONE_RUN / "output.txt").read_text(), (ONE_RUN / "provenance.txt").read_text()
    assert "\nfrom an existing log, not computed again: 0 pairs, 0 k-points\ncomputed in this run: 2 pairs, 336 k-points\n" in output
    assert re.findall(r"^(?:PROVEN|  exactly).*$", output, re.M) == re.findall(r"^(?:PROVEN|  exactly).*$", OUTPUT, re.M)
    assert output.count("PROVEN") == 1 and "UNKNOWN: " not in output and "exit 0" in provenance
    parts_ = re.findall(r"^  (\S+)\s+([-+]\d\.\d+e[-+]\d+)  \(scaled, approximate, NOT a bound\)$", output, re.M)
    assert {name: float(value) for name, value in parts_} == printed() and len(parts_) == 9
    with open(ONE_RUN / "rows.csv", newline="") as file:
        rows = list(csv.DictReader(file))
    without_time = [[{k: v for k, v in row.items() if k != "CPU s"} for row in table] for table in (rows, ROWS)]
    assert without_time[0] == without_time[1] and len(rows) == 338
    done = re.findall(r"^\['(k|pair)', '?(\w+)'?\]: proven, ([\d.]+) CPU s", output, re.M)
    assert [(f"{kind} {name}", seconds) for kind, name, seconds in done] == [(row["task"], row["CPU s"]) for row in rows]
    for name in ("hcp.json", "rho.json"):
        path = RUN / name if name == "hcp.json" else ROOT / "experiments/rhfhcp" / name
        assert hashlib.sha256(path.read_bytes()).hexdigest() in provenance


def test_dftk_number_lies_inside():
    low, high = ends()
    summary = tomllib.loads((RUN.parents[1] / "dftk" / "results.toml").read_text())["summary"]
    dftk = Fr("-2.8118584")
    assert round(summary["energy"], 7) == float(dftk) and 3.5e-7 < summary["error_estimate"] < 4e-7
    assert low < dftk < high
    assert (round(float(1000 * (dftk - low)), 3), round(float(1000 * (high - dftk)), 3)) == (0.041, 0.544)
    assert "−2.8118584 Ry per cell" in NOTE and "0.041 mRy above the lower end and 0.544 mRy below" in NOTE
    assert "gives −2.8118584 Ry (estimated error 4e-7), inside the interval" in README
