"""The certified upper bounds of notes/explicit-trial-state.md, section 10: do the committed certificate, the printed output, the table of the
orbits and the numbers of the note agree? It needs no vectors and no log and takes less than a second. It does not run the checker."""

import csv
import hashlib
import json
import math
import re
from fractions import Fraction as Fr
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / "experiments" / "explicit" / "runs"
NOTE = (ROOT / "notes" / "explicit-trial-state.md").read_text()

# folder: a^2 in bohr^2, density, certified lower end (from an earlier run), section of the note
CASES = {
    "fcc-14": (7.4**2, "experiments/rhfpsp/certificates/helium-40.json", "-1.40586310", "### 10.1"),
    "hcp-21-21-13": (27.38, "experiments/rhfhcp/rho.json", "-2.81189987", "### 10.2"),
}


class Run:
    def __init__(self, name):
        self.a2, self.rho, self.low, heading = CASES[name]
        self.folder = RUNS / name
        self.unit = 4 * math.pi**2 / self.a2  # Ry in one scaled unit
        self.output = (self.folder / "output.txt").read_text()
        self.provenance = (self.folder / "provenance.txt").read_text()
        self.certificate = json.loads((self.folder / "certificate.json").read_text())
        self.section = NOTE.split(heading)[1].split("\n### ")[0]
        with open(self.folder / "rows.csv", newline="") as file:
            self.rows = list(csv.DictReader(file))
        found = re.findall(r"^  (\S.*?)\s+([-+]\d\.\d+e[-+]\d+)(?: \(scaled\))?$", self.output, re.M)
        self.parts = {name: float(value) for name, value in found}
        self.high = Fr(re.findall(r"^  exactly: (-?\d+/\d+)$", self.output, re.M)[0])

    def mean(self, column):
        total = math.prod(self.certificate["grid"])
        key = next(k for k in self.rows[0] if k.startswith(column))
        return sum(int(r["size"]) * float(r[key]) for r in self.rows) / total, total


@pytest.fixture(params=CASES)
def run(request):
    return Run(request.param)


def test_certificate_and_density_are_those_of_the_run(run):
    assert f"certificate {hashlib.sha256((run.folder / 'certificate.json').read_bytes()).hexdigest()}\n" in run.provenance
    assert f"rho {hashlib.sha256((ROOT / run.rho).read_bytes()).hexdigest()}" in run.provenance


def test_no_orbit_came_from_a_log_and_the_readme_names_the_commit(run):
    n = len(run.rows)
    assert f"\norbits from an existing log, not computed again: 0; computed in this run: {n}\n" in run.output
    readme = (RUNS / "README.md").read_text()
    assert f"none: {n} of {n} computed in the run" in readme
    assert f"`{re.search(r'^commit ([0-9a-f]{40})$', run.provenance, re.M)[1]}`" in readme


def test_the_repaired_checker_is_named_by_its_hash():
    """The README and the note say which version gave the fcc bound a second time. After another change of check.py this fails: then name the version of
    that run as an older one, or run it again."""
    digest = hashlib.sha256((ROOT / "experiments" / "explicit" / "check.py").read_bytes()).hexdigest()
    assert f"`{digest}`" in (RUNS / "README.md").read_text() and f"`check.py` with sha256 `{digest}`" in NOTE


def test_one_row_for_each_orbit(run):
    orbits = run.certificate["orbits"]
    assert [(int(r["orbit"]), r["k_0 (steps of the grid)"], int(r["size"])) for r in run.rows] == [
        (i, " ".join(map(str, o["n"])), o["size"]) for i, o in enumerate(orbits)]
    assert sum(int(r["size"]) for r in run.rows) == run.mean("level")[1]
    assert f"{len(orbits)} of {len(orbits)} orbits" in run.output


def test_rows_give_the_printed_parts(run):
    # the table has 12 decimals (level) or 7 digits (the others) and is of one spin; the 2nd order cancels in the sum
    p = run.parts
    assert abs(2 * run.mean("level")[0] - p["levels"]) < 1e-11
    assert abs(2 * run.mean("2nd")[0] - p["second order"]) < 1e-9
    assert abs(2 * run.mean("4th")[0] / p["fourth order"] - 1) < 1e-6
    assert abs(run.mean("rest")[0] / p["2 c_w theta"] - 1) < 1e-6


def test_parts_add_up_to_the_end(run):
    p = run.parts
    energy = ("levels", "second order", "fourth order", "rounding of W", "- D(rho*, rho*)/2", "density", "tail of V")
    assert abs(sum(p[name] for name in energy) - float(run.high)) < 2e-10
    assert abs((p["|rho_2 - rho*|"] + p["2 c_w theta"]) ** 2 / 2 * run.unit / p["density"] - 1) < 1e-8


def test_note_has_the_interval_and_the_parts(run):
    up, low = Fr(math.ceil(run.high * 10**8), 10**8), Fr(run.low)
    assert low < run.high <= up
    assert f"E <= {float(up):.8f} Ry per cell" in run.output
    minus = run.section.replace("−", "-")
    assert f"{run.low}  ≤  E_inf  ≤  {float(up):.8f}  Ry per cell,   width {1e5 * float(up - low):.3f}e-5 Ry" in minus
    p, micro = run.parts, 1e6
    middle = p["levels"] + p["second order"] + p["- D(rho*, rho*)/2"]
    assert f"{middle:.8f}" in minus
    assert f"**{micro * (middle - float(low)):.1f}, {100 * (middle - float(low)) / float(run.high - low):.0f} %**" in run.section
    assert f"| 4th order | {micro * p['fourth order']:.3f} |" in run.section
    assert re.search(rf"^\| density.*\| {micro * p['density']:.3f} \|", run.section, re.M)
    assert f"| **sum** | **{micro * float(run.high - low):.1f}** |" in run.section


def test_note_compares_the_crystals_per_atom():
    """Section 10.4, from the exact upper ends, the kept lower ends and the difference of the ion-ion energies, which is a float."""
    fcc, hcp = Run("fcc-14"), Run("hcp-21-21-13")
    section = NOTE.split("### 10.4")[1].split("\n### ")[0].replace("−", "-")
    ends = {"fcc": (Fr(fcc.low), fcc.high), "hcp": (Fr(hcp.low) / 2, hcp.high / 2)}
    for name, (low, high) in ends.items():
        down, up = Fr(math.floor(low * 10**8), 10**8), Fr(math.ceil(high * 10**8), 10**8)
        assert f"| {name} | {float(down):.8f} | {float(up):.8f} |" in section
    ion = json.loads((ROOT / "experiments" / "fcchcp" / "results" / "ion.json").read_text())
    shift = ion["planes_difference_uRy"]  # micro-Ry per atom, hcp - fcc
    assert f"{shift:.3f}" in section
    least, most = (1e6 * float(x) for x in (ends["hcp"][0] - ends["fcc"][1], ends["hcp"][1] - ends["fcc"][0]))
    assert f"| electrons only | {least:+.1f} | {most:+.1f} |" in section
    assert f"| with the ion-ion energy | {least + shift:+.1f} | {most + shift:+.1f} |" in section
