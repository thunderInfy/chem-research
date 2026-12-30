"""The faults of the detailed-balance checkers that a reading of 30 December 2026 found, each as a test that failed before
its repair.

The numbers of the findings are those of the reading (see notes/claims.md). The certificates are written by hand here,
without the search."""
import hashlib
import json
import subprocess
import sys
from fractions import Fraction

import pytest

from chemcert import balance_check, balance_count_check
from chemcert.balance_check import AT, CLAIMS, COMPATIBLE, EVERY, OWN, PRINTED, SOME
from test_thermo_reading import card

SAME = ("3.5", "0", "0", "0", "0", "0", "0")
WIDE = ("200.", "1000.", "3000.")
NAMES = {value: claim for claim, value in CLAIMS.items()}
COUNTS = {mode: claim for claim, mode in balance_count_check.COUNT_CLAIMS.items()}


def gas(name, temperatures=WIDE, composition="H   1", phase="G", coefficients=SAME):
    return card(name, temperatures, coefficients, coefficients, phase, composition)


def zero(name, temperatures=WIDE):
    """A species with g = 0 at every T, so that a sum of g is an exact zero, not a ball around it."""
    return gas(name, temperatures, coefficients=("0",) * 7)


class Files:
    def __init__(self, folder, reactions, *cards):
        self.mech, self.thermo, self.path = (folder / name for name in ("mech.inp", "thermo.dat", "certificates.json"))
        names = " ".join(record[:24].strip() for record in cards)
        self.mech.write_text(f"SPECIES {names} END\nREACTIONS\n{reactions.strip()}\nEND\n")
        self.thermo.write_text("\n".join(["THERMO", "  200.000  1000.000  3000.000", *cards, "END", ""]))

    def common(self):
        return {"reactions_sha256": hashlib.sha256(self.mech.read_bytes()).hexdigest(),
                "input_sha256": hashlib.sha256(self.thermo.read_bytes()).hexdigest()}

    def bound(self, kind, mode, verdict, lower, upper, witness, **fields):
        claim = NAMES[kind, mode]
        return {**self.common(), "claim": claim, "assumptions": balance_check.assumptions(claim, "cal/mol"),
                "factor": "1.5", "range": ["500", "1000"], "verdict": verdict, "lower": lower, "upper": upper,
                "witness": witness, **({"T": "500"} if kind in (AT, OWN) else {}), **fields}

    def count(self, mode, lower, upper, witness, **fields):
        return {**self.common(), "claim": COUNTS[mode], "assumptions": balance_count_check.count_assumptions(
            COUNTS[mode], "cal/mol"), "T": "500", "factor": "1.5", "lower": lower, "upper": upper, "witness": witness, **fields}

    def check(self, *certificates, module="balance_check"):
        self.path.write_text(json.dumps(certificates))
        return subprocess.run([sys.executable, "-m", f"chemcert.{module}", *map(str, (self.path, self.mech, self.thermo))],
                              capture_output=True, text=True)


def rejected(output, claim):
    return [line for line in output.splitlines() if line.startswith("REJECTED ") and claim in line
            and "no accepted certificate" not in line]


# --- 1: a zero printed without an exponent is an interval ---

HIDDEN = {
    "the REV of one line": ("""
X=Y .40 0E0 0E0
REV / 0 0E0 0E0 /
DUP
Y=>X .10 0E0 0E0
DUP
X+M=Y+M 1.00 0E0 0E0
REV / 1.00 0E0 0E0 /""", "3+6: X=Y", "8: X+M=Y+M"),
    "a line of its own": ("""
X=Y .40 0E0 0E0
REV / .10 0E0 0E0 /
DUP
Y=>X 0 0E0 0E0
DUP
X+M=Y+M 1.00 0E0 0E0
REV / 1.00 0E0 0E0 /""", "3+6: X=Y", "8: X+M=Y+M")}
OWN_ROWS = {COMPATIBLE: (["1.3249254147", "1.4500101756"], ["-0.0100000834", "0.0100000834"]),
            PRINTED: (["1.386294361", "1.386294362"], ["-0.0000000001", "0.0000000001"])}


def refutation(files, kind, mode, first, second):
    """kf/kr is 4 on the first entry and 1 on the second as printed. The two cannot be within 1.5 of one ln Kc."""
    cycle = {first: "1", second: "-1"}
    if kind == OWN:
        rows = dict(zip((first, second), OWN_ROWS[mode]))
        return files.bound(OWN, mode, "REFUTED", "0.6", "1.5", {"ln(kf/kr) - ln Kc": rows})
    witness = {AT: {"cycle": cycle}, EVERY: {"T": "500", "cycle": cycle},
               SOME: {"pieces": [{"to": "1000", "cycle": cycle}]}}[kind]
    return files.bound(kind, mode, "REFUTED", "0.6", None, witness)


@pytest.mark.parametrize("kind", [AT, EVERY, SOME, OWN])
@pytest.mark.parametrize("case", HIDDEN)
def test_1_a_hidden_rate_is_not_refuted(tmp_path, case, kind):
    """The printed 0 may stand for up to .5, for example for .30. Then both ratios are 1 and nothing is wrong."""
    text, first, second = HIDDEN[case]
    files = Files(tmp_path, text, gas("X"), gas("Y"))
    output = files.check(*(refutation(files, kind, mode, first, second) for mode in (PRINTED, COMPATIBLE))).stdout
    assert not rejected(output, NAMES[kind, PRINTED]), output
    assert rejected(output, NAMES[kind, COMPATIBLE]), output


@pytest.mark.parametrize("case", HIDDEN)
def test_1_a_hidden_rate_is_not_counted(tmp_path, case):
    text, first, second = HIDDEN[case]
    files = Files(tmp_path, text, gas("X"), gas("Y"))
    witness = {"cycles": [{"weight": "1", "cycle": {first: "1", second: "-1"}}], "left_out": [first], "g": ["0", "0"]}
    output = files.check(*(files.count(mode, 1, 1, witness) for mode in (PRINTED, COMPATIBLE)), module="balance_count_check").stdout
    assert not rejected(output, COUNTS[PRINTED]) and rejected(output, COUNTS[COMPATIBLE]), output


@pytest.mark.parametrize("printed_zero", ["0", "0.0", "0E0", "0.00E+00"])
def test_1_only_an_exact_zero_is_dropped(tmp_path, printed_zero):
    """A wide zero can be negative too, so with it as the only addition the lowest k is lower and the highest is higher."""
    text = f"X=Y 4.0E0 0E0 0E0\nREV / 1.0E0 0E0 0E0 /\nDUP\nY=>X {printed_zero} 0E0 0E0\nDUP"
    problem = Files(tmp_path, text, gas("X"), gas("Y"))
    problem = balance_check.load(problem.mech, problem.thermo)
    (entry,), ((low, high),), ((printed, _),) = problem.entries, problem.ends[COMPATIBLE], problem.ends[PRINTED]
    t = Fraction(500)
    ratio = [form.at(t) for form in (low, high)]
    assert float(printed.at(t).exp()) == pytest.approx(4)
    unit = {"0": .5, "0.0": .05}.get(printed_zero, 0)
    assert float(ratio[0].exp()) == pytest.approx(3.95 / (1.05 + unit))
    assert float(ratio[1].exp()) == pytest.approx(4.05 / (.95 - unit))


def test_1_nothing_follows_if_no_rate_is_certainly_positive(tmp_path):
    """The lowest k of the reverse direction is .4 - .5: the search says UNKNOWN for the compatible claims."""
    text = HIDDEN["the REV of one line"][0].replace(".10", ".40")
    files = Files(tmp_path, text, gas("X"), gas("Y"))
    result = subprocess.run([sys.executable, "-m", "chemcert.balance", str(files.mech), str(files.thermo), "--factor", "1.5",
                             "--range", "500", "1000", "--out", str(files.path)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    verdicts = {cert["claim"]: cert["verdict"] for cert in json.loads(files.path.read_text())}
    assert verdicts[NAMES[AT, COMPATIBLE]] == "UNKNOWN", verdicts


# --- 2: mixed settings ---

def test_2_mixed_settings_give_no_verdict(tmp_path):
    files = Files(tmp_path, "X=Y 2.0E0 0E0 0E0\nREV / 1.0E0 0E0 0E0 /", gas("X"), gas("Y"))
    witness = {"cycle": {}, "g": ["0.70", "0"]}
    good = files.bound(AT, PRINTED, "VERIFIED", "0", "0.71", witness, factor="3")
    alone = files.check(good).stdout
    assert not rejected(alone, NAMES[AT, PRINTED]) and "VERIFIED  " in alone, alone
    for change in ({"factor": "4"}, {"range": ["500", "1001"]}):
        result = files.check(good, {**good, **change, "T": "600"})
        assert result.returncode == 1
        assert result.stdout.count("REJECTED") == 1 and "several factors or ranges" in result.stdout
        assert "VERIFIED" not in result.stdout and "F = " not in result.stdout


def test_2_settings_are_compared_as_numbers(tmp_path):
    files = Files(tmp_path, "X=Y 2.0E0 0E0 0E0\nREV / 1.0E0 0E0 0E0 /", gas("X"), gas("Y"))
    good = files.bound(AT, PRINTED, "VERIFIED", "0", "0.71", {"cycle": {}, "g": ["0.70", "0"]}, factor="3")
    output = files.check(good, {**good, "T": "600", "factor": "3.0", "range": ["500.0", "1000"]}).stdout
    assert "several" not in output and "at 2 T: 500, 600 K" in output, output


# --- 3: the unit of a bare reference pressure ---

YAML = """{file}species:
{first}- name: Y
{species}  composition: {{H: 1}}
  thermo:
{thermo}    model: NASA7
    reference-pressure: {pressure}
    temperature-ranges: [200.0, 1000.0, 3000.0]
    data:
    - [3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
"""
PLACES = {"file": "units: {{pressure: {0}}}\n", "first": "- units: {{pressure: {0}}}\n",
          "species": "  units: {{pressure: {0}}}\n", "thermo": "    units: {{pressure: {0}}}\n"}


def read_yaml(tmp_path, pressure, **units):
    path = tmp_path / "thermo.yaml"
    path.write_text(YAML.format(pressure=pressure, **{place: units.get(place, "") for place in PLACES}))
    return path, subprocess.run([sys.executable, "-m", "chemcert", str(path), "--out", str(tmp_path / "out.json")],
                                capture_output=True, text=True)


@pytest.mark.parametrize("place", PLACES)
def test_3_a_bare_pressure_in_another_unit_is_refused(tmp_path, place):
    path, result = read_yaml(tmp_path, "101325", **{place: PLACES[place].format("atm")})
    line = next(i for i, text in enumerate(path.read_text().splitlines(), 1) if "reference-pressure" in text)
    assert result.returncode == 2 and f"line {line}" in result.stderr, (result.returncode, result.stderr)
    assert "reference-pressure" in result.stderr


@pytest.mark.parametrize("place", PLACES)
def test_3_cantera_applies_the_unit_there(tmp_path, place):
    """What the refusal rests on: Cantera itself reads the bare number in the unit of each of these places."""
    ct = pytest.importorskip("cantera")
    path, _ = read_yaml(tmp_path, "101325", **{place: PLACES[place].format("atm")})
    path.write_text("phases:\n- {name: gas, thermo: ideal-gas, elements: [H], species: [Y]}\n" + path.read_text())
    if place == "file":
        path.write_text(path.read_text().replace(PLACES["file"].format("atm"), "") + PLACES["file"].format("atm"))
    assert ct.Solution(str(path)).species("Y").thermo.reference_pressure == pytest.approx(101325 * 101325)


def test_3_pascal_is_still_read(tmp_path):
    for units in ({}, {"file": PLACES["file"].format("Pa")}, {"file": "units: {length: cm, quantity: mol}\n"}):
        assert read_yaml(tmp_path, "101325", **units)[1].returncode == 0
    assert read_yaml(tmp_path, "1 atm", file=PLACES["file"].format("bar"))[1].returncode == 0

