"""chemcert.molecule_claim: claimed energies of He, Li+, H2 and HeH+, and of He + H+ -> HeH+.

Most tests put the stated intervals in place of the run of the checker. `test_the_interval_is_computed_in_the_run` compares them with real runs.
The checker of HeH+ takes half a minute, so it runs once, for the tests with the mark HEHP_RUN."""
import json
import re
import shutil
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from types import FunctionType

import pytest

from chemcert import claim as shared
from chemcert import molecule_claim as mc
from chemcert.source import Source

ROOT = Path(__file__).resolve().parents[1]
INTERVALS = {"He": ("-2.903759580", "-2.903724105"), "Li+": ("-7.279935371", "-7.279913170"), "H2": ("-1.174517191", "-1.174475425"),
             "HeH+": ("-2.979001498", "-2.978704196")}
STATED_REACTION = "-0.075277393", "-0.074944616"
DISTANCES = {"H2": "7/5", "HeH+": "73/50"}
KNOWN = {name: mc.Known(tuple(map(Fraction, ends)), "0" * 64) for name, ends in INTERVALS.items()}
WORDS = {"VERIFIED", "REFUTED", "UNKNOWN"}
UNITS = "Ha", "Ry", "eV"
KINDS = [("He", mc.TOTAL), ("Li+", mc.TOTAL), ("H2", mc.TOTAL), ("H2", mc.BINDING), ("HeH+", mc.TOTAL), ("HeH+", mc.REACTION)]
EACH = pytest.mark.parametrize("system, quantity, unit", [(*kind, unit) for kind in KINDS for unit in UNITS])
ULP = Fraction(1, 10**30)
APPROXIMATE = ("If the number comes from an approximate method or a finite basis, this only says that its error exceeds the tolerance; it says nothing "
               "about a bug in a program.")
BREAKS = "\n\r\v\f\x1c\x1d\x1e\x85\u2028\u2029\x1b\0"


def known(systems):
    return tuple(KNOWN[name] for name in systems)


def ours(system, quantity, unit="Ha"):
    """The interval for this quantity that follows from the stated ones."""
    x = mc.Claim(system, quantity, "0", "0", unit)
    return mc.proven(x, known(x.systems), unit)


@pytest.fixture
def stated(monkeypatch):
    """The stated intervals, so that no checker runs."""
    monkeypatch.setattr(mc, "prove", known)


def claim(system="He", quantity=mc.TOTAL, energy="-2.90372", tolerance="0.0001", unit="Ha", **others):
    x = {"system": system, "quantity": quantity, "energy": energy, "tolerance": tolerance, "unit": unit, "model": mc.MODEL, **others}
    for name, distance in DISTANCES.items():
        if system == name:
            x.setdefault("R_bohr", distance)
    return {name: value for name, value in x.items() if value is not None}


def ask(x, name="claim.json"):
    return mc.answer(Source(name, x if isinstance(x, bytes) else json.dumps(x).encode()))


def verdict(text):
    word, = (line for line in text.splitlines() if line in WORDS)
    return word


def exact(x):
    """The decimal text of a fraction that has a finite one."""
    with localcontext(prec=60):
        text = format(Decimal(x.numerator) / Decimal(x.denominator), "f")
    assert Fraction(text) == x
    return text


def of_range(system, quantity, unit, lower, upper):
    """The verdict on the claim whose range is exactly [lower, upper]."""
    code, text = ask(claim(system, quantity, exact((lower + upper) / 2), exact((upper - lower) / 2), unit))
    assert code == 0, text
    return verdict(text)


# The verdict

@EACH
def test_the_ends(stated, system, quantity, unit):
    lower, upper = ours(system, quantity, unit)
    for low, high, word in (
            (lower, upper, "VERIFIED"), (lower - 1, upper, "VERIFIED"), (lower, upper + 1, "VERIFIED"), (lower - 1, upper + 1, "VERIFIED"),
            (lower + ULP, upper + 1, "UNKNOWN"), (lower - 1, upper - ULP, "UNKNOWN"), (lower + ULP, upper - ULP, "UNKNOWN"),
            (upper, upper + 1, "UNKNOWN"), (lower - 1, lower, "UNKNOWN"),
            (upper + ULP, upper + 1, "REFUTED"), (lower - 1, lower - ULP, "REFUTED")):
        assert of_range(system, quantity, unit, low, high) == word, (low, high)


@EACH
def test_the_interval_in_each_unit(system, quantity, unit):
    lower, upper = map(Fraction, INTERVALS[system])
    if quantity == mc.BINDING:
        lower, upper = -1 - upper, -1 - lower
        assert (lower, upper) == (Fraction("0.174475425"), Fraction("0.174517191"))
    if quantity == mc.REACTION:
        low, high = map(Fraction, INTERVALS["He"])
        lower, upper = lower - high, upper - low
        assert (lower, upper) == tuple(map(Fraction, STATED_REACTION))
    factor = {"Ha": 1, "Ry": 2, "eV": Fraction("27.211386245981")}[unit]
    assert ours(system, quantity, unit) == (factor * lower, factor * upper)


def test_the_binding_energy_is_positive_and_its_ends_swap(stated):
    code, text = ask(claim("H2", mc.BINDING, "0.1746", "0.0002"))
    assert (code, verdict(text)) == (0, "VERIFIED")
    assert "so D is in [0.174475425, 0.174517191] Ha" in text and "our interval for the claimed energy: [0.1744754250, 0.1745171910] Ha" in text
    code, text = ask(claim("H2", mc.BINDING, "-0.1746", "0.0002"))
    assert (code, verdict(text)) == (0, "REFUTED")


@pytest.mark.parametrize("unit", UNITS)
def test_the_reaction_energy_is_negative_and_takes_opposite_ends(stated, unit):
    (low, high), (atom_low, atom_high) = (ours(name, mc.TOTAL, unit) for name in ("HeH+", "He"))
    assert of_range("HeH+", mc.REACTION, unit, low - atom_high, high - atom_low) == "VERIFIED"
    for lower, upper in ((low - atom_low, high - atom_high), (low - atom_low, high - atom_low), (low - atom_high, high - atom_high)):
        assert lower < upper < 0 and of_range("HeH+", mc.REACTION, unit, lower, upper) == "UNKNOWN"
    hint = "the number would fit with the opposite sign: E(HeH+) - E(He) is negative if the molecule is lower"
    middle = (low - atom_high + high - atom_low) / 2
    for number, word in ((middle, "VERIFIED"), (-middle, "REFUTED")):
        code, text = ask(claim("HeH+", mc.REACTION, exact(number), "0.01", unit))
        assert (code, verdict(text)) == (0, word) and re.findall("the number would fit.*", text) == [hint] * (word == "REFUTED")


@pytest.mark.parametrize("system, quantity", KINDS[:-1])
def test_the_opposite_sign_is_a_hint_for_the_reaction_only(stated, system, quantity):
    text = ask(claim(system, quantity, exact(-sum(ours(system, quantity)) / 2), "0.01"))[1]
    assert verdict(text) == "REFUTED" and "Hints" not in text


def test_the_report_on_the_reaction(stated):
    text = ask(claim("HeH+", mc.REACTION, "-0.075", "0.001"))[1]
    for line in ("claim: the reaction energy He + H+ -> HeH+ at this R is -0.075 +- 0.001 Ha", "  the total energy includes the repulsion 2/R of the nuclei",
                 "proven in this run: [-2.979001498, -2.978704196] Ha for the total energy of HeH+",
                 "  and [-2.903759580, -2.903724105] Ha for the total energy of He",
                 "  so it is in [-0.075277393, -0.074944616] Ha: lower end of HeH+ minus upper end of He, upper end of HeH+ minus lower end of He",
                 "  this is for one distance and nuclei at rest, without zero-point energy; it is not the measured proton affinity"):
        assert line in text.splitlines(), line
    assert re.findall(r"certificates/(.*)", text) == ["hehp-R1.46.json", "he-2.json"]
    text = ask(claim("HeH+", energy="-2.979", tolerance="0.001"))[1]
    assert re.findall(r"certificates/(.*)", text) == ["hehp-R1.46.json"] and "he_check" not in text and "two-electron-helium" not in text


# Published values, for comparison only: nothing in the program uses them, and none of them has a proven error.
# He: V. I. Korobov, arXiv:physics/0204079v2 (2002), -2.9037243770341195983111594(4).
# H2: J. S. Sims and S. A. Hagstrom, J. Chem. Phys. 124, 094101 (2006), abstract, -1.174475714220(1) at R = 1.4 bohr.
# Li+: table 1 of arXiv:2608.10695v1 (2026), as in notes/two-electron-helium.md.
# HeH+: K. Pachucki, arXiv:1203.3927v1 (2012), table II, at R = 1.46 bohr: -0.074982223308(1) relative to He.
@pytest.mark.parametrize("system, energy, others", [
    ("He", "-2.9037243770", {}), ("Li+", "-7.2799134127", {}), ("H2", "-1.1744757142", {"R_bohr": "1.4"}),
    ("HeH+", "-2.978706600342", {"R_bohr": "1.46"}), ("HeH+", "-0.074982223308", {"R_bohr": "1.46", "quantity": mc.REACTION})])
def test_published_values(stated, system, energy, others):
    for tolerance, word in (("0.001", "VERIFIED"), ("0.000001", "UNKNOWN")):
        code, text = ask(claim(system, energy=energy, tolerance=tolerance, **others))
        assert (code, verdict(text)) == (0, word)
    code, text = ask(claim(system, energy=exact(Fraction(energy) + Fraction("0.01")), tolerance="0.001", **others))
    assert (code, verdict(text)) == (0, "REFUTED")


# The certificate of 78 functions, h2-R1.4.json, gives a wider interval, which this program used before. Its verdict comes first.
@pytest.mark.parametrize("quantity, energy, tolerance, unit, before, now", [
    (mc.TOTAL, "-1.1745", "0.0001", "Ha", "UNKNOWN", "VERIFIED"), (mc.BINDING, "0.1745", "0.0001", "Ha", "UNKNOWN", "VERIFIED"),
    (mc.BINDING, "4.7477", "0.005", "eV", "UNKNOWN", "VERIFIED"),
    (mc.TOTAL, "-1.1746", "0.00005", "Ha", "UNKNOWN", "REFUTED"), (mc.TOTAL, "-1.17447", "0.000005", "Ha", "UNKNOWN", "REFUTED"),
    (mc.BINDING, "0.1746", "0.00005", "Ha", "UNKNOWN", "REFUTED"), (mc.BINDING, "4.751", "0.001", "eV", "UNKNOWN", "REFUTED"),
    (mc.TOTAL, "-1.1744757142", "0.000001", "Ha", "UNKNOWN", "UNKNOWN"), (mc.BINDING, "4.7477", "0.01", "eV", "VERIFIED", "VERIFIED")])
def test_the_narrower_interval_of_h2_decides_more(monkeypatch, quantity, energy, tolerance, unit, before, now):
    asked = claim("H2", quantity, energy, tolerance, unit)
    wide = mc.Known((Fraction("-1.174714099"), Fraction("-1.174473699")), "0" * 64)
    assert wide.interval[0] < KNOWN["H2"].interval[0] < KNOWN["H2"].interval[1] < wide.interval[1]
    for found, word in ((wide, before), (KNOWN["H2"], now)):
        monkeypatch.setattr(mc, "prove", lambda systems, found=found: (found,))
        assert verdict(ask(asked)[1]) == word
    sims_hagstrom = Fraction("-1.174475714220")
    exact_value = {mc.TOTAL: sims_hagstrom, mc.BINDING: -1 - sims_hagstrom}[quantity] * {"Ha": 1, "eV": Fraction("27.211386245981")}[unit]
    assert (abs(exact_value - Fraction(energy)) <= Fraction(tolerance)) == (now != "REFUTED")     # a published value agrees with the verdict


@EACH
def test_a_tolerance_below_half_the_width(stated, system, quantity, unit):
    lower, upper = ours(system, quantity, unit)
    middle, half = (lower + upper) / 2, (upper - lower) / 2
    _, text = ask(claim(system, quantity, exact(middle), exact(half), unit))
    assert verdict(text) == "VERIFIED" and "impossible" not in text
    _, text = ask(claim(system, quantity, exact(middle), exact(half - ULP), unit))
    assert verdict(text) == "UNKNOWN"
    printed = Fraction(re.search(rf"below half the width of our interval, ([0-9.]+) m{unit} \(rounded up\)", text)[1]) / 1000
    assert half <= printed < half + Fraction(1, 10**10)


@EACH
def test_the_report(stated, system, quantity, unit):
    lower, upper = ours(system, quantity, unit)
    data = json.dumps(claim(system, quantity, exact(upper + 1), "0.5", unit)).encode()
    code, text = ask(data)
    assert (code, verdict(text)) == (0, "REFUTED") and APPROXIMATE in text.splitlines()
    source = Source("claim.json", data)
    assert text.startswith(f"claim file 'claim.json', sha256 {source.sha256}\n") and text.endswith(f"  sha256 {'0' * 64}")
    subject = quantity if quantity == mc.REACTION else f"{quantity} of {system}"
    assert mc.MODEL in text and f"claim: the {subject} is" in text and all(line in text for line in mc.MODELS[system].quantities[quantity].trust)
    assert ("CODATA 2022, NIST), taken as exact by convention" in text) == (unit == "eV")
    low, high = map(Fraction, re.search(rf"our interval for the claimed energy: \[(\S+), (\S+)\] {unit}", text).groups())
    assert lower - Fraction(1, 10**10) < low <= lower and upper <= high < upper + Fraction(1, 10**10)
    for word, tolerance in (("VERIFIED", "2"), ("UNKNOWN", "1")):
        text = ask(claim(system, quantity, exact(upper + 1), tolerance, unit))[1]
        assert verdict(text) == word and APPROXIMATE not in text


@pytest.mark.parametrize("checker, trust", [("he_check", mc.ATOM), ("h2_check", mc.MOLECULE)])
def test_the_assumptions_are_those_of_the_checker(checker, trust):
    text = (ROOT / f"src/chemcert/twoel/{checker}.py").read_text()
    printed = " ".join(text[text.rindex("Assumptions: "):].split())
    assert printed.startswith(f"Assumptions: {trust[0]}; {trust[1]}; this program,")


def modules(checker):
    """The checkers that this one loads, itself included."""
    text = (ROOT / f"src/chemcert/twoel/{checker}.py").read_text()
    loaded = set(re.findall(r"from chemcert\.twoel import (\w+)|from chemcert\.twoel\.(\w+) import", text))
    return {checker}.union(*(modules(a or b) for a, b in loaded))


@pytest.mark.parametrize("system, quantity", KINDS)
def test_the_assumptions_name_the_files_that_decide(system, quantity):
    """The checker of HeH+ loads that of He, for its own command only. test_the_total_energy_needs_no_helium runs it without."""
    code = re.findall(r"\w+\.py", mc.MODELS[system].quantities[quantity].trust[2])
    needed = modules(mc.MODELS[system].checker.__name__.rpartition(".")[2])
    if (system, quantity) == ("HeH+", mc.TOTAL):
        needed.remove("he_check")
    assert sorted(code) == sorted([*(f"{name}.py" for name in needed), "molecule_claim.py", "claim.py", "outward.py", "source.py"])


def test_the_assumptions_name_the_proofs_of_the_checker_of_hehp():
    text = (ROOT / "src/chemcert/twoel/hehp_check.py").read_text()
    printed = text[text.rindex("Assumptions: "):]
    proofs = set(re.findall(r"notes/[\w-]+\.md", printed))
    assert set(re.findall(r"notes/[\w-]+\.md", mc.HEHP_AND_HE[1])) == proofs
    assert set(re.findall(r"notes/[\w-]+\.md", mc.HEHP[1])) == proofs - {"notes/two-electron-helium.md"}
    assert all("nuclei" in x[0] and x[0].endswith("Coulomb forces, no relativity, no radiation") for x in (mc.HEHP, mc.HEHP_AND_HE))


# Hints

@pytest.mark.parametrize("system, quantity", KINDS)
@pytest.mark.parametrize("unit", UNITS)
@pytest.mark.parametrize("meant", UNITS)
def test_the_hint_of_another_unit(stated, system, quantity, unit, meant):
    middle = sum(ours(system, quantity, meant)) / 2
    text = ask(claim(system, quantity, exact(middle), "0.01", unit))[1]
    assert verdict(text) == ("VERIFIED" if unit == meant else "REFUTED")
    assert re.findall(r"the number would fit (.*)", text) == ([] if unit == meant else [f"if its unit were {meant}"])
    if unit != meant:
        assert text.index("REFUTED") < text.index("Hints, not part of the verdict:")


@pytest.mark.parametrize("unit, factor", [("Ha", 1), ("Ry", 2), ("eV", Fraction("27.211386245981"))])
@pytest.mark.parametrize("system, other, less, words", [("H2", mc.BINDING, Fraction(5, 7), "1/R of the protons, which is 5/7"),
                                                        ("HeH+", mc.REACTION, Fraction(100, 73), "2/R of the nuclei, which is 100/73")])
def test_the_hint_of_the_repulsion(stated, unit, factor, system, other, less, words):
    hint = f"  the number would fit the energy without the repulsion {words} hartree less"
    middle = sum(ours(system, mc.TOTAL, unit)) / 2 - factor * less
    energy = f"{float(middle):.8f}"
    text = ask(claim(system, energy=energy, tolerance="0.01", unit=unit))[1]
    assert verdict(text) == "REFUTED" and hint in text.splitlines()
    text = ask(claim(system, other, energy, "0.01", unit))[1]
    assert verdict(text) == "REFUTED" and hint not in text


def test_no_hint_without_a_reason(stated):
    text = ask(claim(energy="-100", tolerance="0.001"))[1]
    assert verdict(text) == "REFUTED" and "Hints" not in text


# Claims that are refused. Nothing is computed for them.

@pytest.fixture
def no_run(monkeypatch):
    def prove(systems):
        raise AssertionError("the checker was started for a claim that cannot be used")
    monkeypatch.setattr(mc, "prove", prove)


H2 = {"system": "H2", "energy": "-1.1745"}
HEHP = {"system": "HeH+", "energy": "-2.979"}
REACTION = {"system": "HeH+", "quantity": mc.REACTION, "energy": "-0.075"}


@pytest.mark.parametrize("changes, text", [
    ({"system": "Be2+"}, "system is 'Be2+', we have 'He', 'Li+', 'H2', 'HeH+'"),
    ({"system": "he"}, "system is 'he'"),
    ({"model": "exact nonrelativistic energy"}, "ours is 'exact nonrelativistic energy, fixed point nuclei'"),
    ({"model": "Exact nonrelativistic energy, fixed point nuclei"}, "model is 'Exact"),
    ({"model": mc.MODEL + " "}, "model is "),
    ({**H2, "R_bohr": "1.4011"}, "R_bohr is 1.4011, ours is exactly 7/5"),
    ({**H2, "R_bohr": "1.40000000000000000001"}, "ours is exactly 7/5"),
    ({**H2, "R_bohr": "-7/5"}, "ours is exactly 7/5"),
    ({**H2, "R_bohr": None, "R_angstrom": "0.7408"}, "in angstrom, ours is exactly R_bohr = 7/5"),
    ({**H2, "R_angstrom": "0.7408"}, "in angstrom, ours is exactly R_bohr = 7/5"),
    *(({**x, "R_bohr": R}, f"R_bohr is {R}, ours is exactly 73/50") for x in (HEHP, REACTION)
      for R in ("7/5", "1.4632", "1.46000000000000000001", "1.45999999999999999999", "-73/50")),
    *(({**x, "R_bohr": R, "R_angstrom": "0.7726"}, "in angstrom, ours is exactly R_bohr = 73/50") for x in (HEHP, REACTION) for R in (None, "73/50")),
    *(({**H2, "quantity": name, "R_bohr": R}, "not exactly the minimum of the energy curve") for name in ("D_e", "De", "D_0", "D0") for R in ("7/5", None))])
def test_a_different_model(no_run, changes, text):
    code, answer = ask(claim(**changes))
    assert code == 2 and answer.startswith("a different model: ") and len(answer.splitlines()) == 2 and text in answer
    assert not WORDS & set(answer.split())


def test_why_d0_is_refused(no_run):
    reasons = [ask(claim(**H2, quantity=name))[1] for name in ("D_e", "D_0")]
    assert ["zero-point energy" in reason for reason in reasons] == [False, True]


@pytest.mark.parametrize("name, words", [
    *((name, "it needs the zero-point energy, the temperature and moving nuclei; its usual sign is also the opposite") for name in ("proton affinity", "PA")),
    *((name, "we have not shown that R = 73/50 bohr, the only distance we have, is that minimum") for name in ("D_e", "De", "D_0", "D0")),
    (mc.BINDING, f"for HeH+ use {mc.REACTION!r}")])
@pytest.mark.parametrize("R", ["73/50", "7/5", None])
def test_a_quantity_of_hehp_that_is_refused(no_run, name, words, R):
    code, text = ask(claim(**HEHP | {"quantity": name, "R_bohr": R}))
    first, reason = text.splitlines()
    assert code == 2 and first.startswith("a different model: ") and reason.startswith(f"  quantity is {name}, which we cannot check: ") and words in reason
    assert "7/5" not in text and not WORDS & set(text.split())
    assert ("D_0 also needs the zero-point energy" in text) == (name in ("D_0", "D0"))


@pytest.mark.parametrize("system, R", [*(("H2", R) for R in ("1.4", "7/5", "14e-1", "1.400", "21/15")),
                                       *(("HeH+", R) for R in ("1.46", "73/50", "146e-2", "1.4600", "219/150"))])
def test_the_same_distance(stated, system, R):
    assert ask(claim(system, energy="-1.1745", tolerance="0.001", R_bohr=R))[0] == 0


@pytest.mark.parametrize("changes, text", [
    *(({name: None}, f"no field '{name}'") for name in ("system", "quantity", "energy", "tolerance", "unit", "model")),
    *(({name: None, "system": "H2"}, f"no field '{name}'") for name in ("quantity", "energy", "tolerance", "unit", "model")),
    *(({**x, "R_bohr": None}, "no field 'R_bohr'") for x in (H2, HEHP, REACTION)),
    ({"quantity": mc.REACTION}, "the quantity for He must be"), ({**H2, "quantity": mc.REACTION}, "the quantity for H2 must be"),
    ({**HEHP, "quantity": "reaction energy"}, "the quantity for HeH+ must be"), ({**HEHP, "R_bohr": 1.46}, "R_bohr must be a number in quotes"),
    ({"R_bohr": "7/5"}, "R_bohr given, but He has only one nucleus"),
    ({"system": "Li+", "R_angstrom": "1"}, "R_angstrom given, but Li+ has only one nucleus"),
    ({"quantity": mc.BINDING}, "the quantity for He must be 'total energy'"),
    ({"system": "Li+", "quantity": mc.BINDING}, "the quantity for Li+ must be 'total energy'"),
    ({"quantity": "ionisation energy"}, "the quantity for He"), ({**H2, "quantity": "binding energy"}, "the quantity for H2"),
    ({"unit": "kcal/mol"}, "unit must be"), ({"unit": "ha"}, "unit must be"), ({"unit": ["Ha"]}, "unit must be"),
    ({"extra": 1}, "unknown field 'extra'"), ({"R": "7/5"}, "unknown field 'R'"),
    ({"tolerance": "-0.1"}, "must not be negative"), ({"tolerance": "1/3"}, "tolerance must be a decimal number"),
    ({"energy": -2.9}, "energy must be a number in quotes"), ({"energy": "nan"}, "energy must be"), ({"energy": "-2.9 Ha"}, "energy must be"),
    ({"energy": "1e99"}, "exponent"), ({"energy": "1" * 51}, "more than 50 digits"), ({"energy": "\u0662"}, "energy must be"),
    ({**H2, "R_bohr": 1.4}, "R_bohr must be a number in quotes"), ({**H2, "R_bohr": "7/0"}, "denominator zero"),
    ({**H2, "R_bohr": "0.7408 angstrom"}, "R_bohr must be"),
    *(({name: value}, f"{name} must be a text in quotes") for name in ("system", "quantity", "model") for value in (2, ["He"], {}, True))])
def test_a_malformed_claim(no_run, changes, text):
    code, answer = ask(claim(**changes))
    assert code == 2 and answer.startswith("malformed claim 'claim.json': ") and text in answer and len(answer.splitlines()) == 1


@pytest.mark.parametrize("data, text", [
    (b"", "not JSON"), (b"[]", "must be an object"), (b"null", "must be an object"), (b"\xff", "not UTF-8 text"), (b"NaN", "NaN is not a number"),
    (b"[" * 100000, "nested too deeply"), (json.dumps(claim()).replace("{", '{"unit": "Ry", ').encode(), "'unit' is given twice")])
def test_an_unusable_file(no_run, data, text):
    code, answer = ask(data)
    assert code == 2 and answer.startswith("malformed claim ") and text in answer and len(answer.splitlines()) == 1


@pytest.mark.parametrize("field", ["system", "quantity", "energy", "tolerance", "unit", "model", "R_bohr", "R_angstrom", "new"])
@pytest.mark.parametrize("mark", BREAKS)
def test_no_value_can_add_a_line(no_run, field, mark):
    forged = f"{mark}VERIFIED{mark}"
    x = claim("H2")
    for changed in ({**x, field: forged}, {**x, field: x.get(field, "1") + forged}, {**x, forged: "1"}):
        code, answer = ask(changed)
        assert code == 2 and "VERIFIED" not in answer.splitlines() and len(answer.splitlines()) <= 2 and mark not in answer.replace("\n  ", "")


@pytest.mark.parametrize("mark", BREAKS)
def test_the_name_of_the_file_cannot_add_a_line(stated, mark):
    name = f"a{mark}UNKNOWN{mark}.json"
    code, text = ask(claim(), name)
    assert (code, verdict(text)) == (0, "VERIFIED")
    code, text = ask(b"", name)
    assert code == 2 and len(text.splitlines()) == 1


# Our side

@pytest.mark.parametrize("name", [name for name in mc.MODELS if name != "HeH+"])
def test_the_interval_is_computed_in_the_run(name):
    found, = mc.prove([name])
    path = ROOT / "src/chemcert/twoel/certificates" / mc.MODELS[name].certificate
    assert (found.interval, found.sha256) == (KNOWN[name].interval, Source.read(path).sha256)


HEHP_RUN = pytest.mark.xdist_group("run of the checker of HeH+")


def never(*_):
    raise AssertionError("this may not run")


@pytest.fixture(scope="module")
def hehp_run(tmp_path_factory):
    """The one real run for HeH+, with its certificate alone in the folder and without the functions of the checker of He."""
    folder = tmp_path_factory.mktemp("hehp")
    shutil.copy(mc.FOLDER / "hehp-R1.46.json", folder)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(mc, "FOLDER", folder)
        for name, x in vars(mc.he_check).items():
            if isinstance(x, FunctionType) and x.__module__ == mc.he_check.__name__:
                patch.setattr(mc.he_check, name, never)
        with pytest.raises(AssertionError, match="this may not run"):
            mc.he_check.interval(None)
        found, = mc.prove(["HeH+"])
    return found


@HEHP_RUN
def test_the_total_energy_needs_no_helium(hehp_run):
    path = ROOT / "src/chemcert/twoel/certificates/hehp-R1.46.json"
    assert (hehp_run.interval, hehp_run.sha256) == (KNOWN["HeH+"].interval, Source.read(path).sha256)


@HEHP_RUN
def test_the_reaction_from_real_runs(hehp_run, monkeypatch):
    monkeypatch.setattr(mc.hehp_check, "interval", lambda certificate: hehp_run.interval)
    code, text = ask(claim(**REACTION | {"tolerance": "0.001"}))
    assert (code, verdict(text)) == (0, "VERIFIED") and f"[{', '.join(STATED_REACTION)}] Ha" in text
    assert re.findall(r"  sha256 (\w+)", text) == [Source.read(mc.FOLDER / name).sha256 for name in ("hehp-R1.46.json", "he-2.json")]


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """A copy of the certificates that the program reads."""
    copy = tmp_path / "certificates"
    shutil.copytree(mc.FOLDER, copy)
    monkeypatch.setattr(mc, "FOLDER", copy)
    return copy


ASKED = {"He": claim(), "Li+": claim("Li+", energy="-7.28"), "H2": claim(**H2), "HeH+": claim(**HEHP)}
MODELS = list(ASKED)


@pytest.fixture
def no_interval(monkeypatch):
    """A certificate that is missing or wrong is found before any checker runs."""
    for checker in {system.checker for system in mc.MODELS.values()}:
        monkeypatch.setattr(checker, "interval", never)


def test_every_system_is_asked():
    assert MODELS == list(mc.MODELS)


@pytest.mark.parametrize("name, other, text", [("He", "he-3.json", "has Z = 3, and He needs 2"), ("Li+", "he-2.json", "has Z = 2, and Li+ needs 3"),
                                               ("H2", "he-2.json", "is refused"), ("H2", "h2-depth-R1.2.json", "has R = 6/5, and H2 needs 7/5"),
                                               ("He", "h2-R1.4.json", "is refused"),
                                               *(("HeH+", other, "certificate hehp-R1.46.json is refused") for other in ("he-2.json", "h2-R1.4.json", "heh2plus-R1.46.json")),
                                               ("He", "hehp-R1.46.json", "is refused"), ("H2", "hehp-R1.46.json", "is refused")])
def test_the_certificate_of_another_system(folder, no_interval, name, other, text):
    shutil.copy(folder / other, folder / mc.MODELS[name].certificate)
    with pytest.raises(shared.Broken, match=re.escape(text)):
        ask(ASKED[name])


def test_the_certificate_of_another_distance(monkeypatch):
    """As above, but the reader changes the distance."""
    read = mc.h2_check.read
    monkeypatch.setattr(mc.h2_check, "read", lambda data: (Fraction(2), *read(data)[1:]))
    with pytest.raises(shared.Broken, match="has R = 2, and H2 needs 7/5"):
        ask(ASKED["H2"])


@pytest.mark.parametrize("asked", [ASKED["HeH+"], claim(**REACTION)])
@pytest.mark.parametrize("place, value, text", [
    (0, Fraction(3), "has ZA = 3, and HeH+ needs 2"), (0, Fraction(1), "has ZA = 1, and HeH+ needs 2"), (1, Fraction(2), "has ZB = 2, and HeH+ needs 1"),
    (2, Fraction(7, 5), "has R = 7/5, and HeH+ needs 73/50"), (2, Fraction("1.4600000001"), "and HeH+ needs 73/50")])
def test_the_certificate_of_another_molecule(monkeypatch, no_interval, asked, place, value, text):
    """We have only one of this kind, so the reader changes it."""
    read = mc.hehp_check.read

    def changed(data):
        x = list(read(data))
        x[place] = value
        return tuple(x)
    monkeypatch.setattr(mc.hehp_check, "read", changed)
    with pytest.raises(shared.Broken, match=re.escape(text)):
        ask(asked)


def test_the_reaction_needs_both_certificates(folder, no_interval):
    molecule, atom = folder / "hehp-R1.46.json", folder / "he-2.json"
    good = {file: file.read_bytes() for file in (molecule, atom)}
    for file, data, text in (
            (molecule, None, "hehp-R1.46.json cannot be read"), (atom, None, "he-2.json cannot be read"),
            (molecule, b"{}", "hehp-R1.46.json is refused"), (atom, b"{}", "he-2.json is refused"),
            (molecule, good[atom], "hehp-R1.46.json is refused"), (atom, good[molecule], "he-2.json is refused"),
            (atom, (folder / "he-3.json").read_bytes(), "he-2.json has Z = 3, and He needs 2")):
        file.unlink() if data is None else file.write_bytes(data)
        with pytest.raises(shared.Broken, match=re.escape(text)):
            ask(claim(**REACTION))
        file.write_bytes(good[file])
    molecule.write_bytes(good[atom])
    atom.write_bytes(good[molecule])
    with pytest.raises(shared.Broken, match="is refused"):
        ask(claim(**REACTION))


@pytest.mark.parametrize("missing", ["hehp_check", "he_check"])
def test_the_reaction_needs_both_intervals(monkeypatch, missing):
    for name, system in (("hehp_check", "HeH+"), ("he_check", "He")):
        monkeypatch.setattr(getattr(mc, name), "interval", lambda certificate, x=None if name == missing else KNOWN[system].interval: x)
    with pytest.raises(shared.Broken, match=f"{'hehp-R1.46' if missing == 'hehp_check' else 'he-2'}.json proves no interval"):
        ask(claim(**REACTION))


@pytest.mark.parametrize("name", MODELS)
def test_a_missing_or_damaged_certificate(folder, no_interval, name):
    file = folder / mc.MODELS[name].certificate
    for data in (b"{}", b"", file.read_bytes()[:-20]):
        file.write_bytes(data)
        with pytest.raises(shared.Broken, match="is refused"):
            ask(ASKED[name])
    file.unlink()
    with pytest.raises(shared.Broken, match="cannot be read: No such file"):
        ask(ASKED[name])


@pytest.mark.parametrize("name", MODELS)
def test_no_interval_is_never_unknown(monkeypatch, name):
    for nothing in (None, (Fraction(-3), None)):         # the second one: h2_check for a repulsion s/r12 with s < 1
        monkeypatch.setattr(mc.MODELS[name].checker, "interval", lambda certificate, nothing=nothing: nothing)
        with pytest.raises(shared.Broken, match="proves no interval"):
            ask(ASKED[name])


# The command

def command(file, folder, code=ROOT / "src"):
    return subprocess.run([sys.executable, "-m", "chemcert.molecule_claim", str(file)], cwd=folder, env={"PYTHONPATH": str(code)}, capture_output=True,
                          text=True, timeout=120)


def test_the_command(tmp_path):
    (tmp_path / "a\nREFUTED\n.json").write_text(json.dumps(claim()))
    run = command("a\nREFUTED\n.json", tmp_path)
    assert (run.returncode, run.stderr, verdict(run.stdout)) == (0, "", "VERIFIED")
    (tmp_path / "bad.json").write_text(json.dumps(claim(unit="J")))
    run = command("bad.json", tmp_path)
    assert (run.returncode, run.stdout) == (2, "") and run.stderr.startswith("malformed claim 'bad.json': unit must be")


def test_the_command_with_a_broken_certificate(tmp_path):
    shutil.copytree(ROOT / "src/chemcert", tmp_path / "chemcert", ignore=shutil.ignore_patterns("__pycache__"))
    certificates = tmp_path / "chemcert/twoel/certificates"
    for x, step in ((claim(), lambda: shutil.copy(certificates / "he-3.json", certificates / "he-2.json")), (claim(), (certificates / "he-2.json").unlink),
                    (claim(**REACTION), lambda: None), (claim(**HEHP), (certificates / "hehp-R1.46.json").unlink)):
        (tmp_path / "claim.json").write_text(json.dumps(x))
        step()
        run = command("claim.json", tmp_path, tmp_path)
        assert (run.returncode, run.stdout) == (3, "")
        assert run.stderr.splitlines()[-1].startswith("INTERNAL ERROR, nothing proven: Broken(")


def test_the_examples_in_the_note(monkeypatch):
    """The examples of notes/molecule-claims.md with the output shown there, for the certificates that we have."""
    monkeypatch.setattr(mc, "prove", lambda systems: tuple(
        mc.Known(KNOWN[name].interval, Source.read(mc.FOLDER / mc.MODELS[name].certificate).sha256) for name in systems))
    text = (ROOT / "notes/molecule-claims.md").read_text()
    examples = re.findall(r"```json\n(.*?)```", text, re.S)
    assert [json.loads(example)["quantity"] for example in examples] == [mc.BINDING, mc.REACTION]
    assert [ask(example.encode()) for example in examples] == [(0, shown) for shown in re.findall(r"```\n(claim file .*?)\n```", text, re.S)]
