"""chemcert.molecule_claim: claimed energies of He, Li+ and H2.

Most tests put the stated intervals in place of the run of the checker. `test_the_interval_is_computed_in_the_run` compares them with real runs."""
import json
import re
import shutil
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import pytest

from chemcert import claim as shared
from chemcert import molecule_claim as mc
from chemcert.source import Source

ROOT = Path(__file__).resolve().parents[1]
INTERVALS = {"He": ("-2.903759580", "-2.903724105"), "Li+": ("-7.279935371", "-7.279913170"), "H2": ("-1.174714099", "-1.174473699")}
KNOWN = {name: mc.Known(tuple(map(Fraction, ends)), "0" * 64) for name, ends in INTERVALS.items()}
WORDS = {"VERIFIED", "REFUTED", "UNKNOWN"}
UNITS = "Ha", "Ry", "eV"
KINDS = [("He", mc.TOTAL), ("Li+", mc.TOTAL), ("H2", mc.TOTAL), ("H2", mc.BINDING)]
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
    if system == "H2":
        x.setdefault("R_bohr", "7/5")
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
        assert (lower, upper) == (Fraction("0.174473699"), Fraction("0.174714099"))
    factor = {"Ha": 1, "Ry": 2, "eV": Fraction("27.211386245981")}[unit]
    assert ours(system, quantity, unit) == (factor * lower, factor * upper)


def test_the_binding_energy_is_positive_and_its_ends_swap(stated):
    code, text = ask(claim("H2", mc.BINDING, "0.1746", "0.0002"))
    assert (code, verdict(text)) == (0, "VERIFIED")
    assert "so D is in [0.174473699, 0.174714099] Ha" in text and "our interval for the claimed energy: [0.1744736990, 0.1747140990] Ha" in text
    code, text = ask(claim("H2", mc.BINDING, "-0.1746", "0.0002"))
    assert (code, verdict(text)) == (0, "REFUTED")


# Published values, for comparison only: nothing in the program uses them, and none of them has a proven error.
# He: V. I. Korobov, arXiv:physics/0204079v2 (2002), -2.9037243770341195983111594(4).
# H2: J. S. Sims and S. A. Hagstrom, J. Chem. Phys. 124, 094101 (2006), abstract, -1.174475714220(1) at R = 1.4 bohr.
# Li+: table 1 of arXiv:2608.10695v1 (2026), as in notes/two-electron-helium.md.
@pytest.mark.parametrize("system, energy, others", [("He", "-2.9037243770", {}), ("Li+", "-7.2799134127", {}), ("H2", "-1.1744757142", {"R_bohr": "1.4"})])
def test_published_values(stated, system, energy, others):
    for tolerance, word in (("0.001", "VERIFIED"), ("0.000001", "UNKNOWN")):
        code, text = ask(claim(system, energy=energy, tolerance=tolerance, **others))
        assert (code, verdict(text)) == (0, word)
    code, text = ask(claim(system, energy=exact(Fraction(energy) + Fraction("0.01")), tolerance="0.001", **others))
    assert (code, verdict(text)) == (0, "REFUTED")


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
    assert mc.MODEL in text and f"the {quantity} of {system} is" in text and all(line in text for line in mc.MODELS[system].quantities[quantity].trust)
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


@pytest.mark.parametrize("unit, less", [("Ha", Fraction(5, 7)), ("Ry", Fraction(10, 7)), ("eV", Fraction(5, 7) * Fraction("27.211386245981"))])
def test_the_hint_of_the_repulsion(stated, unit, less):
    hint = "  the number would fit the energy without the repulsion 1/R of the protons, which is 5/7 hartree less"
    middle = sum(ours("H2", mc.TOTAL, unit)) / 2 - less
    energy = f"{float(middle):.8f}"
    text = ask(claim("H2", energy=energy, tolerance="0.01", unit=unit))[1]
    assert verdict(text) == "REFUTED" and hint in text.splitlines()
    text = ask(claim("H2", mc.BINDING, energy, "0.01", unit))[1]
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


@pytest.mark.parametrize("changes, text", [
    ({"system": "Be2+"}, "system is 'Be2+', we have 'He', 'Li+', 'H2'"),
    ({"system": "he"}, "system is 'he'"),
    ({"model": "exact nonrelativistic energy"}, "ours is 'exact nonrelativistic energy, fixed point nuclei'"),
    ({"model": "Exact nonrelativistic energy, fixed point nuclei"}, "model is 'Exact"),
    ({"model": mc.MODEL + " "}, "model is "),
    ({**H2, "R_bohr": "1.4011"}, "R_bohr is 1.4011, ours is exactly 7/5"),
    ({**H2, "R_bohr": "1.40000000000000000001"}, "ours is exactly 7/5"),
    ({**H2, "R_bohr": "-7/5"}, "ours is exactly 7/5"),
    ({**H2, "R_bohr": None, "R_angstrom": "0.7408"}, "in angstrom, ours is exactly R_bohr = 7/5"),
    ({**H2, "R_angstrom": "0.7408"}, "in angstrom, ours is exactly R_bohr = 7/5"),
    *(({**H2, "quantity": name, "R_bohr": R}, "not exactly the minimum of the energy curve") for name in ("D_e", "De", "D_0", "D0") for R in ("7/5", None))])
def test_a_different_model(no_run, changes, text):
    code, answer = ask(claim(**changes))
    assert code == 2 and answer.startswith("a different model: ") and len(answer.splitlines()) == 2 and text in answer
    assert not WORDS & set(answer.split())


def test_why_d0_is_refused(no_run):
    reasons = [ask(claim(**H2, quantity=name))[1] for name in ("D_e", "D_0")]
    assert ["zero-point energy" in reason for reason in reasons] == [False, True]


@pytest.mark.parametrize("R", ["1.4", "7/5", "14e-1", "1.400", "21/15"])
def test_the_same_distance(stated, R):
    assert ask(claim("H2", energy="-1.1745", tolerance="0.001", R_bohr=R))[0] == 0


@pytest.mark.parametrize("changes, text", [
    *(({name: None}, f"no field '{name}'") for name in ("system", "quantity", "energy", "tolerance", "unit", "model")),
    *(({name: None, "system": "H2"}, f"no field '{name}'") for name in ("quantity", "energy", "tolerance", "unit", "model")),
    ({**H2, "R_bohr": None}, "no field 'R_bohr'"),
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

@pytest.mark.parametrize("name", MODELS := list(mc.MODELS))
def test_the_interval_is_computed_in_the_run(name):
    found, = mc.prove([name])
    path = ROOT / "src/chemcert/twoel/certificates" / mc.MODELS[name].certificate
    assert (found.interval, found.sha256) == (KNOWN[name].interval, Source.read(path).sha256)


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """A copy of the certificates that the program reads."""
    copy = tmp_path / "certificates"
    shutil.copytree(mc.FOLDER, copy)
    monkeypatch.setattr(mc, "FOLDER", copy)
    return copy


ASKED = {"He": claim(), "Li+": claim("Li+", energy="-7.28"), "H2": claim(**H2)}


@pytest.mark.parametrize("name, other, text", [("He", "he-3.json", "has Z = 3, and He needs 2"), ("Li+", "he-2.json", "has Z = 2, and Li+ needs 3"),
                                               ("H2", "he-2.json", "is refused"), ("He", "h2-R1.4.json", "is refused")])
def test_the_certificate_of_another_system(folder, name, other, text):
    shutil.copy(folder / other, folder / mc.MODELS[name].certificate)
    with pytest.raises(shared.Broken, match=re.escape(text)):
        ask(ASKED[name])


def test_the_certificate_of_another_distance(monkeypatch):
    """We have no H2 certificate for another R, so the reader changes it."""
    read = mc.h2_check.read
    monkeypatch.setattr(mc.h2_check, "read", lambda data: (Fraction(2), *read(data)[1:]))
    with pytest.raises(shared.Broken, match="has R = 2, and H2 needs 7/5"):
        ask(ASKED["H2"])


@pytest.mark.parametrize("name", MODELS)
def test_a_missing_or_damaged_certificate(folder, name):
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
    monkeypatch.setattr(mc.MODELS[name].checker, "interval", lambda certificate: None)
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
    (tmp_path / "claim.json").write_text(json.dumps(claim()))
    for step in (lambda: shutil.copy(certificates / "he-3.json", certificates / "he-2.json"), (certificates / "he-2.json").unlink):
        step()
        run = command("claim.json", tmp_path, tmp_path)
        assert (run.returncode, run.stdout) == (3, "")
        assert run.stderr.splitlines()[-1].startswith("INTERNAL ERROR, nothing proven: Broken(")


def test_the_example_in_the_note(stated):
    """The example of notes/molecule-claims.md with the output shown there. Only the sha256 of the certificate is not compared."""
    text = (ROOT / "notes/molecule-claims.md").read_text()
    example, = re.findall(r"```json\n(.*?)```", text, re.S)
    shown, = re.findall(r"```\n(claim file .*?)\n```", text, re.S)
    code, answer = ask(example.encode())
    assert code == 0 and answer.splitlines()[:-1] == shown.splitlines()[:-1]
