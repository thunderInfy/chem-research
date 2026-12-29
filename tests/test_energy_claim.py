"""Claims about the energy of a crystal: right ones, wrong ones, malformed ones, and the decision itself."""
import copy
import json
import re
import tomllib
from fractions import Fraction as Fr
from functools import cache
from pathlib import Path

import pytest

from chemcert import energy_claim as ec
from chemcert import ewald
from chemcert.source import Source

ROOT = Path(__file__).resolve().parents[1]
WORDS = ("VERIFIED", "REFUTED", "UNKNOWN")
ENERGY = {"fcc": ("rhfpsp", "k8_E350"), "hcp": ("rhfnband", "summary")}
CONSTANTS = {"fcc": ("Ewald", "PspCorrection"), "hcp": ("Ewald_left_out", "PspCorrection_left_out")}
ATOMS = {"fcc": 1, "hcp": 2}
HARTREE_EV = Fr("27.211386245981")


@cache
def dftk(kind):
    """The electronic energy, Ewald and G -> 0 from DFTK, in Ry per cell."""
    folder, run = ENERGY[kind]
    results = tomllib.loads((ROOT / "experiments" / folder / "dftk" / "results.toml").read_text())
    return tuple(Fr(repr(x)) for x in (results[run]["energy"], *(results["model"][name] for name in CONSTANTS[kind])))


def decimal(x):
    return f"{float(x):.12f}"


def claim(kind, energy, tolerance="0.001", **changes):
    model = json.loads((ec.FOLDER / f"helium-{kind}.json").read_text())["model"]
    return {"energy": energy if isinstance(energy, str) else decimal(energy), "tolerance": tolerance, "unit": "Ry", "per": "primitive cell",
            "terms": {"ewald": "in", "psp_g0": "in"}, "model": model, "numerics": {"k_grid": [8, 8, 8], "cutoff_hartree": "350"}, **changes}


def ask(x):
    return ec.answer(Source("claim.json", (x if isinstance(x, str) else json.dumps(x)).encode()))


def verdict(x):
    code, text = ask(x)
    assert code == 0, text
    word, = [line for line in text.splitlines() if line in WORDS]
    return word


@pytest.fixture(scope="module", autouse=True)
def constants_once():
    """The constants of a crystal take half a second, and most claims here need the same ones."""
    patch = pytest.MonkeyPatch()
    real = ec.constants
    kept = {}

    def constants(crystal, potential):
        key = (crystal, json.dumps(potential))
        if key not in kept:
            kept[key] = real(crystal, potential)
        return kept[key]
    patch.setattr(ec, "constants", constants)
    yield
    patch.undo()


# Right and wrong claims

@pytest.mark.parametrize("kind", ATOMS)
def test_right_claims(kind):
    total = sum(dftk(kind))
    assert verdict(claim(kind, total)) == "VERIFIED"
    assert verdict(claim(kind, total / ATOMS[kind], per="atom")) == "VERIFIED"
    assert verdict(claim(kind, total / 2, unit="Ha")) == "VERIFIED"
    assert verdict(claim(kind, total / 2 * HARTREE_EV, "0.01", unit="eV")) == "VERIFIED"
    electronic, ewald_, rest = dftk(kind)
    for terms, energy in (({"ewald": "out", "psp_g0": "in"}, electronic + rest), ({"ewald": "in", "psp_g0": "out"}, electronic + ewald_),
                          ({"ewald": "out", "psp_g0": "out"}, electronic)):
        assert verdict(claim(kind, energy, terms=terms)) == "VERIFIED"


@pytest.mark.parametrize("kind", ATOMS)
def test_wrong_claims(kind):
    electronic, ewald_, rest = dftk(kind)
    total = electronic + ewald_ + rest
    wrong = {"if its unit were Ha": claim(kind, total / 2), "without the ion-ion (Ewald) energy": claim(kind, electronic + rest)}
    if kind == "hcp":
        wrong["if it were per atom"] = claim(kind, total / 2)
    for hint, x in wrong.items():
        code, text = ask(x)
        assert (code, verdict(x)) == (0, "REFUTED")
        assert "\nThe exact energy of the stated model is not within the tolerance of this number.\n" in text
        assert "It says nothing about a bug in a program, and a coarse k-grid can be the reason." in text
        assert f"  the number would fit {hint}\n" in text.split("Hints, not part of the verdict:\n")[1]


def test_all_hints_that_fit_are_shown():
    """Half of the energy per cell of hcp is both the number in Ha and the number per atom."""
    _, text = ask(claim("hcp", sum(dftk("hcp")) / 2))
    assert re.findall("would fit (.*)", text) == ["if its unit were Ha", "if it were per atom"]


def test_no_hint_when_none_fits():
    assert "Hints" not in ask(claim("hcp", "-1"))[1]
    assert "Hints" not in ask(claim("hcp", sum(dftk("hcp"))))[1]
    assert "Hints" not in ask(claim("hcp", sum(dftk("hcp")) / 2, "0.0001"))[1]  # the changed claim is UNKNOWN


@pytest.mark.parametrize("kind", ATOMS)
def test_a_forgotten_rest_is_not_detected(kind):
    """G -> 0 forgotten but listed as included: 0.137 mRy for fcc and 0.274 for hcp, less than our interval is wide."""
    electronic, ewald_, _ = dftk(kind)
    assert verdict(claim(kind, electronic + ewald_)) == "VERIFIED"
    assert verdict(claim(kind, electronic + ewald_, "0.0001")) == "UNKNOWN"
    low, high = known(kind).total(("ewald", "psp_g0"), "Ry", "primitive cell")
    below, above = electronic + ewald_ - low, high - electronic - ewald_
    assert (round(below * 10**6), round(above * 10**6)) == {"fcc": (178, 329), "hcp": (315, 271)}[kind]


# The decision

def known(kind):
    return ec.reference(*ec.load_record(kind))


@pytest.mark.parametrize("ours, claimed, word", [
    ((2, 3), (1, 4), "VERIFIED"), ((2, 3), (2, 3), "VERIFIED"), ((2, 3), (2, 4), "VERIFIED"), ((2, 3), (1, 3), "VERIFIED"),
    ((2, 3), (4, 5), "REFUTED"), ((2, 3), (0, 1), "REFUTED"), ((2, 3), (Fr(3) + Fr(1, 10**60), 5), "REFUTED"),
    ((2, 3), (0, Fr(2) - Fr(1, 10**60)), "REFUTED"),
    ((2, 3), (3, 4), "UNKNOWN"), ((2, 3), (1, 2), "UNKNOWN"), ((2, 3), (Fr(5, 2), Fr(5, 2)), "UNKNOWN"), ((2, 3), (1, Fr(5, 2)), "UNKNOWN"),
    ((2, 3), (Fr(2) + Fr(1, 10**60), 3), "UNKNOWN"), ((2, 3), (2, Fr(3) - Fr(1, 10**60)), "UNKNOWN"), ((2, 3), (3, 3), "UNKNOWN")])
def test_decide(ours, claimed, word):
    assert ec.decide(ours, claimed) == word


OUT = {"ewald": "out", "psp_g0": "out"}


def test_boundaries_of_a_whole_claim():
    """fcc, both constants out, so that both ends of the interval are decimals: [-1.4058631, -1.40535577]."""
    def at(energy, tolerance):
        return verdict(claim("fcc", energy, tolerance, terms=OUT))
    assert at("-1.405609435", "0.000253665") == "VERIFIED"  # the interval itself
    assert at("-1.405609435", "0.000253664") == "UNKNOWN"
    assert at("-1.40535577", "0") == "UNKNOWN" and at("-1.4058631", "0") == "UNKNOWN" and at("-1.4056", "0") == "UNKNOWN"
    assert at("-1.40435577", "0.001") == "UNKNOWN" and at("-1.4068631", "0.001") == "UNKNOWN"  # they touch
    assert at("-1.40435576", "0.001") == "REFUTED" and at("-1.4068632", "0.001") == "REFUTED"
    assert at("-1.40535576", "0") == "REFUTED"


def test_an_end_known_only_as_a_ball_is_unknown():
    """With G -> 0 in, a claimed range that ends inside the two balls may or may not equal the exact interval, so the answer is UNKNOWN."""
    ours = known("fcc")
    low, high = ours.total({"psp_g0"}, "Ry", "primitive cell")
    exact_low, exact_high = ours.interval
    small, large = ours.constants["psp_g0"]
    assert small < large and low == exact_low + small and high == exact_high + large
    middle = (exact_low + small + exact_low + large) / 2, (exact_high + small + exact_high + large) / 2
    assert ec.decide((low, high), middle) == "UNKNOWN"


def test_impossible_from_the_start():
    text = ask(claim("hcp", sum(dftk("hcp")), "0.0002"))[1]
    assert "VERIFIED was impossible from the start" in text and "0.2929 mRy per primitive cell" in text
    assert "0.1465 mRy per atom" in ask(claim("hcp", sum(dftk("hcp")) / 2, "0.0001", per="atom"))[1]
    assert "impossible" not in ask(claim("hcp", sum(dftk("hcp")), "0.0003"))[1]


@pytest.mark.parametrize("kind", ATOMS)
def test_constants_are_outward_and_belong_to_the_record(kind):
    ours, (_, ewald_, rest) = known(kind), dftk(kind)
    for name, value, digits in (("ewald", ewald_, Fr("1e-13")), ("psp_g0", rest, Fr("1e-17"))):
        low, high = ours.constants[name]
        assert low < high and value - digits < low and high < value + digits
    crystal = {"fcc": ewald.fcc("54.76"), "hcp": ewald.hcp("27.38", "8/3")}[kind]
    assert ours.crystal == crystal
    finer = ewald.ewald_energy(crystal, 2, "0.5", 8)
    with ewald.ctx.workprec(192):
        low, high = (2 * end for end in ewald.ends(finer))
    assert ours.constants["ewald"][0] <= high and low <= ours.constants["ewald"][1]


# The report

@pytest.mark.parametrize("kind", ATOMS)
def test_report(kind):
    text = ask(claim(kind, sum(dftk(kind))))[1]
    record = json.loads((ec.FOLDER / f"helium-{kind}.json").read_text())
    assert record["interval"]["printed"] in text
    for line in (*record["assumptions"], *record["recompute"]["commands"], record["certificate"]["sha256"]):
        assert line in text
    assert "The stored interval was NOT recomputed in this run" in text
    assert f"the energy refers to {ATOMS[kind]} atom" in text and "k-grid 8x8x8, cutoff 350 Ha" in text
    assert {"fcc": "(0, 0, 0)", "hcp": "(1/3, 2/3, 1/4), (-1/3, -2/3, -1/4)"}[kind] in text
    assert "eV" not in text and "27.211386245981 eV (CODATA 2022" in ask(claim(kind, "-1", unit="eV"))[1]
    assert "refers to 1 atom" in ask(claim(kind, "-1", per="atom"))[1]


def test_numerics_do_not_matter():
    x = claim("hcp", sum(dftk("hcp")))
    x["numerics"] = {"k_grid": None, "cutoff_hartree": None}
    assert verdict(x) == "VERIFIED" and "k-grid not given, cutoff not given" in ask(x)[1]


def test_printed_ranges_are_outward():
    text = ask(claim("hcp", sum(dftk("hcp"))))[1]
    low, high = re.search(r"for the claimed energy: \[(\S+), (\S+)\]", text).groups()
    ours = known("hcp").total(ec.TERMS, "Ry", "primitive cell")
    assert Fr(low) <= ours[0] and ours[1] <= Fr(high)


# Another model

def changed(x, path, value):
    x = copy.deepcopy(x)
    *way, last = path.split(".")
    place = x
    for name in way:
        place = place[name]
    place[last] = value
    return x


@pytest.mark.parametrize("path, value", [
    ("model.theory.method", "Kohn-Sham"), ("model.theory.exchange_correlation", "PBE"), ("model.theory.nuclei", "quantum"),
    ("model.theory.temperature_kelvin", "300"), ("model.theory.basis", "plane waves up to 350 Ha"), ("model.geometry.type", "bcc"),
    ("model.geometry.a_squared_bohr2", "27.380001"), ("model.geometry.c2_over_a2", "2.6666666667"), ("model.potential.form", "HGH"),
    ("model.potential.z", "1"), ("model.potential.r_loc_bohr", "0.21"), ("model.potential.c1_hartree", "-9.1120234001"),
    ("model.potential.c2_hartree", "-1.69836797"), ("model.potential.nonlocal", "s"), ("model.zone", "8x8x8"),
    ("model.theory.method", "VERIFIED\nVERIFIED")])
def test_different_model(path, value):
    code, text = ask(changed(claim("hcp", sum(dftk("hcp"))), path, value))
    assert code == 2 and text.startswith("a different model:") and f"  {path.removeprefix('model.')} is " in text
    assert not [line for line in text.splitlines() if line.strip() in WORDS]
    assert value == "VERIFIED\nVERIFIED" or not any(word in text for word in WORDS)
    assert len([line for line in text.splitlines() if " is '" in line]) == 1


def test_every_difference_is_named():
    x = changed(changed(claim("fcc", "-1"), "model.potential.z", "3"), "model.zone", "gamma")
    assert re.findall(r"^  (\S+) is ", ask(x)[1], re.M) == ["potential.z", "zone"]


def test_a_rounded_a():
    a = Fr("5.2326")  # sqrt(27.38) = 5.232590...
    square = str(float(a**2))
    text = ask(changed(claim("hcp", "-1"), "model.geometry.a_squared_bohr2", square))[1]
    assert "'27.38'" in text and "the square of a rounded a is another number" in text
    text = ask(changed(claim("fcc", "-1"), "model.geometry.a_squared_bohr2", "7.4"))[1]
    assert "'54.76'" in text and "this looks like a, and the field asks for a^2" in text


def test_equal_numbers_written_differently():
    x = claim("hcp", sum(dftk("hcp")))
    for path, value in (("model.geometry.a_squared_bohr2", "1369/50"), ("model.geometry.c2_over_a2", "16/6"), ("model.potential.r_loc_bohr", "2e-1"),
                        ("model.potential.z", "2.0"), ("model.potential.c1_hartree", "-9.1120234")):
        x = changed(x, path, value)
    assert verdict(x) == "VERIFIED"


# Malformed claims

GOOD = claim("hcp", "-7.7685")
PATHS = ("energy", "tolerance", "unit", "per", "terms", "model", "numerics", "terms.ewald", "terms.psp_g0", "model.theory", "model.geometry",
         "model.potential", "model.zone", "numerics.k_grid", "numerics.cutoff_hartree",
         *(f"model.{part}.{name}" for part in ("theory", "geometry", "potential") for name in GOOD["model"][part]))


def malformed(x):
    code, text = ask(x)
    assert code == 2 and text.startswith("malformed claim 'claim.json': ") and "\n" not in text and text.isprintable()
    assert not any(word in text for word in WORDS)
    return text


@pytest.mark.parametrize("path", PATHS)
def test_missing_unknown_and_duplicate_fields(path):
    *way, last = path.split(".")
    x = copy.deepcopy(GOOD)
    place = x
    for name in way:
        place = place[name]
    value = place.pop(last)
    malformed(x)
    place[last + "_"] = value
    malformed(x)
    place[last] = value
    assert "unknown field" in malformed(x)
    del place[last + "_"]
    place["@"] = 0
    text = json.dumps(x)
    assert text.count('"@": 0') == 1
    assert "given twice" in malformed(text.replace('"@": 0', f"{json.dumps(last)}: {json.dumps(value)}"))


@pytest.mark.parametrize("path", [p for p in PATHS if p != "numerics.k_grid"])
def test_a_number_where_a_text_belongs(path):
    for value in (1, -7.5, True, [], ["Ry"]):
        malformed(changed(GOOD, path, value))
    if path != "numerics.cutoff_hartree":
        malformed(changed(GOOD, path, None))


@pytest.mark.parametrize("path", [p for p in PATHS if p in ("energy", "tolerance", "numerics.cutoff_hartree") or p.split(".")[-1] in ec.NUMBERS])
def test_bad_numbers(path):
    for value in ("", " ", "nan", "NaN", "inf", "-Infinity", "1,5", "1_000", " 1", "1 ", "1\n", "0x10", "1.", ".5", "1e", "--1", "٣", "1/0", "1/2/3",
                  "1e51", "1e-51", "1e999999999", "1e" + "9" * 5000, "1" * 51, "0." + "1" * 50, "1" * 100000):
        malformed(changed(GOOD, path, value))


def test_limits_of_numbers():
    assert ec.number("1" * 50, "x") and ec.number("-1.5e50", "x") and ec.number("1e-50", "x") and ec.number("8/3", "x", ratio=True)
    assert "more than 50 digits" in malformed(changed(GOOD, "model.geometry.a_squared_bohr2", "1/" + "3" * 51))
    assert "exponent" in malformed(changed(GOOD, "energy", "1e999999999"))


@pytest.mark.parametrize("path, value, message", [
    ("tolerance", "-0.001", "negative"), ("energy", "8/3", "decimal"), ("tolerance", "1/1000", "decimal"),
    ("unit", "ry", "'Ry' or 'Ha' or 'eV'"), ("unit", "Hartree", "unit"), ("per", "cell", "'atom' or 'primitive cell'"), ("per", "unit cell", "per"),
    ("terms.ewald", "yes", "'in' or 'out'"), ("terms", ["ewald"], "object"), ("numerics", None, "object"),
    ("numerics.k_grid", [8, 8], "three"), ("numerics.k_grid", [8, 8, 0], "three"), ("numerics.k_grid", [8, 8, True], "three"),
    ("numerics.k_grid", [8, 8, 8.0], "three"), ("numerics.k_grid", ["8", "8", "8"], "three"), ("numerics.k_grid", "8x8x8", "three"),
    ("numerics.k_grid", [8, 8, 10**60], "digits"), ("numerics.cutoff_hartree", "0", "positive"), ("numerics.cutoff_hartree", "-1", "positive")])
def test_other_malformed_values(path, value, message):
    assert message in malformed(changed(GOOD, path, value))


@pytest.mark.parametrize("text", ["", "{", "[]", "null", "1", '"x"', "{} {}", "NaN", "Infinity", "[" * 100000, "\ufeff{}", '{"energy": 1e999}'])
def test_not_a_claim(text):
    malformed(text)


def test_nan_inside_and_c2_for_fcc():
    for word in ("NaN", "Infinity", "-Infinity"):
        assert "is not a number" in malformed(json.dumps(GOOD).replace('"-7.7685"', word))
    fcc = claim("fcc", "-1")
    fcc["model"]["geometry"]["c2_over_a2"] = "8/3"
    assert "unknown field" in malformed(fcc)
    code, text = ec.answer(Source("claim.json", b'{"energy": "\xff"}'))
    assert code == 2 and "not UTF-8" in text and "\n" not in text


# Our side broken

def test_missing_record(monkeypatch, tmp_path):
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    code, text = ask(GOOD)
    assert code == 1 and text == "broken on our side: our record helium-hcp.json cannot be read: No such file or directory"
    assert ask("{")[0] == 2


@pytest.mark.parametrize("path, value", [
    ("interval.lower", "-1"), ("interval.lower", "nan"), ("interval.unit", "Ha"), ("interval.per", "atom"), ("interval.omits", ["ewald"]),
    ("model.geometry.type", "fcc"), ("model.potential.z", 2), ("assumptions", []), ("recompute", {}), ("certificate", {"path": "x"}), ("extra", 1)])
def test_rejected_record(monkeypatch, tmp_path, path, value):
    record = json.loads((ec.FOLDER / "helium-hcp.json").read_text())
    (tmp_path / "helium-hcp.json").write_text(json.dumps(changed(record, path, value)))
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    code, text = ask(GOOD)
    assert code == 1 and text.startswith("broken on our side: our record helium-hcp.json is not usable: ") and "\n" not in text


def test_unreadable_records(monkeypatch, tmp_path):
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    path = tmp_path / "helium-hcp.json"
    for data in (b"", b"{", b"\xff", b"[" * 100000):
        path.write_bytes(data)
        assert ask(GOOD)[0] == 1
    path.unlink()
    path.mkdir()
    assert ask(GOOD)[0] == 1


def test_a_record_without_constants(monkeypatch, tmp_path):
    record = json.loads((ec.FOLDER / "helium-hcp.json").read_text())
    (tmp_path / "helium-hcp.json").write_text(json.dumps(changed(record, "model.geometry.a_squared_bohr2", "0")))
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    code, text = ask(changed(GOOD, "model.geometry.a_squared_bohr2", "0"))
    assert code == 1 and "cannot be computed" in text


# The README and the note

def test_readme_example():
    text = (ROOT / "README.md").read_text()
    example, = (block for block in re.findall(r"```json\n(.*?)```", text, re.S) if '"tolerance"' in block)
    assert verdict(example) == "VERIFIED"
