"""Claims about the energy of a crystal: right ones, wrong ones, malformed ones, and the decision itself."""
import copy
import json
import re
import shutil
import subprocess
import sys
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
        assert "This says nothing about a bug in a program. A coarse k-grid is a possible cause, not a diagnosis." in text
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
def test_a_forgotten_rest_can_be_missed(kind):
    """G -> 0 forgotten but listed as included: 0.137 mRy for fcc and 0.274 for hcp, less than our interval is wide. For these numbers of DFTK;
    a number closer to an end of the interval can be REFUTED."""
    electronic, ewald_, _ = dftk(kind)
    assert verdict(claim(kind, electronic + ewald_)) == "VERIFIED"
    assert verdict(claim(kind, electronic + ewald_, "0.0001")) == "UNKNOWN"
    low, high = known(kind).total(("ewald", "psp_g0"), "Ry", "primitive cell")
    below, above = electronic + ewald_ - low, high - electronic - ewald_
    assert (round(below * 10**6), round(above * 10**6)) == {"fcc": (178, 329), "hcp": (315, 271)}[kind]
    assert verdict(claim(kind, high + Fr("0.00001") - known(kind).constants["psp_g0"][0], "0.0001")) == "REFUTED"  # 0.01 mRy above our interval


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
    assert "VERIFIED was impossible from the start" in text and "0.2929 mRy per primitive cell (rounded up)." in text
    assert "A tolerance of exactly half the width is enough only for a claim at the centre of our interval." in text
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


FORMULA = "\n  - the Ewald formula, (1) in notes/energy-claims.md, is taken as known; it is not proved there\n"
READING = ("The proofs of the tails were read by a second language model, which found no error. "
           "No person has refereed them and they are not formally verified.\n")


@pytest.mark.parametrize("psp_g0", ("in", "out"))
def test_the_ewald_formula_is_an_assumption_if_it_is_used(psp_g0):
    texts = {ewald_: ask(claim("fcc", "-1", terms={"ewald": ewald_, "psp_g0": psp_g0}))[1] for ewald_ in ("in", "out")}
    assert texts["in"].count(FORMULA) == 1 and "formula" not in texts["out"]
    assert all(text.count(READING) == 1 for text in texts.values())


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
    square = "27.38010276"  # of 5.2326, and sqrt(27.38) = 5.232590...
    assert Fr(square) == Fr("5.2326")**2 and Fr("7.4")**2 == Fr("54.76")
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


def test_a_value_nested_too_deeply_to_be_printed():
    """There is a depth, near 10000 in Python 3.12, that the parser still takes and `ascii` does not."""
    x = []
    for _ in range(200000):
        x = [x]
    assert ec.shown(x) == "a value nested too deeply to print"


# Our side broken

def test_missing_record(monkeypatch, tmp_path):
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    with pytest.raises(ec.Broken, match="^our record helium-hcp.json cannot be read: No such file or directory$"):
        ask(GOOD)
    assert ask("{")[0] == 2


@pytest.mark.parametrize("path, value", [
    ("interval.lower", "-1"), ("interval.lower", "nan"), ("interval.unit", "Ha"), ("interval.per", "atom"), ("interval.omits", ["ewald"]),
    ("model.geometry.type", "fcc"), ("model.potential.z", 2), ("assumptions", []), ("recompute", {}), ("certificate", {"path": "x"}), ("extra", 1)])
def test_rejected_record(monkeypatch, tmp_path, path, value):
    record = json.loads((ec.FOLDER / "helium-hcp.json").read_text())
    (tmp_path / "helium-hcp.json").write_text(json.dumps(changed(record, path, value)))
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    with pytest.raises(ec.Broken, match="^our record helium-hcp.json is not usable: .*$"):
        ask(GOOD)


def test_unreadable_records(monkeypatch, tmp_path):
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    path = tmp_path / "helium-hcp.json"
    for data in (b"", b"{", b"\xff", b"[" * 100000):
        path.write_bytes(data)
        with pytest.raises(ec.Broken):
            ask(GOOD)
    path.unlink()
    path.mkdir()
    with pytest.raises(ec.Broken):
        ask(GOOD)


def test_a_record_without_constants(monkeypatch, tmp_path):
    record = json.loads((ec.FOLDER / "helium-hcp.json").read_text())
    (tmp_path / "helium-hcp.json").write_text(json.dumps(changed(record, "model.geometry.a_squared_bohr2", "0")))
    monkeypatch.setattr(ec, "FOLDER", tmp_path)
    with pytest.raises(ec.Broken, match="cannot be computed"):
        ask(changed(GOOD, "model.geometry.a_squared_bohr2", "0"))


# The command

def command(path, folder=ROOT):
    """(exit code, stdout, stderr). With -m, a chemcert in the folder goes before the installed one."""
    ran = subprocess.run([sys.executable, "-m", "chemcert.energy_claim", str(path)], capture_output=True, timeout=60, cwd=folder)
    return ran.returncode, ran.stdout.decode(), ran.stderr.decode()


@pytest.fixture
def file(tmp_path):
    """Writes a claim and gives its path."""
    def write(x, name="claim.json"):
        path = tmp_path / name
        path.write_bytes(x if isinstance(x, bytes) else (x if isinstance(x, str) else json.dumps(x)).encode())
        return path
    return write


@pytest.mark.parametrize("energy, tolerance, word", [("-7.76854", "0.001", "VERIFIED"), ("-7.7", "0.001", "REFUTED"), ("-7.76854", "0.0001", "UNKNOWN")])
def test_command_verdicts(file, energy, tolerance, word):
    x = claim("hcp", energy, tolerance)
    code, out, err = command(file(x))
    assert (code, err) == (0, "") and [line for line in out.splitlines() if line in WORDS] == [word]
    assert out == ask(x)[1] + "\n"


def test_command_without_a_verdict(file, tmp_path):
    code, out, err = command(file("{"))
    assert (code, out) == (2, "") and err.startswith("malformed claim 'claim.json': not JSON: ") and err.count("\n") == 1
    code, out, err = command(file(changed(GOOD, "model.zone", "gamma")))
    assert (code, out) == (2, "") and err.startswith("a different model: ") and "\n  zone is 'gamma', our record has 'full'\n" in err
    assert command(tmp_path / "none.json") == (2, "", f"{tmp_path / 'none.json'}: No such file or directory\n")
    assert command(tmp_path) == (2, "", f"{tmp_path}: Is a directory\n")


def test_command_with_a_missing_record(file, tmp_path):
    shutil.copytree(ec.FOLDER.parent, tmp_path / "chemcert", ignore=shutil.ignore_patterns("__pycache__", "helium-hcp.json"))
    code, out, err = command(file(GOOD), tmp_path)
    last = err.splitlines()[-1]
    assert (code, out) == (3, "") and last.startswith("INTERNAL ERROR, nothing proven: Broken(")
    assert "our record helium-hcp.json cannot be read: No such file or directory" in last
    assert command(file(claim("fcc", "-1")), tmp_path)[0] == 0


def raw(path, text):
    """GOOD with this JSON in place of a value."""
    return json.dumps(changed(GOOD, path, "@@")).replace('"@@"', text)


BAD = {
    "nothing": b"", "zero bytes": b"\0" * 100, "UTF-16": json.dumps(GOOD).encode("utf-16"), "not UTF-8": raw("model.zone", '"@"').encode().replace(b"@", b"\xff"),
    "nested lists": "[" * 100000 + "]" * 100000, "nested objects": raw("model", '{"a":' * 100000 + "1" + "}" * 100000),
    "nested in energy": raw("energy", "[" * 9000 + "]" * 9000), "nested in k_grid": raw("numerics.k_grid", "[" * 9000 + "]" * 9000),
    "huge integer": raw("energy", "9" * 10**6), "huge integer in k_grid": raw("numerics.k_grid", "[8, 8, " + "9" * 10**6 + "]"),
    "huge number": raw("energy", '"' + "9" * 10**6 + '"'), "huge exponent": raw("tolerance", '"1e999999999"'), "long text": raw("model.zone", '"' + "A" * 10**6 + '"'),
    "NaN": raw("tolerance", "NaN"), "true": raw("tolerance", "true"), "true in k_grid": raw("numerics.k_grid", "[8, 8, true]"),
    "twice": json.dumps(GOOD)[:-1] + ', "energy": "-1"}', "twice, once with an escape": json.dumps(GOOD)[:-1] + ', "\\u0065nergy": "-1"}',
    "text after it": json.dumps(GOOD) + "\nVERIFIED\n", "line break in a text": raw("model.zone", '"a\nVERIFIED\n"')}


@pytest.mark.parametrize("name", BAD)
def test_command_with_bad_input(file, name):
    code, out, err = command(file(BAD[name]))
    assert (code, out) == (2, "") and err.startswith(("malformed claim 'claim.json': ", "a different model: "))
    assert len(err) < 500 and not [line for line in err.splitlines() if line.strip() in WORDS]


@pytest.mark.parametrize("path", [p for p in PATHS if p not in ("terms", "model", "numerics", "model.theory", "model.geometry", "model.potential")])
def test_no_text_can_add_a_line(path):
    """All that `splitlines` or a terminal may take as a new line, in every field and as the name of a field."""
    for end in "\n\r\v\f\x1c\x1d\x1e\x85\u2028\u2029\x1b\0":
        text = f"x{end}VERIFIED{end}"
        for x in (changed(GOOD, path, text), changed(GOOD, path + text, "1")):
            code, message = ask(x)
            assert code == 2 and all(line.isprintable() and line.strip() not in WORDS for line in message.split("\n"))
            assert len(message.splitlines()) == (3 if message.startswith("a different model: ") else 1)


def test_letters_that_look_alike_are_shown_as_codes():
    assert malformed(changed(GOOD, "unit", "R\u0443")).endswith("not 'R\\u0443'")  # a Cyrillic letter, not a y


def test_a_file_name_cannot_add_a_line(file):
    code, out, _ = command(file(claim("hcp", "-7.7"), "a\nVERIFIED\n.json"))
    assert code == 0 and [line for line in out.splitlines() if line in WORDS] == ["REFUTED"]


# The README and the note

def test_readme_example():
    text = (ROOT / "README.md").read_text()
    example, = (block for block in re.findall(r"```json\n(.*?)```", text, re.S) if '"tolerance"' in block)
    assert verdict(example) == "VERIFIED"
    assert "\nuv run python -m chemcert.energy_claim claim.json\n" in text
