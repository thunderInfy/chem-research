"""Verdicts on the made-up species in data/synthetic.inp (expected values are worked out there), and tampering."""
import copy
import dataclasses
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest

from flint import ctx

from chemcert import check, search
from chemcert.reader import parse_number, read_reactions, read_thermo
from made_up import NOT_CERTIFICATES, get_at, misspelt, set_at

FILE = Path(__file__).parent / "data" / "synthetic.inp"


@pytest.fixture(autouse=True)
def the_bits_of_the_command():
    """check.py sets 256 bits only when it is imported, and refuses good certificates at 53: notes/caller-precision.md, defect 1."""
    ctx.prec = 256


def run(module, *args):
    return subprocess.run([sys.executable, "-m", module, *map(str, args)], capture_output=True, text=True)


@pytest.fixture(scope="module")
def certificates(tmp_path_factory):
    out = tmp_path_factory.mktemp("out") / "certificates.json"
    result = run("chemcert", FILE, "--reactions", FILE, "--out", out, "--threshold", "6e-9")
    assert result.returncode == 0, result.stderr
    return json.loads(out.read_text())


def find(certificates, species, claim):
    return next(c for c in certificates if (c["species"], c["claim"]) == (species, claim))


def problems(certificates, tmp_path, file=FILE):
    path = tmp_path / "certificates.json"
    path.write_text(json.dumps(certificates))
    return check.check_file(path, file, file)[1]


@pytest.mark.parametrize("species, verdict, growth", [
    ("CLEAN", "VERIFIED", None), ("INSIDE", "VERIFIED", 0.9), ("OUTSIDE", "REFUTED", 1.1), ("JOINT", "REFUTED", 5),
    ("COND", "VERIFIED", 0), ("OTHER", "VERIFIED", 0)])
def test_continuity(certificates, species, verdict, growth):
    certificate = find(certificates, species, check.CONTINUITY)
    assert certificate["verdict"] == verdict
    if growth is not None:
        assert certificate["informational"]["box_growth_needed"] == pytest.approx(growth, rel=1e-5)


def test_joint_failure_is_not_a_failure_of_one_function():
    species = read_thermo(FILE).species["JOINT"]
    for y in search.UNIT_VECTORS:
        assert not check.separates(species, y, "nearest", False)
    assert check.separates(species, [F(-1000), F(1), F(0)], "nearest", False)


def test_wide_zeros(certificates):
    assert find(certificates, "OUTSIDE", check.CONTINUITY)["wide_zeros"] == {"verdict": "NOT REFUTED"}
    exponent, fixed = parse_number("0.00000000E+00"), parse_number("0.0")
    assert check.interval(exponent, "nearest", False) == (0, 0)
    assert check.interval(exponent, "nearest", True) == (F(-1, 2 * 10**8), F(1, 2 * 10**8))
    assert check.interval(fixed, "nearest", False) == (F(-1, 20), F(1, 20))


def test_truncation():
    assert check.interval(parse_number("-1.5"), "truncate", False) == (F("-1.6"), F("-1.5"))
    # OUTSIDE needs a1 high = a1 low - 1E-9, but truncated digits give a1 high >= 2.50000001 > a1 low.
    # INSIDE needs a1 high = a1 low + 1E-9: 2.50000001 and 2.500000009 will do.
    thermo = read_thermo(FILE)
    assert search.continuity(thermo.species["OUTSIDE"], thermo, "truncate")["verdict"] == "REFUTED"
    assert search.continuity(thermo.species["INSIDE"], thermo, "truncate")["verdict"] == "VERIFIED"


def test_cp_dip_between_grid_points(certificates):
    certificate = find(certificates, "DIP", check.CP_POSITIVE)
    assert certificate["verdict"] == "REFUTED"
    assert (F(certificate["witness"]["T"]), F(certificate["witness"]["below_bound_by"])) == (F("512.5"), F(1, 10**4))
    coefficients = check.cp_polynomial(read_thermo(FILE).species["DIP"], "low", check.CP_POSITIVE, "nearest")
    assert all(check.evaluate(coefficients, F(t)) > 0 for t in range(300, 1001, 10))


def test_five_halves(certificates):
    for claim in (check.CP_PRINTED, check.CP_COMPATIBLE):
        assert find(certificates, "OTHER", claim)["verdict"] == "VERIFIED"  # equality everywhere
        assert find(certificates, "DIP", claim)["verdict"] == "REFUTED"
        assert not any((c["species"], c["claim"]) == ("COND", claim) for c in certificates)
    # OUTSIDE: cp/R - 5/2 = -T*1E-12, lowest at Tmid; the half-unit of a1 (5E-9) covers it.
    printed = find(certificates, "OUTSIDE", check.CP_PRINTED)
    assert printed["verdict"] == "REFUTED" and F(printed["witness"]["below_bound_by"]) == F(1, 10**9)
    assert find(certificates, "OUTSIDE", check.CP_COMPATIBLE)["verdict"] == "VERIFIED"


def test_jump_sizes(certificates):
    def middle(entry):
        return float(sum(map(F, entry["enclosure"])) / 2)

    assert middle(find(certificates, "CLEAN", check.G_JUMP)["witness"]) == pytest.approx(1.017863e-9, rel=1e-6)
    assert middle(find(certificates, "JOINT", check.G_JUMP)["witness"]) == pytest.approx(5e-9, rel=1e-9)
    jumps = find(certificates, None, check.LN_KC)["witness"]["jumps"]
    assert [(e["Tmid"], e["exceeds_threshold"]) for e in jumps] == [("1000", "YES"), ("1000", "NO"), ("1400", "NO")]
    assert [middle(e) for e in jumps] == pytest.approx([8.982137e-9, 5e-9, 0], rel=1e-6, abs=1e-20)


def test_ln_kc_sign():
    thermo, reactions = read_thermo(FILE), read_reactions(FILE.read_text())
    assert check.ln_kc_jumps(reactions[1], thermo) == {1000: (F(5, 10**9), 0), 1400: (0, 0)}


def test_untouched_certificates_pass(certificates, tmp_path):
    assert problems(certificates, tmp_path) == []


def nudge(items, index, amount):
    items[index] = str(F(items[index]) + F(amount))


def shift_both_a6(c):
    """Keeps h continuous but leaves the rounding box."""
    nudge(c["witness"]["coefficients"], 5, "1")
    nudge(c["witness"]["coefficients"], 12, "1")


# name: (species, claim, change, part of the expected complaint)
TAMPERINGS = {
    "hash": ("JOINT", check.CONTINUITY, lambda c: c.update(input_sha256="0" * 64), "different sha256"),
    "y": ("JOINT", check.CONTINUITY, lambda c: c["witness"].update(y=["1", "0", "0"]), "that y separates"),
    "zero y": ("JOINT", check.CONTINUITY, lambda c: c["witness"].update(y=["0", "0", "0"]), "that y separates"),
    "point nudged": ("CLEAN", check.CONTINUITY, lambda c: nudge(c["witness"]["coefficients"], 0, "1e-30"),
                     "not continuous"),
    "point outside the box": ("CLEAN", check.CONTINUITY, shift_both_a6, "outside its rounding interval"),
    "verdict": ("JOINT", check.CONTINUITY, lambda c: c.update(verdict="VERIFIED"), "malformed"),
    "assumption dropped": ("JOINT", check.CONTINUITY, lambda c: c["assumptions"].pop(), "assumptions"),
    "rounding": ("CLEAN", check.CONTINUITY, lambda c: c.update(rounding="truncate"), "mix several rounding rules"),
    "wide zeros": ("OUTSIDE", check.CONTINUITY, lambda c: c.update(
        wide_zeros={"verdict": "REFUTED", "y": c["witness"]["y"]}), "the wide-zero y separates"),
    "T": ("DIP", check.CP_POSITIVE, lambda c: c["witness"].update(T="600"), "bound holds"),
    "T outside the range": ("DIP", check.CP_PRINTED, lambda c: c["witness"].update(T="10"), "outside the range"),
    "depth": ("DIP", check.CP_POSITIVE, lambda c: c["witness"].update(below_bound_by="1"), "wrong depth"),
    "range not covered": ("CLEAN", check.CP_POSITIVE, lambda c: nudge(c["witness"]["low"], 0, "1"), "misses part"),
    "false cp claim": ("DIP", check.CP_POSITIVE, lambda c: c.update(
        verdict="VERIFIED", witness={"low": ["300", "1000"], "high": ["1000", "3000"]}), "do not prove it"),
    "5/2 for a solid": ("CLEAN", check.CP_PRINTED, lambda c: c.update(species="COND"), "not a claim"),
    "enclosure": ("JOINT", check.G_JUMP, lambda c: c["witness"].update(enclosure=["0", "1e-9"]), "could not certify that the stated interval contains the jump"),
    "threshold": ("JOINT", check.G_JUMP, lambda c: c.update(threshold="1e-9"), "threshold"),
    "reaction dropped": (None, check.LN_KC, lambda c: c["witness"]["jumps"].pop(), "missing"),
    "reaction hash": (None, check.LN_KC, lambda c: c.update(reactions_sha256="0" * 64), "different sha256"),
    "reaction jump": (None, check.LN_KC, lambda c: c["witness"]["jumps"][0].update(enclosure=["0", "1e-9"]),
                      "could not certify that the stated interval contains the jump"),
}


@pytest.mark.parametrize("name", TAMPERINGS)
def test_tampering_is_rejected(certificates, tmp_path, name):
    species, claim, change, complaint = TAMPERINGS[name]
    changed = copy.deepcopy(certificates)
    change(find(changed, species, claim))
    found = problems(changed, tmp_path)
    assert complaint in found[0]


@pytest.mark.parametrize("species, claim, path", [
    ("JOINT", check.CONTINUITY, ("witness", "y", 1)),
    ("CLEAN", check.CONTINUITY, ("witness", "coefficients", 0)),
    ("CLEAN", check.G_JUMP, ("witness", "enclosure", 1)),
    ("CLEAN", check.G_JUMP, ("threshold",)),
    ("DIP", check.CP_POSITIVE, ("witness", "T")),
    ("DIP", check.CP_POSITIVE, ("witness", "below_bound_by")),
    ("CLEAN", check.CP_POSITIVE, ("witness", "low", 0)),
    (None, check.LN_KC, ("witness", "jumps", 0, "Tmid")),
    (None, check.LN_KC, ("witness", "jumps", 0, "enclosure", 0))])
def test_numbers_in_an_unusual_form_are_rejected(certificates, tmp_path, species, claim, path):
    for value in misspelt(get_at(find(certificates, species, claim), path)):
        if path == ("threshold",) and value is None:
            continue  # no threshold
        changed = copy.deepcopy(certificates)
        set_at(find(changed, species, claim), path, value)
        found = problems(changed, tmp_path)
        assert found and ("is not a string" in found[0] or "must be strings" in found[0]), (value, found)


@pytest.mark.parametrize("name, a7, coefficients", [
    # The other 13 values are inside their intervals and make cp and h continuous, so only the free a7 can fail.
    # a1 high = 4 - 1E-9 and a2 low = 1E-3 - 1E-12: cp fits, a6 high takes up 5E-7 (its half-unit), and s needs
    # a7 high = 11 - 1E-9 - (1 - 1E-9) ln T = 4.09224472 + 6.926E-9, more than the half-unit 5E-9 away.
    ("CLEAN", None, ["3.999999999", "0", "0", "0", "0", "-499.9999995", None,
                     "3", "0.000999999999", "0", "0", "0", "0", "10"]),
    # Nothing jumps and ln T cancels, so s needs a7 high = 0, but 0.001 is printed.
    ("COND", "1.00000000E-03", ["1", "0", "0", "0", "0", "0", None, "1", "0", "0", "0", "0", "0", "0"]),
])
def test_free_a7_outside_its_interval_is_rejected(name, a7, coefficients):
    species = copy.deepcopy(read_thermo(FILE).species[name])
    if a7:
        high = [*species.high[:6], parse_number(a7)]
        species = dataclasses.replace(species, high=type(species.high)(high))
    certificate = {"verdict": "VERIFIED", "witness": {"free": "a7 high", "coefficients": coefficients}}
    with pytest.raises(check.Rejected, match="free a7 is not certainly inside"):
        check.check_continuity(certificate, species, "nearest")


def test_missing_and_repeated_certificates_are_rejected(certificates, tmp_path):
    assert "no accepted certificate" in problems(certificates[1:], tmp_path)[0]
    assert "duplicate" in problems(certificates + certificates[:1], tmp_path)[0]


def test_changed_coefficient_is_rejected(certificates, tmp_path):
    changed = tmp_path / "changed.inp"
    text = FILE.read_text()
    assert text.count("-7.45374995E+02") == 1
    changed.write_text(text.replace("-7.45374995E+02", "-7.45375000E+02"))  # now JOINT is continuous
    assert len(problems(certificates, tmp_path, changed)) >= len(certificates)
    # With the hashes updated as well, the witness itself must fail.
    updated = [{**c, "input_sha256": check.sha256(changed)} for c in certificates]
    updated[-1]["reactions_sha256"] = check.sha256(changed)
    assert any(p.startswith("JOINT") and "that y separates" in p for p in problems(updated, tmp_path, changed))


def test_checker_command_line(certificates, tmp_path):
    path = tmp_path / "certificates.json"
    path.write_text(json.dumps(certificates))
    good = run("chemcert.check", path, FILE, "--reactions", FILE)
    assert good.returncode == 0 and "OK: every certificate checks" in good.stdout
    for text in ("g/RT-jump: ", "rounded to nearest", "exact as printed", "jumps exceed 3/500000000 in size"):
        assert text in good.stdout
    path.write_text(json.dumps(certificates[1:]))
    assert run("chemcert.check", path, FILE, "--reactions", FILE).returncode == 1


def test_report_names_the_compatible_claims():
    result = run("chemcert", FILE)
    assert result.returncode == 0, result.stderr
    header = next(line for line in result.stdout.splitlines() if line.startswith("species"))
    assert "compatible with continuity" in header and "compatible with cp/R>=5/2" in header
    assert "The checker does not verify that none exists." in result.stdout
    assert "\ncompatible with continuity  VERIFIED " in result.stdout
    assert "\ncompatible with cp/R>=5/2   VERIFIED " in result.stdout


def test_checker_does_not_import_the_search():
    code = ("import sys, chemcert.check; "
            "print([m for m in ('chemcert.search', 'scipy', 'numpy', 'cantera', 'ruamel.yaml') if m in sys.modules])")
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.stdout.strip() == "[]", result.stderr


@pytest.mark.parametrize("end, value", [(0, "-1e9"), (1, "1e9"), (0, "-1"), (1, "1e-19")])
@pytest.mark.parametrize("species, claim", [("JOINT", check.G_JUMP), (None, check.LN_KC)])
def test_wide_enclosures_are_rejected(certificates, tmp_path, species, claim, end, value):
    """[-1e9, 1e9] contains every jump, so it would be VERIFIED and say nothing."""
    changed = copy.deepcopy(certificates)
    witness = find(changed, species, claim)["witness"]
    entry = witness["jumps"][0] if claim == check.LN_KC else witness
    entry["enclosure"][end] = str(F(entry["enclosure"][end]) + F(value))
    assert any("narrow enough" in text for text in problems(changed, tmp_path))


def test_a_rounding_rule_that_the_assumptions_do_not_name_is_rejected(certificates, tmp_path):
    changed = copy.deepcopy(certificates)
    for cert in changed:
        cert["rounding"] = "truncate"
    found = problems(changed, tmp_path)
    assert any(text.startswith(f"CLEAN: {check.CONTINUITY}: ") and "assumptions" in text for text in found)


def test_negative_threshold_is_rejected(certificates, tmp_path):
    changed = copy.deepcopy(certificates)
    limited = [cert for cert in changed if cert["claim"] in (check.G_JUMP, check.LN_KC)]
    for cert in limited:
        cert["threshold"] = "-1"
        for entry in cert["witness"].get("jumps", [cert["witness"]]):
            entry["exceeds_threshold"] = "YES"
    assert sum("the threshold is negative" in text for text in problems(changed, tmp_path)) == len(limited)
    assert run("chemcert", FILE, "--threshold=-1").returncode == 2



@pytest.mark.parametrize("claim, change, message", [
    (check.CP_POSITIVE, {"rounding": "truncate"}, "rounding rules"), (check.G_JUMP, {"threshold": "1000"}, "thresholds"),
    (check.G_JUMP, {"threshold": None}, "thresholds")])
def test_certificates_share_their_settings(certificates, tmp_path, claim, change, message):
    """One certificate with a looser setting than the others would be counted with them."""
    changed = copy.deepcopy(certificates)
    cert = find(changed, "JOINT", claim)
    cert.update(change)
    if "threshold" in change:
        cert["witness"]["exceeds_threshold"] = None if change["threshold"] is None else "NO"
    (found,) = problems(changed, tmp_path)
    assert message in found


def test_a_rejection_prints_the_text_of_a_certificate_on_one_line(certificates, tmp_path):
    path = tmp_path / "certificates.json"
    path.write_text(json.dumps([*certificates, {**certificates[0], "species": "X\nOK: every certificate checks"}]))
    result = run("chemcert.check", path, FILE, "--reactions", FILE)
    assert result.returncode == 1 and "REJECTED X\\nOK: every certificate checks: " in result.stdout, result.stdout
    assert "OK: every certificate checks" not in result.stdout.splitlines()


def test_checker_prints_what_the_readers_ignored(tmp_path):
    path, file = tmp_path / "certificates.json", tmp_path / "remark.inp"
    file.write_text(FILE.read_text() + "\nH2=2H 1 0 0\n")
    assert run("chemcert", file, "--reactions", file, "--out", path).returncode == 0
    result = run("chemcert.check", path, file, "--reactions", file)
    assert result.returncode == 0 and "Reader: " in result.stdout, result.stdout + result.stderr


@pytest.mark.parametrize("text, complaint", NOT_CERTIFICATES)
def test_a_file_without_a_list_of_certificates_is_rejected(tmp_path, text, complaint):
    path = tmp_path / "certificates.json"
    path.write_text(text)
    result = run("chemcert.check", path, FILE, "--reactions", FILE)
    assert result.returncode == 1 and result.stderr == ""
    assert f"REJECTED certificate file: {complaint}" in result.stdout and "\nFAILED: 1 problems\n" in result.stdout
