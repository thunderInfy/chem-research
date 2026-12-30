"""The number of entries that break detailed balance, on made-up mechanisms with counts worked out by hand, and tampering
with the certificates. L_r = ln(kf/kr) is ln A of the forward rate, since every reverse rate is 1. E is in kelvins."""
import copy
import json
import subprocess
import sys
from fractions import Fraction as F
from math import exp, log

import pytest
from made_up import (BAD_READINGS, NOT_CERTIFICATES, get_at, mechanism_text, misspelt, problem, set_at,
                     thermo_text)

from chemcert import balance_count_check as check
from chemcert.balance_check import COMPATIBLE, PRINTED
from chemcert.balance_count_search import certify_counts


def reactions(*items):
    """(equation, L) pairs, with L exact to 9 digits of A."""
    return "\n".join(f"{equation} {exp(value):.9E} 0E0 0E0\nREV/1.000000000E0 0E0 0E0/" for equation, value in items)


def counts(text, factor=2, t=1000, mode=PRINTED):
    """The certificate, which balance_count_check.verify has accepted."""
    p = problem(text)
    return next(c for c in certify_counts(p, [F(t)], [F(factor)]) if check.COUNT_CLAIMS[c["claim"]] == mode)


def bounds(certificate):
    return certificate["lower"], certificate["upper"]


CONSISTENT = [("A=B", 1), ("B=C", 2), ("A=C", 3)]
# A=B, 2A=2B and 3A=3B want ln Kc of A=B to be 0, 10 and 20. Each two of them form a violating cycle.
THREE_WAYS = [("A=B", 0), ("A+A=B+B", 20), ("3A=3B", 60)]


@pytest.mark.parametrize("items, expected", [
    (CONSISTENT, 0),
    ([("A=B", 5), ("B=C", 2), ("A=C", 3)], 1),
    ([("A=B", 0), ("A+M=B+M", 9), ("B=C", 0), ("B+M=C+M", 9)], 2),  # two pairs that share no entry
    ([("A=B", 40)], 0)])
def test_counts_by_hand(items, expected):
    assert bounds(counts(reactions(*items))) == (expected, expected)


def test_weights_beat_disjoint_cycles():
    """Two cycles always share an entry, so disjoint cycles give 1. Weight 1/2 on each of the three pairs gives 3/2."""
    certificate = counts(reactions(*THREE_WAYS))
    assert bounds(certificate) == (2, 2)
    assert sorted(c["weight"] for c in certificate["witness"]["cycles"]) == ["1/2"] * 3


@pytest.mark.parametrize("factor, expected", [("1.99", 1), ("2.01", 0)])
def test_the_factor_is_applied_to_every_entry(factor, expected):
    """Around the triangle L adds up to 3 ln 2, so all three can just be within F = 2."""
    text = reactions(("A=B", 3 * log(2)), ("B=C", 0), ("A=C", 0))
    assert bounds(counts(text, factor)) == (expected, expected)


def test_the_digits_budget():
    """A = 9. against 1.0: ln 9 > 2 ln F as printed. The digits allow 8.5/1.05 against 1.05/0.95."""
    text = "A=B 9. 0E0 0E0\nREV/1.0 0E0 0E0/\nA+M=B+M 1.0 0E0 0E0\nREV/1.0 0E0 0E0/"
    edge = ((log(8.5 / 1.05)) - log(1.05 / 0.95)) / 2
    for factor, printed, compatible in ((exp(edge - 0.01), 1, 1), (exp(edge + 0.01), 1, 0), (3.01, 0, 0)):
        factor = F(factor).limit_denominator(10**6)
        assert bounds(counts(text, factor)) == (printed, printed)
        assert bounds(counts(text, factor, mode=COMPATIBLE)) == (compatible, compatible)


def test_the_count_depends_on_temperature():
    text = "A=B 1E0 0E0 -900E0\nREV/1E0 0E0 0E0/\nB=C 1E0 0E0 0E0\nREV/1E0 0E0 0E0/\nA=C 1E0 0E0 0E0\nREV/1E0 0E0 0E0/"
    assert bounds(counts(text, t=400)) == (1, 1)  # 900/400 > 3 ln 2
    assert bounds(counts(text, t=500)) == (0, 0)


def test_an_undefined_rate_must_be_left_out():
    text = "A=B 1E0 0E0 0E0\nREV/1E0 0E0 0E0/\nDUP\nA=B -2E0 0E0 0E0\nREV/1E0 0E0 0E0/\nDUP\nB=C 1E0 0E0 0E0\nREV/1E0 0E0 0E0/"
    certificate = counts(text)
    assert certificate["upper"] == 1 and certificate["lower"] == 0
    assert certificate["witness"]["left_out"][0].endswith("A=B")


# --- Tampering ---

def replace(witness, key, value):
    witness[key] = value


def first_cycle(c):
    return c["witness"]["cycles"][0]


def heavier(c):
    first_cycle(c)["weight"] = "3/4"


def negative(c):
    first_cycle(c)["weight"] = "-1/2"
    c["lower"] = 1


def twice_the_same(c):
    c["witness"]["cycles"].append(copy.deepcopy(first_cycle(c)))


def open_cycle(c):
    cycle = first_cycle(c)["cycle"]
    name = next(iter(cycle))
    cycle[name] = str(F(cycle[name]) + 1)


def harmless_cycle(c):
    """One that closes but does not violate: the opposite sign."""
    cycle = first_cycle(c)["cycle"]
    for name in cycle:
        cycle[name] = str(-F(cycle[name]))


def shorter_list(c):
    c["witness"]["left_out"].pop()
    c["upper"] -= 1


def moved_g(c):
    c["witness"]["g"] = [str(k * 100) for k, _ in enumerate(c["witness"]["g"])]


TAMPERINGS = {
    "a heavier weight": (heavier, "add up to more than 1"),
    "a negative weight": (negative, "negative"),
    "a cycle counted twice": (twice_the_same, "add up to more than 1"),
    "a cycle that does not close": (open_cycle, "does not close"),
    "a cycle that does not violate": (harmless_cycle, "a cycle violates the factor"),
    "a cycle through an unknown entry": (lambda c: first_cycle(c)["cycle"].update({"99: A=B": "1"}), "no such"),
    "an empty cycle": (lambda c: replace(first_cycle(c), "cycle", {}), "a cycle violates the factor"),
    "a larger lower bound": (lambda c: c.update(lower=c["lower"] + 1), "lower bound"),
    "a shorter list": (shorter_list, "outside the list are within the factor"),
    "a smaller upper bound": (lambda c: c.update(upper=c["upper"] - 1), "length of the list"),
    "an entry listed twice": (lambda c: c["witness"]["left_out"].append(c["witness"]["left_out"][0]), "twice"),
    "an unknown entry in the list": (lambda c: replace(c["witness"]["left_out"], 0, "99: A=B"), "not tested"),
    "other g": (moved_g, "outside the list are within the factor"),
    "one g missing": (lambda c: c["witness"]["g"].pop(), "bad potentials"),
    "a smaller factor": (lambda c: c.update(factor="1"), "outside the list are within the factor"),
    "a larger factor": (lambda c: c.update(factor="1000000"), "a cycle violates the factor"),
    "a factor below 1": (lambda c: c.update(factor="1/2"), "at least 1"),
    "the other claim": (lambda c: c.update(claim=next(k for k, m in check.COUNT_CLAIMS.items() if m == COMPATIBLE)),
                        "assumptions"),
    "a hidden assumption": (lambda c: c["assumptions"].pop(), "assumptions"),
}
# The last two differ by 0.5: within F = 2, but not within F = 1.
SLIGHTLY_OFF = [*THREE_WAYS, ("B=C", 0), ("B+M=C+M", 0.5)]


@pytest.fixture(scope="module")
def good():
    p = problem(reactions(*SLIGHTLY_OFF))
    certificate = next(c for c in certify_counts(p, [F(1000)], [F(2)]) if check.COUNT_CLAIMS[c["claim"]] == PRINTED)
    assert bounds(certificate) == (2, 2)
    return p, certificate


@pytest.mark.parametrize("name", TAMPERINGS)
def test_tampering_is_rejected(good, name):
    p, certificate = good
    change, complaint = TAMPERINGS[name]
    changed = copy.deepcopy(certificate)
    check.verify(changed, p)
    change(changed)
    with pytest.raises(check.Rejected, match=complaint):
        check.verify(changed, p)


@pytest.mark.parametrize("path", [("T",), ("factor",), ("witness", "g", 0), ("witness", "cycles", 0, "weight")])
def test_numbers_in_an_unusual_form_are_rejected(good, path):
    p, certificate = good
    for value in misspelt(get_at(certificate, path)):
        changed = copy.deepcopy(certificate)
        set_at(changed, path, value)
        with pytest.raises(check.Rejected, match="is not a string|must be strings"):
            check.verify(changed, p)


def test_command_and_checker(tmp_path):
    mechanism, thermo, out = tmp_path / "m.inp", tmp_path / "t.dat", tmp_path / "c.json"
    mechanism.write_text(mechanism_text(reactions(*THREE_WAYS)))
    thermo.write_text(thermo_text())

    def run(module, *args):
        return subprocess.run([sys.executable, "-m", module, *map(str, args)], capture_output=True, text=True)

    made = run("chemcert.balance_count", mechanism, thermo, "--temperatures", 500, 1000, "--factors", 2, 1e6, "--list",
               "--out", out)
    assert made.returncode == 0, made.stderr
    assert made.stdout.count("[2, 2]") == 4 and "one set that is sufficient" in made.stdout
    assert "VERIFIED" not in made.stdout and "REFUTED" not in made.stdout
    checked = run("chemcert.balance_count_check", out, mechanism, thermo)
    assert checked.returncode == 0 and "OK: every certificate checks" in checked.stdout
    assert checked.stdout.count("2 <= N <= 2") == 4
    assert "Assumed: Ideal gas and mass action" in checked.stdout and "reaction lines tested" in checked.stdout

    certificates = json.loads(out.read_text())
    out.write_text(json.dumps(certificates + certificates[:1]))
    assert "given twice" in run("chemcert.balance_count_check", out, mechanism, thermo).stdout
    out.write_text(json.dumps(certificates))
    mechanism.write_text(mechanism.read_text() + "! changed\n")
    failed = run("chemcert.balance_count_check", out, mechanism, thermo)
    assert failed.returncode == 1 and "different reactions_sha256" in failed.stdout


def test_checker_prints_the_factor_it_checked(tmp_path):
    """Rounded for print, F = 1.9999999 was "2"."""
    mechanism, thermo, out = tmp_path / "m.inp", tmp_path / "t.dat", tmp_path / "c.json"
    mechanism.write_text(mechanism_text(reactions(*THREE_WAYS)) + "A=B 1 0 0\n")
    thermo.write_text(thermo_text())
    for module, *args in (("balance_count", mechanism, thermo, "--temperatures", "1000", "--factors", "1.9999999", "--out", out),
                          ("balance_count_check", out, mechanism, thermo)):
        result = subprocess.run([sys.executable, "-m", f"chemcert.{module}", *map(str, args)], capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
    assert "F = 2," not in result.stdout and "Reader: " in result.stdout
    assert f"F = {json.loads(out.read_text())[0]['factor']}," in result.stdout


def test_checker_does_not_import_the_search():
    code = ("import sys, chemcert.balance_count_check; print([m for m in ('chemcert.search', 'chemcert.balance_search', "
            "'chemcert.balance_count_search', 'scipy', 'numpy', 'cantera', 'ruamel.yaml') if m in sys.modules])")
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, text=True).stdout.strip() == "[]"


def test_a_temperature_in_another_form_does_not_count_twice(tmp_path):
    mechanism, thermo, out = tmp_path / "m.inp", tmp_path / "t.dat", tmp_path / "c.json"
    mechanism.write_text(mechanism_text(reactions(*THREE_WAYS)))
    thermo.write_text(thermo_text())
    command = [sys.executable, "-m", "chemcert.balance_count", mechanism, thermo, "--temperatures", "1000", "--factors", "2",
               "--out", out]
    subprocess.run([str(x) for x in command], check=True, capture_output=True)
    certificates = json.loads(out.read_text())
    for change in ({"T": "1000.0"}, {"factor": "2.0"}, {"factor": "4/2"}):
        out.write_text(json.dumps(certificates + [{**certificates[0], **change}]))
        assert ["given twice" in text for text in check.check_file(out, mechanism, thermo)[1]] == [True]


def run(module, *args):
    return subprocess.run([sys.executable, "-m", module, *map(str, args)], capture_output=True, text=True)


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    folder = tmp_path_factory.mktemp("count")
    (folder / "m.inp").write_text(mechanism_text(reactions(*THREE_WAYS)))
    (folder / "t.dat").write_text(thermo_text())
    result = run("chemcert.balance_count", folder / "m.inp", folder / "t.dat", "--temperatures", 1000, "--factors", 2,
                 "--out", folder / "c.json")
    assert result.returncode == 0, result.stderr
    return folder, json.loads((folder / "c.json").read_text())


@pytest.mark.parametrize("text, complaint", NOT_CERTIFICATES)
def test_a_file_without_a_list_of_certificates_is_rejected(files, tmp_path, text, complaint):
    path = tmp_path / "certificates.json"
    path.write_text(text)
    result = run("chemcert.balance_count_check", path, files[0] / "m.inp", files[0] / "t.dat")
    assert result.returncode == 1 and result.stderr == ""
    assert f"REJECTED certificate file: {complaint}" in result.stdout and "\nFAILED: 1 problems\n" in result.stdout


@pytest.mark.parametrize("options, complaint", BAD_READINGS)
def test_bad_reading_options_are_rejected(files, tmp_path, options, complaint):
    path = tmp_path / "certificates.json"
    path.write_text(json.dumps([{**c, "reading": options} for c in files[1]]))
    result = run("chemcert.balance_count_check", path, files[0] / "m.inp", files[0] / "t.dat")
    assert result.returncode == 1 and result.stderr == ""
    assert f"REJECTED reading: {complaint}" in result.stdout and "\nFAILED: 1 problems\n" in result.stdout


def test_a_fault_while_loading_is_not_reported_as_a_bad_certificate(files, tmp_path, monkeypatch):
    path = tmp_path / "certificates.json"
    path.write_text(json.dumps(files[1]))
    for fault in (ValueError, TypeError, KeyError):
        def broken(*args, **options):
            raise fault("a fault in the checker")

        monkeypatch.setattr("chemcert.balance_check.load", broken)
        with pytest.raises(fault, match="a fault in the checker"):
            check.check_file(path, files[0] / "m.inp", files[0] / "t.dat")
