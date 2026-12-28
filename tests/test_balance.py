"""Detailed balance on made-up mechanisms with sizes worked out by hand, and tampering with the certificates.

A, B and C are isomers with equal thermo, so every ln Kc of the file is 0 unless a test changes it. E is in kelvins.
"0E0" is an exact zero; "0.0" would have a rounding interval."""
import copy
import json
import subprocess
import sys
from fractions import Fraction as F
from math import exp, log

import pytest
from made_up import mechanism_text, problem, thermo_text

from chemcert import balance_check as check
from chemcert.balance import is_placeholder
from chemcert.balance_check import AT, COMPATIBLE, EVERY, OWN, PRINTED, SOME
from chemcert.balance_search import NAMES, Search, certify
from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin

# L = 900/T, 0, 0 around A > B > C > A, so size(T) = 300/T. Every two of the three reactions agree with some thermo.
TRIANGLE = """
    A=B 1E0 0E0 -900E0
    REV/1E0 0E0 0E0/
    B=C 1E0 0E0 0E0
    REV/1E0 0E0 0E0/
    A=C 1E0 0E0 0E0
    REV/1E0 0E0 0E0/
"""


def run(module, *args):
    return subprocess.run([sys.executable, "-m", module, *map(str, args)], capture_output=True, text=True)


def certified(p, factor, first=300, last=1000, count=4):
    """{(kind, mode): [certificates]}. certify() only returns what balance_check.verify accepted."""
    found = {}
    for c in certify(p, F(first), F(last), F(factor), count):
        found.setdefault(check.CLAIMS[c["claim"]], []).append(c)
    return found


def bounds(certificate):
    return [float(F(certificate[key])) for key in ("lower", "upper")]


def size(reactions, mode, t=1000, **changes):
    p = problem(reactions, **changes)
    search = Search(p)
    cycle, g = search.solve(mode, F(t))
    return float(search.lower(mode, cycle, F(t))), float(search.upper(mode, g, F(t))), cycle


def test_triangle():
    found = certified(problem(TRIANGLE), 2)
    for c in found[AT, PRINTED]:
        assert bounds(c) == pytest.approx([300 / float(F(c["T"]))] * 2, abs=1e-9)
        assert sorted(map(abs, map(F, c["witness"]["cycle"].values()))) == [1, 1, 1]
    (every,), (some,) = found[EVERY, PRINTED], found[SOME, PRINTED]
    assert bounds(every) == pytest.approx([1, 1], abs=1e-3) and every["witness"]["T"] == "300"
    assert bounds(some) == pytest.approx([0.3, 0.3], abs=1e-3)
    assert (every["verdict"], some["verdict"]) == ("REFUTED", "VERIFIED")  # ln 2 = 0.69
    assert [c["verdict"] for c in found[AT, PRINTED]] == ["REFUTED", "VERIFIED", "VERIFIED", "VERIFIED"]


@pytest.mark.parametrize("factor, verdicts", [("1.3", ("REFUTED", "REFUTED")), (3, ("VERIFIED", "VERIFIED"))])
def test_triangle_over_the_whole_range(factor, verdicts):
    found = certified(problem(TRIANGLE), factor)
    assert tuple(found[kind, PRINTED][0]["verdict"] for kind in (EVERY, SOME)) == verdicts


@pytest.mark.parametrize("dropped", [0, 1, 2])
def test_the_triangle_fails_only_as_a_whole(dropped):
    lines = TRIANGLE.strip().splitlines()
    lower, upper, cycle = size("\n".join(lines[:2 * dropped] + lines[2 * dropped + 2:]), PRINTED)
    assert lower == 0 and upper < 1e-9 and not cycle


def test_consistent_mechanism_is_not_flagged():
    """ln Kc: A=B 2 - 300/T, A+A=D2 as the file's thermo gives; rates that follow it exactly at every T."""
    changes = {"B": ("H   1", 300, 0), "C": ("H   1", -600, 0)}
    found = certified(problem("""
        A=B 1E0 0E0 300E0
        REV/1E0 0E0 0E0/
        A+M=B+M 5E0 1E0 1300E0
        REV/5E0 1E0 1000E0/
        B=C 1E0 0E0 -900E0
        REV/1E0 0E0 0E0/
        A=C 1E0 0E0 -600E0
        REV/1E0 0E0 0E0/
    """, **changes), "1.000001")
    assert {c["verdict"] for certificates in found.values() for c in certificates} == {"VERIFIED"}
    assert all(bounds(c)[1] < 1e-9 for c in found[OWN, PRINTED])


def two_ways(a):
    """The same net reaction through two rate laws: L = ln(a) and 0."""
    return f"A=B {a} 0E0 0E0\nREV/1.0 0E0 0E0/\nA+M=B+M 1.0 0E0 0E0\nREV/1.0 0E0 0E0/"


@pytest.mark.parametrize("a, printed, compatible", [
    ("1.1", log(1.1) / 2, 0),  # 1.05/1.05 is allowed
    ("1.3", log(1.3) / 2, (log(1.25 / 1.05) - log(1.05 / 0.95)) / 2),
    ("0.7", -log(0.7) / 2, (-log(0.75 / 0.95) - log(1.05 / 0.95)) / 2)])
def test_rounding_budget(a, printed, compatible):
    assert size(two_ways(a), PRINTED)[:2] == pytest.approx([printed] * 2, abs=1e-9)
    assert size(two_ways(a), COMPATIBLE)[:2] == pytest.approx([compatible] * 2, abs=1e-9)


@pytest.mark.parametrize("a, size, resolution", [
    # L of the first line is ln(3) and must fall: to ln(2.5/1.05). The L = 0 of the second must rise, to ln(1.05/0.95).
    ("3.", log(3) / 2, (log(3 / 2.5) + log(1.05) + log(1.05 / 0.95)) / 2),
    # ln(0.3) must rise, to ln(0.35/0.95), and the second L must fall, to ln(0.95/1.05)
    ("0.3", -log(0.3) / 2, (log(0.35 / 0.3) - log(0.95) - log(0.95 / 1.05)) / 2),
    ("1.1", log(1.1) / 2, (log(1.1 / 1.05) + log(1.05) + log(1.05 / 0.95)) / 2)])  # larger than the size
def test_resolution_uses_the_end_that_shrinks_the_sum(a, size, resolution):
    """The other ends would give (ln(3.5/3) - ln(0.95) + ln(1.05/0.95))/2 for "3.", 0.153 and not 0.166."""
    search = Search(problem(two_ways(a)))
    cycle, _ = search.solve(PRINTED, F(1000))
    assert float(search.lower(PRINTED, cycle, F(1000))) == pytest.approx(size, abs=1e-9)
    assert search.resolution(cycle, F(1000)) == pytest.approx(resolution, abs=1e-12)
    turned = {name: str(-F(c)) for name, c in cycle.items()}
    assert search.resolution(turned, F(1000)) == pytest.approx(resolution, abs=1e-12)


def test_resolution_is_informational(files, tmp_path):
    certificates = copy.deepcopy(files[2])
    found = [c["informational"] for c in certificates if "informational" in c]
    assert len(found) == 4 and all(item.pop("resolution") > 0 for item in found)  # as in certificates of before
    assert problems(files, certificates, tmp_path) == []
    assert Search(problem(TRIANGLE)).resolution({}, F(1000)) is None  # no cycle, so size 0


def test_rounding_of_n_and_e():
    low, high = problem("A=B 1E0 0.0 10.\nREV/1E0 1.0 0E0/").ends[COMPATIBLE][0]
    t = 1000  # A in 0.5 to 1.5, n within 0.05, the forward E within 0.5
    assert float(low.at(F(t))) == pytest.approx(log(0.5 / 1.5) + (-0.05 - 1.05) * log(t) - 10.5 / t, abs=1e-12)
    assert float(high.at(F(t))) == pytest.approx(log(1.5 / 0.5) + (0.05 - 0.95) * log(t) - 9.5 / t, abs=1e-12)


def test_rounding_of_a_negative_term():
    low, high = problem("A=B 1.0E6 0E0 0E0\nREV/1E0 0E0 0E0/\nDUP\nA=B -2E0 1.0 10.\nREV/1E0 0E0 0E0/\nDUP"
                        ).ends[COMPATIBLE][0]
    t = 1000  # the negative term is largest in size at the low end; each reverse A is in 0.5 to 1.5
    assert float(low.at(F(t))) == pytest.approx(log((0.95e6 - 2.5 * t**1.05 * exp(-9.5 / t)) / 3), abs=1e-12)
    assert float(high.at(F(t))) == pytest.approx(log((1.05e6 - 1.5 * t**0.95 * exp(-10.5 / t)) / 1), abs=1e-12)


def test_a_maximum_inside_a_piece_is_found():
    form = check.Form(q=F(-1), r=F(-500))  # -ln T - 500/T is largest at 500 K
    peak = F(-log(500) - 1)
    assert not form.at_most(peak - F(1, 1000), F(300), F(900))
    assert form.at_most(peak + F(1, 1000), F(300), F(900))


@pytest.mark.parametrize("rates", ["A=B 2E0 0E0 0E0\nREV/1E0 0E0 0E0/", "A=B 1E0 0E0 0E0\nREV/2E0 0E0 0E0/"])
def test_upper_bounds_hold_for_both_signs(rates):
    p, t = problem(rates), F(1000)  # L is ln 2 or -ln 2, and 0.69 < ln 2 < 0.70
    own, zero = Search(p).own(PRINTED, t)[0], [F(0)] * len(p.species)
    check.check_potentials(p, PRINTED, [(t, zero)], F("0.70"))
    check.check_own(p, PRINTED, own, F(0), F("0.70"), t)
    with pytest.raises(check.Rejected, match="by more than the upper bound"):
        check.check_potentials(p, PRINTED, [(t, zero)], F("0.69"))
    with pytest.raises(check.Rejected, match="exceeds the upper bound"):
        check.check_own(p, PRINTED, own, F(0), F("0.69"), t)


@pytest.mark.parametrize("lower, upper, expected", [("0.5", "0.6", "VERIFIED"), ("0.70", "0.8", "REFUTED"),
                                                    ("0.6", "0.8", "UNKNOWN"), ("0", "0.70", "UNKNOWN"),
                                                    ("0.6", None, "UNKNOWN"), ("0.70", None, "REFUTED")])
def test_verdict(lower, upper, expected):
    assert check.verdict(F(lower), None if upper is None else F(upper), F(2)) == expected  # ln 2 = 0.693...


def test_energy_unit():
    text = "A=B 1E0 0E0 1000E0\nREV/1E0 0E0 0E0/"
    for unit, expected in (("KELVINS", 1000), ("CAL/MOLE", 1000 * 4.184 / 8.31446261815324),
                           ("KJOULES/MOLE", 10**6 / 8.31446261815324)):
        assert -500 * float(problem(text, unit).ends[PRINTED][0][0].at(F(500))) == pytest.approx(expected, rel=1e-14)


def test_duplicates_are_tested_as_sums():
    """Channel by channel ln(kf/kr) is 0 and ln 3, but only ln((1 + 3)/(1 + 1)) = ln 2 is observable."""
    pair = "A=B 1E0 0E0 0E0\nREV/1E0 0E0 0E0/\nDUP\nA=B 3E0 0E0 0E0\nREV/1E0 0E0 0E0/\nDUP\n"
    assert size(pair, PRINTED)[1] < 1e-9
    lower, upper, _ = size(pair + "A+M=B+M 1E0 0E0 0E0\nREV/1E0 0E0 0E0/", PRINTED)
    assert [lower, upper] == pytest.approx([log(2) / 2] * 2, abs=1e-9)


def test_bounds_on_a_sum_hold_between_the_nodes():
    p = problem("""
        A=B 1E0 0E0 0E0
        REV/1E0 0E0 0E0/
        DUP
        A=B 1E3 0E0 3000E0
        REV/1E0 0E0 0E0/
        DUP
        A+M=B+M 1E0 0E0 0E0
        REV/1E0 0E0 0E0/
    """)
    found = certified(p, 2)
    low, high = bounds(found[SOME, PRINTED][0])[0], bounds(found[EVERY, PRINTED][0])[1]
    sizes = [abs(log((1 + 1000 * exp(-3000 / t)) / 2)) / 2 for t in range(300, 1001)]
    assert low <= min(sizes) and max(sizes) <= high
    form = p.ends[PRINTED][0][0]
    enclosure = form.on(F(500), F(600))
    assert all(enclosure.contains(form.at(F(t)).mid()) for t in range(500, 601, 5))
    assert not form.at_most(F(log((1 + 1000 * exp(-5)) / 2)) - F(1, 1000), F(500), F(600))


UNDEFINED = """
    B=C 1E0 0E0 0E0
    REV/1E0 0E0 0E0/
    DUP
    B=C -2E0 0E0 1000E0
    REV/1E0 0E0 0E0/
    DUP
"""  # 1 - 2 exp(-1000/T) <= 0 above 1443 K


def test_a_sum_that_may_not_be_positive_is_unknown():
    found = certified(problem(UNDEFINED), 100, 300, 3000)
    for kind in (AT, OWN):
        for c in found[kind, PRINTED]:
            assert (c["verdict"], c["upper"] is None) == (
                ("UNKNOWN", True) if F(c["T"]) > 1443 else ("VERIFIED", False)), (kind, c["T"])
    assert found[EVERY, PRINTED][0]["verdict"] == "UNKNOWN"
    # The other reactions can still refute.
    found = certified(problem(UNDEFINED + two_ways("9.0")), 2, 300, 3000)
    assert {c["verdict"] for kind in (AT, EVERY, SOME, OWN) for c in found[kind, PRINTED]} == {"REFUTED"}


@pytest.mark.parametrize("reactions, changes", [
    (TRIANGLE, {}), (TRIANGLE, {"B": ("H   1", -400, 1)}), (two_ways("1.3"), {"B": ("H   1", 0, 2)}),
    (TRIANGLE + "A+A=D2 1E9 0E0 0E0\nREV/1E9 0E0 0E0/", {})])
def test_own_thermo_is_never_closer_than_the_best_thermo(reactions, changes):
    found = certified(problem(reactions, **changes), 2)
    for mode in (PRINTED, COMPATIBLE):
        for best, own in zip(found[AT, mode], found[OWN, mode], strict=True):
            assert best["T"] == own["T"] and F(own["upper"]) >= F(best["lower"])


def test_own_thermo_by_hand():
    # ln Kc of A=B is a7(B) - a6(B)/T = 2 - 300/T
    c = certified(problem("A=B 1E0 0E0 0E0\nREV/1E0 0E0 0E0/", B=("H   1", 300, 2)), 2)[OWN, PRINTED][0]
    assert bounds(c) == pytest.approx([1, 1], abs=1e-9) and c["verdict"] == "REFUTED"


def test_leaving_out_reactions():
    text = mechanism_text(TRIANGLE + "\n".join(["A+M=B+M 1E0 0E0 0E0\nREV/1E0 0E0 0E0/\nDUP"] * 2))
    mechanism, thermo = read_mechanism(text), read_chemkin(thermo_text())
    everything = check.Problem(mechanism, thermo)
    assert [e.name for e in everything.entries] == ["8: A=B", "10: B=C", "12: A=C", "14+17: A+M=B+M"]
    left = check.Problem(mechanism, thermo, [10, 17])  # 17 is half of a sum, so the whole sum goes
    assert [e.name for e in left.entries] == ["8: A=B", "12: A=C"]
    assert left.excluded == [(line, equation, check.LEFT_OUT)
                             for line, equation in ((10, "B=C"), (14, "A+M=B+M"), (17, "A+M=B+M"))]
    assert len(left.ends[PRINTED]) == 2
    with pytest.raises(ValueError, match="cannot leave out line 11"):
        check.Problem(mechanism, thermo, [8, 11])


# --- the two commands, and tampering ---

@pytest.fixture(scope="module")
def files(tmp_path_factory):
    folder = tmp_path_factory.mktemp("balance")
    (folder / "mech.inp").write_text(mechanism_text(TRIANGLE + "A+A=D2 1E9 0E0 0E0\nREV/1E9 0E0 0E0/\nA=>P++E 1 0 0"))
    (folder / "thermo.dat").write_text(thermo_text())
    result = run("chemcert.balance", folder / "mech.inp", folder / "thermo.dat", "--range", 300, 1000, "--factor", 2,
                 "--nodes", 4, "--out", folder / "certificates.json")
    assert result.returncode == 0, result.stderr
    return folder, result.stdout, json.loads((folder / "certificates.json").read_text())


def problems(files, certificates, tmp_path, mechanism=None):
    path = tmp_path / "certificates.json"
    path.write_text(json.dumps(certificates))
    return check.check_file(path, mechanism or files[0] / "mech.inp", files[0] / "thermo.dat")[1]


def test_report(files):
    text = files[1]
    assert "5 reaction lines: 4 tested, as 4 entries; 1 excluded" in text
    assert f"1  {check.classify.__globals__['NO_REVERSE']}" in text
    assert f"REFUTED: {NAMES[EVERY, PRINTED]}" in text and f"VERIFIED: {NAMES[SOME, PRINTED]}" in text
    assert "no thermodynamic data can reproduce these kf/kr" in text and "R = 8.31446261815324" in text
    assert all(line in text for line in ("x  8: A=B", "x  10: B=C", "x  12: A=C"))


@pytest.mark.parametrize("rate, expected", [
    ("1.000E+00 0 0", True), ("1.0 0.0 0.0", True), ("1E-1 0 0", True), ("1.00E-30 0 0", True), ("0.001 0 0", True),
    ("0.0 0.0 0.0", False), ("1E1 0 0", False), ("2E-1 0 0", False), ("1.1E-3 0 0", False), ("5E-1 0 0", False),
    ("1E-3 0.1 0", False), ("1E-3 0 10", False), ("-1E0 0 0", False)])
def test_placeholder_rule(rate, expected):
    (line,) = read_mechanism(mechanism_text(f"A=B 3E0 0E0 0E0\nREV/{rate}/")).reactions
    assert is_placeholder(line.reverse) is expected


def test_placeholders_are_left_out_by_line(files, tmp_path):
    """Forward and reverse both count, a whole sum goes, and a REV of zero is not tested in the first place."""
    mechanism, out = tmp_path / "mech.inp", tmp_path / "certificates.json"
    mechanism.write_text(mechanism_text("""
        A=B 3E0 0E0 0E0
        REV/1E-5 0E0 0E0/
        B=C 1E-2 0E0 0E0
        REV/3E0 0E0 0E0/
        A=C 3E0 0E0 0E0
        REV/0E0 0E0 0E0/
        A+M=B+M 3E0 0E0 0E0
        REV/1E0 0E0 0E0/
        DUP
        A+M=B+M 3E0 0E0 0E0
        REV/3E0 0E0 0E0/
        DUP
        A=C 3E0 0E0 0E0
        REV/2E0 0E0 0E0/"""))
    result = run("chemcert.balance", mechanism, files[0] / "thermo.dat", "--range", 300, 1000, "--factor", 2, "--nodes", 2,
                 "--leave-out-placeholders", "--out", out)
    assert result.returncode == 0, result.stderr
    assert "Placeholder rule: 3 lines left out: 8, 10, 14" in result.stdout
    certificates = json.loads(out.read_text())
    assert certificates[0]["reading"]["leave_out"] == [8, 10, 14]
    checked = run("chemcert.balance_check", out, mechanism, files[0] / "thermo.dat")
    assert checked.returncode == 0 and "4 lines left out by the user" in checked.stdout, checked.stdout


def test_factor_and_range_have_no_default(files):
    paths = files[0] / "mech.inp", files[0] / "thermo.dat"
    assert run("chemcert.balance", *paths, "--range", 300, 1000).returncode == 2
    assert run("chemcert.balance", *paths, "--factor", 2).returncode == 2
    outside = run("chemcert.balance", *paths, "--range", 200, 1000, "--factor", 2)
    assert outside.returncode == 2 and "cover 300 to 5000 K" in outside.stderr


def test_checker_command_line(files, tmp_path):
    folder, _, certificates = files
    good = run("chemcert.balance_check", folder / "certificates.json", folder / "mech.inp", folder / "thermo.dat")
    assert good.returncode == 0 and "OK: every certificate checks" in good.stdout
    path = tmp_path / "changed.json"
    path.write_text(json.dumps([{**c, "input_sha256": "0" * 64} for c in certificates]))
    assert run("chemcert.balance_check", path, folder / "mech.inp", folder / "thermo.dat").returncode == 1


def nudge(container, key, amount):
    container[key] = str(F(container[key]) + F(amount))


def table(c):
    return c["witness"]["ln(kf/kr) - ln Kc"]


def replace_cycle(factor):
    def change(c):
        c["witness"]["cycle"] = {name: str(factor * F(x)) for name, x in c["witness"]["cycle"].items()}
    return change


# name: (kind, change, part of the expected complaint), applied to the first certificate of that kind, as printed
TAMPERINGS = {
    "c": (AT, lambda c: nudge(c["witness"]["cycle"], "8: A=B", 1), "does not close"),
    "reaction added": (AT, lambda c: c["witness"]["cycle"].update({"14: A+A=D2": "1"}), "does not close"),
    "reaction invented": (AT, lambda c: c["witness"]["cycle"].update({"99: A=B": "1"}), "no such tested reaction"),
    "empty cycle": (AT, lambda c: c["witness"].update(cycle={}), "an empty cycle proves nothing"),
    "zero cycle": (AT, replace_cycle(0), "an empty cycle proves nothing"),
    "T": (AT, lambda c: c.update(T="301"), "does not prove the lower bound"),
    "T outside": (AT, lambda c: c.update(T="299"), "outside the range"),
    "T of the maximum": (EVERY, lambda c: c["witness"].update(T="310"), "does not prove the lower bound"),
    "T of the maximum outside": (EVERY, lambda c: c["witness"].update(T="200"), "outside the range"),
    "lower": (AT, lambda c: (nudge(c, "lower", "1e-11"), nudge(c, "upper", "1e-11")), "does not prove the lower bound"),
    "upper": (AT, lambda c: nudge(c, "upper", "-1e-11"), "bound"),
    "bounds swapped": (AT, lambda c: c.update(lower=c["upper"], upper=c["lower"]), "not in order"),
    "g": (AT, lambda c: nudge(c["witness"]["g"], 1, "1e-6"), "by more than the upper bound"),
    "g dropped": (AT, lambda c: c["witness"]["g"].pop(), "bad potentials"),
    "g between the nodes": (EVERY, lambda c: nudge(c["witness"]["nodes"][1]["g"], 1, "1"),
                            "by more than the upper bound"),
    "nodes": (EVERY, lambda c: c["witness"]["nodes"].pop(), "potentials do not cover the range"),
    "nodes reversed": (EVERY, lambda c: c["witness"]["nodes"].insert(1, c["witness"]["nodes"][2]), "not increasing"),
    "pieces": (SOME, lambda c: c["witness"]["pieces"].pop(), "pieces do not cover the range"),
    "piece cycle": (SOME, lambda c: c["witness"]["pieces"][1].update(cycle={}), "an empty cycle proves nothing"),
    "minimum too high": (SOME, lambda c: c.update(lower="0.3001", upper="0.4"), "does not prove the lower bound"),
    "node of the minimum": (SOME, lambda c: c["witness"]["node"].update(T="1001"), "outside the range"),
    "verdict": (AT, lambda c: c.update(verdict="VERIFIED"), "verdict does not follow"),
    "assumption dropped": (AT, lambda c: c["assumptions"].pop(), "assumptions"),
    "claim": (AT, lambda c: c.update(claim=NAMES[AT, COMPATIBLE]), "assumptions"),
    "factor": (AT, lambda c: c.update(factor="3"), "several factors"),
    "range": (EVERY, lambda c: c.update(range=["300", "2000"]), "several factors or ranges"),
    "reaction hash": (AT, lambda c: c.update(reactions_sha256="0" * 64), "different reactions_sha256"),
    "thermo hash": (AT, lambda c: c.update(input_sha256="0" * 64), "different input_sha256"),
    "own enclosure": (OWN, lambda c: nudge(table(c)["8: A=B"], 0, "0.001"), "wrong enclosure"),
    "own enclosure widened": (OWN, lambda c: nudge(table(c)["8: A=B"], 1, "0.001"), "wrong enclosure"),
    "own reaction dropped": (OWN, lambda c: table(c).pop("10: B=C"), "does not list every"),
    "own enclosure dropped": (OWN, lambda c: (table(c).update({"10: B=C": None}), c.update(upper=None)), "is missing"),
    "own upper": (OWN, lambda c: c.update(lower="0", upper="1"), "exceeds the upper bound"),
    "own upper dropped": (OWN, lambda c: c.update(upper=None), "an upper bound is missing"),
    "own lower": (OWN, lambda c: (nudge(c, "lower", 100), nudge(c, "upper", 100)), "no reaction reaches"),
}


@pytest.mark.parametrize("name", TAMPERINGS)
def test_tampering_is_rejected(files, tmp_path, name):
    kind, change, complaint = TAMPERINGS[name]
    changed = copy.deepcopy(files[2])
    assert problems(files, changed, tmp_path) == []
    change(next(c for c in changed if c["claim"] == NAMES[kind, PRINTED]))
    assert any(complaint in text for text in problems(files, changed, tmp_path))


def test_scaling_a_cycle_changes_nothing(files, tmp_path):
    changed = copy.deepcopy(files[2])
    for factor in (F(-7, 3), F(5)):
        replace_cycle(abs(factor))(changed[0])
        assert problems(files, changed, tmp_path) == []
    replace_cycle(-1)(changed[0])  # this proves size >= -lower, which is not the claim
    assert "does not prove the lower bound" in problems(files, changed, tmp_path)[0]


def test_missing_and_repeated_certificates_are_rejected(files, tmp_path):
    without = [c for c in files[2] if c["claim"] != NAMES[SOME, PRINTED]]
    assert problems(files, without, tmp_path) == [f"{NAMES[SOME, PRINTED]}: no accepted certificate"]
    assert "given twice" in problems(files, files[2] + files[2][:1], tmp_path)[0]


def test_changed_rate_is_rejected(files, tmp_path):
    changed = tmp_path / "changed.inp"
    changed.write_text((files[0] / "mech.inp").read_text().replace("-900E0", "-600E0"))
    assert len(problems(files, files[2], tmp_path, changed)) >= len(files[2])
    # With the hash updated as well, the witness itself must fail.
    updated = [{**c, "reactions_sha256": check.sha256(changed)} for c in files[2]]
    assert any("does not prove the lower bound" in p for p in problems(files, updated, tmp_path, changed))


def test_options_are_recorded_and_used_by_the_checker(files, tmp_path):
    thermo = thermo_text()
    card = thermo.index("\n", thermo.index("\nB ") + 1) + 1  # the three data cards of B follow
    again = thermo[thermo.index("\nB ") + 1:card + 3 * 81]
    path = tmp_path / "thermo.dat"
    path.write_text(thermo.replace("END", again.replace("0.00000000E+00", "1.00000000E+00") + "END")
                    .replace("4\nE  ", " \nE  "))  # B twice, and P+ without its card number
    out, mechanism = tmp_path / "certificates.json", files[0] / "mech.inp"
    command = ["chemcert.balance", mechanism, path, "--range", 300, 1000, "--factor", 2, "--nodes", 2, "--out", out]
    assert run(*command).returncode != 0 and not out.exists()
    result = run(*command, "--duplicates", "first", "--repair-columns", "--leave-out", 12)
    assert result.returncode == 0, result.stderr
    assert "REPAIRED cards: P+" in result.stdout and "they differ for 1: B" in result.stdout
    assert "1  left out by the user\n           12: A=C" in result.stdout
    checked = run("chemcert.balance_check", out, mechanism, path)
    assert checked.returncode == 0, checked.stdout
    assert "REPAIRED cards: P+" in checked.stdout and "1 lines left out by the user: 12: A=C" in checked.stdout

    certificates = json.loads(out.read_text())
    assert certificates[0]["reading"] == {"duplicates": "first", "repair_columns": True, "leave_out": [12]}

    def complaints(change, which=slice(None)):
        changed = copy.deepcopy(certificates)
        for c in changed[which]:
            c["reading"].update(change)
        out.write_text(json.dumps(changed))
        return check.check_file(out, mechanism, path)[1]

    assert complaints({}) == []
    assert any("wrong enclosure" in text for text in complaints({"duplicates": "last"}))
    assert any("by more than the upper bound" in text or "does not list every" in text
               for text in complaints({"leave_out": []}))  # with line 12 the size is not 0
    assert "read the files in different ways" in complaints({"leave_out": []}, slice(1, 2))[0]


def test_checker_does_not_import_the_search():
    code = ("import sys, chemcert.balance_check; print([m for m in ('chemcert.search', 'chemcert.balance_search', "
            "'scipy', 'numpy', 'cantera', 'ruamel.yaml') if m in sys.modules])")
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.stdout.strip() == "[]", result.stderr
