"""A reactant with several transport entries whose values differ: k_lim with the largest sigma and the largest eps can refute k <= F k_lim
for every one of them, and nothing can verify it. The species A, B, C and D2 are those of made_up.py, all with s = 3 and eps = 100 but D2."""
import copy
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as F
from itertools import permutations, product
from math import exp, pi, sqrt

import pytest
from made_up import mechanism_text, thermo_text
from test_collision import TRANSPORT, k_lim

from chemcert import collision_check as check
from chemcert import collision_total_check as total
from chemcert import transport as transport_module
from chemcert.collision import main
from chemcert.collision_search import certificate
from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin
from chemcert.transport import read_transport

SMALL, LARGE = (100, 3), (400, 4)  # eps in K and sigma in Angstrom
WIDE, DEEP = (100, 4), (400, 3)  # the largest sigma and the largest eps in different entries
LINE = "A+B=>C+C {} 0E0 0E0"
FACTORS = [F(1), F(10)]


def table(*entries, name="A"):
    """The transport data of made_up.py with these entries for one species."""
    kept = [line for line in TRANSPORT.splitlines() if line.split()[0] != name]
    return "\n".join([*kept, *(e if type(e) is str else f"{name} 0 {e[0]}.0 {e[1]}.000 0 0 0" for e in entries)]) + "\n"


def texts(reactions, transport):
    return mechanism_text(reactions), thermo_text(), transport


def problem(reactions, transport, first=1000, last=1001):
    reactions, thermo, transport = texts(reactions, transport)
    return check.Problem(read_mechanism(reactions), read_chemkin(thermo), read_transport(transport), F(first), F(last))


def only(p, factors=FACTORS):
    """The item of the only direction, accepted by the checker."""
    (item,), (direction,) = certificate(p, factors)["one_sided"], p.one_sided.values()
    check.verify_one_sided(item, direction, p, factors)
    return item


def limit(a, b=SMALL, t=1000):
    """k_lim of A and B with these numbers, by the formula of test_collision.py."""
    return k_lim(t, sigma=(a[1] + b[1]) / 2 * 1e-10, eps=sqrt(a[0] * b[0]))


# --- The rule ---

@pytest.mark.parametrize("entries", [(SMALL, LARGE), (WIDE, DEEP), (SMALL, WIDE, DEEP)])
def test_a_rate_is_refuted_only_above_the_limit_of_the_largest_sigma_and_eps(entries):
    """In every order of the entries. The last two have no entry with both numbers."""
    top = limit(LARGE)
    lowest = min(map(limit, entries))
    assert all(limit(e) <= top for e in entries) and lowest < 0.9 * top
    for order in permutations(entries):
        for rate, expected in ((1.02 * top, "REFUTED"), (0.98 * top, "UNKNOWN"), ((lowest + top) / 2, "UNKNOWN"), (0.5 * lowest, "UNKNOWN")):
            p = problem(LINE.format(f"{rate:.8E}"), table(*order))
            assert not p.directions and p.excluded[0][-1] == check.TRANSPORT + transport_module.DIFFER
            item = only(p)
            assert item["verdicts"] == {"1": expected, "10": "UNKNOWN"} and item["high"] is None and item["nodes"] is None
            assert float(F(item["low"])) == pytest.approx(rate / limit(LARGE, t=float(F(item["T"]))), rel=1e-4)
            assert item["reason"] == "transport entries differ"
            assert [(e["eps"], e["sigma"]) for e in item["entries"]["A"]] == [(f"{e}.0", f"{s}.000") for e, s in order]
            assert len(item["entries"]["B"]) == 1


def test_both_reactants_can_have_entries_that_differ_and_be_the_same_species():
    """For A + A a program may take one entry for each molecule; all four choices are covered."""
    top = k_lim(1000, sigma=4e-10, eps=400) / 2
    choices = [k_lim(1000, sigma=(a[1] + b[1]) / 2 * 1e-10, eps=sqrt(a[0] * b[0])) / 2 for a, b in product((WIDE, DEEP), repeat=2)]
    assert max(choices) < top
    for rate, expected in ((1.01 * top, "REFUTED"), (0.99 * top, "UNKNOWN")):
        assert only(problem(f"A+A=>D2 {rate:.8E} 0E0 0E0", table(WIDE, DEEP)))["verdicts"]["1"] == expected
    both = table(WIDE, DEEP).replace("B ", "B 0 400. 2.0 0 0 0\nB ", 1)
    item = only(problem(LINE.format("1E16"), both))
    assert [len(found) for found in item["entries"].values()] == [2, 2]
    assert float(F(item["low"])) == pytest.approx(1e16 / k_lim(float(F(item["T"])), sigma=3.5e-10, eps=400), rel=1e-4)


def test_a_version_that_takes_the_first_entry_is_caught(monkeypatch):
    """The seeded fault: with it a rate between the two limits is refuted in one order of the entries."""
    rate = f"{(limit(SMALL) + limit(LARGE)) / 2:.8E}"
    orders = [table(SMALL, LARGE), table(LARGE, SMALL)]
    assert [only(problem(LINE.format(rate), text))["verdicts"]["1"] for text in orders] == ["UNKNOWN"] * 2
    original = check.Ratio.__init__

    def first(self, direction, p):
        original(self, direction, p)
        self.limit = self._limit(*([getattr(found[0], number).value for found in self.entries] for number in ("sigma", "eps")))

    monkeypatch.setattr(check.Ratio, "__init__", first)
    assert [only(problem(LINE.format(rate), text))["verdicts"]["1"] for text in orders] == ["REFUTED", "UNKNOWN"]


# --- The argument it rests on ---

def test_every_coefficient_of_omega_is_positive():
    """So each term a x^-b and c exp(-d x) falls for every x > 0: this is the proof that Omega falls, not a sample."""
    for a, b, terms in check.OMEGA.values():
        assert a > 0 and b > 0 and all(c > 0 and d > 0 for c, d in terms)


@pytest.mark.parametrize("integral", check.OMEGA)
def test_the_checker_evaluates_the_formula_of_that_argument(integral):
    """Limit.log is ln(const sigma^2 sqrt(T) Omega(T/eps)) with these terms and no other, and grows with sigma and eps."""
    a, b, terms = check.OMEGA[integral]

    def value(sigma, eps, t):
        found = check.Limit(F(sigma), check.ball(F(eps)), F(1, 2), F(1), integral).log(check.ball(F(t)), check.log_ball(F(t)))
        return float(found.exp().mid())

    for t in (300, 1000, 3000):
        previous = 0
        for sigma, eps in ((2, 1), (2, 50), (3, 50), (3, 400), (3, 20000), (6, 20000)):  # x = T/eps from 0.015 to 3000
            x = t / eps
            omega = float(a) * x**-float(b) + sum(float(c) * exp(-float(d) * x) for c, d in terms)
            expected = 6.02214076e23 * (sigma * 1e-10)**2 * sqrt(8 * pi * 1.380649e-23 * t * 6.02214076e23 / 0.0005) * omega * 1e6
            assert value(sigma, eps, t) == pytest.approx(expected, rel=1e-9)
            assert value(sigma, eps, t) > previous
            previous = value(sigma, eps, t)


# --- Within the digits ---

def test_within_the_digits_the_widest_interval_of_all_entries_counts():
    """sigma = 4. can be 4.5 and 4.1 only 4.15, although 4.1 is the larger number."""
    rate = f"{1.02 * limit((400, 4.1)):.8E}"
    for order in permutations(("A 0 400.0 4. 0 0 0", "A 0 400.0 4.1 0 0 0")):
        p = problem(LINE.format(rate), table(*order))
        item = only(p)
        assert item["verdicts"]["1"] == "REFUTED"
        widest = k_lim(1000, sigma=3.775e-10, eps=sqrt(400.05 * 100.05))  # B prints 3.0 and 100.0: up to 3.05 and 100.05
        assert float(F(item["within_digits"]["low"])) == pytest.approx(float(rate) / widest, rel=2e-3)
        item["within_digits"]["low"] = "0.95"
        with pytest.raises(check.Rejected, match="within the digits"):
            check.verify_one_sided(item, *p.one_sided.values(), p, FACTORS)


# --- What stays without data ---

@pytest.mark.parametrize("bad", ["A 0 0.0 3.0 0 0 0", "A 0 100.0 -5.0 0 0 0", "A 7 100.0 3.0 0 0 0", "A 0 100.0 3.0 0 0", "a 0 x 3.0 0 0 0"])
def test_a_bad_entry_among_entries_that_differ_leaves_no_data(bad):
    """Not positive, or not readable, in any place."""
    why = transport_module.DIFFER if bad.startswith("A 0") and len(bad.split()) == 7 else transport_module.UNREADABLE
    good = "A 0 100.0 3.0 0 0 0", "A 0 400.0 4.0 0 0 0"
    for order in permutations((*good, bad)):
        p = problem(LINE.format("1E20"), table(*order))
        assert not p.directions and not p.one_sided and p.excluded[0][-1] == check.TRANSPORT + why
        assert p.transport.all_of("A") == ([], why)


BROKEN = {"cut short": "A 0 400.0 4.0", "not a number": "A 0 4OO.0 4.0 0 0 0", "another shape": "A 7 400.0 4.0 0 0 0", "another case": "a 0 400.0 4.0"}


@pytest.mark.parametrize("broken_first", [False, True])
@pytest.mark.parametrize("name", BROKEN)
def test_a_line_that_cannot_be_read_leaves_the_species_without_data(name, broken_first, tmp_path):
    """Through the programs: the file does not say that the good line counts, so there is no verdict on A + B, not even REFUTED. B + C,
    in the same file, keeps its verdict."""
    entries = ["A 0 100.0 3.0 0 0 0", BROKEN[name]]
    lines = f"{LINE.format('1E10')}\nA+B=>D2 1E20 0E0 0E0\nB+C=>D2 1E10 0E0 0E0"
    paths = [tmp_path / file for file in ("mech.inp", "therm.dat", "tran.dat")]
    for path, text in zip(paths, texts(lines, table(*(entries[::-1] if broken_first else entries)))):
        path.write_text(text)
    for flags, module in ([], "collision_check"), (["--total"], "collision_total_check"):
        out = tmp_path / f"{module}.json"
        assert main([*map(str, paths), "--range", "1000", "1001", "--factor", "1", *flags, "--out", str(out)]) == 0
        cert = json.loads(out.read_text())
        found = {"+".join(i["channels"]): i["verdicts"]["1"] for i in cert["items"]}
        done = subprocess.run([sys.executable, "-m", f"chemcert.{module}", out, *paths], capture_output=True, text=True)
        assert done.returncode == 0, done.stdout
        assert found == {"10f": "VERIFIED"} and not cert.get("one_sided"), done.stdout
        assert check.TRANSPORT + "a transport line of this name cannot be read" in done.stdout


@pytest.mark.parametrize("bad", ["A 0 400.0 4.0", "a 0 400.0 4.0"])
@pytest.mark.parametrize("good", [["A 0 100.0 3.0 0 0 0"], ["a 0 100.0 3.0 0 0 0"], ["A 0 100.0 3.0 0 0 0", "A 0 400.0 4.0 0 0 0"], []])
def test_no_look_up_gives_data_beside_a_line_that_cannot_be_read(good, bad):
    """One good entry, one in another case, two that differ, or none."""
    for order in permutations((*good, bad)):
        data = read_transport(table(*order))
        assert data.entries_of("A") == data.all_of("A") == ([], transport_module.UNREADABLE)
        assert data.find("A") == (None, transport_module.UNREADABLE)
        assert "A" not in data.ignoring_case(["A", "B"])  # the report would say that A has its data from another name
        assert data.find("B")[0].eps.value == 100


def test_other_reasons_are_not_lifted():
    differ = table(SMALL, LARGE)
    for line, transport in (("A+B+M=>C+C+M 1E20 0 0", differ), ("A+P+=>C 1E20 0 0", differ),
                            (LINE.format("1E20"), differ.replace("B ", "X ", 1)),  # B has no entry
                            (LINE.format("1E20"), table(SMALL, SMALL))):  # A has data, so this one is tested as ever
        assert not problem(line, transport).one_sided
    assert only(problem(LINE.format("0"), differ))["low"] == "0"  # a rate of zero is below every limit


def test_a_direction_with_one_value_keeps_its_item():
    """The entries of A do not touch B + C."""
    lines = "B+C=D2 1E14 0E0 0E0\nA+B=>C+C 1E20 0E0 0E0"
    alone, both = (certificate(problem(lines, table(*entries)), FACTORS) for entries in ((SMALL,), (SMALL, LARGE)))
    assert both["items"] == [i for i in alone["items"] if i["channels"] != ["9f"]] and len(both["items"]) == 1
    assert not alone["one_sided"] and [i["channels"] for i in both["one_sided"]] == [["9f"]]


# --- Other forms of a rate ---

def test_falloff_plog_reverse_and_duplicate_lines():
    p = problem("A+B(+M)=D2(+M) 1E20 0 0\nLOW /1E20 0 0/\n"
                "A+B=>C+C 1 0 0\nPLOG /1 1E10 0 0/\nPLOG /10 1E20 0 0/\n"
                "D2=A+B 1E20 0 0\n"
                "A+C=>D2 1E16 0 0\nDUPLICATE\nA+C=>D2 1E16 0 0\nDUPLICATE", table(SMALL, LARGE))
    found = {"+".join(i["channels"]): i for i in certificate(p, FACTORS)["one_sided"]}
    assert set(found) == {"8f", "10f", "13r", "14f+16f"}
    assert [i["class"] for i in found.values()] == [check.HIGH_PRESSURE, check.PLOG, check.THERMAL, check.FORWARD]
    assert found["10f"]["P"] == "10" and found["10f"]["positive"] == {} and found["10f"]["verdicts"]["10"] == "REFUTED"
    assert float(F(found["14f+16f"]["low"])) == pytest.approx(2e16 / limit(LARGE, t=float(F(found["14f+16f"]["T"]))), rel=1e-4)
    for name, item in found.items():
        check.verify_one_sided(item, p.one_sided[name], p, FACTORS)
    assert not p.falloffs()  # no witness at a pressure is looked for


def test_the_total_rate_of_the_pair_stays_untested():
    p = problem(LINE.format("1E20"), table(SMALL, LARGE))
    pairs = total.Totals(p)
    assert not pairs.sums and not pairs.bounded
    assert [list(x) for x in pairs.no_limit] == [["A + B", check.TRANSPORT + "several transport entries that differ"]]


def test_the_range_of_the_fit_counts_every_entry():
    """T/eps runs from 1000/200 to 1001/10 for eps_A = 400 and 1."""
    p = problem(LINE.format("1E20"), table((1, 3), (400, 3)))
    assert p.outside_fit() == [] and p.outside_fit(p.one_sided) == ["8f"]
    p = problem(LINE.format("1E20"), table(SMALL, LARGE))
    assert p.outside_fit(p.one_sided) == []


# --- Certificates ---

@pytest.fixture
def files(tmp_path):
    lines = f"{LINE.format('1E20')}\nA+B=>D2 1E10 0E0 0E0"
    paths = [tmp_path / name for name in ("mech.inp", "therm.dat", "tran.dat")]
    for path, text in zip(paths, texts(lines, table(WIDE, DEEP))):
        path.write_text(text)
    return paths


@pytest.fixture
def cert(files, tmp_path, capsys):
    out = tmp_path / "cert.json"
    assert main([*map(str, files), "--range", "1000", "1001", "--factor", "1", "10", "--out", str(out)]) == 0
    printed = capsys.readouterr().out
    assert "for every entry and every mix: 8f" in printed and "Certificate for 2 directions written" in printed
    return json.loads(out.read_text())


def checked(cert, files, tmp_path):
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    return subprocess.run([sys.executable, "-m", "chemcert.collision_check", tmp_path / "forged.json", *files], capture_output=True, text=True)


def test_the_report_names_all_entries_and_what_the_ratio_is(cert, files, tmp_path):
    done = checked(cert, files, tmp_path)
    assert done.returncode == 0, done.stdout
    (at,) = [i for i, line in enumerate(done.stdout.splitlines()) if "REFUTED at F = 1, 10 for every entry and every mix: 8f" in line]
    lines = done.stdout.splitlines()[at:at + 2]
    assert "a lower bound for every one of them" in lines[0] and "at most" not in lines[0]
    a = [n for n, line in enumerate(files[2].read_text().splitlines(), 1) if line.startswith("A ")]
    assert lines[1] == (f"    A: line {a[0]}: eps = 100.0, sigma = 4.000; line {a[1]}: eps = 400.0, sigma = 3.000. "
                        "Taken: eps = 400.0 K, sigma = 4.000 Angstrom")
    assert "F = 1: 1 REFUTED, 1 UNKNOWN (transport entries differ)" in done.stdout
    assert "does not depend on which one a program reads" in done.stdout


def low_item(c):
    return next(i for i in c["one_sided"] if i["channels"] == ["9f"])


def moved(c):
    c["items"].append(c["one_sided"].pop())


FORGED = {
    "verified": (lambda c: low_item(c)["verdicts"].update({"1": "VERIFIED"}), "nothing can be VERIFIED"),
    "bounded": (lambda c: low_item(c).update(high="0.5", nodes=["1000", "1001"], reason=None,
                                             verdicts={"1": "VERIFIED", "10": "VERIFIED"}), "there can be no upper bound"),
    "high only": (lambda c: low_item(c).update(high="0.5"), "there can be no upper bound"),
    "as an item with a limit": (moved, "not a direction that is tested"),
    "refuted": (lambda c: low_item(c)["verdicts"].update({"1": "REFUTED"}), "the verdicts do not follow"),
    "too high": (lambda c: low_item(c).update(low="0.9"), "does not reach the lower bound"),
    "an entry less": (lambda c: low_item(c)["entries"]["A"].pop(), "the transport entries are not those of the file"),
    "no reason": (lambda c: low_item(c).update(reason=None), "wrong reason"),
    "missing": (lambda c: c["one_sided"].pop(), "no certificate"),
    "no list": (lambda c: c.pop("one_sided"), "one_sided")}


@pytest.mark.parametrize("name", FORGED)
def test_forged_certificates_are_rejected(name, cert, files, tmp_path):
    forge, complaint = FORGED[name]
    forged = copy.deepcopy(cert)
    forge(forged)
    done = checked(forged, files, tmp_path)
    assert done.returncode == 1 and complaint in done.stdout and "gives no verdict" in done.stdout, done.stdout


def test_no_upper_bound_can_be_shown_at_all():
    """Below the function that reads an item: a caller that forgets the rule gets no bound either."""
    p = problem(LINE.format("1E10"), table(SMALL, LARGE))
    with pytest.raises(check.Rejected, match="transport entries differ"):
        check.Ratio(*p.one_sided.values(), p).at_most(F(1), F(1000), F(1001))


def test_a_certificate_for_one_entry_is_rejected_when_the_file_has_two(files, tmp_path):
    """The hash updated, a certificate that verified the direction does not pass."""
    files[2].write_text(table(SMALL))
    out = tmp_path / "one.json"
    assert main([*map(str, files), "--range", "1000", "1001", "--factor", "1", "--out", str(out)]) == 0
    old = json.loads(out.read_text())
    assert "VERIFIED" in [i["verdicts"]["1"] for i in old["items"]]
    files[2].write_text(table(SMALL, LARGE))
    old["transport_sha256"] = hashlib.sha256(files[2].read_bytes()).hexdigest()
    done = checked(old, files, tmp_path)
    assert done.returncode == 1 and "not a direction that is tested" in done.stdout


def test_the_report_names_every_line_of_equal_entries_once():
    p = problem(LINE.format("1E20"), table(SMALL, LARGE, SMALL))
    first = [n for n, line in enumerate(table(SMALL, LARGE, SMALL).splitlines(), 1) if line.startswith("A ")][0]
    assert check.entries_line("A", p.transport) == (f"A: lines {first}, {first + 2}: eps = 100.0, sigma = 3.000; line {first + 1}: "
                                                    "eps = 400.0, sigma = 4.000. Taken: eps = 400.0 K, sigma = 4.000 Angstrom")
