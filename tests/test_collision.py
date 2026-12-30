"""The collision limit on made-up mechanisms, and tampering with the certificates.

A, B and C have the mass of one H atom, D2 that of two, and equal thermo, so every Kc of A+B=C+C is 1. E is in kelvins."""
import copy
import json
import subprocess
import sys
from fractions import Fraction as F
from math import exp, log, pi, sqrt

import cantera as ct
import pytest
from made_up import NOT_A_CERTIFICATE, get_at, mechanism_text, misspelt, set_at, thermo_text, with_phase

from chemcert import collision_check as check
from chemcert import collision_total_check
from chemcert.collision import missed
from chemcert.collision_search import certificate, certify
from chemcert.mechanism import NOT_GAS, ORDERS, RATE_FORM, UNBALANCED, read_mechanism
from chemcert.reader import ReadError, read_chemkin
from chemcert.transport import ATOMIC_WEIGHTS, read_transport

TRANSPORT = """A   0  100.0  3.0  0.0  0.0  0.0
B   0  100.0  3.0  0.0  0.0  0.0  ! same as A
C   0  100.0  3.0  0.0  0.0  0.0
D2  1  400.0  4.0  0.0  0.8  280.0
P+  0  100.0  3.0  0.0  0.0  0.0
"""
FLAT = [2.5, 0, 0, 0, 0, 0, 0]


def problem(reactions, first=300, last=3000, definition=None, transport=TRANSPORT, units="KELVINS", **thermo):
    return check.Problem(read_mechanism(mechanism_text(reactions, units)), read_chemkin(thermo_text(**thermo)),
                         read_transport(transport), F(first), F(last), definition)


def items(p, *factors):
    """{name: item}, each accepted by the checker."""
    found = {}
    for name, direction in p.directions.items():
        found[name] = certify(direction, p, [F(f) for f in factors])
        check.verify(found[name], direction, p, [F(f) for f in factors])
    return found


def omega(x):
    return 1.16145 * x**-0.14874 + 0.52487 * exp(-0.7732 * x) + 2.16178 * exp(-2.43787 * x)


def k_lim(t, sigma=3e-10, eps=100, mass=0.504):
    """In cm3/(mol s), written out again in SI units from kB and masses in kg."""
    speed = sqrt(8 * pi * 1.380649e-23 * t / (mass * 1e-3 / 6.02214076e23))
    return sigma**2 * speed * omega(t / eps) * 6.02214076e23 * 1e6


# --- The limit itself ---

def test_limit_by_hand():
    """A+B at 1000 K. mu = 0.504 g/mol = 8.3691e-28 kg, sqrt(8 pi kB T/mu) = 20362 m/s, T/eps = 10,
    Omega = 1.16145 * 0.71000 + 0.52487 * 4.4e-4 = 0.82486, sigma^2 = 9e-20 m2. The product is 1.5116e-15 m3/s for one
    pair of molecules, times 6.02214e23 * 1e6 = 9.103e14 cm3/(mol s)."""
    p = problem("A+B=>D2 1E0 0E0 0E0\nA+A=>D2 1E0 0E0 0E0\nA+D2=>B+D2 1E0 0E0 0E0")
    different, same, mixed = (-float(check.Ratio(d, p).at(F(1000))) for d in p.directions.values())
    assert exp(different) == pytest.approx(9.103e14, rel=1e-4)
    assert exp(different) == pytest.approx(k_lim(1000), rel=1e-12)
    assert exp(same) == pytest.approx(k_lim(1000) / 2, rel=1e-12)
    # sigma = (3 + 4)/2, eps = sqrt(100 * 400), mu = 1.008 * 2.016/3.024 = 0.672
    assert exp(mixed) == pytest.approx(k_lim(1000, 3.5e-10, 200, 0.672), rel=1e-12)


def test_limit_against_cantera_diffusion():
    """Cantera computes the binary diffusion coefficient D = 3/16 sqrt(2 pi (kB T)^3/mu)/(p pi sigma^2 Omega(1,1)*) from
    tables of the collision integral. That gives sigma^2 Omega(1,1)*, so k_lim with the (1,1)* fit. Its fits of D in T
    add errors of a percent or so."""
    gas = ct.Solution("gri30.yaml")
    gas.transport_model = "mixture-averaged"
    a, b = gas.species("CH4"), gas.species("N2")
    mass = a.molecular_weight * b.molecular_weight / (a.molecular_weight + b.molecular_weight)
    boltzmann = 1.380649e-23
    limit = check.Limit((F("3.746") + F("3.621")) / 2, check.ball(F("141.4") * F("97.53")).sqrt(), F(mass), F(1),
                        "(1,1)*")
    for t in (400, 1000, 2000):
        gas.TP = t, 1e5
        d = gas.binary_diff_coeffs[gas.species_index("CH4"), gas.species_index("N2")]
        mu = mass * 1e-3 / 6.02214076e23
        area = 3 / 16 * sqrt(2 * pi * (boltzmann * t)**3 / mu) / (1e5 * pi * d)
        theirs = 6.02214076e29 * area * sqrt(8 * pi * boltzmann * t / mu)
        assert exp(float(limit.log(check.ball(F(t)), check.log_ball(F(t))))) == pytest.approx(theirs, rel=0.02)


def test_the_choice_of_integral():
    """(2,2)* is larger than (1,1)* by 7 to 14 % over the range of the fit. Cantera's table of (2,2)*, for no dipole, has
    1.5929 at 1, 0.82435 at 10 and 0.5887 at 100. The last is 0.55 % above the printed fit."""
    def values(integral, x):
        limit = check.Limit(F(1), check.ball(F(1)), F(1), F(1), integral)
        return float(limit._omega(check.ball(x))[0])

    ratios = [values("(2,2)*", x) / values("(1,1)*", x) for x in (F(3, 10) * F(107, 100)**k for k in range(86))]
    assert 1.07 < min(ratios) and max(ratios) < 1.14
    for x, table in ((1, 1.5929), (10, 0.82435), (100, 0.5887)):
        assert values("(2,2)*", F(x)) == pytest.approx(table, rel=6e-3)
    # Example of the `chemicals` library for (1,1)* at T/eps = 100
    assert values("(1,1)*", F(100)) == pytest.approx(0.516717697672334, rel=1e-12)


def test_atomic_weights_equal_cantera():
    for symbol, weight in ATOMIC_WEIGHTS.items():
        assert float(weight) == pytest.approx(ct.Element(symbol.capitalize()).weight, rel=1e-4), symbol


def test_slopes():
    """The derivatives that the range proof uses, against differences."""
    p = problem("A+B=C+C 2E10 1.5E0 700E0", C=("H   1", [2.5, 1e-3, -2e-7, 3e-11, -1e-15, 50, 1], FLAT))
    ratio, step = check.Ratio(p.directions["8r"], p), F(1, 1000)
    for t in (F(400), F(2100)):
        (term,) = ratio.terms(t, t)
        slope = term.slope(check.ball(t)) - ratio.limit.slope(check.ball(t))
        assert float(slope) == pytest.approx(float((ratio.at(t + step) - ratio.at(t - step)) / check.ball(2 * step)), rel=1e-6)


# --- Verdicts ---

def hump(peak):
    """A rate constant with k/k_lim = peak at 1000 K, near its maximum, and far less at 300 and 3000 K."""
    return f"{peak * k_lim(1000) / (1000**-5 * exp(-5.5)):.12E} -5E0 5500E0"


def test_above_in_the_middle_only():
    p = problem(f"A+B=>D2 {hump(1.5)}")
    (item,) = items(p, 1, 2).values()
    assert item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"}
    assert float(F(item["low"])) == pytest.approx(1.5, rel=0.01) and 900 < F(item["T"]) < 1100
    ratio = check.Ratio(p.directions["8f"], p)
    assert all(ratio.at(F(t)) < 0 for t in (300, 3000))
    assert missed([item], p, [F(300), F(3000)]) == {"1": ["8f"]}
    assert missed([item], p, [F(300), F(900)]) == {}


def test_just_below_everywhere():
    (item,) = items(problem(f"A+B=>D2 {hump(0.99)}"), 1).values()
    assert item["verdicts"] == {"1": "VERIFIED"} and F(item["high"]) <= 1


def test_factor_between_the_bounds_is_unknown():
    assert [check.verdict(F(1), F(2), F(f)) for f in ("0.9", "1", "1.5", "2")] == [
        "REFUTED", "UNKNOWN", "UNKNOWN", "VERIFIED"]


@pytest.mark.parametrize("sign", [1, -1])
def test_jump_at_tmid(sign):
    """g/RT of C jumps by -a7, so the reverse rate constant changes by a factor of e^2 or e^-2 at 1000 K, from 0.3 k_lim
    to 2.2 k_lim or from 2 k_lim to 0.27 k_lim."""
    a = k_lim(1000) / 2 / sqrt(1000) * (0.3 if sign > 0 else 2)
    p = problem(f"A+B=C+C {a:.12E} 0.5E0 0E0", C=("H   1", [*FLAT[:6], -sign], FLAT))
    item = items(p, 1)["8r"]
    ratio = check.Ratio(p.directions["8r"], p)
    below, above = float(ratio.at(F(1000))), float(ratio.at(F(1000) + F(1, 10**6)))
    assert above - below == pytest.approx(2 * sign, abs=1e-6)
    assert item["class"] == check.THERMAL and "1000" in item["nodes"]
    assert item["verdicts"] == {"1": "REFUTED"}
    item["nodes"].remove("1000")
    with pytest.raises(check.Rejected, match="across Tmid"):
        check.verify(item, p.directions["8r"], p, [F(1)])


def test_two_identical_reactants():
    """0.8 k_lim(A+B) for A+A: above the limit for n^2/2 pairs, below the one without the factor 1/2."""
    line = f"A+A=>D2 {0.8 * k_lim(1000):.12E} 0E0 0E0"
    for half, expected in ((True, "REFUTED"), (False, "VERIFIED")):
        definition = {"integral": "(2,2)*", "half_for_identical": half}
        p = problem(line, 900, 1100, definition)
        assert items(p, 1)["8f"]["verdicts"] == {"1": expected}
        assert ("NO factor 1/2" in " ".join(check.assumptions(definition, "KELVINS"))) == (not half)


def test_duplicates_are_summed():
    """Each line is below the limit and the sum is not; a negative A brings a sum below it; k < 0 is below any limit."""
    a = k_lim(1000)
    both = "A+B=>D2 {:.12E} 0E0 0E0\nDUPLICATE\nA+B=>D2 {:.12E} 0E0 0E0\nDUPLICATE"
    for first, second, expected in ((0.7, 0.7, "REFUTED"), (1.7, -1.0, "VERIFIED"), (0.7, -1.0, "VERIFIED")):
        p = problem(both.format(first * a, second * a), 900, 1100)
        assert list(p.directions) == ["8f+10f"]
        (item,) = items(p, 1).values()
        assert item["verdicts"] == {"1": expected}
    assert item["low"] == "0"


def test_explicit_reverse_is_not_taken_from_thermo():
    p = problem(f"A+B=C+C 1E0 0E0 0E0\nREV/{k_lim(1000):.12E} 0E0 0E0/", 900, 1100)
    found = items(p, 1)
    assert [(i["class"], i["verdicts"]["1"]) for i in found.values()] == [
        (check.FORWARD, "VERIFIED"), (check.EXPLICIT, "REFUTED")]


def test_reverse_and_high_pressure_limit():
    """The reverse of a falloff reaction: the printed kinf over Kc, with Kc = p0/RT for A+B=D2 here."""
    p = problem("D2(+M)=A+B(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/", D2=("H   2", *[[5, 0, 0, 0, 0, 0, 0]] * 2))
    (direction,) = p.directions.values()
    assert (direction.label, direction.kind) == ("A+B(+M)=>D2(+M)", check.HIGH_PRESSURE)
    kc = 101325 / (8.31446261815324 * 1000) * 1e-6  # of D2=A+B in mol/cm3
    assert float(check.Ratio(direction, p).at(F(1000))) == pytest.approx(log(1e13 / kc / k_lim(1000)), abs=1e-10)


@pytest.mark.parametrize("assumptions", [check.assumptions, collision_total_check.assumptions])
def test_the_rule_for_a_printed_zero_is_stated(assumptions):
    """n = 0e1 is taken as exact, although half a unit in its last digit is 5. The reports must say so."""
    rule = "A zero printed with an exponent is exactly zero; a zero printed without one keeps its rounding interval."
    assert sum(rule in text for text in assumptions(check.DEFINITION, "KELVINS")) == 1


def test_only_a_refuted_item_counts_as_refuted_within_the_digits():
    """The certificate of the search with low = 0 in place of the bound, and the witness within the digits kept."""
    p = problem(f"A+B=>D2 {3 * k_lim(1000):.12E} 0E0 0E0")
    item = items(p, 1)["8f"]
    assert check.count_lines([item])[1].split()[-1] == "1"
    item = {**item, "low": "0", "verdicts": {"1": "UNKNOWN"}}
    check.verify(item, p.directions["8f"], p, [F(1)])
    assert check.count_lines([item])[1].split() == ["forward", "1", "1", "0", "0", "1", "0"]


def test_within_the_digits():
    """1.0E+15 can be 0.95E+15. The limit is 9.1033e14 at 1000 K, and up to 3.4 % more for sigma = 3.05."""
    def digits(a, t=1000):
        p = problem(f"A+B=>D2 {a} 0E0 0E0", t, t + 1)
        return float(check.Ratio(p.directions["8f"], p).within_digits(F(t)))

    omega_low = k_lim(1000, 3.05e-10, 100.05)
    assert digits("1.0E+15") == pytest.approx(log(0.95e15 / omega_low), abs=1e-9)
    assert digits("1.00E+15") == pytest.approx(log(0.995e15 / omega_low), abs=1e-9)


@pytest.mark.parametrize("zero, exact", [("0.", False), ("0", False), ("0.0", False), ("0E0", True), ("0.00E+00", True)])
@pytest.mark.parametrize("line", ["A+B=>D2 {} 0E0", "C+C=A+B 1E0 0E0 0E0\nREV/{} 0E0/", "A+B(+M)=>D2(+M) {} 0E0\nLOW/1E16 0E0 0E0/"])
def test_a_duplicate_line_with_a_printed_zero_counts_within_the_digits(line, zero, exact):
    """3 k_lim(1000 K) = 2.7e15, and a second line that is 0 as printed. At T >= 900 K it can be -0.05 * 900^6 = -2.7e16, or ten
    times that. The old checker left it out of the sum and accepted REFUTED within digits for F = 1."""
    first, second = f"{3 * k_lim(1000):.12E} 0E0", f"{zero} 6."
    p = problem(f"{line.format(first)}\nDUP\n{line.format(second)}\nDUP", 900, 1100)
    item = next(item for item in items(p, 1).values() if item["direction"].startswith("A+B"))
    assert item["verdicts"] == {"1": "REFUTED"} and len(item["channels"]) == (1 if exact else 2)
    low = F(item["within_digits"]["low"])
    assert low > 2 if exact else low == 0
    assert (check.ZERO in [reason for *_, reason in p.excluded]) is exact


@pytest.mark.parametrize("units, energy", [("CAL/MOLE", "1000"), ("KCAL/MOLE", "1"), ("JOULES/MOLE", "4184"),
                                           ("KELVINS", str(4184 / 8.31446261815324))])
def test_energy_units(units, energy):
    """exp(-1000 cal/mol / (1.98720 cal/(mol K) * 500 K)) = exp(-1.00644)"""
    p = problem(f"A+B=>D2 1E10 0E0 {energy}", units=units)
    value = float(check.Ratio(p.directions["8f"], p).at(F(500)))
    assert value == pytest.approx(log(1e10 / k_lim(500)) - 1.006439, abs=1e-6)


@pytest.mark.parametrize("line, forward, reverse", [
    ("A+B=>D2 1E0 0E0 0E0", None, check.NO_REVERSE),
    ("A+B=D2 1E0 0E0 0E0", None, check.MOLECULES[0]),
    ("A+B+C=A+D2 1E0 0E0 0E0", check.MOLECULES[1], None),
    ("A+B+M=D2+M 1E0 0E0 0E0", check.THIRD_BODY, check.THIRD_BODY),
    ("A+B=C+C 1E0 0E0 0E0\nREV/0E0 0E0 0E0/", None, check.ZERO),
    ("A+B=D2 1E0 0E0 0E0\nPLOG/1E0 1E0 0E0 0E0/\nPLOG/2E0 1E0 0E0 0E0/", None, check.MOLECULES[0]),
    ("A+B(+M)=D2(+M) 1E0 0E0 0E0\nHIGH/1E0 0E0 0E0/", check.OTHER_PRESSURE, check.OTHER_PRESSURE),
    ("A+B(+M)=D2(+M) 1E0 0E0 0E0", check.NO_LOW, check.NO_LOW),
    ("A+B(+M)=>D2(+M) 1E0 0E0 0E0\nA/2/", check.NO_LOW, check.NO_REVERSE),
    ("A+B(+C)=D2(+C) 1E0 0E0 0E0\nTROE/0.5 1E2 1E3/", check.NO_LOW, check.NO_LOW),
    ("A+B=C+C 1E0 0E0 0E0\nFORD/A 0.5/", ORDERS, ORDERS),
    ("A+B=C+C 1E0 0E0 0E0\nLT/1E0 1E0/", RATE_FORM, RATE_FORM),
    ("1.5A+0.5B=D2 1E0 0E0 0E0", check.FRACTIONAL, check.MOLECULES[0]),
    ("A+B=C+D2 1E0 0E0 0E0", None, UNBALANCED),
    ("P++E=A 1E0 0E0 0E0", check.CHARGED, check.MOLECULES[0])])
def test_what_is_not_tested(line, forward, reverse):
    p = problem(line)
    reasons = {way: reason for _, way, _, reason in p.excluded}
    assert (reasons.get("f"), reasons.get("r")) == (forward, reverse)
    assert len(p.directions) + len(p.excluded) == 2


def test_missing_data_are_reasons():
    line = "A+B=C+C 1E0 0E0 0E0"
    for transport, reason in ((TRANSPORT.replace("A ", "X ", 1), "no transport data"),
                              (TRANSPORT + "A 0 101.0 3.0 0 0 0\n", "several transport entries that differ"),
                              (TRANSPORT.replace("A   0  100.0", "A   0    0.0"), "eps or sigma is not positive")):
        p = problem(line, transport=transport)
        assert list(p.directions) == ["8r"] and p.excluded[0][3] == check.TRANSPORT + reason
    p = problem(line, first=200)  # the thermo data begin at 300 K, and only Kc needs them
    assert list(p.directions) == ["8f"] and p.excluded[0][3] == check.THERMO_RANGE
    assert problem(line, first=20).outside_fit() == ["8f"] and problem(line).outside_fit() == []


# --- The transport reader ---

def test_a_species_that_is_not_a_gas_has_no_collision_limit_and_no_kc():
    """As a reactant it excludes both directions, one for the limit and one for Kc. As a product only the one from Kc."""
    p = problem("A+B=C+D2 1E0 0E0 0E0\nA+B=>C+D2 1E0 0E0 0E0", D2=("H   1", 0, 0))
    assert [e[:2] for e in p.excluded] == [(9, "r")] and list(p.directions) == ["8f+9f", "8r"]

    def excluded(name, phase):
        other = check.Problem(p.mechanism, with_phase(p.thermo, name, phase), p.transport, p.first, p.last)
        return [(line, way) for line, way, _, reason in other.excluded if reason == NOT_GAS], list(other.directions)

    for phase in "LS":
        assert excluded("A", phase) == ([(8, "f"), (8, "r"), (9, "f")], [])
        assert excluded("D2", phase) == ([(8, "r")], ["8f+9f"])
    assert excluded("A", "") == excluded("P+", "S") == ([], ["8f+9f", "8r"])


def test_transport_reader():
    text = """TRANSPORT
note between the entries
A 0 100.0 3.0 0.0 0.0 0.0 free text
b 1 90. 2.5 0 0 0   ! comment
A 0 100.00 3.00 1.0 0.0 0.0
C 2 80. 2.5 0 0
D 7 80. 2.5 0 0 0
E 2 80. 2.5 0 0 0
E 2 81. 2.5 0 0 0
END
F 2 80. 2.5 0 0 0
"""
    data = read_transport(text)
    entry, reason = data.find("A")
    assert (entry.line, entry.eps.value, entry.sigma.value, reason) == (3, 100, 3, None)
    assert data.find("B")[0].eps.value == 90  # case is ignored if one name fits
    assert [data.find(name)[1] for name in "CDEF"] == [
        "a transport line of this name cannot be read", "a transport line of this name cannot be read",
        "several transport entries that differ", "no transport data"]
    assert "3 lines are not transport entries" in data.remarks[0]
    assert "2 species with several transport entries: A, E" in data.remarks[1] and data.remarks[1].endswith(": E")


def test_transport_section_of_a_combined_file():
    """Nothing before TRANSPORT counts, not even a line that looks like an entry, and nothing after END."""
    text = "SPECIES\nA B\nEND\nA 0 1. 1. 0 0 0\nTRANSPORT ALL\nA 0 100. 3. 0 0 0\nEND\nREACTIONS\nA=B 1 0 0\nEND\n"
    data = read_transport(text)
    assert [(e.line, e.eps.value) for e in data.entries["A"]] == [(6, 100)] and not data.remarks
    with pytest.raises(ReadError, match="second TRANSPORT"):
        read_transport("TRANSPORT\n" + text)


def test_lines_after_the_end_of_a_transport_file_are_listed():
    data = read_transport("A 0 100. 3. 0 0 0\nEND\nA 0 200. 3. 0 0 0\n")
    assert data.find("A")[0].eps.value == 100
    assert data.remarks == ("IGNORED 1 lines after the END of the transport entries: line 3: 'A 0 200. 3. 0 0 0'",)


# --- Certificates ---

def run(*args):
    return subprocess.run([sys.executable, "-m", *map(str, args)], capture_output=True, text=True)


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    folder = tmp_path_factory.mktemp("collision")
    mechanism = f"A+B=>D2 {hump(1.5)}\nA+B=C+C {k_lim(1000) / 100:.6E} 0E0 0E0"
    contents = {"mech.txt": mechanism_text(mechanism), "therm.txt": thermo_text(), "tran.txt": TRANSPORT}
    for name, text in contents.items():
        (folder / name).write_text(text)
    return [folder / name for name in contents]


@pytest.fixture(scope="module")
def written(files):
    out = files[0].with_name("certificate.json")
    done = run("chemcert", "collision", *files, "--range", 300, 3000, "--factor", 1, 2, "--out", out)
    assert done.returncode == 0, done.stderr
    assert "1 (8f)" in done.stdout.replace("  ", " ")  # missed at the two ends
    return out


def test_command_and_checker(files, written):
    checked = run("chemcert.collision_check", written, *files)
    assert checked.returncode == 0 and "OK: every certificate checks" in checked.stdout


def change(cert, name, **values):
    next(i for i in cert["items"] if i["channels"] == [name]).update(values)


def refuted(cert):
    return next(i for i in cert["items"] if i["channels"] == ["8f"])


TAMPERING = {
    "gap": (lambda c: refuted(c)["nodes"].pop(), "the pieces miss the range"),
    "gap at the start": (lambda c: refuted(c)["nodes"].pop(0), "the pieces miss the range"),
    "nodes out of order": (lambda c: refuted(c)["nodes"].insert(0, "300"), "not increasing"),
    "too few nodes": (lambda c: refuted(c).update(nodes=["300", "3000"]), "upper bound is not proved"),
    "witness outside": (lambda c: refuted(c).update(T="3001"), "outside the range"),
    "witness elsewhere": (lambda c: refuted(c).update(T="300"), "does not reach the lower bound"),
    "upper bound": (lambda c: refuted(c).update(high="14e-1", low="1"), "upper bound is not proved"),
    "verdict": (lambda c: refuted(c).update(verdicts={"1": "VERIFIED", "2": "VERIFIED"}), "do not follow"),
    "digits": (lambda c: refuted(c).update(within_digits=None), "within_digits is missing"),
    "digits bound": (lambda c: refuted(c)["within_digits"].update(low="2"), "within the digits"),
    "direction": (lambda c: refuted(c).update(direction="A+B=>C+C"), "wrong direction"),
    "class": (lambda c: refuted(c).update({"class": "explicit reverse"}), "wrong direction or class"),
    "channels": (lambda c: refuted(c).update(channels=["8r"]), "not a direction that is tested"),
    "swapped": (lambda c: (change(c, "9f", channels=["x"]), change(c, "9r", channels=["9f"]),
                           change(c, "x", channels=["9r"])), "wrong direction"),
    "missing": (lambda c: c["items"].pop(), "no certificate"),
    "twice": (lambda c: c["items"].append(copy.deepcopy(c["items"][0])), "given twice"),
    "factor": (lambda c: c.update(factors=["1/2", "2"]), "do not follow"),
    "negative factor": (lambda c: c.update(factors=["-1"]), "must be positive"),
    "range": (lambda c: c.update(range=["300", "3500"]), "the pieces miss the range"),
    "claim": (lambda c: c.update(claim="k <= k_lim"), "unknown claim"),
    "assumptions": (lambda c: c["assumptions"].pop(), "assumptions"),
    "definition": (lambda c: c["definition"].update(half_for_identical=False), "assumptions"),
    "an unused NaN": (lambda c: c.update(unused=float("nan")), "not JSON"),
    "definition as a list of pairs": (lambda c: c.update(definition=[*map(list, c["definition"].items())]),
                                      "the definition is not an object"),
    "integral": (lambda c: c["definition"].update(integral="(3,3)*"), "unknown definition"),
    **{f"{name} hash": (lambda c, k=f"{name}_sha256": c.update({k: "0" * 64}), f"different {name}_sha256")
       for name in ("reactions", "input", "transport")}}


@pytest.mark.parametrize("path", [
    ("range", 1), ("factors", 0), ("items", 0, "low"), ("items", 0, "high"), ("items", 0, "T"), ("items", 0, "nodes", 0),
    ("items", 0, "within_digits", "low"), ("items", 0, "within_digits", "T")])
def test_numbers_in_an_unusual_form_are_rejected(path, files, written, tmp_path):
    cert = json.loads(written.read_text())
    place = next(i for i, item in enumerate(cert["items"]) if item["within_digits"] and isinstance(item["nodes"], list))
    path = tuple(place if key == 0 and path[k - 1] == "items" else key for k, key in enumerate(path))
    for value in misspelt(get_at(cert, path)):
        if path[-1] == "high" and value is None:
            continue  # no upper bound
        changed = json.loads(written.read_text())
        set_at(changed, path, value)
        (tmp_path / "changed.json").write_text(json.dumps(changed))
        _, found, _ = check.check_file(tmp_path / "changed.json", *files)
        assert any("is not a string" in text or "must be strings" in text for text in found), (value, found)


@pytest.mark.parametrize("name", TAMPERING)
def test_altered_certificates_are_rejected(name, files, written, tmp_path):
    alter, complaint = TAMPERING[name]
    cert = json.loads(written.read_text())
    alter(cert)
    path = tmp_path / "altered.json"
    path.write_text(json.dumps(cert))
    _, problems, _ = check.check_file(path, *files)
    assert problems and any(complaint in text for text in problems), problems


def test_checker_exit_code(files, written, tmp_path):
    cert = json.loads(written.read_text())
    cert["items"].pop()
    path = tmp_path / "altered.json"
    path.write_text(json.dumps(cert))
    checked = run("chemcert.collision_check", path, *files)
    assert checked.returncode == 1 and "FAILED: 1 problems" in checked.stdout


@pytest.mark.parametrize("data, complaint", NOT_A_CERTIFICATE)
def test_a_file_that_is_no_certificate_is_rejected(data, complaint, files, tmp_path):
    (tmp_path / "broken.json").write_bytes(data)
    checked = run("chemcert.collision_check", tmp_path / "broken.json", *files)
    assert checked.returncode == 1 and not checked.stderr, checked.stderr
    assert "REJECTED" in checked.stdout and complaint in checked.stdout and "FAILED: 1 problems" in checked.stdout


def test_certificate_holds_every_tested_direction():
    p = problem("A+B=C+C 1E0 0E0 0E0\nA+B=>D2 1E0 0E0 0E0")
    assert ["+".join(i["channels"]) for i in certificate(p, [F(1)])["items"]] == list(p.directions) == ["8f", "8r", "9f"]


def test_checker_prints_what_the_verdicts_rest_on(files, tmp_path):
    out = tmp_path / "weaker.json"
    done = run("chemcert", "collision", *files, "--range", 300, 3000, "--factor", "3/2", "--no-half", "--out", out)
    assert done.returncode == 0, done.stderr
    printed = run("chemcert.collision_check", out, *files).stdout
    for text in ("Range 300 to 3000 K, F = 3/2", "NO factor 1/2 for two identical", "Omega(2,2)*", "1 cal = 4.184 J"):
        assert text in printed, text


def test_pressures_without_plog_lines_are_rejected(files, written, tmp_path):
    for key, value in (("P", "1"), ("positive", {}), ("not_positive", {"8f 1": "300"})):
        cert = json.loads(written.read_text())
        refuted(cert)[key] = value
        (tmp_path / "changed.json").write_text(json.dumps(cert))
        _, found, _ = check.check_file(tmp_path / "changed.json", *files)
        assert any("no PLOG line" in text for text in found), key


def test_high_pressure_limits_with_different_colliders_are_named():
    line = "A+B(+{0})=D2(+{0}) 1E10 0E0 0E0\nLOW/1E10 0E0 0E0/\nDUPLICATE"
    p = problem(line.format("M") + "\n" + line.format("C"))
    assert any("8f+11f" in text and "colliders M, C" in text for text in check.input_lines(p)), check.input_lines(p)
    p = problem(line.format("M") + "\n" + line.format("M"))
    assert not any("colliders" in text for text in check.input_lines(p))
