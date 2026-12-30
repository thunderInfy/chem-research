"""The points of the third reading of the collision checkers. Its fixtures, shortened, on the made-up species of made_up.py."""
from fractions import Fraction as F
from pathlib import Path

import pytest
from made_up import mechanism_text, thermo_text
from test_collision import TRANSPORT

from chemcert import collision_check as check
from chemcert import collision_total_check as total
from chemcert.collision_search import certify, witness
from chemcert.collision_total import certify_bounded, certify_total
from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin
from chemcert.transport import read_transport

ATOM = "H   1", 0, 0
WIDE, FINE = "0 100.0 3. 0 0 0", "0 100.0 3.000 0 0 0"  # the same values, sigma to 1 and to 4 digits


def problem(reactions, transport=TRANSPORT, species="", **thermo):
    """At 1000 to 1001 K, with these species besides those of made_up.py."""
    text = mechanism_text(reactions).replace("SPECIES\n", f"SPECIES\n{species} ", 1)
    return check.Problem(read_mechanism(text), read_chemkin(thermo_text(**thermo)), read_transport(transport), F(1000), F(1001))


# --- Several transport entries that could be the one of a species ---

def of_aa(*entries):
    return problem("aa+aa=>D2 5E14 0E0 0E0", TRANSPORT + "\n".join(entries), "aa", aa=ATOM)


@pytest.mark.parametrize("second", [FINE, WIDE, "0 100.0 4.000 0 0 0"])
def test_two_names_that_fit_ignoring_case_are_no_data(second):
    """Also if their values agree, and in either order."""
    for entries in ((f"Aa {FINE}", f"aA {second}"), (f"aA {second}", f"Aa {FINE}")):
        p = of_aa(*entries)
        assert p.transport.find("aa") == (None, "several names fit")
        assert not p.directions and p.excluded[0][-1] == check.TRANSPORT + "several names fit"


def test_an_exact_name_comes_before_the_others():
    p = of_aa(f"Aa {WIDE}", f"aa {FINE}", f"aA {WIDE}")
    assert p.transport.find("aa")[0].sigma.text == "3.000" and len(p.directions) == 1
    assert not any("ignoring case" in line for line in check.input_lines(p))


@pytest.mark.parametrize("name", ["aa", "AA"])
def test_entries_with_equal_values_count_with_the_digits_of_all(name):
    """k/k_lim is 1.10 as printed and with sigma to 4 digits, and can be 0.8 if sigma is 3 to one digit. The order of the
    entries in the file decides nothing."""
    alone = of_aa(f"{name} {WIDE}")
    (direction,) = alone.directions.values()
    expected = certify(direction, alone, [F(1)])
    assert expected["verdicts"] == {"1": "REFUTED"} and F(expected["within_digits"]["low"]) < 1
    for entries in ((WIDE, FINE), (FINE, WIDE), (FINE, WIDE, FINE)):
        p = of_aa(*(f"{name} {x}" for x in entries))
        (direction,) = p.directions.values()
        item = certify(direction, p, [F(1)])
        assert item == expected
        check.verify(item, direction, p, [F(1)])
        item["within_digits"]["low"] = "1.05"
        with pytest.raises(check.Rejected, match="within the digits k/k_lim can be below the bound"):
            check.verify(item, direction, p, [F(1)])


def test_the_digits_of_eps_count_too():
    """The widest interval of each number, here from different entries."""
    both = of_aa("aa 0 100.0 3. 0 0 0", "aa 0 1E2 3.000 0 0 0")
    widest = of_aa("aa 0 1E2 3. 0 0 0")
    found = [certify(*p.directions.values(), p, [F(1)])["within_digits"] for p in (both, widest)]
    assert found[0] == found[1]


def test_a_match_that_ignores_case_is_printed():
    lines = check.input_lines(of_aa(f"AA {FINE}", f"C2H {FINE}"))
    assert "Reader: 1 species have their transport data from the one name that fits ignoring case: aa from AA" in lines


# --- P -> 0 is not [M] -> 0 ---

def test_the_class_of_low_pressure_is_about_p():
    """In pure D2 the third-body line has [M] = 0 at every pressure, but the PLOG line has the rate of its lowest pressure only as
    P -> 0: at 2 atm it has another one, 2e15 times smaller."""
    p = problem("A+B=>D2 1 0 0\nPLOG /1 2E15 0 0/\nPLOG /2 1 0 0/\nA+B+M=>D2+M 1 0 0\nD2 /0/")
    sums = total.Totals(p)
    (pair,) = sums.sums.values()
    assert pair.kind == total.LOW_DENSITY == "complete for P -> 0" and pair.left_out[0][-1] == "third body, vanishes as P -> 0"
    item = certify_total(pair, p, [F(1)])
    total.verify(item, pair, p, [F(1)])
    assert item["verdicts"] == {"1": "REFUTED"} and item["P"] == "1"
    assert check.Ratio(pair.slices()["2"][0], p).at(F(1000)) < -30
    assert "as P -> 0 at fixed T and composition" in total.MEANING[total.LOW_DENSITY]
    texts = [*total.MEANING.values(), *total.CLASSES, total.FALLOFF, total.COLLIDER, total.FALLOFF_UNKNOWN, *total.input_lines(sums)]
    assert not any("[M] -> 0" in text for text in texts)


# --- Masses that are not positive ---

@pytest.mark.parametrize("card, reason", [
    ("H  -2", "the mass of a reactant is not positive"), ("H 667N -48", "the mass of a reactant is not positive"), ("H   1", None)])
def test_each_mass_must_be_positive(card, reason):
    """With -2 H and 1 H the reduced mass is that of 2 H, so k_lim looked like a number. 667 H weigh as much as 48 N."""
    p = problem("A+B=>D2 1E14 0E0 0E0", A=(card, 0, 0), B=ATOM)
    pairs = total.Totals(p)
    if reason is None:
        assert len(p.directions) == len(pairs.sums) == 1
        return
    assert not p.directions and p.excluded[0][-1] == reason
    assert not pairs.sums and [list(x) for x in pairs.no_limit] == [["A + B", reason]]


# --- What a witness says ---

def test_a_witness_names_the_only_collider_of_a_line():
    """In pure C: the first line counts C alone, the second D2 alone, so its rate is 0, and the third every gas. A printed REV rate
    does not depend on the gas."""
    p = problem("""A+B(+C)=>D2(+C) 1E16 0 0\nLOW /1E22 0 0/\nDUP\nA+B(+D2)=>D2(+D2) 1E16 0 0\nLOW /1E22 0 0/\nDUP
A+B(+M)=>D2(+M) 1E16 0 0\nLOW /1E22 0 0/\nDUP\nD2(+C)=A+A(+C) 1E16 0 0\nLOW /1E22 0 0/\nREV /1E16 0 0/""")
    items = [witness(d, p, [F(1)], "C", ["1"]) for d in p.falloffs().values()]
    lines = [line for line in check.witness_lines(items, "C", ["1"], p.only_colliders()) if "REFUTED at" in line]
    names = [str(r.line) for r in p.mechanism.reactions]
    (three,) = (line for line in lines if f"{names[0]}f" in line)
    assert three.endswith(f" ({names[0]}f: C is the only collider; {names[1]}f: D2 is the only collider, so its rate is 0 here)")
    (reverse,) = (line for line in lines if f"{names[3]}r" in line)
    assert "collider" not in reverse


def test_the_claim_about_a_pressure_is_the_one_that_a_witness_refutes():
    assert check.WITNESS_CLAIM.startswith("k(T, P) <= F k_lim(T) at every T in the range")
    assert "REFUTED: this is false, for at the point given k(T, P) > F k_lim(T)." in check.WITNESS_CLAIM


# --- UNKNOWN without a bound ---

@pytest.mark.parametrize("line", ["A+B=>D2 1 0 0", "A+B(+M)=>D2(+M) 1 0 0\nLOW /1 0 0/"])
def test_unknown_needs_no_bound(line):
    """A certificate may give no bound, for each kind of line, and then says UNKNOWN. It may give no pieces for a bound that is
    not there, and no VERIFIED."""
    p = problem(line)
    if "LOW" in line:
        (thing,), make, verify = total.Totals(p).bounded.values(), certify_bounded, total.verify_bounded
    else:
        (thing,), make, verify = p.directions.values(), certify, check.verify
    item = make(thing, p, [F(1)])
    assert item["verdicts"] == {"1": "VERIFIED"}
    nodes, item = item["nodes"], {**item, "high": None, "nodes": None, "verdicts": {"1": "UNKNOWN"}}
    verify(item, thing, p, [F(1)])
    for changes, complaint in (({"nodes": nodes}, "pieces without an upper bound"), ({"verdicts": {"1": "VERIFIED"}}, "do not follow")):
        with pytest.raises(check.Rejected, match=complaint):
            verify({**item, **changes}, thing, p, [F(1)])


# --- What a REFUTED sum leaves out ---

@pytest.mark.parametrize("more, expected", [
    ("", ["REFUTED at F = 1, 2: A + B [complete], 1000 K: nothing is left out, so it holds for the total, at every pressure"]),
    ("A+B+M=>D2+M 1 0 0", ["REFUTED at F = 1, 2: A + B [complete for P -> 0], 1000 K: at this T it extends to the total, at every pressure",
                           "  left out  {}f: A+B+M=>D2+M (third body, vanishes as P -> 0)"]),
    ("A+B+M=>D2+M -1 0 0", ["REFUTED at F = 1, 2: A + B [complete for P -> 0], 1000 K: not shown for the total at every pressure, because a "
                            "left-out rate is not proved to be defined and >= 0 at this T",
                            "  left out  {}f: A+B+M=>D2+M (third body, vanishes as P -> 0)"])])
def test_the_total_names_what_a_refuted_sum_leaves_out(more, expected):
    p = problem(f"A+B=>D2 1E16 0 0\n{more}")
    sums = total.Totals(p)
    items = [certify_total(pair, p, [F(1), F(2), F(10**6)]) for pair in sums.sums.values()]
    line = p.mechanism.reactions[-1].line
    assert total.refuted_lines(items, sums) == [text.format(line) for text in expected]


def test_the_total_says_at_which_pressure_a_sum_is_refuted():
    p = problem("A+B=>D2 1 0 0\nPLOG /1 1E16 0 0/\nPLOG /2 1 0 0/")
    sums = total.Totals(p)
    items = [certify_total(pair, p, [F(1)]) for pair in sums.sums.values()]
    assert total.refuted_lines(items, sums) == [
        "REFUTED at F = 1: A + B [complete], 1000 K, 1 atm: nothing is left out, so it holds for the total, at this P"]


def test_a_sum_of_printed_constants_is_not_about_the_total():
    p = problem("A+B(+M)=>D2(+M) 1E16 0 0\nLOW /1E22 0 0/")
    sums = total.Totals(p)
    (item,) = (certify_total(pair, p, [F(1)]) for pair in sums.sums.values())
    assert total.refuted_lines([item], sums) == [
        "REFUTED at F = 1: A + B [with high-pressure limits], 1000 K: about the sum of these printed constants, not about the total"]


def test_the_claims_say_at_which_temperature_a_sum_extends():
    text = (Path(__file__).resolve().parents[1] / "notes/claims.md").read_text()
    assert "A REFUTED sum extends to the total at that temperature if" in text
