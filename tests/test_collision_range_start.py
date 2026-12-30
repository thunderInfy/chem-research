"""A range that starts at a Tmid. At that one T the data below Tmid count, and no piece of the range uses them."""

from fractions import Fraction as F

import pytest

from chemcert import collision_check as single, collision_total_check as total
from chemcert.check import MAX_LENGTH
from chemcert.collision_search import certify
from chemcert.collision_total import certify_bounded, certify_total
from test_collision import FLAT, problem
from test_collision_total import flat

SMOOTH = {"C": ("H   1", FLAT, FLAT), "D2": ("H   2", FLAT, FLAT)}
JUMP = {"C": ("H   1", FLAT, [*FLAT[:6], -10]),  # below 1000 K and at it C+C => A+B is faster by a factor of e^20,
        "D2": ("H   2", FLAT, [*FLAT[:6], 10])}  # and A+B(+M) => D2(+M) by e^10
SLOW = f"A+B=C+C {flat(0.1)}"
PLOG = f"{SLOW}\nPLOG/1E0 {flat(0.1)}/\nPLOG/1E1 {flat(0.05)}/"
FALLOFF = "D2(+M)=A+B(+M) 1E14 0E0 0E0\nLOW/1E21 0E0 0E0/"


def direction(p):
    return p.directions["8r"], certify, single.verify


def pair(p):
    return next(s for s in total.Totals(p).sums.values() if "8r" in [c.name for c in s.channels]), certify_total, total.verify


def every_pressure(p):
    return next(iter(total.Totals(p).bounded.values())), certify_bounded, total.verify_bounded


CASES = {"a direction": (direction, SLOW), "a direction with PLOG": (direction, PLOG), "a pair": (pair, SLOW),
         "a pair with PLOG": (pair, PLOG), "every pressure": (every_pressure, FALLOFF)}


@pytest.mark.parametrize("name", CASES)
def test_the_start_counts_with_the_data_below_tmid(name):
    """The certificate for thermo data without the jump proves the bound above 1000 K, but not at 1000 K."""
    claim_of, lines = CASES[name]
    for first, complaint in ((1000, "is not proved at 1000 K, the start of the range"), (999, r"is not proved on \[999, ")):
        good, bad = (problem(lines, first, 1001, **thermo) for thermo in (SMOOTH, JUMP))
        claim, search, verify = claim_of(good)
        item = search(claim, good, [F(10**6)])
        verify(item, claim, good, [F(10**6)])
        assert item["verdicts"] == {"1000000": "VERIFIED"}
        with pytest.raises(single.Rejected, match=complaint):
            verify(item, claim_of(bad)[0], bad, [F(10**6)])


@pytest.mark.parametrize("name", CASES)
def test_the_search_finds_the_value_at_the_start(name):
    claim_of, lines = CASES[name]
    p = problem(lines, 1000, 1001, **JUMP)
    claim, search, verify = claim_of(p)
    item = search(claim, p, [F(1)])
    verify(item, claim, p, [F(1)])
    assert item["verdicts"]["1"] != "VERIFIED" and F(item["high"]) > 10


def test_the_assumptions_state_the_rule():
    assert any("at T = Tmid the coefficients for low T" in text for text in single.assumptions(single.DEFINITION, "KELVINS"))


LONG = "999." + "0" * (MAX_LENGTH - 5) + "1"  # the longest number that a certificate may have


@pytest.mark.parametrize("name", CASES)
def test_a_node_with_many_digits(name):
    """It is a rational like any other. With the wrong thermo data the item is rejected for the right reason. One digit more is refused."""
    claim_of, lines = CASES[name]
    good, bad = (problem(lines, 999, 1001, **thermo) for thermo in (SMOOTH, JUMP))
    claim, search, verify = claim_of(good)
    item = search(claim, good, [F(10**6)])
    slices = item["nodes"] if type(item["nodes"]) is dict else None

    def put(long):
        nodes = ["999", long, "1000", "1001"]
        item["nodes"] = nodes if slices is None else dict.fromkeys(slices, nodes)

    put(LONG.replace(".", ".0"))
    with pytest.raises(single.Rejected, match=f"has more than {MAX_LENGTH} characters"):
        verify(item, claim, good, [F(10**6)])
    put(LONG)
    verify(item, claim, good, [F(10**6)])
    with pytest.raises(single.Rejected, match=r"is not proved on \[999, 999\.0"):
        verify(item, claim_of(bad)[0], bad, [F(10**6)])
