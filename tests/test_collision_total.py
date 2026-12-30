"""All reactions of A + B together against the collision limit, on made-up mechanisms, and tampering with the certificates.

Species as in test_collision: A, B and C have the mass of one H atom, D2 that of two, and every Kc of A+B=C+C is 1."""
import copy
import json
from dataclasses import replace
from fractions import Fraction as F
from math import exp

import pytest
from made_up import NOT_A_CERTIFICATE, get_at, mechanism_text, misspelt, set_at, thermo_text, with_phase
from test_collision import TRANSPORT, k_lim, problem, run

from chemcert import collision_check, falloff, mechanism
from chemcert import collision_total_check as check
from chemcert.balance_check import ball
from chemcert.collision import missed
from chemcert.collision_total import certify_bounded, certify_total, only_in_total, shares
from chemcert.reader import read_chemkin

FALLOFF = "A+B(+M)=>D2(+M) {:.12E} 0E0 0E0\nLOW/1E16 0E0 0E0/"


def flat(share):
    """A rate constant that is this share of k_lim(A+B) at 1000 K, and nearly so from 900 to 1100 K."""
    return f"{share * k_lim(1000):.12E} 0E0 0E0"


def hump(peak, at):
    """A rate constant with k/k_lim = peak at this T, near its maximum."""
    return f"{peak * k_lim(at) / (at**-5 * exp(-5)):.12E} -5E0 {5 * at}E0"


def totals(reactions, first=900, last=1100, **options):
    return check.Totals(problem(reactions, first, last, **options))


def extends(sums, name="8f", *temperatures):
    """Whether REFUTED at 1000 K, or at each of these temperatures, extends from this sum to the total."""
    found = [sums.sums[name].extends(sums.problem, F(t)) for t in temperatures or [1000]]
    return found if temperatures else found[0]


def items(sums, *factors):
    """{(pair, class): item}, each accepted by the checker."""
    factors, found = [F(f) for f in factors], {}
    for pair in sums.sums.values():
        item = certify_total(pair, sums.problem, factors)
        check.verify(item, pair, sums.problem, factors)
        found[item["direction"], item["class"]] = item
    return found


# --- The sum ---

def test_two_channels_exceed_the_limit_only_together():
    sums = totals(f"A+B=>D2 {flat(0.7)}\nB+A=>C+C {flat(0.7)}")
    found = items(sums, 1, 2)
    (item,) = found.values()
    assert item["channels"] == ["8f", "9f"] and item["direction"] == "A + B" and item["class"] == check.COMPLETE
    assert item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"}
    new = only_in_total(list(found.values()), sums.problem, [F(1), F(2)])
    ((total, singles),) = new["1"]
    assert total is item and new["2"] == []
    assert [s["verdicts"]["1"] for s in singles] == ["VERIFIED", "VERIFIED"]
    assert dict(shares(sums.sums["8f+9f"], sums.problem, F(1000))) == pytest.approx({"8f": 0.7, "9f": 0.7})


def test_not_new_if_one_direction_exceeds_it_alone():
    sums = totals(f"A+B=>D2 {flat(1.2)}\nA+B=>C+C {flat(0.7)}")
    assert only_in_total(list(items(sums, 1).values()), sums.problem, [F(1)]) == {"1": []}


def test_above_only_between_two_peaks():
    """The channels peak at 800 and 1250 K with 0.75 k_lim. The sum is above k_lim between them and below at both ends."""
    sums = totals(f"A+B=>D2 {hump(0.75, 800)}\nA+B=>C+C {hump(0.75, 1250)}", 300, 3000)
    (item,) = items(sums, 1, 2).values()
    assert item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"} and 800 < F(item["T"]) < 1250
    assert missed([item], sums.problem, [F(300), F(3000)], sums.sums) == {"1": ["8f+9f"]}
    assert len(only_in_total([item], sums.problem, [F(1)])["1"]) == 1


def test_a_reaction_written_both_ways_counts_once_per_line():
    """Kc = 1, so each line gives its k in both directions."""
    sums = totals(f"A+B=C+C {flat(0.3)}\nC+C=A+B {flat(0.1)}")
    assert {pair.label: [c.name for c in pair.channels] for pair in sums.sums.values()} == {
        "A + B": ["8f", "9r"], "C + C": ["8r", "9f"]}
    for name, share in (("8f+9r", 0.4), ("8r+9f", 0.8)):  # C + C has the factor 1/2 in the limit
        ratio = collision_check.Ratio(sums.sums[name], sums.problem).at(F(1000))
        assert exp(float(ratio)) == pytest.approx(share, rel=1e-9)


def test_two_identical_reactants():
    """0.3 + 0.3 of k_lim(A+B) is 1.2 of the limit for A + A."""
    (item,) = items(totals(f"A+A=>D2 {flat(0.3)}\nA+A=>C+C {flat(0.3)}"), 1).values()
    assert item["direction"] == "A + A" and item["verdicts"] == {"1": "REFUTED"}
    assert float(F(item["low"])) == pytest.approx(1.2, rel=0.05)


def test_negative_duplicate_is_part_of_the_sum():
    lines = f"A+B=>D2 {flat(0.9)}\nDUPLICATE\nA+B=>D2 {flat(-0.4)}\nDUPLICATE\nA+B=>C+C {flat(0.4)}"
    (item,) = items(totals(lines), 1).values()
    assert item["channels"] == ["8f", "10f", "12f"] and item["verdicts"] == {"1": "VERIFIED"}


def test_a_direction_that_returns_its_reactants_is_listed():
    sums = totals(f"A+B=>D2 {flat(0.7)}\nA+B=>B+A {flat(0.7)}")
    (item,) = items(sums, 1).values()
    assert item["channels"] == ["8f"] and item["class"] == check.COMPLETE
    assert sums.not_reactions == [("9f", "A+B=>B+A")]


@pytest.mark.parametrize("line", ["A+B=>B+A {}", "A+B+M=>B+A+M {}", "A+B(+M)=>B+A(+M) {}\nLOW/1E16 0E0 0E0/"])
def test_a_line_without_a_net_change_takes_part_in_no_sum(line):
    """A negative rate of such a line would hide what the others do together."""
    sums = totals(f"A+B(+M)=>C+C(+M) {flat(2)}\nLOW/1E16 0E0 0E0/\nA+B=>D2 {flat(0.1)}\n{line.format(flat(-2))}")
    assert [name for name, _ in sums.not_reactions] == ["11f"]
    assert all("11f" not in name for name in [*sums.sums, *sums.bounded]) and not sums.not_bounded
    assert all(not pair.left_out or pair.left_out == (("8f", "A+B(+M)=>C+C(+M)", check.FALLOFF),) for pair in sums.sums.values())


def test_zero_coefficient_in_a_mechanism_from_elsewhere():
    """The reader refuses A+B=>A+B+0C, so we put the zero in afterwards."""
    p = problem(f"A+B=>D2 {flat(1.5)}\nA+B=>A+B {flat(-1)}", 900, 1100)
    first, second = p.mechanism.reactions
    p.mechanism = replace(p.mechanism, reactions=(first, replace(second, right={**second.right, "C": F(0)})))
    sums = check.Totals(p)
    assert list(sums.sums) == ["8f"] and [name for name, _ in sums.not_reactions] == ["9f"]


# --- What is left out ---

MAIN = f"A+B=>C+C {flat(0.7)}\n"


@pytest.mark.parametrize("line, kind, reasons", [
    ("", check.COMPLETE, []),
    ("A+D2=>B+D2 1E0 0E0 0E0", check.COMPLETE, []),  # another pair
    ("A+B=>C+C 0E0 0E0 0E0", check.COMPLETE, []),  # no rate
    ("A+B+M=>C+C+M 0E0 0E0 0E0\nC/2/", check.COMPLETE, []),
    ("D2(+M)=A+B(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/\nREV/0E0 0E0 0E0/", check.COMPLETE, []),  # REV stands alone
    # Not proved to be 0: without LOW there is no formula, and with it the formula is 0/0
    ("A+B(+M)=>C+C(+M) 0E0 0E0 0E0", check.INCOMPLETE, [collision_check.NO_LOW]),
    ("A+B(+M)=>C+C(+M) 0E0 0E0 0E0\nLOW/1E16 0E0 0E0/", check.INCOMPLETE, [check.ZERO_KINF]),
    ("A+B(+M)=>C+C(+M) 0E0 0E0 0E0\nLOW/0E0 0E0 0E0/", check.INCOMPLETE, [check.ZERO_KINF]),
    ("A+B(+M)=>C+C(+M) 0E0 0E0 0E0\nHIGH/1E16 0E0 0E0/", check.INCOMPLETE, [collision_check.OTHER_PRESSURE]),
    ("A+B=>C+C 0E0 0E0 0E0\nLT/1E0 1E0/", check.INCOMPLETE, None),
    (FALLOFF.format(1e14), check.LOW_DENSITY, [check.FALLOFF]),
    ("D2(+M)=A+B(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/", check.LOW_DENSITY, [check.FALLOFF]),
    ("A+B+M=>D2+M 1E16 0E0 0E0", check.LOW_DENSITY, [check.COLLIDER]),
    ("A+B+C=>D2+C 1E16 0E0 0E0", check.LOW_DENSITY, [check.COLLIDER]),
    ("A+B+A=>D2+A 1E16 0E0 0E0", check.LOW_DENSITY, [check.COLLIDER]),
    ("A+B=>D2 1E13 0E0 0E0\nPLOG/1E0 1E13 0E0 0E0/", check.INCOMPLETE, [mechanism.PLOG_ONE]),
    ("A+B=>D2 1E13 0E0 0E0\nPLOG/2E0 1E13 0E0 0E0/\nPLOG/1E0 1E13 0E0 0E0/", check.INCOMPLETE, [mechanism.PLOG_ORDER]),
    ("A+B+M=>D2+M 1E16 0E0 0E0\nPLOG/1E0 1E16 0E0 0E0/\nPLOG/2E0 1E16 0E0 0E0/\nC/2.0/", check.INCOMPLETE,
     [collision_check.PLOG_EFFICIENCIES]),
    ("A+B(+M)=>C+C(+M) 1E13 0E0 0E0\nHIGH/1E16 0E0 0E0/", check.INCOMPLETE, [collision_check.OTHER_PRESSURE]),
    ("A+B(+M)=>C+C(+M) 1E13 0E0 0E0", check.INCOMPLETE, [collision_check.NO_LOW]),
    ("A+B=>D2 1E13 0E0 0E0\nFORD/A 0.5/", check.INCOMPLETE, None),
    ("A+B=>D2 1E13 0E0 0E0\nLT/1E0 1E0/", check.INCOMPLETE, None),
    (FALLOFF.format(1e14) + "\nTROE/2E0 1E30 1E-30/", check.INCOMPLETE, [check.FALLOFF_UNKNOWN])])
def test_the_three_kinds(line, kind, reasons):
    sums = totals(MAIN + line)
    (pair,) = (p for p in sums.sums.values() if p.reactants == ("A", "B") and p.kind != check.AT_HIGH_PRESSURE)
    assert (pair.kind, [c.name for c in pair.channels]) == (kind, ["8f"])
    assert len(pair.left_out) == (kind != check.COMPLETE) and all(x[0][:-1] == "9" for x in pair.left_out)
    assert reasons is None or [reason for *_, reason in pair.left_out] == reasons


@pytest.mark.parametrize("low", ["", "LOW/1E16 0E0 0E0/"])
def test_a_falloff_line_with_a_kinf_of_0_blocks_every_claim_about_the_total(low):
    line = f"A+B(+M)=>C+C(+M) 0E0 0E0 0E0\n{low}"
    sums = totals(f"{MAIN}{FALLOFF.format(1e10)}\n{line}")
    assert {pair.kind for pair in sums.sums.values()} == {check.INCOMPLETE, check.AT_HIGH_PRESSURE}
    assert not sums.bounded and len(sums.not_bounded) == 1
    assert not any(extends(sums, name) for name in sums.sums)
    assert totals(line).only_left_out == [("A + B", "8f")]  # alone it is listed


def test_plog_with_m_on_both_sides_is_part_of_the_sum():
    """M is a label there. 0.7 + 0.5 is above the limit; the same line without M gives the same sum."""
    peak = f"{0.5 * k_lim(1000):.12E} 0E0 0E0"
    found = [items(totals(f"{MAIN}A+B{m}=>D2{m} 1E0 0E0 0E0\nPLOG/1E0 {peak}/\nPLOG/2E0 {peak}/"), 1) for m in ("+M", "")]
    assert found[0] == found[1]
    (item,) = found[0].values()
    assert (item["class"], item["channels"], item["verdicts"]) == (check.COMPLETE, ["8f", "9f"], {"1": "REFUTED"})
    assert 1.2 <= float(F(item["low"])) < 1.25


@pytest.mark.parametrize("data, complaint", [
    ("TROE/0.9, 700 400/", "TROE, not a number: '0.9,'"),
    ("TROE/0.9 700/", "TROE, expected 3 or 4 numbers, found 2"),
    ("SRI/0.5 100 1000 1.2 x/", "SRI, not a number: 'x'")])
def test_unreadable_falloff_data_are_named(data, complaint):
    """Not the reason of a line that is read but not proved to vanish. The first is as in JetSurF, line 1963."""
    sums = totals(MAIN + FALLOFF.format(1e14) + "\n" + data)
    main = sums.sums["8f"]
    assert main.kind == check.INCOMPLETE and not extends(sums)
    reason = f"falloff with auxiliary data that we cannot read: {complaint}"
    assert main.left_out == (("9f", "A+B(+M)=>D2(+M)", reason),)
    assert f"Reader: cannot read the auxiliary data of line 9, A+B(+M)=>D2(+M): {complaint}" in check.input_lines(sums)


@pytest.mark.parametrize("data", ["TROE/2 1E30 1E-30/", "TROE/0.9 0 400/", "SRI/0.5 100 0/"])
def test_falloff_that_is_read_but_not_proved_to_vanish(data):
    """Fcent < 0, T3 = 0 and c = 0: numbers that are read, so nothing to correct in the format."""
    sums = totals(MAIN + FALLOFF.format(1e14) + "\n" + data)
    main = sums.sums["8f"]
    assert main.kind == check.INCOMPLETE and extends(sums, "8f", 900, 1000, 1100) == [False] * 3
    assert [reason for *_, reason in main.left_out] == ["falloff that we read but cannot show to vanish as [M] -> 0"]
    assert not any("cannot read" in line for line in check.input_lines(sums))


def test_missing_thermo_for_a_reverse_makes_the_pair_incomplete():
    sums = totals(MAIN + "D2=A+B 1E10 0E0 0E0", first=200)  # the thermo data begin at 300 K
    (pair,) = sums.sums.values()
    assert pair.kind == check.INCOMPLETE and pair.left_out == (("9r", "D2=A+B", collision_check.THERMO_RANGE),)


def test_a_species_that_is_not_a_gas():
    """Its pairs have no limit. A reverse rate that needs its Kc is left out of the sum of a pair of gases, so that sum is incomplete."""
    p = problem(MAIN + "D2=A+B 1E10 0E0 0E0\nA+D2=>C+C+C 1E0 0E0 0E0", 900, 1100)
    solid = collision_check.Problem(p.mechanism, with_phase(p.thermo, "D2", "S"), p.transport, p.first, p.last)
    before, after = check.Totals(p), check.Totals(solid)
    assert before.no_limit == [] and before.sums["8f+9r"].kind == check.COMPLETE
    assert after.no_limit == [("A + D2", mechanism.NOT_GAS)]
    (pair,) = after.sums.values()
    assert pair.kind == check.INCOMPLETE and pair.left_out == (("9r", "D2=A+B", mechanism.NOT_GAS),)


def altered(p, how):
    """The totals of this problem with D2 marked solid, or without its thermo data, or as it is."""
    if how == "solid":
        thermo = with_phase(p.thermo, "D2", "S")
    elif how == "no thermo":
        thermo = replace(p.thermo, species={name: s for name, s in p.thermo.species.items() if name != "D2"})
    else:
        thermo = p.thermo
    return check.Totals(collision_check.Problem(p.mechanism, thermo, p.transport, p.first, p.last))


ORDER = "\nRORD/A -1/"  # of D2=A+B, so of its reverse
NO_KC = [("", "no thermo", collision_check.NO_THERMO), ("", "solid", mechanism.NOT_GAS),
         (ORDER, None, mechanism.ORDERS), ("unbalanced", None, mechanism.UNBALANCED), ("", 200, collision_check.THERMO_RANGE)]


@pytest.mark.parametrize("left, right", [("D2", "A+B"), ("D2+M", "A+B+M"), ("D2(+M)", "A+B(+M)")])
@pytest.mark.parametrize("a", ["1E10", "0E0"])
@pytest.mark.parametrize("extra, how, reason", NO_KC)
def test_a_reverse_rate_without_a_kc_is_neither_0_nor_positive_nor_vanishing(left, right, a, extra, how, reason):
    """Its class would say that the total is in the sum, or is in the limit [M] -> 0, and REFUTED would extend to the total. Where
    only the thermo range is short, REFUTED does extend at a T inside it, and the class stays."""
    if extra == "unbalanced":
        left, extra = left.replace("D2", "C"), ""
    low = "\nLOW/1E16 0E0 0E0/" if "(" in left else ""
    text = f"{MAIN}{left}={right} {a} 0E0 0E0{low}{extra}"
    sums = altered(problem(text, 200 if how == 200 else 900, 1100), how)
    main = sums.sums["8f"]
    assert main.kind == check.INCOMPLETE and not extends(sums, "8f", sums.problem.first)[0]
    assert extends(sums) is (how == 200 and not (low and a == "0E0"))  # with kinf = 0 the falloff formula is 0/0
    assert main.left_out == (("9r", f"{left}={right}", reason),)


def test_a_reverse_rate_of_0_with_a_kc_is_still_no_rate():
    sums = totals(MAIN + "D2=A+B 0E0 0E0 0E0")
    assert (sums.sums["8f"].kind, extends(sums)) == (check.COMPLETE, True)


@pytest.mark.parametrize("line, name", [
    ("A+B=>C+C {} 6. 0.", "9f"), ("A+B=>D2 {} 6. 0.", "9f"), ("C+C=A+B 1E0 0E0 0E0\nREV/{} 6. 0./", "9r"),
    ("C+C=A+B {} 6. 0.", "9r")])  # the last is kf/Kc with Kc = 1
@pytest.mark.parametrize("zero, exact", [("0.", False), ("0", False), ("0.0", False), ("0E0", True), ("0.00E+00", True)])
def test_a_zero_without_an_exponent_counts_within_the_digits(line, name, zero, exact):
    """k(8f) is 1.5 k_lim(1000 K) = 1.37e15 cm3/(mol s). At T >= 900 K the other line is 0 as printed, but it can be
    -0.5 * 900^6 = -2.7e17 for 0. and 0, and -0.05 * 900^6 = -2.7e16 for 0.0. So a sum that rounds to these digits can be
    below k_lim, and below 0. The old checker dropped the line and accepted a sum of 8f alone, called complete and REFUTED
    within digits: at least 1.505 k_lim at 900 K."""
    sums = totals(f"A+B=>D2 {flat(1.5)}\n{line.format(zero)}")
    item = items(sums, 1, 2)["A + B", check.COMPLETE]
    assert item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"} and item["left_out"] == [] and item["T"] == "900"
    assert float(F(item["low"])) == pytest.approx(1.5 * k_lim(1000) / k_lim(900), rel=1e-6)
    assert item["channels"] == (["8f"] if exact else ["8f", name])
    low = F(item["within_digits"]["low"])
    assert low > F(3, 2) if exact else low == 0


def test_the_old_certificate_of_a_sum_without_its_printed_zero_is_refused():
    """What the old checker accepted for A = 0.: the sum of line 8 alone."""
    text = f"A+B=>D2 {flat(1.5)}\nA+B=>C+C {{}} 6. 0."
    old = items(totals(text.format("0E0")), 1)["A + B", check.COMPLETE]
    assert old["channels"] == ["8f"] and F(old["within_digits"]["low"]) > 1
    sums = totals(text.format("0."))
    new = items(sums, 1)["A + B", check.COMPLETE]
    for item in old, {**new, "within_digits": old["within_digits"]}:
        with pytest.raises(check.Rejected):
            check.verify(item, sums.sums["8f+9f"], sums.problem, [F(1)])


def test_a_printed_zero_too_small_to_change_the_verdict():
    """0. 4. 0. can be -0.5 * 900^4.5 exp(0.5/900) = -9.8e12 at 900 K, with n = 4.5 and E/R = -0.5 K. That is about 1.1 % of
    k_lim there, which can be 3.4 % larger than printed (see test_collision.test_within_the_digits)."""
    def low(line):
        item = items(totals(f"A+B=>D2 {flat(1.5)}{line}"), 1)["A + B", check.COMPLETE]
        assert item["verdicts"] == {"1": "REFUTED"} and item["T"] == "900"
        return float(F(item["within_digits"]["low"]))

    share = 0.5 * 900**4.5 * exp(0.5 / 900) / k_lim(900, 3.05e-10, 100.05)
    assert 0.010 < share < 0.012
    assert low("\nA+B=>C+C 0. 4. 0.") == pytest.approx(low("") - share, rel=1e-6)


@pytest.mark.parametrize("line, kind, why", [
    ("A+B+M=>C+C+M {} 6. 0.", check.LOW_DENSITY, check.COLLIDER),
    ("D2(+M)=A+B(+M) 1E10 0E0 0E0\nLOW/1E16 0E0 0E0/\nREV/{} 6. 0./", check.INCOMPLETE, check.FALLOFF_UNKNOWN)])
def test_a_printed_zero_outside_the_main_sum_is_named(line, kind, why):
    """The old checker dropped both without a word and called the sum complete."""
    item = items(totals(f"A+B=>D2 {flat(1.5)}\n{line.format('0.')}"), 1)["A + B", kind]
    assert [reason for *_, reason in item["left_out"]] == [why] and item["refuted_extends"] is True
    ((key, item),) = items(totals(f"A+B=>D2 {flat(1.5)}\n{line.format('0E0')}"), 1).items()
    assert key == ("A + B", check.COMPLETE) and item["left_out"] == []


def test_a_printed_zero_in_the_sum_with_high_pressure_limits():
    """As printed, kinf = 0 adds nothing to the sum of the constants, but its falloff formula stays 0/0."""
    text = f"{FALLOFF.format(1.5 * k_lim(1000))}\nDUP\nA+B(+M)=>D2(+M) {{}} 6. 0.\nLOW/1E16 0E0 0E0/\nDUP"
    for zero, channels in ("0.", ["8f", "11f"]), ("0E0", ["8f"]):
        sums = totals(text.format(zero))
        item = items(sums, 1)["A + B", check.AT_HIGH_PRESSURE]
        assert item["channels"] == channels and item["verdicts"] == {"1": "REFUTED"}
        assert (F(item["within_digits"]["low"]) == 0) is (zero == "0.")
        assert sums.not_bounded == [("A + B", [("11f", check.ZERO_KINF)])] and not sums.bounded


def test_a_bound_at_every_pressure_with_a_printed_zero():
    """This claim is about the numbers as printed, so the bound is kinf = 0.5 k_lim(1000 K), 0.519 k_lim at 900 K."""
    sums = totals(FALLOFF.format(0.5 * k_lim(1000)) + "\nA+B=>C+C 0. 6. 0.")
    (pair,) = sums.bounded.values()
    item = certify_bounded(pair, sums.problem, [F(1)])
    check.verify_bounded(item, pair, sums.problem, [F(1)])
    assert item["channels"] == ["10f", "8f"] and item["verdicts"] == {"1": "VERIFIED"}
    assert 0.5 * k_lim(1000) / k_lim(900) < F(item["high"]) < 0.53


def test_a_pair_with_nothing_but_printed_zeros():
    """As printed k = 0. Nothing is REFUTED, so nothing is said within the digits."""
    item = items(totals("A+B=>C+C 0. 6. 0.\nB+A=>D2 0.0 6. 0."), 1)["A + B", check.COMPLETE]
    assert item["verdicts"] == {"1": "VERIFIED"} and item["low"] == "0" and item["within_digits"] is None
    assert not totals("A+B=>C+C 0E0 6. 0.").sums


def test_a_new_total_with_a_printed_zero_among_its_lines():
    sums = totals(f"A+B=>D2 {flat(0.7)}\nA+B=>C+C {flat(0.7)}\nA+B=>A+C 0. 3. 0.")
    ((total, singles),) = only_in_total(list(items(sums, 1).values()), sums.problem, [F(1)])["1"]
    assert total["channels"] == ["8f", "9f", "10f"] and [s["verdicts"]["1"] for s in singles] == ["VERIFIED"] * 3


def test_a_printed_zero_with_a_huge_exponent_does_not_hide_the_other_rates():
    """exp(1E6/T) is e^1000 at 1000 K, and nothing times 0. The search must still find 8f."""
    item = items(totals(f"A+B=>D2 {flat(1.5)}\nA+B=>C+C 0. 0. -1E6"), 1)["A + B", check.COMPLETE]
    assert item["verdicts"] == {"1": "REFUTED"} and F(item["within_digits"]["low"]) == 0


@pytest.mark.parametrize("line", ["A+B=>D2 1E10 0E0 0E0\nFORD/A -1/", "A+B=>D2 0E0 0E0 0E0\nFORD/A -1/",
                                  "A+B+M=>D2+M 1E10 0E0 0E0\nFORD/A -1/", "D2=A+B 1E10 0E0 0E0\nREV/1E10 0E0 0E0/\nRORD/A -1/",
                                  "D2=A+B 1E10 0E0 0E0\nREV/0E0 0E0 0E0/\nRORD/A -1/"])
def test_a_rate_with_orders_of_its_own_is_neither_0_nor_positive(line):
    """With a negative order it has no value without A, and it is no rate constant of A + B."""
    sums = totals(MAIN + line)
    main = sums.sums["8f"]
    assert (main.kind, extends(sums), [reason for *_, reason in main.left_out]) == (check.INCOMPLETE, False, [mechanism.ORDERS])


def test_no_bound_of_a_total_with_an_undefined_reverse_rate():
    """The case of the second reading: VERIFIED for a total to which 0/Kc belongs, without the thermo data of Kc."""
    p = problem(FALLOFF.format(1) + "\nD2=A+B 0E0 0E0 0E0", 900, 1100)
    whole, missing = altered(p, None), altered(p, "no thermo")
    assert len(whole.bounded) == 1 and not whole.not_bounded
    assert not missing.bounded and missing.not_bounded == [("A + B", [("10r", collision_check.NO_THERMO)])]


def test_a_collider_that_could_be_two_species_is_left_out_of_both_pairs():
    sums = totals(f"A+C+D2=>A+C+B+B 1E16 0E0 0E0\nA+D2=>B+B+B {flat(0.1)}\nC+D2=>B+B+B {flat(0.1)}\nA+C=>D2 {flat(0.1)}")
    assert {p.label: p.kind for p in sums.sums.values()} == {
        "A + D2": check.LOW_DENSITY, "C + D2": check.LOW_DENSITY, "A + C": check.COMPLETE}
    assert all(p.left_out == (("8f", "A+C+D2=>A+C+B+B", check.COLLIDER),) for p in sums.sums.values() if "D2" in p.label)


def test_three_reactants_without_a_collider_belong_to_no_pair():
    sums = totals(MAIN + "A+B+C=>D2 1E16 0E0 0E0\n0.5A+0.5B=>C 1E0 0E0 0E0\nA+M=>B+M 1E0 0E0 0E0")
    assert sums.no_pair == [("9f", "A+B+C=>D2"), ("10f", "0.5A+0.5B=>C")] and len(sums.sums) == 1


def test_pairs_without_a_verdict():
    transport = TRANSPORT.replace("D2 ", "X  ", 1)
    sums = totals(MAIN + "A+D2=>B+D2 1E0 0E0 0E0\nC+C+M=>D2+M 1E16 0E0 0E0", transport=transport)
    assert sums.no_limit == [("A + D2", collision_check.TRANSPORT + "no transport data")]
    assert sums.only_left_out == [("C + C", "10f")] and [p.label for p in sums.sums.values()] == ["A + B"]


def test_falloff_counts_only_in_the_second_sum():
    found = items(totals(MAIN + FALLOFF.format(0.7 * k_lim(1000))), 1)
    main, second = found["A + B", check.LOW_DENSITY], found["A + B", check.AT_HIGH_PRESSURE]
    assert (main["channels"], main["verdicts"]) == (["8f"], {"1": "VERIFIED"})
    assert (second["channels"], second["verdicts"]) == (["8f", "9f"], {"1": "REFUTED"})
    assert main["refuted_extends"] and not second["refuted_extends"] and second["left_out"] == []


@pytest.mark.parametrize("line, expected", [
    ("A+B+M=>D2+M 1E16 0E0 0E0", True), ("A+B+M=>D2+M -1E16 0E0 0E0", False),
    (FALLOFF.format(-1e14), False), (FALLOFF.format(1e14).replace("1E16", "-1E16"), False),
    ("A+B=>D2 1E13 0E0 0E0\nPLOG/1E0 -1E13 0E0 0E0/", False), ("A+B=>D2 1E13 0E0 0E0\nPLOG/1E0 1E13 0E0 0E0/", False),  # one pressure
    ("A+B+M=>D2+M 1E16 0E0 0E0\nPLOG/1E0 1E16 0E0 0E0/\nPLOG/2E0 -1E16 0E0 0E0/\nC/2.0/", False),
    ("A+B+M=>D2+M 1E16 0E0 0E0\nPLOG/1E0 1E16 0E0 0E0/\nPLOG/2E0 1E16 0E0 0E0/\nC/2.0/", False),  # no defined meaning
    ("A+B=>D2 1E13 0E0 0E0\nPLOG/1E0, 1E13 0E0 0E0/", False), ("A+B=>D2 1E13 0E0 0E0\nPLOG/1E0/", False),
    (FALLOFF.format(1e14).replace("0E0/", "0E0,/"), False), (FALLOFF.format(1e14) + "\nTROE/0.9, 700 400/", False),
    ("A+B=>D2 1E13 0E0 0E0\nLT/1E0 1E0/", False),
    (FALLOFF.format(1e14), True), (FALLOFF.format(1e14) + "\nTROE/0.7 100 2000/", True),
    (FALLOFF.format(1e14) + "\nSRI/0.5 100 1000/", True),
    (FALLOFF.format(1e14) + "\nSRI/-2 0 1000/", False),  # B < 0: negative or undefined
    (FALLOFF.format(1e14) + "\nSRI/0.5 100 1000 -1.2 0/", False),  # d < 0
    (FALLOFF.format(1e14) + "\nTROE/2 1E30 1E-30/", False),  # Fcent < 0
    ("A+B(+M)=>D2(+M) 1E13 0E0 0E0", False),  # no LOW
    ("A+B(+M)=>D2(+M) 1E13 0E0 0E0\nHIGH/1E16 0E0 0E0/", False),
    ("A+B+M=>D2+M 1E16 0E0 0E0\nC/2/", True),
    ("A+B+M=>D2+M 1E16 0E0 0E0\nPLOG/1E0 1E16 0E0 0E0/\nPLOG/2E0 1E16 0E0 0E0/", None),  # in the sum itself
    ("D2(+M)=A+B(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/\nSRI/-2 0 1000/", False),
    ("D2(+M)=A+B(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/\nREV/1E10 0E0 0E0/", True),  # REV is that rate alone
    ("D2(+M)=A+B(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/\nREV/-1E10 0E0 0E0/", False)])
def test_refuted_extends_only_if_every_left_out_rate_is_proved_to_be_no_less_than_0(line, expected):
    sums = totals(MAIN + line)
    if expected is None:
        assert sums.sums["8f+9f"].left_out == ()
    else:
        assert sums.sums["8f"].left_out and extends(sums) is expected


# --- At which T a refutation extends to the total ---

def ending(name, top):
    """The made-up thermo data, from 300 K, with those of one species ending at this T and not at 5000 K."""
    line = next(line for line in thermo_text().splitlines() if line.startswith(name + " "))
    return thermo_text().replace(line, line.replace("5000.000", f"{top}.000"))


def with_thermo(text, thermo, first=900, last=3000):
    p = problem(text, first, last)
    return check.Totals(collision_check.Problem(p.mechanism, read_chemkin(thermo), p.transport, p.first, p.last))


REVERSE = ["D2=A+B 1E10 0E0 0E0", "D2+M=A+B+M 1E10 0E0 0E0", "D2(+M)=A+B(+M) 1E10 0E0 0E0\nLOW/1E16 0E0 0E0/"]


@pytest.mark.parametrize("line", REVERSE)
def test_a_reverse_rate_extends_where_its_thermo_data_are(line):
    """The ends of the data are inside them, as for the whole range."""
    above, below = F(2000) + F(1, 10**30), F(300) - F(1, 10**30)
    sums = with_thermo(MAIN + line, ending("D2", 2000))
    assert sums.sums["8f"].left_out == (("9r", line.split()[0], collision_check.THERMO_RANGE),)
    assert extends(sums, "8f", 900, 1500, 2000, above, 3000) == [True, True, True, False, False]
    sums = with_thermo(MAIN + line, thermo_text(), first=200)
    assert extends(sums, "8f", 200, below, 300, 3000) == [False, False, True, True]


@pytest.mark.parametrize("line", REVERSE)
@pytest.mark.parametrize("peak, expected", [(1500, True), (2500, False)])
def test_the_flag_is_that_of_the_t_of_the_item(line, peak, expected):
    """And the checker accepts no other."""
    sums = with_thermo(f"A+B=>C+C {hump(1.5, peak)}\n{line}", ending("D2", 2000))
    item = items(sums, 1)["A + B", check.INCOMPLETE]
    assert item["verdicts"] == {"1": "REFUTED"} and (F(item["T"]) < 2000) is expected
    assert item["refuted_extends"] is expected
    for wrong in (not expected, int(expected), str(expected), None):
        with pytest.raises(check.Rejected, match="wrong refuted_extends"):
            check.verify({**item, "refuted_extends": wrong}, sums.sums["8f"], sums.problem, [F(1)])


@pytest.mark.parametrize("n, moved", [(-1, "2500"), (2, "1000")])
def test_an_item_moved_to_another_t_needs_the_flag_of_that_t(n, moved):
    """k is above k_lim on the whole range, so the item is right at both temperatures, apart from the flag."""
    sums = with_thermo(f"A+B=>C+C {20 * k_lim(1000) / 1000**n:.12E} {n}E0 0E0\n{REVERSE[0]}", ending("D2", 2000))
    item, main = items(sums, 1)["A + B", check.INCOMPLETE], sums.sums["8f"]
    changed = {**item, "T": moved, "low": "1.01"}
    assert item["refuted_extends"] is (n < 0) and item["verdicts"] == {"1": "REFUTED"}
    with pytest.raises(check.Rejected, match="wrong refuted_extends"):
        check.verify(changed, main, sums.problem, [F(1)])
    check.verify({**changed, "refuted_extends": n > 0}, main, sums.problem, [F(1)])


@pytest.mark.parametrize("form", ["TROE/1.5 10000 1200/", "SRI/-0.3 0 1250/"])  # Fcent and B change sign near 1500 K
@pytest.mark.parametrize("peak", [1200, 2500])
def test_a_falloff_rate_extends_where_its_centre_is_positive(form, peak):
    sums = totals(f"A+B=>C+C {hump(1.5, peak)}\n{FALLOFF.format(1e14)}\n{form}", 900, 3000)
    assert sums.sums["8f"].kind == check.INCOMPLETE  # its rate is not shown to vanish on the whole range
    assert items(sums, 1)["A + B", check.INCOMPLETE]["refuted_extends"] is (peak == 1200)


def test_the_centre_at_one_temperature():
    """An interval of zero width: a sign that the balls decide, and 0, which is not positive and must not be halved for ever."""
    assert falloff.is_positive(lambda t: t - 1, F(1001, 1000), F(1001, 1000))
    calls, third = [], F(1, 3)
    assert not falloff.is_positive(lambda t: calls.append(t) or t - ball(third), third, third)
    assert len(calls) < 100


@pytest.mark.parametrize("line", [
    "A+B+M=>D2+M -1E16 0E0 0E0", "D2+M=A+B+M -1E10 0E0 0E0", FALLOFF.format(1e14) + "\nTROE/0.9, 700 400/",
    "A+B=>D2 1E13 0E0 0E0\nFORD/A 0.5/", "D2=A+B 1E10 0E0 0E0\nRORD/A 0.5/", "A+B(+M)=>D2(+M) 1E13 0E0 0E0"])
def test_what_is_not_shown_to_be_positive_extends_at_no_t(line):
    sums = with_thermo(MAIN + line, ending("D2", 2000))
    assert sums.sums["8f"].left_out and extends(sums, "8f", 900, 1500, 2000, 2500, 3000) == [False] * 5


@pytest.mark.parametrize("line", [*REVERSE, *(line.replace("1E10", "0E0") for line in REVERSE)])
def test_what_is_decided_on_the_whole_range_does_not_follow_the_t_of_the_item(line):
    """The class, what is left out and the total at every pressure, for a sum that is VERIFIED at a T inside the data of D2."""
    text = f"A+B=>C+C {hump(0.7, 1500)}\n{FALLOFF.format(1e10)}\n{line}"
    sums = with_thermo(text, ending("D2", 2000))
    item = items(sums, 1)["A + B", check.INCOMPLETE]
    assert item["verdicts"] == {"1": "VERIFIED"} and F(item["T"]) < 2000
    assert ["11r", line.split()[0], collision_check.THERMO_RANGE] in item["left_out"]
    assert not sums.bounded and sums.not_bounded == [("A + B", [("11r", collision_check.THERMO_RANGE)])]
    whole = with_thermo(text, thermo_text())
    kinf_is_0 = "(" in line and " 0E0 0E0 0E0" in line
    assert {pair.kind for pair in whole.sums.values()} >= {check.INCOMPLETE if kinf_is_0 else check.LOW_DENSITY}
    grows_with_m = line == REVERSE[1]  # k0 [M] has no upper bound
    assert bool(whole.bounded) is not (kinf_is_0 or grows_with_m)


def test_the_texts_say_at_which_t():
    for kind in (check.COMPLETE, check.LOW_DENSITY, check.INCOMPLETE):
        assert "the T of the item" in check.MEANING[kind]
    text = " ".join(check.assumptions(problem(MAIN).definition, "KELVINS"))
    assert "at the T of the item" in text and "nothing about the total at any other temperature" in text and "within_digits" in text
    assert "means something only for REFUTED" in text


@pytest.mark.parametrize("form, expected", [
    ("", True),
    ("TROE/0.7 100 2000 5000/", True), ("TROE/0.7 100 2000/", True), ("TROE/0 1E-30 1E30/", False),
    ("TROE/0.7 100 2000 0/", True), ("TROE/1.5 1000 100 0/", False),  # positive only if T** = 0 adds exp(0) = 1
    ("TROE/-18.5 246 28 50000/", True),  # as in JetSurF: Fcent is up to 19.5 exp(-T/246), and positive
    ("TROE/1.5 1000 100/", False),  # 1.5 exp(-T/100) - 0.5 exp(-T/1000) changes sign at 122 K, below the range
    ("TROE/1.5 100 1000/", True),
    ("SRI/0.5 100 1000/", True), ("SRI/-1 0 1000/", False), ("SRI/0.5 100 1000 1.2 0.1/", True)])
def test_which_falloff_forms_vanish(form, expected):
    (r,) = problem(FALLOFF.format(1e14) + "\n" + form).mechanism.reactions
    assert check.vanishes(r, F(300), F(3000)) is expected


# --- The command and its certificates ---

@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """One pair of each kind: A + B is complete for [M] -> 0, A + A complete, and B + B incomplete."""
    folder = tmp_path_factory.mktemp("total")
    lines = (f"A+B=>C+C {flat(0.7)}\nB+A=>D2 {flat(0.7)}\n{FALLOFF.format(1e14)}\nA+A=>D2 {flat(0.1)}\n"
             f"B+B=>D2 {flat(0.1)}\nB+B=>C+C 1E13 0E0 0E0\nPLOG/1E0 1E13 0E0 0E0/")
    contents = {"mech.txt": mechanism_text(lines), "therm.txt": thermo_text(), "tran.txt": TRANSPORT}
    for name, text in contents.items():
        (folder / name).write_text(text)
    return [folder / name for name in contents]


@pytest.fixture(scope="module")
def written(files):
    out = files[0].with_name("certificate.json")
    done = run("chemcert", "collision", *files, "--range", 900, 1100, "--factor", 1, 2, "--total", "--out", out)
    assert done.returncode == 0, done.stderr
    for text in ("F = 1: 1\n    A + B [complete for [M] -> 0]: at least 1.4", "8f: A+B=>C+C", "9f: B+A=>D2",
                 "left out  10f: A+B(+M)=>D2(+M) (falloff, vanishes as [M] -> 0)",
                 "VERIFIED holds for the total in that limit",
                 "VERIFIED holds for the listed channels only, not for the total"):
        assert text in done.stdout, text
    return out


def test_command_and_checker(files, written):
    checked = run("chemcert.collision_total_check", written, *files)
    assert checked.returncode == 0 and "OK: every certificate checks" in checked.stdout
    cert = json.loads(written.read_text())
    assert [(i["direction"], i["class"]) for i in cert["items"]] == [
        ("A + B", check.LOW_DENSITY), ("A + B", check.AT_HIGH_PRESSURE), ("A + A", check.COMPLETE),
        ("B + B", check.INCOMPLETE)]
    other = run("chemcert.collision_check", written, *files)  # the checker for single directions refuses it
    assert other.returncode == 1 and "unknown claim" in other.stdout


@pytest.mark.parametrize("data, complaint", NOT_A_CERTIFICATE)
def test_a_file_that_is_no_certificate_is_rejected(data, complaint, files, tmp_path):
    (tmp_path / "broken.json").write_bytes(data)
    checked = run("chemcert.collision_total_check", tmp_path / "broken.json", *files)
    assert checked.returncode == 1 and not checked.stderr, checked.stderr
    assert "REJECTED" in checked.stdout and complaint in checked.stdout and "FAILED: 1 problems" in checked.stdout


def pair(cert, k=0):
    return cert["items"][k]


TAMPERING = {
    "channel dropped": (lambda c: pair(c).update(channels=["8f"]), "not a direction that is tested"),
    "channel added": (lambda c: pair(c)["channels"].append("12f"), "not a direction that is tested"),
    "channel twice": (lambda c: pair(c)["channels"].append("9f"), "not a direction that is tested"),
    "left out not declared": (lambda c: pair(c).update(left_out=[]), "left-out directions"),
    "left out for another reason": (lambda c: pair(c, 3)["left_out"][0].__setitem__(2, check.FALLOFF), "left-out directions"),
    "kind": (lambda c: pair(c).update({"class": check.COMPLETE}), "wrong direction or class"),
    "kind and left out": (lambda c: pair(c, 3).update({"class": check.COMPLETE, "left_out": []}), "left-out directions"),
    "pair": (lambda c: pair(c).update(direction="A + A"), "wrong direction or class"),
    "extends": (lambda c: pair(c, 1).update(refuted_extends=True), "wrong refuted_extends"),
    "meaning": (lambda c: c["meaning"].update({check.LOW_DENSITY: c["meaning"][check.COMPLETE]}), "meaning"),
    "apart": (lambda c: c["apart"]["no_limit"].append(["A + C", "no data"]), "in no sum"),
    "missing": (lambda c: c["items"].pop(), "no certificate"),
    "twice": (lambda c: c["items"].append(copy.deepcopy(pair(c))), "given twice"),
    "verdict": (lambda c: pair(c).update(verdicts={"1": "VERIFIED", "2": "VERIFIED"}), "do not follow"),
    "upper bound": (lambda c: pair(c).update(high="14e-1", low="1"), "upper bound is not proved"),
    "lower bound": (lambda c: pair(c).update(low="1.9", high="1.95"), "does not reach the lower bound"),
    "gap": (lambda c: pair(c)["nodes"].pop(), "the pieces miss the range"),
    "digits": (lambda c: pair(c)["within_digits"].update(low="1.6"), "within the digits"),
    "assumptions": (lambda c: c["assumptions"].pop(), "assumptions"),
    "claim": (lambda c: c.update(claim=collision_check.CLAIM), "unknown claim"),
    "hash": (lambda c: c.update(reactions_sha256="0" * 64), "different reactions_sha256")}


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


@pytest.mark.parametrize("value", [None, 1000, "", "warm", "1/0", "1E3 ", "0", "-1000", "899.99", "1100.01", ["1000"], {}])
def test_a_wrong_temperature_is_a_rejection_and_no_error(value, files, written, tmp_path):
    """The flag is decided at T, so nothing may be computed from T before it is known to be a number in the range."""
    cert = json.loads(written.read_text())
    pair(cert, 3)["T"] = value  # B + B, with a left-out rate
    (tmp_path / "changed.json").write_text(json.dumps(cert))
    checked = run("chemcert.collision_total_check", tmp_path / "changed.json", *files)
    assert checked.returncode == 1 and "REJECTED" in checked.stdout and not checked.stderr, checked.stdout + checked.stderr


@pytest.mark.parametrize("name", TAMPERING)
def test_altered_certificates_are_rejected(name, files, written, tmp_path):
    alter, complaint = TAMPERING[name]
    cert = json.loads(written.read_text())
    alter(cert)
    path = tmp_path / "altered.json"
    path.write_text(json.dumps(cert))
    _, problems, _ = check.check_file(path, *files)
    assert problems and any(complaint in text for text in problems), problems


def test_checker_prints_what_the_verdicts_rest_on(files, written):
    printed = run("chemcert.collision_total_check", written, *files).stdout
    for text in ("Range 900 to 1100 K, F = 1, 2", "k_lim has a factor 1/2", "Omega(2,2)*"):
        assert text in printed, text


def test_a_large_coefficient_is_counted_and_not_written_out(monkeypatch):
    """1000000000000 H are no pair. They were once written out as a list of names, which fills the memory; 20000 show it here."""
    seen = []
    monkeypatch.setattr(check, "sorted", lambda names, **more: seen.append(list(names)) or sorted(seen[-1], **more), raising=False)
    sums = totals(f"20000A=>D2 {flat(1)}\nA+20000B+M=>D2+M {flat(1)}\nA+B=>D2 {flat(0.5)}")
    assert list(sums.sums) == ["10f"]
    assert max(map(len, seen)) < 10
