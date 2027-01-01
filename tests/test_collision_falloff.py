"""Falloff lines at a finite pressure: the formula against Cantera, the witness k(T, P) > F k_lim, the bound of the total of a
pair at every pressure, and forged certificates of both. Species as in test_collision; C is the bath gas."""
import copy
import hashlib
import json
from dataclasses import replace
from fractions import Fraction as F
from math import exp, log10

import cantera as ct
import pytest
from flint import arb
from made_up import mechanism_text, thermo_text
from test_collision import TRANSPORT, k_lim, problem, run
from test_collision_total import flat, hump

from chemcert import collision_check as single
from chemcert import collision_total_check as total
from chemcert import falloff
from chemcert.collision_search import certify, witness
from chemcert.collision_total import certify_bounded
from chemcert.precision import own_precision
from chemcert.source import say

LOW = "1E17 -1E0 250E0"  # E in kelvins
TEMPERATURES = 300, 500, 1000, 2000, 2500
FORMS = {"LOW": (), "TROE, 3 numbers": (.6, 100, 1000), "TROE, 4 numbers": (.6, 100, 1000, 2000),
         "TROE, tiny Fcent": (.5, 10, 10), "TROE, Fcent near 2": (.1, 1e30, 1e30, 10),
         "TROE, Fcent up to 5.4": (-5, 1e4, 200), "TROE, Fcent = 3.9 at 300 K": (1, 1e30, 1.0, -410),
         "SRI, 3 numbers": (.45, 797, 979), "SRI, 5 numbers": (.45, 797, 979, 1.5, -.1),
         "SRI, B > 1": (5, 100, 1e4, 2, .1), "SRI, B near 0": (1e-6, 10, 20)}
HIGH_CENTRE = "TROE/1 1E30 1E3 -500/"  # Fcent = 2.02 at 1000 K
ONE_ATM = 1000 * 82.057366  # 1/[M] in cm3/mol at 1000 K and 1 atm, for the efficiency 1


@pytest.fixture(autouse=True)
def the_bits_of_the_checkers():
    """The tests call parts of the checkers. Only the whole checkers set their precision."""
    with own_precision():
        yield


def aux(name, numbers):
    return f"{name}/{' '.join(map(repr, numbers))}/" if numbers else ""


def reaction(extra="", kinf="1E13 0E0 0E0", low=LOW, collider="M"):
    return f"A+B(+{collider})=>D2(+{collider}) {kinf}\nLOW/{low}/\n{extra}"


def line(*args, **kwargs):
    """(the reaction line, its Falloff)"""
    p = problem(reaction(*args, **kwargs))
    (r,) = p.mechanism.reactions
    return r, falloff.Falloff(r, p.kelvin)


def share(line_and_falloff, t, pressure, gas="C"):
    r, own = line_and_falloff
    return own.share(F(t), falloff.concentration(falloff.efficiency(r, gas), F(pressure), F(t), single.GAS_CONSTANT))


# --- The formula ---

@pytest.mark.parametrize("name", FORMS)
def test_rates_agree_with_cantera(name):
    """k/kinf from Cantera's rate objects, in gas C with a printed efficiency of 3, over 20 decades of pressure."""
    form, numbers = name.split(",")[0], FORMS[name]
    ours = line(f"{aux(form, numbers)}\nC/3.0/")
    kind = {"LOW": ct.LindemannRate, "TROE": ct.TroeRate, "SRI": ct.SriRate}[form]
    theirs = kind(low=ct.ArrheniusRate(1e17 / 1000**2, -1, 250 * ct.gas_constant), high=ct.ArrheniusRate(1e13 / 1000, 0, 0),
                  falloff_coeffs=list(numbers))
    for t in TEMPERATURES:
        for power in range(-10, 11, 2):
            pressure = F(10) ** power
            value = share(ours, t, pressure)
            reference = theirs(t, 3 * float(pressure) * ct.one_atm / (ct.gas_constant * t)) / 1e10
            assert float(value) == pytest.approx(reference, rel=1e-9, abs=1e-300), (t, power)
            assert value.rad() < value * 1e-20


def test_named_collider_and_efficiencies():
    assert falloff.efficiency(line(collider="C")[0], "C") == 1
    assert falloff.efficiency(line(collider="C")[0], "B") == 0
    r, _ = line("C/0.4/")
    assert falloff.efficiency(r, "C") == F(2, 5) and falloff.efficiency(r, "B") == 1
    # 1 atm at 1000 K: 101325/(8.314462618 * 1000) = 12.18660 mol/m3
    assert float(falloff.concentration(F(2, 5), F(1), F(1000), single.GAS_CONSTANT)) == pytest.approx(4.874639e-6, rel=1e-6)


def value(x, centre):
    return float(falloff.broadening(arb(x), arb(centre)))


def test_troe_by_hand():
    """x = 0 and Fcent = 0.1: c = 0.27, n = 2.02, y = 0.27/1.9822, F = 10^(-1/1.018554) = 0.104284. Fcent = 2: 1.284026."""
    assert value(0, 0.1) == pytest.approx(0.104284, rel=1e-5)
    assert value(0, 2) == pytest.approx(1.284026, rel=1e-6)
    assert value(0.4, 1) == 1


def test_troe_where_its_denominator_is_zero():
    """At n = 0.14 (x + c) y is infinite, so F = 1. Near that point F is smooth, and a ball over the pole stays narrow."""
    for centre in (0.1, 0.5, 2):
        log_f = log10(centre)
        x = (0.75 - 1.27 * log_f) / 0.14 + 0.4 + 0.67 * log_f
        assert value(x, centre) == pytest.approx(1, abs=1e-12)
        around = falloff.broadening(arb(x, 1e-3), arb(centre))
        assert around.contains(arb(1)) or abs(float(around) - 1) < 1e-6
        assert float(around.rad()) < 1e-3


def test_troe_without_a_value_is_refused():
    """n = 0 at Fcent = 10^(0.75/1.27). At x + c = 0 both parts of y are then 0."""
    log_f = arb(75) / 127
    centre = (log_f * arb(10).log()).exp()
    with pytest.raises(falloff.Undefined, match="both 0"):
        falloff.broadening(arb("0.4") + arb("0.67") * log_f, centre)
    # n = 0 alone needs no special case: y = -1/0.14
    assert float(falloff.broadening(arb(3), centre)) == pytest.approx(10 ** (75 / 127 / (1 + 1 / 0.14**2)), rel=1e-12)


def test_sri_at_reduced_pressure_one():
    """X = 1 at Pr = 1, so F = d T^e B and k/kinf is half of that. k0 = kinf/[M] at 1000 K and 1 atm."""
    low = f"{1e13 * ONE_ATM:.12E} 0E0 0E0"
    b = .45 * exp(-.797) + exp(-1000 / 979)
    assert float(share(line("SRI/.45 797 979/", low=low), 1000, 1)) == pytest.approx(b / 2, rel=1e-7)
    five = line("SRI/.45 797 979 1.5 -.1/", low=low)
    assert float(share(five, 1000, 1)) == pytest.approx(1.5 * 1000**-.1 * b / 2, rel=1e-7)


def test_both_readings_of_a_zero_are_enclosed():
    """T** = 0 is no term in Cantera, and exp(0) = 1 by the formula."""
    both, without = line("TROE/.6 100 1000 0/"), line("TROE/.6 100 1000/")
    with_term = line("TROE/.6 100 1000 1E-20/")
    assert both[1].two_readings and not without[1].two_readings
    for t in TEMPERATURES:
        for pressure in (F(1, 100), F(1), F(100)):
            ball, *ends = (share(each, t, pressure) for each in (both, without, with_term))
            assert ball.overlaps(ends[0]) and ball.overlaps(ends[1])
            assert float(ball.lower()) == pytest.approx(min(map(float, ends)), abs=1e-8 * max(map(float, ends)))
            assert float(ball.upper()) == pytest.approx(max(map(float, ends)), rel=1e-8)


# --- The bound over all pressures ---

@pytest.mark.parametrize("name", [*FORMS, "TROE, T** = 0", "SRI, d < 0"])
def test_ceiling_holds_at_every_pressure(name):
    numbers = {**FORMS, "TROE, T** = 0": (.6, 100, 1000, 0), "SRI, d < 0": (.45, 797, 979, -1, 0)}[name]
    ours = line(aux(name.split(",")[0], numbers))
    for a, b in ((300, 310), (300, 600), (1000, 1001), (600, 2500)):
        factor, power = ours[1].ceiling(F(a), F(b))
        for t in (a, (a + b) // 2, b):
            top = float(factor.upper()) * t ** float(power)
            for exponent in range(-10, 11):
                assert float(share(ours, t, F(10) ** exponent).upper()) <= top * (1 + 1e-12), (a, b, t, exponent)


def test_ceiling_is_exactly_one_where_the_centre_is_at_most_one():
    assert line()[1].ceiling(F(300), F(3000)) == (arb(1), 0)
    assert line("TROE/.6 100 1000/")[1].ceiling(F(300), F(3000)) == (arb(1), 0)
    assert line(HIGH_CENTRE)[1].ceiling(F(1000), F(1001))[0] > 2
    crossing = line("TROE/1 1E30 3E2 200/")[1]  # exp(-T/300) + exp(-200/T): 0.88 at 300 K, 0.86 at 1000 K, 0.94 at 3000 K
    assert crossing.ceiling(F(300), F(310))[0] == 1 and crossing.ceiling(F(1000), F(1100))[0] == 1
    assert line("TROE/.6 100 1000 0/")[1].ceiling(F(1000), F(1001))[0] > 1  # T** = 0 counts as a term 1


@pytest.mark.parametrize("a, b", [(1000, 1001), (1000, 1010), (1000, 1100), (300, 2500)])
def test_ceiling_holds_at_the_ends_of_its_piece(a, b):
    """Fcent = 1 + exp(500/T) - tiny falls with T: the value in the middle is too small for the lower end."""
    ours = line("TROE/1 1E30 1E30 -500/")[1]
    top = ours.ceiling(F(a), F(b))[0]
    assert top >= 1 + exp(500 / a) - 1e-9
    assert top > 1 + exp(500 / ((a + b) / 2))


def test_ceiling_of_a_rate_that_is_never_positive_is_zero():
    negative = line(kinf="-1E13 0E0 0E0", low="-1E17 0E0 0E0")
    assert negative[1].ceiling(F(300), F(600)) == (arb(0), 0)
    turned = line("SRI/.45 797 979 -1 0/", kinf="-1E13 0E0 0E0", low="-1E17 0E0 0E0")[1]
    assert turned.ceiling(F(300), F(600))[0] < 0  # times kinf < 0 this is positive, as k is


@pytest.mark.parametrize("extra, kinf, low, reason", [
    ("TROE/0.5 0 0 0/", "1E13 0E0 0E0", LOW, falloff.NO_TROE), ("TROE/0.5 1E2 0 0/", "1E13 0E0 0E0", LOW, falloff.NO_TROE),
    ("SRI/.45 797 0/", "1E13 0E0 0E0", LOW, falloff.NO_SRI), ("", "1E13 0E0 0E0", "-1E17 0E0 0E0", falloff.SIGNS),
    ("", "-1E13 0E0 0E0", LOW, falloff.SIGNS), ("", "1E13 0E0 0E0", "0E0 0E0 0E0", falloff.SIGNS),
    ("TROE/.6 100 1000/\nSRI/.45 797 979/", "1E13 0E0 0E0", LOW, falloff.OTHER_FORM)])
def test_lines_that_do_not_meet_the_conditions(extra, kinf, low, reason):
    (r,) = problem(reaction(extra, kinf, low)).mechanism.reactions
    with pytest.raises(falloff.Undefined) as err:
        falloff.Falloff(r, F(1))
    assert str(err.value) == reason


def test_negative_efficiency_is_refused():
    r, _ = line("C/3.0/")
    with pytest.raises(falloff.Undefined, match=falloff.NEGATIVE):
        falloff.Falloff(replace(r, efficiencies={"C": F(-1)}), F(1))


# --- The witness ---

def lindemann(high, extra="", way="=>", at=1000):
    """A+B(+M)=>D2(+M) with kinf = high k_lim and Pr = 1 at 1 atm and 1000 K for the efficiency 1."""
    kinf = high * k_lim(at)
    return f"A+B(+M){way}D2(+M) {kinf:.12E} 0E0 0E0\nLOW/{kinf * ONE_ATM:.12E} 0E0 0E0/\n{extra}"


def witnesses(p, *factors, gas="C", pressures=("1", "100")):
    """{name: item}, each accepted by the checker."""
    factors, found = [F(f) for f in factors], {}
    for name, direction in p.falloffs().items():
        found[name] = witness(direction, p, factors, gas, pressures)
        single.verify_witness(found[name], direction, p, factors, gas, pressures)
    return found


def test_witness_at_the_lowest_pressure_that_works():
    """k/k_lim = 4 Pr/(1 + Pr) at 1000 K: 2 at 1 atm, 3.96 at 100 atm."""
    (item,) = witnesses(problem(lindemann(4), 1000, 1001), 1, 3, 10).values()
    assert item["verdicts"] == {"1": "REFUTED", "3": "REFUTED", "10": "UNKNOWN"} and item["reason"] is None
    assert [point and point["P"] for point in item["at"].values()] == ["1", "100", None]
    assert float(item["at"]["1"]["low"]) == pytest.approx(2, rel=1e-3)
    assert float(item["at"]["3"]["low"]) == pytest.approx(400 / 101, rel=1e-3)


def test_efficiency_of_the_gas_counts():
    """With an efficiency of 0.1 k/k_lim is 4 * 0.1/1.1 = 0.36 at 1 atm and 4 * 10/11 = 3.6 at 100."""
    p = problem(lindemann(4, "C/0.1/"), 1000, 1001)
    (item,) = witnesses(p, 1).values()
    assert item["at"]["1"]["P"] == "100" and float(item["at"]["1"]["low"]) == pytest.approx(40 / 11, rel=1e-3)
    (other,) = witnesses(p, 1, gas="B").values()
    assert other["at"]["1"]["P"] == "1"
    (none,) = witnesses(problem(lindemann(4, "C/0/"), 1000, 1001), 1).values()
    assert none["reason"] == single.NO_COLLIDER and none["verdicts"] == {"1": "UNKNOWN"}
    (absent,) = witnesses(p, 1, gas="N2").values()
    assert absent["reason"] == single.NO_GAS and absent["at"] == {"1": None}


def test_named_collider_is_the_only_one():
    text = lindemann(4).replace("(+M)", "(+C)")
    (item,) = witnesses(problem(text, 1000, 1001), 1).values()
    assert item["at"]["1"]["P"] == "1"
    (other,) = witnesses(problem(text, 1000, 1001), 1, gas="B").values()
    assert other["reason"] == single.NO_COLLIDER


def test_reverse_rate_is_divided_by_the_equilibrium_constant():
    """D2(+M)=A+B(+M) with cp/R = 5 for D2, so that Kc = 101325/(R 1000) 1e-6 mol/cm3 at 1000 K. The rate of A+B is
    kinf/Kc Pr/(1 + Pr), and Pr is that of the line as written."""
    kc = 101325 / (8.314462618 * 1000) * 1e-6
    kinf = 4 * k_lim(1000) * kc
    p = problem(f"D2(+M)=A+B(+M) {kinf:.12E} 0E0 0E0\nLOW/{kinf * ONE_ATM:.12E} 0E0 0E0/", 1000, 1001,
                D2=("H   2", *[[5, 0, 0, 0, 0, 0, 0]] * 2))
    item = witnesses(p, 1)["8r"]
    assert item["direction"] == "A+B(+M)=>D2(+M)" and float(item["at"]["1"]["low"]) == pytest.approx(2, rel=5e-3)


def test_a_printed_reverse_rate_counts_as_it_is():
    """REV on the falloff line: 2 k_lim at every pressure, although kinf/Kc is far below, and no bound for the total of the pair."""
    p = problem(f"D2(+M)<=>A+B(+M) 1E-10 0E0 0E0\nLOW/1E-10 0E0 0E0/\nREV/{flat(2)}/", 1000, 1001)
    item = witnesses(p, 1)["8r"]
    assert item["at"]["1"]["P"] == "1" and float(item["at"]["1"]["low"]) == pytest.approx(2, rel=1e-3)
    found, missing = bounded(p, 1)
    assert "A + B" not in found and missing["A + B"]


def test_duplicates_are_added():
    text = f"{lindemann(1.5, 'DUPLICATE')}\n{lindemann(1.5, 'DUPLICATE')}"
    (item,) = witnesses(problem(text, 1000, 1001), 1).values()
    assert len(item["channels"]) == 2 and float(item["at"]["1"]["low"]) == pytest.approx(1.5, rel=1e-3)


def test_witness_where_kinf_is_below_the_limit():
    """Fcent = exp(-1) + exp(1/2) = 2.0166 at 1000 K. At Pr = 4, x + c = -0.002, so F is Fcent, and k = 0.9 * 0.8 * 2.0166."""
    p = problem(lindemann(0.9, HIGH_CENTRE), 1000, 1001)
    assert certify(p.directions["8f"], p, [F(1)])["verdicts"] == {"1": "VERIFIED"}
    (item,) = witnesses(p, 1, pressures=("1", "4", "100")).values()
    assert item["at"]["1"]["P"] == "4" and float(item["at"]["1"]["low"]) == pytest.approx(1.452, rel=1e-3)


@pytest.mark.parametrize("extra, reason", [
    ("TROE/0.5 0 0 0/", falloff.NO_TROE), ("SRI/.45 797 0/", falloff.NO_SRI),
    ("TROE/2 1E30 1 1E9/", falloff.NOT_POSITIVE), ("SRI/-5 0 1E3/", falloff.NOT_POSITIVE)])
def test_no_witness_where_the_formula_has_no_value(extra, reason):
    (item,) = witnesses(problem(lindemann(4, extra), 1000, 1001), 1).values()
    assert reason in item["reason"] and item["verdicts"] == {"1": "UNKNOWN"}


def test_both_readings_must_be_above():
    """T** = 0 at 1000 K and Pr = 1: F = 0.27 without the term and near 1.2 with it. Only the larger is above k_lim."""
    text = lindemann(3, "TROE/.6 100 1000 {}/")
    readings = {name: witnesses(problem(text.format(name), 1000, 1001), 1, pressures=("1",))["8f"]["verdicts"]["1"]
                for name in ("", "1E-20", "0")}
    assert readings == {"": "UNKNOWN", "1E-20": "REFUTED", "0": "UNKNOWN"}


# --- The bound for the total of a pair ---

def bounded(p, *factors):
    """({pair: item}, {pair: reasons}), each item accepted by the checker."""
    sums, factors, found = total.Totals(p), [F(f) for f in factors], {}
    for pair in sums.bounded.values():
        found[pair.label] = certify_bounded(pair, p, factors)
        total.verify_bounded(found[pair.label], pair, p, factors)
    return found, dict(sums.not_bounded)


PLAIN = f"A+B=>C+C {flat(0.3)}"


def test_bound_of_a_sum():
    found, missing = bounded(problem(f"{PLAIN}\n{lindemann(0.5)}", 1000, 1001), 1)
    item = found["A + B"]
    assert not missing and item["channels"] == ["8f", "9f"] and item["verdicts"] == {"1": "VERIFIED"}
    assert 0.8 <= float(F(item["high"])) < 0.82


def test_bound_uses_the_centre_and_refutes_nothing():
    """0.3 + 0.5 * 2.02 = 1.31, while the sum with kinf is 0.8."""
    found, _ = bounded(problem(f"{PLAIN}\n{lindemann(0.5, HIGH_CENTRE)}", 1000, 1001), 1, 2)
    assert found["A + B"]["verdicts"] == {"1": "UNKNOWN", "2": "VERIFIED"}
    assert 1.3 < float(F(found["A + B"]["high"])) < 1.35


def test_bound_with_sri_and_a_power():
    found, _ = bounded(problem(lindemann(0.5, "SRI/5 100 1E4 2 .1/"), 1000, 1001), 10)
    b = 5 * exp(-.1) + exp(-.1)
    assert float(F(found["A + B"]["high"])) == pytest.approx(0.5 * 2 * 1000**.1 * b, rel=2e-2)


def test_bound_in_reverse_is_divided_by_the_equilibrium_constant():
    kc = 101325 / (8.314462618 * 1000) * 1e-6
    p = problem(f"D2(+M)=A+B(+M) {0.5 * k_lim(1000) * kc:.12E} 0E0 0E0\nLOW/1E16 0E0 0E0/\n{HIGH_CENTRE}", 1000, 1001,
                D2=("H   2", *[[5, 0, 0, 0, 0, 0, 0]] * 2))
    assert float(F(bounded(p, 1)[0]["A + B"]["high"])) == pytest.approx(0.5 * 2.0166, rel=2e-2)


def test_bound_with_plog_takes_each_printed_pressure():
    """The PLOG rate is 0.1 k_lim at 1 atm and 0.6 at 10. With 0.5 of the falloff line the total can reach 1.1."""
    plog = f"A+B=>C+C {flat(0.6)}\nPLOG/1E0 {flat(0.1)}/\nPLOG/1E1 {flat(0.6)}/"
    found, _ = bounded(problem(f"{plog}\n{lindemann(0.5)}", 1000, 1001), 1, 2)
    item = found["A + B"]
    assert set(item["nodes"]) == {"1E0", "1E1"} and item["verdicts"] == {"1": "UNKNOWN", "2": "VERIFIED"}
    assert 1.1 <= float(F(item["high"])) < 1.13


def test_bound_with_a_negative_plog_rate_is_open():
    plog = (f"A+B=>C+C {flat(0.1)}\nPLOG/1E0 {flat(0.1)}/\nPLOG/1E1 {flat(-0.1)}/")
    found, _ = bounded(problem(f"{plog}\n{lindemann(0.5)}", 1000, 1001), 1)
    assert found["A + B"]["high"] is None and found["A + B"]["verdicts"] == {"1": "UNKNOWN"}


@pytest.mark.parametrize("second, forge, complaint", [
    (0.6, lambda i: i["nodes"].pop("1E1"), "the pressures are not the printed ones"),
    (0.6, lambda i: None, "P = 1E1 atm: the upper bound is not proved"),
    (-0.1, lambda i: None, "it is not shown that every rate is positive"),
    (-0.1, lambda i: i["positive"].update({"8f 1E1": ["1000", "1001"]}), "8f 1E1: a positive sum is not proved")])
def test_forged_bounds_with_plog_are_rejected(second, forge, complaint):
    """The item of a file whose PLOG rate at 10 atm is as low as at 1 atm, for one where it is higher or negative."""
    def sums(rate):
        plog = f"A+B=>C+C {flat(0.1)}\nPLOG/1E0 {flat(0.1)}/\nPLOG/1E1 {flat(rate)}/"
        return problem(f"{plog}\n{lindemann(0.5)}", 1000, 1001)
    item, p = bounded(sums(0.1), 1)[0]["A + B"], sums(second)
    assert item["verdicts"] == {"1": "VERIFIED"} and item["positive"] == {}
    forge(item)
    (pair,) = total.Totals(p).bounded.values()
    with pytest.raises(single.Rejected) as caught:
        total.verify_bounded(item, pair, p, [F(1)])
    assert complaint in str(caught.value)


def test_duplicates_count_twice_and_negative_ones_as_zero():
    twice = f"{lindemann(0.3, 'DUPLICATE')}\n{lindemann(0.3, 'DUPLICATE')}"
    assert 0.6 <= float(F(bounded(problem(twice, 1000, 1001), 1)[0]["A + B"]["high"])) < 0.62
    one = lindemann(-0.2, "DUPLICATE")
    found, _ = bounded(problem(f"{lindemann(0.5, 'DUPLICATE')}\n{one}", 1000, 1001), 1)
    assert 0.5 <= float(F(found["A + B"]["high"])) < 0.51


OPPOSITE = lindemann(0.5).replace("LOW/", "LOW/-")
NOT_BOUNDED = {
    "A + B + M": f"A+B+M=>D2+M 1E10 0E0 0E0\n{lindemann(0.5)}",
    "T*** and T* are 0": lindemann(0.5, "TROE/0.5 0 0 0/"),
    "Fcent < 0": lindemann(0.5, "TROE/2 1E30 1 1E9/"),
    "c of SRI is 0": lindemann(0.5, "SRI/.45 797 0/"),
    "opposite signs": OPPOSITE,
    "kinf is 0": f"{lindemann(0.5)}\nA+B(+M)=>C+C(+M) 0E0 0E0 0E0\nLOW/1E16 0E0 0E0/",
    "commas": lindemann(0.5, "TROE/.6, 100, 1000/"),
    "a reverse rate without a valid Kc": f"{lindemann(0.5)}\nC(+M)<=>A+B(+M) 1E10 0E0 0E0\nLOW/1E16 0E0 0E0/",  # not balanced
    "HIGH": f"{lindemann(0.5)}\nA+B(+M)=>C+C(+M) 1E10 0E0 0E0\nHIGH/1E5 0E0 0E0/"}


@pytest.mark.parametrize("name", NOT_BOUNDED)
def test_no_bound_and_a_forged_one_is_rejected(name):
    """The item is that of the pair without the trouble. Its channels are named like those of the pair in question."""
    p = problem(NOT_BOUNDED[name], 1000, 1001)
    found, missing = bounded(p, 1)
    assert "A + B" not in found and missing["A + B"]
    good = problem(f"{PLAIN}\n{lindemann(0.5)}" if name == "A + B + M" else lindemann(0.5), 1000, 1001)
    item = bounded(good, 1)[0]["A + B"]
    assert item["verdicts"] == {"1": "VERIFIED"}
    accepted, problems = single.check_items(single.by_channels([item]), total.Totals(p).bounded, p, [F(1)], total.verify_bounded)
    assert not accepted and "not a direction that is tested" in problems[0]


def test_no_bound_with_a_negative_efficiency():
    """The reader refuses such a line, so we put the number in afterwards."""
    p = problem(lindemann(0.5, "C/3.0/"), 1000, 1001)
    p.mechanism = replace(p.mechanism, reactions=[replace(p.mechanism.reactions[0], efficiencies={"C": F(-1)})])
    sums = total.Totals(p)
    assert not sums.bounded and sums.not_bounded[0][0] == "A + B"
    (item,) = witnesses(p, 1).values()
    assert falloff.NEGATIVE in item["reason"]


@pytest.mark.parametrize("extra", [HIGH_CENTRE, "SRI/5 100 1E4/", "TROE/.6 100 1000 0/"])
def test_kinf_in_place_of_the_bound_is_rejected(extra):
    """kinf alone is 0.9 k_lim. The item of the same line without TROE or SRI is what a wrong bound would give."""
    item = bounded(problem(lindemann(0.9), 1000, 1001), 1)[0]["A + B"]
    p = problem(lindemann(0.9, extra), 1000, 1001)
    (pair,) = total.Totals(p).bounded.values()
    assert item["verdicts"] == {"1": "VERIFIED"} and item["channels"] == [c.name for c in pair.channels]
    with pytest.raises(single.Rejected, match="the upper bound is not proved"):
        total.verify_bounded(item, pair, p, [F(1)])


# --- Forged certificates, through the files and the commands ---

LINES = f"{lindemann(4, 'C/0.5/')}\nA+B=>C+C {hump(0.01, 1000)}\nA+A(+M)=>D2(+M) {flat(0.1)}\nLOW/1E16 0E0 0E0/\nA+A=>B+C {flat(0.1)}"


def write(folder, lines):
    contents = {"mech.txt": mechanism_text(lines), "therm.txt": thermo_text(), "tran.txt": TRANSPORT}
    for name, text in contents.items():
        (folder / name).write_text(text)
    return [folder / name for name in contents]


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    return write(tmp_path_factory.mktemp("falloff"), LINES)


@pytest.fixture(scope="module")
def of_directions(files):
    out = files[0].with_name("single.json")
    done = run("chemcert", "collision", *files, "--range", 1000, 1001, "--factor", 1, 3, 5, "--bath", "C", "--pressures", 100, 1,
               "--out", out)
    assert done.returncode == 0, done.stderr
    checked = run("chemcert.collision_check", out, *files)
    assert checked.returncode == 0 and "OK: every certificate checks" in checked.stdout, checked.stdout
    for text in (done.stdout, checked.stdout):
        assert "in pure C at 100, 1 atm" in text and "is the one for an ideal gas" in text
        assert "REFUTED at 1000 K, 1 atm of C: k(T, P) at least 1.33" in text  # 4 * 0.5/1.5
        assert "REFUTED at 1000 K, 100 atm of C: k(T, P) at least 3.92" in text  # 4 * 50/51
        assert "UNKNOWN (no witness supplied)" in text
    return out


@pytest.fixture(scope="module")
def of_totals(files):
    out = files[0].with_name("total.json")
    done = run("chemcert", "collision", *files, "--range", 1000, 1001, "--factor", 1, "--total", "--out", out)
    assert done.returncode == 0, done.stderr
    checked = run("chemcert.collision_total_check", out, *files)
    assert checked.returncode == 0 and "OK: every certificate checks" in checked.stdout, checked.stdout
    assert total.BOUNDED in checked.stdout and "At every pressure" not in checked.stdout
    return out


def test_without_a_species_of_that_name_there_is_no_witness(files):
    done = run("chemcert", "collision", *files, "--range", 1000, 1001, "--factor", 1)
    assert done.returncode == 0 and f"UNKNOWN, no witness is accepted: 8f: A+B(+M)=>D2(+M): {single.NO_GAS}" in done.stdout, done.stdout


@pytest.mark.parametrize("pressures", [["0"], ["-1"], ["1", "nan"], ["one"]])
def test_pressures_must_be_positive_numbers(pressures, files):
    done = run("chemcert", "collision", *files, "--range", 1000, 1001, "--pressures", *pressures)
    assert done.returncode == 2 and "--pressures" in done.stderr


LONG = "1000." + "3" * 5000  # Python prints no integer of more than 4300 digits


@pytest.mark.parametrize("total", [False, True])
@pytest.mark.parametrize("old, new, complaint", [
    ("1001", "1e309", "the range ends above"), ("1001", "1e9999", "the range ends above"),
    ("1001", LONG, "has more than 4000 characters"), ("1", "1e9999", "a factor is not"), ("1", "1e-9999", "a factor is not")])
def test_a_number_out_of_all_proportion_ends_in_a_rejection(old, new, complaint, total, files, request, tmp_path):
    """These ended in an internal error, exit code 3."""
    text = request.getfixturevalue("of_totals" if total else "of_directions").read_text()
    (tmp_path / "forged.json").write_text(text.replace(f'"{old}"', f'"{new}"'))
    done = run(f"chemcert.collision{'_total' * total}_check", tmp_path / "forged.json", *files)
    assert done.returncode == 1 and complaint in done.stdout and "FAILED: 1 problems" in done.stdout, done.stdout + done.stderr


@pytest.mark.parametrize("options", [
    ("--range", "1e309", "2e309"), ("--range", 1000, "1e309"), ("--range", 1000, LONG), ("--factor", "1e9999"),
    ("--factor", "1e-9999"), ("--pressures", "1e-9999"), ("--pressures", "1e9999")])
@pytest.mark.parametrize("total", [[], ["--total"]])
def test_the_search_refuses_such_a_number(options, total, files):
    done = run("chemcert", "collision", *files, "--range", 1000, 1001, "--factor", 1, *options, *total)
    assert done.returncode == 2 and "error: " in done.stderr, done.stderr


def join_channels(cert):
    long = next(i for name in ("items", "bounded") for i in cert.get(name, ()) if len(i["channels"]) > 1)
    long["channels"] = ["+".join(long["channels"])]


FORMS_OF_A_CERTIFICATE = {
    "factors": (lambda c: c.update(factors="135"), "the factors is not a list"),
    "range": (lambda c: c.update(range="12"), "the range is not a list"),
    "range of three": (lambda c: c.update(range=["1000", "1001", "1002"]), "the range has not 2 entries"),
    "items": (lambda c: c.update(items={}), "a list of items is not a list"),
    "channels": (lambda c: c["items"][0].update(channels="8f"), "the channels is not a list"),
    "nodes": (lambda c: c["items"][0].update(nodes="12"), "the nodes is not a list"),
    "no reading": (lambda c: c.update(reading={}), "the options for reading the files"),
    "another reading": (lambda c: c["reading"].update(leave_out=[1]), "the options for reading the files"),
    "duplicates": (lambda c: c["reading"].update(duplicates="middle"), "duplicates is not"),
    "repair_columns": (lambda c: c["reading"].update(repair_columns=1), "repair_columns is not true or false")}


def rejected_as_a_whole(module, path, files, complaint):
    """Nothing in the report can be taken for a verdict, whatever else in the certificate holds."""
    done = run(module, path, *files)
    lines = done.stdout.splitlines()
    assert done.returncode == 1 and complaint in done.stdout, done.stdout + done.stderr
    assert all(text.startswith("REJECTED ") for text in lines[:-1]), done.stdout
    assert lines[-1] == f"FAILED: {len(lines) - 1} problems. The certificate is rejected as a whole and gives no verdict."


@pytest.mark.parametrize("module, fixture", [("collision_check", "of_directions"), ("collision_total_check", "of_totals")])
@pytest.mark.parametrize("name", FORMS_OF_A_CERTIFICATE)
def test_the_form_of_a_certificate(name, module, fixture, files, request, tmp_path):
    change, complaint = FORMS_OF_A_CERTIFICATE[name]
    cert = json.loads(request.getfixturevalue(fixture).read_text())
    change(cert)
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    rejected_as_a_whole(f"chemcert.{module}", tmp_path / "forged.json", files, complaint)


def test_channels_are_compared_as_a_list(files, of_totals, tmp_path):
    cert = json.loads(of_totals.read_text())
    join_channels(cert)
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    rejected_as_a_whole("chemcert.collision_total_check", tmp_path / "forged.json", files, "not a direction that is tested")


def test_a_string_for_the_pressures(files, of_directions, tmp_path):
    cert = json.loads(of_directions.read_text())
    cert["pressures"] = "1"
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    rejected_as_a_whole("chemcert.collision_check", tmp_path / "forged.json", files, "the pressures is not a list")


@pytest.mark.parametrize("module, fixture", [("collision_check", "of_directions"), ("collision_total_check", "of_totals")])
def test_a_repeated_key_is_rejected(module, fixture, files, request, tmp_path):
    text = request.getfixturevalue(fixture).read_text()
    (tmp_path / "forged.json").write_text('{"factors":["1000"],' + text[1:])
    rejected_as_a_whole(f"chemcert.{module}", tmp_path / "forged.json", files, "'factors' is given twice")


@pytest.mark.parametrize("module, fixture", [("collision_check", "of_directions"), ("collision_total_check", "of_totals")])
def test_a_report_names_the_options_of_the_certificate(module, fixture, files, request):
    done = run(f"chemcert.{module}", request.getfixturevalue(fixture), *files)
    assert "as the certificate gives them: duplicates = None, repair_columns = False, skip_unreadable = False" in done.stdout


def item(cert):
    return next(i for i in cert["witnesses"] if i["channels"] == ["8f"])


def point(cert, factor="1"):
    return item(cert)["at"][factor]


FORGED_WITNESS = {
    "P not in the header": (lambda c: point(c).update(P="50"), "P is not one of the pressures"),
    "P taken out of the header": (lambda c: c.update(pressures=["100"]), "P is not one of the pressures"),
    "negative P": (lambda c: c.update(pressures=["-1", "1", "100"]), "a pressure is not positive"),
    "another gas": (lambda c: None, None),
    "no such gas": (lambda c: c.update(gas="N2"), "the reason for no witness"),
    "T too low": (lambda c: point(c).update(T="999"), "T is outside the range"),
    "T too high": (lambda c: point(c).update(T="1002"), "T is outside the range"),
    "more than k": (lambda c: point(c).update(low="1.3334"), "does not reach the lower bound"),
    "not above F": (lambda c: point(c).update(low="1"), "the lower bound is not above F"),
    "above another F": (lambda c: item(c)["at"].update({"5": {"T": "1000", "P": "100", "low": "5.01"}}),
                        "does not reach the lower bound"),
    "verdict": (lambda c: item(c)["verdicts"].update({"5": "REFUTED"}), "the verdicts do not follow"),
    "VERIFIED": (lambda c: item(c)["verdicts"].update({"5": "VERIFIED"}), "the verdicts do not follow"),
    "no factor": (lambda c: item(c)["at"].pop("5"), "the factors are not those"),
    "direction": (lambda c: item(c).update(direction="A + A => D2"), "wrong direction"),
    "a reason": (lambda c: item(c).update(reason="none"), "the reason for no witness"),
    "channel": (lambda c: item(c).update(channels=["9f"]), "not a direction that is tested"),
    "missing": (lambda c: c["witnesses"].pop(), "no certificate"),
    "twice": (lambda c: c["witnesses"].append(copy.deepcopy(item(c))), "given twice"),
    "claim": (lambda c: c.update(witness_claim="k(T, P) <= F k_lim"), "unknown claim about falloff")}


@pytest.mark.parametrize("name", FORGED_WITNESS)
def test_forged_witnesses_are_rejected(name, files, of_directions, tmp_path):
    forge, complaint = FORGED_WITNESS[name]
    cert = json.loads(of_directions.read_text())
    forge(cert)
    if name == "another gas":  # the rates of B, which counts 1, claimed for C, which counts 1/2
        for f, value in (("1", "1.99"), ("3", "3.95")):
            item(cert)["at"][f]["low"] = value
        complaint = "does not reach the lower bound"
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    _, _, _, problems, _ = single.check_all(tmp_path / "forged.json", *files)
    assert any(complaint in text for text in problems), problems


SPOOF = "    REFUTED at 1000 K, 1 atm of H"


@pytest.mark.parametrize("gas", [f"absent\n{SPOOF}\n", "absent H", "", "absent\u2028"])
def test_a_gas_that_is_not_one_word_is_rejected(gas, files, of_directions, tmp_path):
    """No line is made for it, so there is no witness, and the name was printed as it is: here with a verdict of its own."""
    cert = json.loads(of_directions.read_text())
    cert["gas"] = gas
    for i in cert["witnesses"]:
        i.update(at=dict.fromkeys(i["at"]), verdicts=dict.fromkeys(i["verdicts"], "UNKNOWN"), reason=single.NO_GAS)
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    done = run("chemcert.collision_check", tmp_path / "forged.json", *files)
    assert done.returncode == 1 and "the gas is not one word" in done.stdout, done.stdout
    assert SPOOF not in done.stdout.splitlines()


@pytest.mark.parametrize("program, key", [("collision_check", "items"), ("collision_check", "witnesses"),
                                          ("collision_total_check", "items"), ("collision_total_check", "bounded")])
def test_a_rejection_prints_the_text_of_a_certificate_on_one_line(program, key, request, files, tmp_path):
    cert = json.loads(request.getfixturevalue("of_directions" if program == "collision_check" else "of_totals").read_text())
    cert[key][0]["channels"] = [f"1f\n{SPOOF}"]
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    done = run(f"chemcert.{program}", tmp_path / "forged.json", *files)
    assert done.returncode == 1 and f"1f\\n{SPOOF}: not a direction that is tested" in done.stdout, done.stdout
    assert SPOOF not in done.stdout.splitlines()


def test_the_search_refuses_a_gas_that_is_not_one_word(files):
    done = run("chemcert", "collision", *files, "--range", 1000, 1001, "--bath", f"C\n{SPOOF}")
    assert done.returncode == 2 and "--bath" in done.stderr and SPOOF not in done.stdout


@pytest.mark.parametrize("t", ["1000.0001", "1000.00000000000000000001", "3001/3"])
def test_the_temperature_of_a_witness_is_printed_as_certified(t, files, of_directions, tmp_path):
    cert = json.loads(of_directions.read_text())
    point(cert).update(T=t, low="1.3")
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    _, witnessed, _, problems, _ = single.check_all(tmp_path / "forged.json", *files)
    text = "\n".join(single.witness_lines(witnessed, cert["gas"], cert["pressures"], {}))
    assert not problems and f"REFUTED at {t} K, 1 atm of C: k(T, P) at least 1.3 " in text, (problems, text)


def test_no_temperature_is_rounded_in_a_report():
    texts = "1000", "1e3", "1000.50", "8000001/8000", "3001/3", "1234567.891", "1000.00000000000000000001"
    assert [single.plain(text) for text in texts] == ["1000", "1000", "1000.5", "1000.000125", "3001/3", "1234567.891", texts[-1]]
    assert single.plain(F(2001, 2)) == "1000.5"


def test_a_witness_for_another_efficiency_is_rejected(of_directions, tmp_path):
    """The certificate is for the efficiency 0.5, the file says 0.1: 4 * 0.1/1.1 is below k_lim."""
    files = write(tmp_path, LINES.replace("C/0.5/", "C/0.1/"))
    cert = json.loads(of_directions.read_text())
    cert["reactions_sha256"] = hashlib.sha256(files[0].read_bytes()).hexdigest()
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    _, witnessed, _, problems, _ = single.check_all(tmp_path / "forged.json", *files)
    assert any("does not reach the lower bound" in text for text in problems), problems
    assert all(i["channels"] != ["8f"] for i in witnessed)


def test_a_witness_just_below_the_limit_is_rejected():
    """k/k_lim = 2 (1 - 1e-9) at 1 atm and 1000 K. The certificate says a bit more than 2, at F = 2."""
    p = problem(lindemann(4 * (1 - 1e-9)), 1000, 1001)
    direction = p.falloffs()["8f"]
    high = single.AtPressure(direction, p, "C").at(F(1000), F(1)).exp()
    assert high < 2 and high > 1.999  # the made-up numbers have 8 digits or more
    forged = {"channels": ["8f"], "direction": direction.label, "reason": None, "verdicts": {"2": "REFUTED"},
              "at": {"2": {"T": "1000", "P": "1", "low": "2.0000000001"}}}
    with pytest.raises(single.Rejected, match="does not reach the lower bound"):
        single.verify_witness(forged, direction, p, [F(2)], "C", ["1"])


def test_a_witness_where_the_formula_has_no_value_is_rejected():
    p = problem(lindemann(4, "TROE/0.5 0 0 0/"), 1000, 1001)
    direction = p.falloffs()["8f"]
    forged = witness(problem(lindemann(4), 1000, 1001).falloffs()["8f"], problem(lindemann(4), 1000, 1001), [F(1)], "C", ["1"])
    with pytest.raises(single.Rejected, match="the reason for no witness"):
        single.verify_witness(forged, direction, p, [F(1)], "C", ["1"])
    forged["reason"] = single.AtPressure(direction, p, "C").obstacle
    with pytest.raises(single.Rejected, match="a witness where there can be none"):
        single.verify_witness(forged, direction, p, [F(1)], "C", ["1"])


def test_a_witness_where_the_centre_is_negative_is_rejected():
    """Fcent = 2 exp(-T/2000) - 1 is positive below 1386 K and negative above."""
    p = problem(lindemann(4000, "TROE/-1 2000 1E30/"), 1000, 2000)
    direction = p.falloffs()["8f"]
    good = witness(direction, p, [F(1)], "C", ["1"])
    single.verify_witness(good, direction, p, [F(1)], "C", ["1"])
    good["at"]["1"]["T"] = "1500"
    with pytest.raises(single.Rejected, match=f"no rate at this T and P: {falloff.NOT_POSITIVE}"):
        single.verify_witness(good, direction, p, [F(1)], "C", ["1"])


def of_aa(cert):
    return next(i for i in cert["bounded"] if i["direction"] == "A + A")


FORGED_BOUND = {
    "channel left out": (lambda c: of_aa(c)["channels"].pop(), "not a direction that is tested"),
    "channel added": (lambda c: of_aa(c)["channels"].append("8f"), "not a direction that is tested"),
    "bound too low": (lambda c: of_aa(c).update(high="0.39"), "the upper bound is not proved"),
    "no bound": (lambda c: of_aa(c).update(high=None), "pieces without an upper bound"),
    "negative bound": (lambda c: of_aa(c).update(high="-1"), "the upper bound is not positive"),
    "a piece missing": (lambda c: of_aa(c)["nodes"].pop(), "the pieces miss the range"),
    "verdict": (lambda c: of_aa(c).update(verdicts={"1": "REFUTED"}), "the verdicts do not follow"),
    "VERIFIED": (lambda c: next(i for i in c["bounded"] if i["direction"] == "A + B").update(verdicts={"1": "VERIFIED"}),
                 "the verdicts do not follow"),
    "class": (lambda c: of_aa(c).update({"class": total.COMPLETE}), "wrong pair or class"),
    "another entry": (lambda c: of_aa(c).update(low="1"), "not the entries of its class"),
    "missing": (lambda c: c["bounded"].pop(), "no certificate"),
    "twice": (lambda c: c["bounded"].append(copy.deepcopy(of_aa(c))), "given twice"),
    "pairs without a bound": (lambda c: c["apart"]["not_bounded"].append(["A + C", []]), "in no sum"),
    "claim": (lambda c: c.update(bound_claim=c["claim"]), "unknown claim about the total"),
    "meaning": (lambda c: c["meaning"].pop(total.BOUNDED), "meaning")}


@pytest.mark.parametrize("name", FORGED_BOUND)
def test_forged_bounds_are_rejected(name, files, of_totals, tmp_path):
    forge, complaint = FORGED_BOUND[name]
    cert = json.loads(of_totals.read_text())
    forge(cert)
    (tmp_path / "forged.json").write_text(json.dumps(cert))
    _, _, problems, _ = total.check_all(tmp_path / "forged.json", *files)
    assert any(complaint in text for text in problems), problems


def test_no_two_gases_look_alike_in_a_report(capsys):
    """An escape character and the four characters that stand for it in a report. Only the first gas is a collider: the witness
    holds for it, and k = 0 in the other."""
    control, literal = "X\x1b", "X\\x1b"
    lines = {}
    for gas in (control, literal, "N2", "CH2(S)", '"N2"'):
        found = [{"channels": ["8f"], "direction": "A+B(+M)=>D2(+M)", "reason": None,
                  "at": {"1": {"T": "1000", "P": "1", "low": "2"}}}]
        say(*single.witness_lines(found, gas, ["1"], {}))
        lines[gas] = capsys.readouterr().out
        assert lines[gas].count("\n") == 4
    assert len(set(lines.values())) == len(lines)
    assert '1 atm of "X\\u001b": k' in lines[control] and '1 atm of "X\\\\x1b": k' in lines[literal]
    assert "in pure N2 at 1 atm" in lines["N2"] and "1 atm of CH2(S): k" in lines["CH2(S)"]
