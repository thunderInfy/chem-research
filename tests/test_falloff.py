"""The float estimate of k(T, P) in experiments/survey1/falloff.py: values worked out by hand, and the bounds of
notes/falloff-pressure.md against random Pr."""
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest
from test_collision import k_lim, problem

SURVEY = str(Path(__file__).resolve().parents[1] / "experiments" / "survey1")
sys.path.insert(0, SURVEY)
import falloff  # noqa: E402

sys.path.remove(SURVEY)

GRID = [F(t) for t in range(700, 901, 50)]
LINE = "A+B(+M)=>D2(+M) {:.12E} 0E0 0E0\nLOW/{:.12E} 0E0 0E0/"


def case(reactions, grid=GRID):
    return falloff.Case(problem(reactions, int(grid[0]), int(grid[-1])), grid)


def read(auxiliary, a0="1E16"):
    p = problem(f"A+B(+M)=>D2(+M) 1E13 0E0 0E0\nLOW/{a0} 0E0 0E0/\n{auxiliary}", 700, 900)
    return falloff.read(p.mechanism.reactions[0], GRID, p.kelvin)


# --- k/kinf of one line. Pr = 1000 [M], with [M] in mol/cm3 ---

@pytest.mark.parametrize("auxiliary, log_m, expected", [
    ("", -3, 1 / 2), ("", -2, 10 / 11),
    # Fcent = 0.9*0 + 0.1*1: L = -1, C = 0.27, N = 2.02; at Pr = 1 y = 0.27/(2.02 - 0.0378) = 0.136212, F = 10^-0.981784
    ("TROE/.9 1E30 1E-30/", -3, 0.5 * 0.104284), ("TROE/.1 1E-30 1E30/", -3, 0.5 * 0.104284),
    # Fcent = 1 + exp(-0/T) = 2 as printed, L = 0.30103, C = -0.601690, N = 0.367692; at Pr = 1 y = -0.601690/0.451929, F = 10^0.108574
    ("TROE/.5 1E30 1E30 1E-30/", -3, 0.5 * 1.284026),
    # B = 0.01: at Pr = 1 X = 1, at Pr = 10 X = 1/2; and with d T^e = 2 T
    ("SRI/.01 0 1E-30/", -3, 0.5 * 0.01), ("SRI/.01 0 1E-30/", -2, 10 / 11 * 0.1),
    ("SRI/.01 0 1E-30 2 1/", -2, 10 / 11 * 0.1 * 2 * np.arange(700, 901, 50))])
def test_k_over_kinf_by_hand(auxiliary, log_m, expected):
    assert falloff.blend(read(auxiliary), log_m) == pytest.approx(np.broadcast_to(expected, 5), rel=1e-5)


def test_an_sri_bracket_that_is_0_at_800_kelvin():
    """B = exp(-T/800) - exp(-800/T) is positive below and negative above."""
    k = falloff.blend(read("SRI/-1 800 800/"), -3)
    assert k[1] > 0 and k[2] == 0 and np.isnan(k[3])


def test_the_temperature_dependence_of_pr():
    """k0/kinf = 1000 T^-2 exp(-(3000 - 1000)/T)."""
    p = problem("A+B(+M)=>D2(+M) 1E13 1E0 1E3\nLOW/1E16 -1E0 3E3/", 700, 900)
    line, t = falloff.read(p.mechanism.reactions[0], GRID, p.kelvin), np.array(GRID, dtype=float)
    assert 10**line.low == pytest.approx(1000 * t**-2 * np.exp(-2000 / t))


@pytest.mark.parametrize("auxiliary, printed, program", [
    ("TROE/.5 0 0 0/", None, 1e-300), ("TROE/.5 100 0/", None, 0.5 * np.exp(-8)), ("TROE/2 1 1E-3/", None, 1e-300),
    ("TROE/.4 0 1E30/", None, 0.4), ("TROE/.4 1E30 1E30 0/", 2, 1), ("SRI/-2 1 1/", None, None), ("SRI/1 100 0/", None, None)])
def test_the_two_readings(auxiliary, printed, program):
    line = read(auxiliary)
    for found, expected in ((line.printed[2], printed), (line.program[2], program)):
        assert np.isnan(found) if expected is None else found == pytest.approx(np.log10(expected), abs=1e-9)
    assert np.isnan(falloff.bound(line, "printed")).all() == (printed is None)


def test_opposite_signs_and_no_k0():
    assert np.isnan(falloff.bound(read("", "-1E16"), "printed")).all()
    for auxiliary in ("", "TROE/.5 100 1000/", "SRI/1 100 300/"):
        assert (falloff.blend(read(auxiliary, "0E0"), 3) == 0).all()


# --- The bounds, in floats ---

def made(form, log_f, scale=1.0):
    log_f = np.asarray(log_f, dtype=float)
    return falloff.Line(form, np.zeros(log_f.shape), log_f, log_f, scale * np.ones(log_f.shape))


@pytest.mark.parametrize("form", ["LOW", "TROE", "SRI"])
def test_the_bound_holds_at_random_pr(form):
    random = np.random.default_rng(154)
    log_f = 0 * np.ones(200000) if form == "LOW" else np.concatenate([
        random.uniform(-3, 0, 80000), random.uniform(0, 2, 80000), random.uniform(-300, 0, 20000), random.uniform(0.55, 0.63, 20000)])
    line = made(form, log_f, 0.7 if form == "SRI" else 1.0)
    for spread in (3, 20, 3000):
        k = falloff.blend(line, random.uniform(-spread, spread, len(log_f)))
        assert (k >= 0).all() and (k <= falloff.bound(line, "printed") * (1 + 1e-12)).all()


def test_the_bound_at_and_near_the_pole():
    """N = 0.14 x: there F = 1, so with Fcent <= 1 the bound kinf is reached to 1.8e-6; with Fcent > 1 it still holds."""
    log_f = np.concatenate([np.linspace(-20, 0, 1001), np.linspace(0.001, 1.3, 1001)])
    line = made("TROE", log_f)
    pole = (0.75 - 1.27 * log_f) / 0.14 + 0.4 + 0.67 * log_f
    assert pole == pytest.approx(5.757143 - 8.401429 * log_f, abs=1e-5)
    for shift in (0, *(sign * 10.0**-n for n in range(1, 16) for sign in (1, -1))):
        k = falloff.blend(line, pole + shift)
        assert (k <= falloff.bound(line, "printed") * (1 + 1e-12)).all()
    k = falloff.blend(line, pole)[:1001]
    assert (k > 1 - 1.8e-6).all() and (k <= 1).all()


@pytest.mark.parametrize("form, most", [("TROE", 1.4), ("SRI", 2)])
def test_how_much_too_large_the_bound_is_above_1(form, most):
    line = made(form, np.linspace(0.001, 1.3, 300))
    # The peak at x = 0 is narrow where N is near 0, so it is not left to the scan
    best = np.max([falloff.blend(line, x) for x in (0.4 + 0.67 * line.printed, *np.arange(-6, 8, 0.01))], axis=0)
    gap = falloff.bound(line, "printed") / best
    assert (gap >= 1).all() and (gap <= most * (1 + 1e-5)).all()
    if form == "TROE":
        assert (gap <= 1 + 0.399 * 10**(-0.67 * line.printed)).all()


def test_the_bound_where_n_is_0():
    """L = 75/127: y = -1/0.14 at every x but 0, so F = Fcent^(49/2549) = 1.02648 and the bound is too large by Fcent^(2500/2549)."""
    line, places = made("TROE", [75 / 127]), np.arange(-6.005, 20, 0.01)  # x = 0 is at 0.7957, between two of them
    k = np.array([falloff.blend(line, x)[0] for x in places])
    assert k * (1 + 10.0**-places) == pytest.approx(np.full(len(places), 1.0264843), rel=1e-6)
    assert falloff.bound(line, "printed")[0] / k.max() == pytest.approx(3.794887, rel=1e-6)


# --- Directions and sums ---

def test_k_over_k_lim_in_a_mixture_and_the_first_pressure():
    """kinf = 4 k_lim(700 K) and k_lim grows with T, so at 700 K k passes k_lim first, where Pr/(1 + Pr) = 1/4."""
    kinf = 4 * k_lim(700)
    c = case(LINE.format(kinf, 1000 * kinf) + "\nC/0.5/ P+/0.0/")
    (d,) = c.problem.directions.values()
    rates = c.rates(d)
    ((_, ratio),) = rates
    assert ratio == pytest.approx([kinf / k_lim(float(t)) for t in GRID])
    pressure = 1 / 3 / 1000 * 82.057366 * 700  # atm
    assert c.at(rates, pressure)[0] == pytest.approx(1)
    assert c.at(rates, 2 * pressure, "C")[0] == pytest.approx(1)
    assert (c.at(rates, 1, "P+") == 0).all()
    assert c.first_above(rates) == pytest.approx([pressure, 700], rel=1e-3)
    assert c.first_above(rates, "C") == pytest.approx([2 * pressure, 700], rel=1e-3)
    assert c.first_above(rates, "P+") is None


def test_a_named_collider_is_the_only_one():
    kinf = 4 * k_lim(700)
    c = case(LINE.format(kinf, 1000 * kinf).replace("+M", "+C"))
    assert [c.efficiency("%df" % c.problem.mechanism.reactions[0].line, gas) for gas in (None, "C", "N2")] == [1, 1, 0]


def test_what_is_counted_for_single_directions():
    """The bound: below, above because of Fcent = 2, and missing; then a kinf above the limit."""
    results = []
    for share, auxiliary in ((0.9, "TROE/.5 100 1000/"), (0.9, "TROE/.5 1E30 1E30 1E-30/"), (0.9, "TROE/.5 0 0 0/"), (2, "")):
        c = case(LINE.format(share * k_lim(700), 1e16) + "\n" + auxiliary)
        results.append(falloff.single_directions(c, list(c.problem.directions.values())))
    below, centre, undefined, above = results
    assert below["counts"]["1"]["bound below F, printed"] == 1 and not below["bound fails"] and not below["k at a pressure"]
    (x,) = centre["bound fails"]
    assert x["fails at F"] == {"printed": [1], "program": [1]} and x["reason"] == falloff.CENTRE
    assert x["bound"]["printed"] == [1.8, 700]
    # At x = 0 F = Fcent = 2 and Pr = 10^-C = 2.51 * 2^0.67 = 3.997, so the largest k/kinf is at least 2*3.997/4.997
    assert 0.9 * 1.5997 < x["largest over T and [M]"]["printed"] < 1.8
    (x,) = undefined["bound fails"]
    assert x["fails at F"] == {"printed": [1, 2, 10, 100], "program": []} and x["reason"] == falloff.UNDEFINED
    assert above["counts"]["1"]["kinf above F"] == 1 and above["counts"]["2"]["bound below F, printed"] == 1
    assert above["counts"]["1"]["kinf and k at some P above 1"] == 1


@pytest.mark.parametrize("extra, today, stays_out", [
    ("", "complete for [M] -> 0", []), ("\nTROE/.5 0 0 0/", "incomplete", [falloff.UNDEFINED]),
    ("\nA+B+M=>D2+M 1E10 0E0 0E0", "complete for [M] -> 0", ["third body, vanishes as [M] -> 0"])])
def test_pair_sums(extra, today, stays_out):
    """A plain channel at 0.5 k_lim and a falloff one at 0.4 k_lim: 0.9 at every pressure."""
    limit = k_lim(700)
    c = case(f"A+B=>C+C {0.5 * limit:.12E} 0E0 0E0\n" + LINE.format(0.4 * limit, 1e16) + extra)
    counts = falloff.pair_sums(c, falloff.total.Totals(c.problem))["counts"]
    found = counts[today]
    assert found["with (+M)"] == 1 and list(found["stays out"]) == stays_out
    assert found["would be complete"] == (not stays_out)
    assert found["complete"]["1"]["bound below F"] == (not stays_out)


def sri(share, d):
    """A line with kinf = share k_lim(700), Pr = 1000 [M], B = 1 and e = 0."""
    kinf = share * k_lim(700)
    return LINE.format(kinf, 1000 * kinf) + f"\nSRI/1 0 1E-30 {d} 0/"


def rate_and_bound(reactions):
    """Of the only direction, over k_lim at 700 K; the rate at Pr = 1."""
    c = case(reactions)
    (d,) = c.problem.directions.values()
    rates = c.rates(d)
    return c.at(rates, 1e-3 * falloff.GAS * 700)[0], c.bounded(rates, "printed")[0]


@pytest.mark.parametrize("share, d, rate, bound", [(-1, -1, 0.5, 1), (-1, 1, -0.5, 0), (1, -1, -0.5, 0), (1, 1, 0.5, 1)])
def test_an_sri_line_with_any_signs(share, d, rate, bound):
    """k = kinf d/2 at Pr = 1, and the bound is max(0, kinf d)."""
    assert rate_and_bound(sri(share, d)) == pytest.approx((rate, bound))


def test_a_troe_line_with_a_negative_kinf_and_fcent_above_1():
    """Fcent = 2. At Pr = 1 k = -1.284026/2 (F as worked out above). The bound is 0; kinf Fcent = -2 would be below the rate."""
    kinf = -k_lim(700)
    assert rate_and_bound(LINE.format(kinf, 1000 * kinf) + "\nTROE/.5 1E30 1E30 1E-30/") == pytest.approx((-0.642013, 0), rel=1e-5)


def test_a_duplicate_with_a_negative_kinf_and_a_negative_d():
    """1/2 + 0.75/2 = 0.875 at Pr = 1, and the bound is 1 + 0.75. A bound 0 for the first line would give 0.75, below the rate."""
    assert rate_and_bound(f"{sri(-1, -1)}\nDUPLICATE\n{sri(0.75, 1)}\nDUPLICATE") == pytest.approx((0.875, 1.75))


@pytest.mark.parametrize("plain, low, bound, below", [
    (0.5, 0.4, 0.9, [1, 1]), (0.5, 0.8, 1.3, [0, 1]), (2, 0.4, 2.4, [0, 0]), (None, 1.5, 1.5, [0, 1])])
def test_a_pair_with_no_plog_line_is_tested_once(plain, low, bound, below):
    """Shares of k_lim(700). With no printed pressure the condition of Proposition 3 must not pass by being empty."""
    limit = k_lim(700)
    c = case((f"A+B=>C+C {plain * limit:.12E} 0E0 0E0\n" if plain else "") + LINE.format(low * limit, 1e16))
    found = falloff.pair_sums(c, falloff.total.Totals(c.problem))
    (counts,) = [x["complete"] for x in found["counts"].values() if x["with (+M)"]]
    assert [counts[f]["bound below F"] for f in ("1", "2")] == below
    assert [x["bound"] for x in found["complete, bound above 1"]] == ([bound] if bound > 1 else [])


def test_the_printed_pressures_of_all_plog_lines_count():
    """Shares of k_lim(700): 0.1, 0.8, 0.1 at 1, 4, 16 atm; 0.1, 0.2 at 2, 8 atm; a falloff line with 0.1. The sum is largest at 4 atm,
    0.8 + 0.1 sqrt(2) + 0.1 = 1.0414. At 2 and 8 atm it is at most 0.1 sqrt(8) + 0.2 + 0.1 = 0.583."""
    limit = k_lim(700)

    def plog(line, shares):
        return "\n".join([f"{line} 1E10 0E0 0E0"] + [f"PLOG/{p}E0 {x * limit:.12E} 0E0 0E0/" for p, x in shares.items()])

    c = case("\n".join([plog("A+B=>C+C", {1: 0.1, 4: 0.8, 16: 0.1}), plog("A+B=>D2", {2: 0.1, 8: 0.2}), LINE.format(0.1 * limit, 1e16)]))
    (x,) = falloff.pair_sums(c, falloff.total.Totals(c.problem))["complete, bound above 1"]
    assert x["bound"] == pytest.approx(0.9 + 0.1 * 2**0.5, rel=1e-3)
