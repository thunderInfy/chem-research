"""The variant builder of experiments/ignition1 on a small made-up mechanism, against rates computed by hand."""
from math import exp, log
from pathlib import Path

import cantera as ct
import numpy as np
import pytest
from made_up import mechanism_text, problem, thermo_text
from plain_imports import PlainImports

with PlainImports(Path(__file__).parents[1] / "experiments" / "ignition1"):
    import variants

THERMO = {"B": ("H   1", -1000, 2)}  # so ln Kc of A=B is 2 + 1000/T, which is 3 at 1000 K
REACTIONS = """
A=B            1.0E+05  0.0  0.0
REV/ 1.0E+05  0.0  0.0 /
A=C            2.0E+05  0.0  0.0
REV/ 1.0E+05  0.0  0.0 /
DUPLICATE
A=C            3.0E+05  0.0  0.0
REV/ 3.0E+05  0.0  0.0 /
DUPLICATE
D2+M=A+A+M     1.0E+15  0.0  0.0
REV/ 1.0E+12  0.0  0.0 /
D2/3.0/
A+B=D2         1.0E+10  0.0  0.0
REV/ 0.0  0.0  0.0 /
B=>C           1.0E+03  0.0  0.0
B+C=D2         1.0E+09  0.0  0.0
"""


@pytest.fixture(scope="module")
def mechanism(tmp_path_factory):
    folder = tmp_path_factory.mktemp("ignition1")
    (folder / "mech.txt").write_text(mechanism_text(REACTIONS))
    (folder / "therm.txt").write_text(thermo_text(**THERMO))
    made_up = problem(REACTIONS, **THERMO)
    return variants.Mechanism(made_up, variants.convert(made_up, folder / "mech.txt", folder / "therm.txt",
                                                        folder / "out.yaml"))


def equation(mechanism, e):
    return mechanism.names[e].split(":")[1].strip()


def test_entries_and_selection(mechanism):
    # A=B; the two lines A=C as one entry; D2+M. In the published list they are reactions 0-1, 2-5 and 6-7.
    assert (mechanism.forward, mechanism.reverse) == ([[0], [2, 4], [6]], [[1], [3, 5], [7]])
    assert mechanism.zero == [8]
    worst = variants.worst_residuals(mechanism)
    # A=B: |0 - (2 + 1000/T)| is largest at 500 K. A=C: kf/kr = 5/4 and Kc = 1.
    assert worst[0] == pytest.approx(4, abs=1e-9)
    assert worst[1] == pytest.approx(log(5 / 4), abs=1e-9)
    assert {v: mechanism.swapped(v, worst) for v in variants.VARIANTS} == {
        "A": set(), "B10": {0, 2}, "B2": {0, 2}, "C": {1}, "D": {0, 1, 2}, "E": {0, 1, 2}}
    assert {v: mechanism.swapped(v, worst) for v in variants.FORWARD} == {"B10f": {0, 2}, "Cf": {1}}


def test_swap_of_one_entry(mechanism):
    gas, kept = mechanism.build({0})
    assert kept == [0, *range(2, 11)]
    gas.TP = 1000, ct.one_atm
    assert gas.forward_rate_constants[0] == pytest.approx(1e5, rel=1e-12)
    assert gas.reverse_rate_constants[0] == pytest.approx(1e5 / exp(3), rel=1e-9)
    assert not gas.reverse_rate_constants[1:-1].any() and gas.reverse_rate_constants[-1] > 0
    assert variants.check_variant(mechanism, {0})[0] < 1e-9


def test_duplicates_third_body_and_zero_reverse(mechanism):
    gas, kept = mechanism.build({1, 2}, zero=True)
    assert kept == [0, 1, 2, 4, 6, 8, 9, 10]
    assert [r.reversible for r in gas.reactions()] == [False, False, True, True, True, True, False, True]
    gas.TPX = 1000, ct.one_atm, "A:1, B:1, C:1, D2:2"
    kf, kr = gas.forward_rate_constants, gas.reverse_rate_constants
    assert kr[2] + kr[3] == pytest.approx(5e5, rel=1e-9)  # Kc of A=C is 1
    # g/RT of D2 and of A is 5/2 - 5/2 ln T, so Kc of D2=2A is exp(-5/2 + 5/2 ln T) times one atmosphere over RT
    kc = 1000**2.5 * exp(-2.5) * 101325 / (8314.462618 * 1000)
    assert kf[4] / kr[4] == pytest.approx(kc, rel=1e-8)
    # The third body, with its efficiencies, enters both directions: [M] = c (3 + 3*2)/5
    concentration = gas.density_mole
    a, d2, m = concentration / 5, 2 * concentration / 5, concentration * 9 / 5
    assert gas.forward_rates_of_progress[4] == pytest.approx(1e12 * d2 * m, rel=1e-9)
    assert gas.reverse_rates_of_progress[4] == pytest.approx(1e12 / kc * a * a * m, rel=1e-8)
    assert variants.check_variant(mechanism, {0, 1, 2}, zero=True)[0] < 1e-9


def test_forward_rates_replaced(mechanism):
    gas, kept = mechanism.build({0, 1, 2}, forward=True)
    assert kept == [1, 3, 5, 7, 8, 9, 10]  # the printed reverse directions B=A, C=A (twice) and A+A+M=D2+M stay
    assert [r.reversible for r in gas.reactions()] == [True, True, True, True, False, False, True]
    gas.TPX = 1000, ct.one_atm, "A:1, B:1, C:1, D2:2"
    printed, new = gas.forward_rate_constants, gas.reverse_rate_constants
    assert printed[:4] == pytest.approx([1e5, 1e5, 3e5, 1e6], rel=1e-12)  # the last one from cm6/mol2 to m6/kmol2
    assert new[0] == pytest.approx(1e5 * exp(3), rel=1e-9)  # kr Kc of A=B
    assert new[1] + new[2] == pytest.approx(4e5, rel=1e-9)  # Kc of A=C is 1, so the sum of the two printed kr
    kc = 1000**2.5 * exp(-2.5) * 101325 / (8314.462618 * 1000)  # of D2=2A, as above
    assert new[3] == pytest.approx(1e6 * kc, rel=1e-8)
    d2, m = 2 * gas.density_mole / 5, gas.density_mole * 9 / 5
    assert gas.reverse_rates_of_progress[3] == pytest.approx(1e6 * kc * d2 * m, rel=1e-8)
    assert variants.check_variant(mechanism, {0, 1, 2}, forward=True)[0] < 1e-9
    assert variants.check_variant(mechanism, {0}, forward=True)[0] < 1e-9
    assert np.max(variants.imbalance_at_equilibrium(gas, 1000, "A:1")) < 1e-6


def test_fast_rates(mechanism):
    # A=B is off by exp(-2 - 1000/T), so kr Kc = 1e5 exp(2 + 1000/T) is largest at 500 K, and kf/Kc at 2000 K
    (e, new, t, printed), = variants.fast_rates(mechanism, forward=True, order=1, limit=1e6)
    assert (e, t) == (0, 500) and (new, printed) == pytest.approx((1e5 * exp(4), 1e5), rel=1e-9)
    (_, new, t, _), = [x for x in variants.fast_rates(mechanism, order=1, limit=1e3) if x[0] == 0]
    assert t == 2000 and new == pytest.approx(1e5 * exp(-2.5), rel=1e-9)
    # D2+M=A+A+M has 2 reactants with the third body; kr = 1e12 cm6/(mol2 s) and Kc in mol/cm3
    (e, new, t, printed), = variants.fast_rates(mechanism, forward=True, order=2, limit=1e6)
    kc = 2000**2.5 * exp(-2.5) * 101325 / (8314.462618 * 2000) / 1000
    assert (e, t) == (2, 2000) and (new, printed) == pytest.approx((1e12 * kc, 1e15), rel=1e-8)


def test_equilibrium_stops_the_swapped_reactions(mechanism):
    gas = variants.check_variant(mechanism, {0, 1, 2})[1]
    assert np.max(variants.imbalance_at_equilibrium(gas, 1000, "A:1")) < 1e-6
