"""The float estimates for HeH+ (experiments/twoel/heh_one.py, heh_two.py) on known cases."""
from pathlib import Path

import pytest
from flint import fmpq
from plain_imports import PlainImports

DIR = Path(__file__).resolve().parents[1] / "experiments" / "twoel"
PLAIN = PlainImports(DIR)


@pytest.fixture
def heh_two():
    with PLAIN:
        import heh_two
        yield heh_two


def test_one_electron(heh_two):
    # charges 2, 0: helium ion; charges 1, 1: notes/h2plus-exact.md. Each level has its own best exponent
    levels = heh_two.heh_one.levels
    assert levels(1.46, 2, 0, 1.46, 5, 9)[0][0] == pytest.approx(-2, abs=1e-5)             # exp(-2 rA) and exp(-rA) in x: 1.46, 0.73
    assert levels(1.46, 2, 0, 0.73, 5, 9)[0][1] == pytest.approx(-0.5, abs=1e-5)
    assert levels(1.4, 1, 1, 1.4, 5, 6)[0][0] == pytest.approx(-1.284269242343, abs=1e-6)
    assert levels(1.4, 1, 1, 0.8, 5, 6)[0][1] == pytest.approx(-0.61207998, abs=1e-6)
    ritz, _, low = levels(1.46, 2, 1, 1.4, 2, 3)
    better = levels(1.46, 2, 1, 1.6, 5, 8)[0]
    assert (low < better[:2]).all() and (better[:2] < ritz[:2]).all() and ritz[1] < -9 / 8 < better[2]


def test_a_level_equal_to_the_separator_gives_no_lower_bound(heh_two):
    """Charges 2, 0: the separator -1/2 is the second level itself, so the Ritz value differs from it by rounding alone."""
    e, _, low = heh_two.heh_one.levels(1.46, 2, 0, 0.73, 5, 9)
    assert e[1] == pytest.approx(-0.5, abs=1e-9) and low is None


def test_equal_charges_give_the_numbers_of_h2(heh_two):
    E, tau = heh_two.h2_vector(2)                      # notes/h2-exact.md and h2-integrals.md, 9 functions
    assert E == pytest.approx(-1.173419271715, abs=1e-12)
    assert tau == pytest.approx(7.80453947587e-3, rel=1e-11)


@pytest.mark.parametrize("charges", [(1, 1), (2, 1)])
def test_without_repulsion_the_energy_is_that_of_two_single_electrons(heh_two, charges):
    E, twice = heh_two.without_repulsion(fmpq(73, 50), *charges, fmpq(7, 5), 1, 1)
    assert E == pytest.approx(twice, abs=1e-10)
