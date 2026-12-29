"""The two constants of src/chemcert/ewald.py against values from outside, and the proven tails of the lattice sums."""
import tomllib
from fractions import Fraction as Fr
from pathlib import Path

import pytest
from flint import arb, ctx

from chemcert import ewald

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
CRYSTALS = {"fcc": ewald.fcc("54.76"), "hcp": ewald.hcp("27.38", "8/3")}
ETAS = ("0.3", "0.4", "0.6")
# K_M of table 1 in Baiko, Potekhin and Yakovlev (2001), Phys. Rev. E 64, 057402, arXiv physics/0109018: energy per charge K_M Z^2/r_s in Ha
BAIKO = {"fcc": "-0.895873615195", "hcp": "-0.895838120459"}
HELIUM = ("2", "0.2", "-9.11202340", "1.69836797")
DFTK = {"fcc": (EXPERIMENTS / "rhfpsp", "Ewald", "PspCorrection"), "hcp": (EXPERIMENTS / "rhfnband", "Ewald_left_out", "PspCorrection_left_out")}


@pytest.fixture(autouse=True)
def precision():
    with ctx.workprec(192):
        yield


@pytest.fixture(scope="module")
def energies():
    """Ha per cell for every crystal and eta."""
    return {(kind, eta): ewald.ewald_energy(crystal, 2, eta) for kind, crystal in CRYSTALS.items() for eta in ETAS}


def near(x, value, tolerance):
    low, high = ewald.ends(x)
    return Fr(value) - Fr(tolerance) <= low and high <= Fr(value) + Fr(tolerance)


@pytest.mark.parametrize("kind", CRYSTALS)
def test_geometry(kind):
    crystal = CRYSTALS[kind]
    assert near(ewald.volume(crystal), {"fcc": "101.306", "hcp": "202.612"}[kind], "1e-40")
    nearest = min(ewald.square(crystal.metric, tuple(x + p - q for x, p, q in zip(m, a, b)))
                  for a in crystal.positions for b in crystal.positions for m, _ in ewald.points(crystal.metric, (0, 0, 0), 12)
                  if any(m) or a != b)
    assert nearest == Fr("27.38")


@pytest.mark.parametrize("kind", CRYSTALS)
def test_ewald_literature(kind, energies):
    n = len(CRYSTALS[kind].positions)
    r_s = (3 * ewald.volume(CRYSTALS[kind]) / (4 * arb.pi() * n)).root(3)
    assert near(energies[kind, "0.4"] * r_s / (4 * n), BAIKO[kind], "6e-13")


@pytest.mark.parametrize("kind", CRYSTALS)
def test_both_constants_dftk(kind, energies):
    folder, name, correction = DFTK[kind]
    model = tomllib.loads((folder / "dftk" / "results.toml").read_text())["model"]
    assert near(2 * energies[kind, "0.4"], repr(model[name]), "1e-13")
    assert near(2 * ewald.psp_g0_energy(CRYSTALS[kind], *HELIUM), repr(model[correction]), "1e-17")


@pytest.mark.parametrize("kind", CRYSTALS)
def test_ewald_is_independent_of_eta(kind, energies):
    balls = [energies[kind, eta] for eta in ETAS]
    assert all(a.overlaps(b) for a in balls for b in balls)
    assert all(high - low < Fr("1e-15") for low, high in map(ewald.ends, balls))


@pytest.mark.parametrize("kind", CRYSTALS)
@pytest.mark.parametrize("reach", (1, 2, 3))
def test_sums_cut_too_early(kind, reach, energies):
    """The bound of the tail covers what is missing, in each sum by itself: the terms are positive, so the sum without it is too small."""
    crystal = CRYSTALS[kind]
    eta = ewald.ball("0.4")
    for total, cut in zip((ewald.real_sum, ewald.reciprocal_sum), ewald.cuts(crystal, eta, reach)):
        converged = total(crystal, eta, cut + 8 * (Fr(5, 2) if total is ewald.real_sum else Fr(1, 8)))
        assert ewald.ends(total(crystal, eta, cut))[0] < ewald.ends(converged)[0]
        assert total(crystal, eta, cut).contains(converged)
    assert ewald.ewald_energy(crystal, 2, "0.4", reach).contains(energies[kind, "0.4"])


@pytest.mark.parametrize("kind", CRYSTALS)
def test_tail_bounds_against_sums(kind):
    """The tail beyond a cut, summed up to a much larger one, stays below its bound, for the shifted lattices too."""
    metric, eta = CRYSTALS[kind].metric, ewald.ball("0.4")
    dual = ewald.inverse(metric)
    cut = ewald.cuts(CRYSTALS[kind], eta, 1)
    for shift in ((0, 0, 0), (Fr(1, 3), Fr(2, 3), Fr(1, 2))):
        squares = [q for _, q in ewald.points(metric, shift, 26)]
        total = sum((eta * ewald.ball(q).sqrt()).erfc() / ewald.ball(q).sqrt() for q in squares if q > cut[0]**2)
        assert 0 < total < ewald.real_tail(metric, eta, cut[0])
    g2 = [4 * arb.pi()**2 * ewald.ball(q) for _, q in ewald.points(dual, (0, 0, 0), Fr(4, 5)) if q > cut[1]**2]
    assert 0 < sum((-x / (4 * eta**2)).exp() / x for x in g2) < ewald.reciprocal_tail(metric, eta, cut[1])


@pytest.mark.parametrize("kind, rho, dual_rho", [
    ("fcc", 54.76**0.5 * 3**0.5 / 2, 11**0.5 / 54.76**0.5 / 2), ("hcp", (27.38 * 17 / 3)**0.5 / 2, (4.375 / 27.38)**0.5 / 2)])
def test_tail_bounds_against_their_integrals(kind, rho, dual_rho):
    """Sections 2.2 and 2.3 of the note. The sums above are far below the bounds, so a lost factor would not show there. The radii are by hand."""
    from scipy.integrate import quad
    from math import exp, inf, pi
    metric, eta, omega = CRYSTALS[kind].metric, 0.4, float(ewald.volume(CRYSTALS[kind]))
    s = 5.0
    integral = 4 * pi / omega * (1 + rho / s)**2 * quad(lambda t: exp(-(eta * t)**2) * t, s, inf, epsabs=0)[0]
    assert float(ewald.real_tail(metric, ewald.ball("0.4"), Fr(s + 2 * rho))) == pytest.approx(integral, rel=1e-9)
    s, rho = 4.0, 2 * pi * dual_rho
    integral = 4 * pi / ((2 * pi)**3 / omega) * (1 + rho / s)**2 * quad(lambda t: exp(-t * t / (4 * eta**2)), s, inf, epsabs=0)[0]
    bound = float(ewald.reciprocal_tail(metric, ewald.ball("0.4"), Fr((s + 2 * rho) / (2 * pi))))
    assert integral < bound < 1.05 * integral


def test_a_cut_without_a_bound_is_refused():
    with pytest.raises(ValueError, match="too early"):
        ewald.real_tail(CRYSTALS["fcc"].metric, ewald.ball("0.4"), Fr(12))
    with pytest.raises(ValueError, match="eta"):
        ewald.ewald_energy(CRYSTALS["fcc"], 2, "0")


CUBE = ((3, 0, 0), (0, 3, 0), (0, 0, 3))


def test_whole_numbers_and_fractions_give_the_same_ball():
    """With whole numbers `/` once gave floats, and the ball of this crystal missed the energy by 5e-18 Ha."""
    whole = ewald.Crystal("cube", CUBE, ((0, 0, 0),))
    fractions = ewald.Crystal("cube", tuple(tuple(map(Fr, row)) for row in CUBE), ((Fr(0),) * 3,))
    assert whole == fractions and {type(x) for row in (*whole.metric, *whole.positions) for x in row} == {Fr}
    energy = ewald.ewald_energy(whole, 1, 1, 7)
    assert ewald.ends(energy) == ewald.ends(ewald.ewald_energy(fractions, 1, 1, 7))
    assert energy.contains(ewald.ewald_energy(whole, 1, 1, 9))
    assert ewald.inverse(CUBE) == ewald.inverse(whole.metric) and ewald.inverse(CUBE)[0][0] == Fr(1, 3)
    skew = ((2, 1, 0), (1, 2, 0), (0, 0, 1))
    assert ewald.ends(ewald.cell_radius(skew)) == ewald.ends(ewald.cell_radius(tuple(tuple(map(Fr, row)) for row in skew)))


def test_floats_are_refused():
    with pytest.raises(ValueError, match="exact"):
        ewald.Crystal("cube", ((3.0, 0, 0), *CUBE[1:]), ((0, 0, 0),))
    with pytest.raises(ValueError, match="exact"):
        ewald.Crystal("cube", CUBE, ((0, 0, 0), (0.5, 0, 0)))
    with pytest.raises(ValueError, match="exact"):
        ewald.fcc(54.76)
    with pytest.raises(ValueError, match="exact"):
        ewald.hcp("27.38", 8 / 3)


@pytest.mark.parametrize("second", [(0, 0, 0), (1, -2, 0)])
def test_two_atoms_on_one_site_are_refused(second):
    """Their distance is 0, and the sum over R would drop it without a word. A lattice vector apart is the same site."""
    with pytest.raises(ValueError, match="same site"):
        ewald.Crystal("cube", CUBE, ((0, 0, 0), second))
    assert ewald.Crystal("cube", CUBE, ((0, 0, 0), (Fr(1, 2), *second[1:])))


def test_points_are_complete():
    """Against all m of a large cube."""
    metric, shift = CRYSTALS["hcp"].metric, (Fr(1, 3), Fr(2, 3), Fr(1, 2))
    cube = [(i, j, k) for i in range(-7, 8) for j in range(-7, 8) for k in range(-7, 8)]
    squares = {m: ewald.square(metric, tuple(x + d for x, d in zip(m, shift))) for m in cube}
    inside = {m: q for m, q in squares.items() if q <= 15**2}
    assert dict(ewald.points(metric, shift, 15)) == inside and len(inside) > 60


def test_psp_g0_is_the_integral():
    """alpha = 4 pi int (V(r) + Z/r) r^2 dr, integrated numerically; V as in section 1 of notes/rhf-local-psp.md."""
    from scipy.integrate import quad
    from scipy.special import erfc
    from math import exp, pi, sqrt
    z, r_loc, c1, c2 = map(float, HELIUM)

    def integrand(r):
        x = r / r_loc
        return 4 * pi * r**2 * (z / r * erfc(x / sqrt(2)) + exp(-x * x / 2) * (c1 + c2 * x * x)) if r else 0.0
    alpha = quad(integrand, 0, 4, epsabs=1e-14, epsrel=1e-13, limit=200)[0]
    for crystal in CRYSTALS.values():
        n = len(crystal.positions)
        assert near(ewald.psp_g0_energy(crystal, *HELIUM), 2 * n * n * alpha / float(ewald.volume(crystal)), "1e-14")
