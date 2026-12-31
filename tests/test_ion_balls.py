"""The ion-ion energy of fcc and hcp in balls: against published constants, between routes, and with mistakes put in on purpose."""
import importlib.util
from fractions import Fraction as Fr
from pathlib import Path

import pytest
from flint import arb, ctx
from plain_imports import PlainImports

spec = importlib.util.spec_from_file_location("ion_balls", Path(__file__).parents[1] / "experiments/fcchcp/ion_balls.py")
ion = importlib.util.module_from_spec(spec)
with PlainImports():  # it puts src/ on sys.path
    spec.loader.exec_module(ion)
ewald = ion.ewald

FCC, HCP, HEXAGONAL = ewald.fcc("54.76"), ewald.hcp("27.38", Fr(8, 3)), ion.fcc_hexagonal(Fr("27.38"))

# bcc, fcc, hcp: Baiko, Potekhin, Yakovlev (2001), Phys. Rev. E 64, 057402, arXiv physics/0109018, table I, column K_M (Z^2/r_s Ha), read in
# the PDF on 2026-12-31. sc: Kozhberov (2020), Contrib. Plasma Phys., doi 10.1002/ctpp.202000021, section 3, read in the author's PDF that day.
PUBLISHED = [(ion.cubic("bcc", Fr(50)), "-0.895929255682"), (FCC, "-0.895873615195"), (HCP, "-0.895838120459"), (ion.cubic("sc", Fr(27)), "-0.88005944211")]


@pytest.mark.parametrize("crystal,printed", PUBLISHED, ids=lambda x: getattr(x, "kind", x))
def test_published_constants(crystal, printed):
    with ctx.workprec(ewald.PRECISION):
        radius = (3 * ewald.volume(crystal) / len(crystal.positions) / (4 * arb.pi())).root(3)
        found = ewald.ends(ion.per_atom(crystal) * radius / 2 / ion.Z**2)
    unit = Fr(1, 10**len(printed.split(".")[1]))
    assert ion.agrees(found, Fr(printed), unit)
    assert not ion.agrees(found, Fr(printed) + 3 * unit, unit)


def test_the_enclosure_and_the_float_known_before():
    found = ion.enclose()
    assert all(0 < high - low < 2 * ion.RADIUS for low, high in found.values())
    assert ion.agrees([10**6 * x for x in found["difference"]], ion.FLOAT, Fr(1, 10**5))
    assert not ion.agrees([10**6 * x for x in found["difference"]], ion.FLOAT + Fr(3, 10**5), Fr(1, 10**5))
    lines = []
    assert ion.main(lines.append) == 0
    assert lines[0] == ion.ASSUMES


def test_a_result_that_contradicts_the_float_stops(monkeypatch):
    monkeypatch.setattr(ion, "FLOAT", Fr("98.1911"))
    lines = []
    assert ion.main(lines.append) == 1
    assert lines[-1].startswith("STOP")


def test_volumes_are_equal_exactly():
    assert ion.volume2(FCC) == ion.volume2(HCP) == ion.volume2(HEXAGONAL) == Fr("101.306")**2


def test_the_sum_plane_by_plane_against_its_first_shell_by_hand():
    """Six vectors with g D = 4 pi sqrt(2)/3: the number worked out in notes/ion-ion.md section 4."""
    low, high = ewald.ends(ion.planes(Fr("27.38")))
    assert abs(low - Fr("9.819e-5")) < Fr("1e-8") and low > 0


def test_the_tail_of_the_planes_covers_what_is_left_out():
    full = ion.planes(Fr("27.38"))
    for shells in (0, 1, 2):
        assert ion.planes(Fr("27.38"), shells).contains(full)
        assert not ion.planes(Fr("27.38"), shells, tail=False).overlaps(full)


# --- mistakes put in on purpose --------------------------------------------------------------------------------------------------

def changed(monkeypatch, extra):
    right = ewald.ewald_energy

    def wrong(crystal, charge, eta="0.4", reach=7):
        n, t = len(crystal.positions), ewald.ball(Fr(eta))
        return right(crystal, charge, eta, reach) + extra(n, charge, t, ewald.volume(crystal))
    monkeypatch.setattr(ewald, "ewald_energy", wrong)


def test_mistake_no_self_term(monkeypatch):
    changed(monkeypatch, lambda n, z, eta, omega: eta / arb.pi().sqrt() * n * z**2)
    with pytest.raises(ion.Bad, match="eta"):
        ion.enclose()


def test_mistake_background_with_the_wrong_sign(monkeypatch):
    changed(monkeypatch, lambda n, z, eta, omega: arb.pi() * (n * z)**2 / (omega * eta**2))
    with pytest.raises(ion.Bad, match="eta"):
        ion.enclose()


def moved(crystal, by):
    first, *rest = crystal.positions
    return ewald.Crystal(crystal.kind, crystal.metric, (tuple(x + y for x, y in zip(first, by)), *rest))


@pytest.mark.parametrize("by", [(0, 0, Fr(1, 1000)), (Fr(1, 1000), 0, 0)])
def test_mistake_one_atom_moved(monkeypatch, by):
    """No split parameter shows this one; the second route and the primitive cell do."""
    monkeypatch.setattr(ewald, "hcp", lambda *a: moved(HCP, by))
    with pytest.raises(ion.Bad, match="plane by plane"):
        ion.enclose()
    monkeypatch.undo()
    monkeypatch.setattr(ion, "fcc_hexagonal", lambda *a: moved(HEXAGONAL, by))
    with pytest.raises(ion.Bad, match="1 and 3 atoms"):
        ion.enclose()


def test_mistake_layers_in_the_order_of_hcp(monkeypatch):
    """The third layer on top of the first is not fcc: the structure factors of the basis are tested."""
    a, b, c = HEXAGONAL.positions
    monkeypatch.setattr(ion, "fcc_hexagonal", lambda *_: ewald.Crystal("fcc, 3 layers", HEXAGONAL.metric, (a, b, (0, 0, c[2]))))
    with pytest.raises(ion.Bad, match="1 and 3 atoms"):
        ion.enclose()


@pytest.mark.parametrize("crystal", [FCC, HCP], ids=lambda c: c.kind)
def test_mistake_a_tail_left_out(monkeypatch, crystal):
    """Sums cut early: with the tails the balls of two eta overlap and hold the value, without them they do not."""
    full = ion.per_atom(crystal)
    early = [ion.per_atom(crystal, eta, 2) for eta in ("0.3", "0.6")]
    assert early[0].overlaps(early[1]) and all(x.contains(full) for x in early)
    monkeypatch.setattr(ewald, "widened", lambda total, tail: total)
    bare = [ion.per_atom(crystal, eta, 2) for eta in ("0.3", "0.6")]
    assert not bare[0].overlaps(bare[1]) and not any(x.overlaps(full) for x in bare)


def test_mistake_another_density(monkeypatch):
    monkeypatch.setattr(ion, "HCP_A2", Fr("27.39"))
    with pytest.raises(ion.Bad, match="volumes"):
        ion.enclose()


def test_a_wide_ball_is_no_result(monkeypatch):
    monkeypatch.setattr(ion, "RADIUS", Fr(1, 10**40))
    with pytest.raises(ion.Bad, match="wider"):
        ion.enclose()
