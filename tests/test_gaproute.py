"""The gap route (experiments/gaproute): the checker on small certificates, against a second evaluation, and with errors made on purpose.

The small certificates have too few plane waves for a useful lower bound; what is tested is that every number is the right one.
experiments/onestate/evaluator.py was written from the definition of the functional and shares no code with the checker."""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "experiments" / "gaproute"), str(ROOT / "experiments" / "onestate")]
import check  # noqa: E402
import core  # noqa: E402
import evaluator  # noqa: E402
from flint import arb  # noqa: E402

pytestmark = pytest.mark.xdist_group("gaproute")
SMALL = [c for c in ("fcc", "hcp") if (ROOT / f"tests/data/gaproute-{c}-small.xz").exists()]
# Certified before by another route (notes/theorems.md, T7 and T8), Ry per primitive cell, rounded outward
KNOWN = {"fcc": (-1.4058228752, -1.40580999), "hcp": (-2.81189987, -2.81185459)}


@lru_cache
def small(name):
    return check.load(ROOT / f"tests/data/gaproute-{name}-small.xz")[0]


@lru_cache
def good(name):
    return check.check(small(name), skip_gap=True)


def number(text):
    """Midpoint of a printed ball."""
    return float(text.strip("[]").split(" +/-")[0])


def state(data, points):
    """Weights, reduced k, and orthonormal vectors on the plane waves of the certificate at Gauss points of the wedges, in floats."""
    cr, _, _, g, _, u, _, frames = check.read(data)
    x, w = np.polynomial.legendre.leggauss(points)
    u = np.ldexp(u.astype(float), -core.U_BITS)
    for wedge, share, c in zip(cr.wedges, core.shares(cr), frames, strict=True):
        p = np.array([[float(q) for q in v] for v in wedge])
        for (i, a), (j, b), (k, d) in ((s, t, r) for s in enumerate((1 + x) / 2) for t in enumerate((1 + x) / 2) for r in enumerate((1 + x) / 2)):
            if cr.top is None:
                xi, jac = a * ((1 - b) * p[1] + b * ((1 - d) * p[2] + d * p[3])), 6 * a * a * b
            else:
                xi, jac = a * ((1 - b) * p[1] + b * p[2]) + d * np.array([float(q) for q in cr.top]), 2 * a
            t = [np.cos(np.arange(m) * np.arccos(2 * y - 1)) for m, y in zip(c.shape, (a, b, d), strict=False)]
            psi = np.einsum("i,j,k,ijkab->ab", *t, c, optimize=True) @ u
            yield float(share) * w[i] * w[j] * w[k] / 8 * jac, xi, g, np.linalg.qr(psi.T)[0]


@pytest.mark.parametrize("name", SMALL)
def test_energy_against_the_evaluator(name):
    """B0 + |sigma - s|^2/2 is the energy of the trial state. A Hartree term twice too large is refused by the checker, since no band is negative
    then. One half as large passes the checker; it is seen here, by about 1 Ry per atom."""
    data, crystal = small(name), getattr(evaluator, name)()
    blocks = [(w, xi @ crystal.b, g, c) for w, xi, g, c in state(data, 5)]
    assert abs(sum(b[0] for b in blocks) - 1) < 1e-12
    energy = evaluator.energy(crystal, blocks)[0]["total"]
    out = good(name)
    inside = number(out["B0"]) + number(out["a"])**2 / 2
    assert abs(energy - inside) < 2e-5                                                 # frame not orthonormal, 5 Gauss points
    assert energy < float(Fr(out["upper"]))
    with pytest.raises(core.Bad, match="H3"):
        check.check(data, skip_gap=True, hartree=2)
    wrong = check.check(data, skip_gap=True, hartree=arb("0.5"))
    assert abs(energy - number(wrong["B0"]) - number(wrong["a"])**2 / 2) > 1


@pytest.mark.parametrize("name", SMALL)
def test_residual_against_a_direct_product(name):
    """Tr U*H^2 U at single k, with H applied in the program below. The part of v*u outside the sphere is most of it: without it (inside=True)
    the checker itself notices nothing and prints an interval that is too narrow; this comparison sees it."""
    data = small(name)
    cr, nq, stars, g, n, u, _, frames = check.read(data)
    crystal = getattr(evaluator, name)()
    pot = core.potential(cr, nq, stars)
    s = np.ldexp(pot.s.astype(float), -core.V_BITS)
    v = crystal.V(pot.g).real + crystal.W(pot.g, s).real
    assert abs(v - np.ldexp(pot.v.astype(float), -core.V_BITS)).max() < 1e-13
    shape = tuple(2 * (abs(g).max(0) + abs(pot.g).max(0)) + 1)
    field = np.zeros(shape)
    field[tuple(pot.g.T)] = v
    field = np.fft.ifftn(field) * field.size
    everywhere = evaluator.box(shape)
    gr, cut = core.grams(cr, pot, g, n, u), core.grams(cr, pot, g, n, u, inside=True)
    f, wedge = core.Frame(frames[0]), cr.wedges[0]
    t = [arb("0.3"), arb("-0.4"), arb("0.7")]
    bands = next(f.slices([[x] for x in t]))
    xi = core.wedge_point(cr, wedge, t)
    z = [core.momenta(cr, xi)]
    _, sm, mm = core.small_forms(cr, gr, bands, z)
    exact, inner = check.squares(gr, bands, z, sm, mm)[0], check.squares(cut, bands, z, sm, mm)[0]
    k = np.array([float(x.mid()) for x in xi]) @ crystal.b
    direct = 0
    for i, b in enumerate(bands):
        psi = np.zeros(shape, complex)
        psi[tuple(g.T)] = np.array([float(x.mid()) for x in b.entries()]) @ np.ldexp(u.astype(float), -core.U_BITS)
        h = np.fft.fftn(np.fft.ifftn(psi) * field) + ((k + everywhere @ crystal.b)**2).sum(1).reshape(shape) * psi
        assert abs(np.vdot(psi, h).real - float(mm[i, i][0].mid())) < 1e-11
        direct += np.vdot(h, h).real
    assert abs(direct - float(exact.mid())) < 1e-9
    assert direct - float(inner.mid()) > .1


@pytest.mark.parametrize("name", SMALL)
def test_a_changed_certificate_stays_valid(name):
    """A wrong coefficient of the frame, or s times 1.01 (a wrong charge), gives another true statement. s_0 is not in the certificate at all."""
    cr, _, stars, *_ = check.read(small(name))
    data = dict(small(name))
    data["c0"] = data["c0"].copy()
    data["c0"][1, 0, 0, 0, 2] += 0.03
    out = check.check(data, skip_gap=True)
    assert KNOWN[name][0] < float(Fr(out["upper"]))
    assert number(out["q"]) > number(good(name)["q"])
    assert Fr(out["upper"]) != Fr(good(name)["upper"])
    scaled = {**small(name), "s": check.shuffle(np.rint(stars * 1.01).astype(np.int64))}
    out = check.check(scaled, skip_gap=True)
    assert KNOWN[name][0] < float(Fr(out["upper"]))
    assert number(out["a"]) > number(good(name)["a"])


@pytest.mark.parametrize("name", SMALL)
def test_gap(name):
    """The gap is proved for beta of the certificate and refused for a beta above the second band."""
    cr, nq, stars, *_, beta, _ = check.read(small(name))
    pot = core.potential(cr, nq, stars)
    check.gap(cr, pot, beta)
    with pytest.raises(core.Bad, match="no gap above beta|middle block"):
        check.gap(cr, pot, Fr(1))


def test_a_wedge_left_out():
    with pytest.raises(core.Bad, match="do not fill"):
        core.shares(core.FCC, core.FCC.wedges[:2])
    with pytest.raises(core.Bad, match="do not fill"):
        check.check(small("fcc"), wedges=[0, 2])


@pytest.mark.parametrize("name", ["fcc", "hcp"])
def test_symmetry_is_tested(name):
    """One coefficient of v changed by one unit is refused; for hcp the sign (-1)^g3 is needed for half of the operations."""
    cr = core.CRYSTALS[name]
    g, _ = core.lattice(cr, 400)
    g = g[1:]
    v = np.rint(getattr(evaluator, name)().V(g).real * 2**40).astype(np.int64)
    box = core.Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    first = np.min([place[box.index(g @ t)] for t in core.group(cr)], axis=0)
    v = np.abs(v[first]) * np.sign(v)                                                  # the same size on a whole star
    chi = [c for _, c in core.characters(cr, g, v)]
    assert len(chi) == {"fcc": 48, "hcp": 24}[name] and chi.count(2) == {"fcc": 0, "hcp": 12}[name]
    v[np.flatnonzero(v)[5]] += 1
    with pytest.raises(core.Bad, match="symmetry"):
        core.characters(cr, g, v)


def test_products_are_exact():
    rng = np.random.default_rng(3)
    a, b = rng.integers(-2**50, 2**50, (3, 4, 5)), rng.integers(-2**34, 2**34, (2, 3, 4))
    want = np.zeros((4, 6, 8), dtype=object)
    for i in np.ndindex(a.shape):
        for j in np.ndindex(b.shape):
            want[tuple(np.add(i, j))] += int(a[i]) * int(b[j])
    conv = core.Convolver(a, b.shape)
    assert list(conv.exact(b, np.arange(want.size))) == list(want.ravel())
    assert all(abs(2**32 * int(x) - y) <= 2**31 for x, y in zip(conv.rounded(b), want.ravel(), strict=True))
    x = rng.integers(-2**61, 2**61, (3, 9000))
    exact = x.astype(object) @ x.astype(object).T
    assert (core.gram((lambda s: x[:, s], 9000), rng) == exact).all()


def test_shuffle_and_ends():
    x = np.array([[0, 1, -1], [2**60, -2**60, 7]])
    assert (check.unshuffle(check.shuffle(x), x.shape) == x).all()
    assert check.decimal(Fr(-1, 3), 3, True) == "-0.333" and check.decimal(Fr(-1, 3), 3, False) == "-0.334"
    assert check.ends(arb(1, 2**-20)) != (1, 1)


def test_the_records_and_the_difference(capsys):
    """The records belong to the certificates and to the programs as they are now, and every interval meets the older ones. The proofs
    themselves are not repeated here: they take minutes (experiments/gaproute/README.md has the commands)."""
    import difference
    e = dict(difference.read(ROOT / f"experiments/gaproute/results/{c}.json") for c in ("fcc", "hcp"))
    assert difference.main([ROOT / f"experiments/gaproute/results/{c}.json" for c in ("fcc", "hcp")]) == 0
    assert "hcp is lower" in capsys.readouterr().out
    for name, (lo, hi) in e.items():
        assert KNOWN[name][0] <= lo <= hi <= KNOWN[name][1]
        assert (hi - lo) / difference.ATOMS[name] < Fr("1e-7")
    lo, hi = difference.difference(e, difference.ion_balls.enclose())
    assert 0 < lo < hi and hi - lo < Fr("1e-7")
