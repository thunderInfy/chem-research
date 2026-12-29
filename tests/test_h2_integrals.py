"""The enclosed H2 integrals of experiments/twoel/h2_neumann.py against exact identities, direct sums and sampling."""
import importlib
import sys
from pathlib import Path

import numpy as np
import pytest

DIR = Path(__file__).resolve().parents[1] / "experiments" / "twoel"
sys.path.insert(0, str(DIR))
try:
    h2, hn, singles, vectors, old = (importlib.import_module(name) for name in
                                     ("h2", "h2_neumann", "h2_singles", "h2_vectors", "h2_integral"))
finally:
    sys.path.remove(str(DIR))

B = 2
F = hn.X1 ** 2 * hn.Y1 * hn.X2 * hn.Y2 ** 3 + hn.Y1 ** 2 * hn.X2


@pytest.fixture(autouse=True)
def precision():
    before = hn.ctx.prec
    hn.ctx.prec = 200
    yield
    hn.ctx.prec = before


def same(a, b, digits=1e-18):
    """Two balls that overlap and are both small."""
    return a.overlaps(b) and float(a.rad()) < digits and float(b.rad()) < digits


@pytest.mark.parametrize("m", range(5))
def test_neumann_series_at_a_point(m):
    # average of cos(m phi)/rho over the angle, by the trapezoidal rule (converges geometrically)
    x1, y1, x2, y2 = 2.5, 0.3, 1.2, -0.6
    w = np.sqrt((x1 ** 2 - 1) * (1 - y1 ** 2) * (x2 ** 2 - 1) * (1 - y2 ** 2))
    phi = 2 * np.pi * np.arange(400) / 400
    s = x1 ** 2 + y1 ** 2 + x2 ** 2 + y2 ** 2 - 2 - 2 * x1 * y1 * x2 * y2
    want = (np.cos(m * phi) / np.sqrt(s - 2 * w * np.cos(phi))).mean()
    total, L = hn.arb(0), (hn.arb(7) / 3).log()                  # (x1 + 1)/(x1 - 1) = 7/3
    q = [hn.fmpq(*map(int, t)) for t in ((5, 2), (3, 10), (6, 5), (-3, 5))]
    for n in range(m, m + 45):
        p, second = hn.radial(n, m)
        angles = p(q[1]) * p(q[3]) / ((q[1] ** 2 - 1) * (q[3] ** 2 - 1)) ** m
        radial = p(q[2]) / ((q[2] ** 2 - 1) * (q[0] ** 2 - 1)) ** m * (hn.arb(p(q[0])) * L / 2 - hn.arb(second(q[0])))
        total += hn.arb(hn.kappa(n, m) * angles) * radial
    assert float(total) * w ** m == pytest.approx(want, rel=1e-10)


@pytest.mark.parametrize("k", range(1, 5))
def test_powers_of_rho_at_a_point(k):
    x = [hn.fmpq(*t) for t in ((5, 2), (3, 10), (6, 5), (-3, 5))]
    s, v = float(hn.S(*x)), float(hn.V(*x))
    for phi in (0.0, 0.7, 2.0):
        total = sum(float(hn.angular(k, m)(*x)) * v ** (m / 2) * np.cos(m * phi) for m in range(k + 1))
        assert total == pytest.approx((s - 2 * v ** 0.5 * np.cos(phi)) ** k, rel=1e-12)


@pytest.mark.parametrize("q", [-1, 0, 1, 2, 3, 5])
def test_denominator_and_exchange(q):
    # D1/D1 = 1 ties the integrals with a denominator to those without; exchange swaps inner and outer variable
    plain = hn.integral({q: F}, B, bits=70)
    assert same(plain, hn.integral({q: F * hn.D1}, B, True, bits=70))
    assert same(plain, hn.integral(hn.swap({q: F}), B, bits=70))


@pytest.mark.parametrize("powers", [(0, 0, 0, 0), (3, 3, 2, 3)])
def test_against_the_m0_code(powers):
    a, b, c, d = powers
    mine = hn.integral({-1: singles.monomial(powers)}, B, True, bits=90)
    before = old.singular_integral(a, b, c, d, B) * hn.arb(hn.R) / (4 * hn.arb.pi())
    assert abs(float(mine - before)) < 1e-24              # the older ball leaves out the two ends


def test_kinds_against_sampling():
    kinds = [(("m", m), over, powers) for m in range(3) for over in (False, True)
             for powers in (singles.LOW[0], singles.HIGH[1])]
    mean, error = singles.sampled(kinds, 13)
    z = [(mean[i] - float(singles.enclosed(*kind, bits=40))) / error[i] for i, kind in enumerate(kinds)]
    assert np.abs(z).max() < 4, z


def test_hamiltonian_at_points():
    terms = h2.basis(3)
    rng = np.random.default_rng(3)
    c = rng.integers(-5, 6, len(terms))
    r1, r2 = rng.normal(size=(2, 4, 3))
    f, hf, r12 = h2.evaluate(r1, r2, 0.9, terms, c)
    U = hn.trial(terms, [int(x) for x in c])
    P = hn.hamiltonian(U, hn.fmpq(9, 10))
    for i in range(4):
        ra1, rb1, ra2, rb2 = (np.linalg.norm(r - A) for r in (r1[i], r2[i]) for A in h2.NUCLEI)
        x = [(ra1 + rb1) / h2.R, (ra1 - rb1) / h2.R, (ra2 + rb2) / h2.R, (ra2 - rb2) / h2.R]

        def at(g, x):
            return sum(float(v) * np.prod([z ** int(i) for z, i in zip(x, e)]) * (2 * r12[i] / h2.R) ** q
                       for q, p in g.items() for e, v in p.to_dict().items())

        decay = np.exp(-0.9 * (x[0] + x[2]))
        assert at(U, x) * decay == pytest.approx(f[0, i], rel=1e-9)
        got = at(P, x) / (x[0] ** 2 - x[1] ** 2) + at(P, x[2:] + x[:2]) / (x[2] ** 2 - x[3] ** 2)
        assert got * decay == pytest.approx(hf[0, i], rel=1e-8)


def test_h_is_symmetric():
    # (f, Hg) = (Hf, g), exactly, for two different functions with r12
    a = hn.fmpq(9, 10)
    f, g = hn.trial([(1, 0, 0, 0, 1), (0, 0, 1, 1, 0)], [2, 3]), hn.trial([(0, 0, 0, 0, 0), (0, 0, 2, 0, 2)], [1, 5])
    one = hn.integral(hn.scale(hn.times(f, hn.hamiltonian(g, a)), 2 * hn.D2), 2 * a, bits=70)
    two = hn.integral(hn.scale(hn.times(g, hn.hamiltonian(f, a)), 2 * hn.D2), 2 * a, bits=70)
    assert same(one, two)


def test_residual_does_not_depend_on_the_split():
    # P/D1 + P'/D2 is unchanged by P -> P + D1 K with K odd under exchange, but both parts of the square change
    a = hn.fmpq(9, 10)
    P = hn.hamiltonian(hn.trial(h2.basis(1), [3, 1, -1, 2][:len(h2.basis(1))]), a)
    K = {-1: hn.X1 - hn.X2, 0: hn.X1 * hn.Y2 ** 2 - hn.X2 * hn.Y1 ** 2}
    values = []
    for Q in (P, hn.plus(P, hn.scale(K, hn.D1))):
        red = hn.Reduced(2 * a)
        for part, over in hn.residual_parts(Q):
            red.add(part, over)
        values.append(red.enclose(70))
    assert same(*values)


def test_bounds_of_the_ends_hold():
    # the integral of |integrand| over a piece of each end, by quadrature, stays below the bound
    red = hn.Reduced(B).add({-1: F, 1: F}, True)
    size = red.size()
    red.calls = 0
    f = red.integrand()

    def piece(low, high):
        y = np.linspace(low, high, 2001)
        v = [abs(float(f(hn.acb(t), False).real)) for t in y]
        return sum(v) * (y[1] - y[0])

    assert 0 < piece(3, 12) < float(red.lower_end(hn.arb(-3).exp(), size))
    assert 0 < piece(-3.5, -2) < float(red.upper_end(hn.arb(2).exp(), size))


def test_norm_of_r12_times_exponentials():
    # u = r12 exp(-xi1 - xi2): J = 2 h^2 (13/6)(122/15) e^-4, and N is the integral over space in bohr
    J = hn.quantities([(0, 0, 0, 0, 1)], [hn.fmpq(1, 2)], 1, log=lambda text: None, bits=70)["J"]
    assert same(J, hn.arb(hn.fmpq(38857, 2250)) * hn.arb(-4).exp())
    # N without prolate coordinates: r12^2 = r1^2 + r2^2 - 2 r1.r2 and the last term integrates to 0,
    # so N = 2 M0 M2 with Mk = int |r|^k exp(-2 xi) d^3r, in spherical coordinates about the midpoint of the nuclei
    z, w = np.polynomial.legendre.leggauss(200)
    h = h2.R / 2
    moments = np.zeros(2)
    for low, high in ((0, h), (h, 5 * h), (5 * h, 30 * h)):
        r, cos = (low + high) / 2 + (high - low) / 2 * z[:, None], (1 + z) / 2           # the half cos > 0, twice
        focal = [np.sqrt(r * r + h * h + 2 * sign * r * h * cos) for sign in (1, -1)]
        weight = 2 * np.pi * r * r * np.exp(-2 * sum(focal) / h2.R) * w[:, None] * (high - low) / 2 * w
        moments += [weight.sum(), (weight * r * r).sum()]
    assert float(hn.space_factor() * J) == pytest.approx(2 * moments[0] * moments[1], rel=1e-6)
    assert float(hn.space_factor()) == pytest.approx(4.64459635273505, rel=1e-14)


def test_hypotheses_of_the_ends_are_checked():
    red, size = hn.Reduced(B), hn.arb_poly([1])
    for delta in (0, 0.6, 2, hn.arb(0.5, 0.01), hn.arb("nan")):
        with pytest.raises(ValueError):
            red.lower_end(hn.arb(delta), size)
    with pytest.raises(ValueError):
        hn.Reduced(hn.fmpq(1, 2)).lower_end(hn.arb(0.01), size)
    for T in (1.9, hn.arb(2, 0.01), hn.arb("nan")):
        with pytest.raises(ValueError):
            red.upper_end(hn.arb(T), size)
    with pytest.raises(ValueError):
        hn.Reduced(hn.fmpq(1, 10)).upper_end(hn.arb(5), size)


def test_useless_balls_are_refused(monkeypatch):
    with pytest.raises(ArithmeticError, match="positive"):
        hn.quantities([(0, 0, 0, 0, 0)], [0], 1, log=lambda text: None, bits=20)
    monkeypatch.setattr(hn.Reduced, "integrand", lambda self: lambda y, analytic: hn.acb("nan"))
    with pytest.raises(ArithmeticError, match="finite"):
        hn.integral({0: F}, B, bits=20)


def test_decimals_are_read_exactly(tmp_path):
    file = tmp_path / "vector.json"
    text = '{"terms": [[0, 0, 0, 0, 0]], "coefficients": [%s], "a": %s}'
    file.write_text(text % ('"0.1", "-1e-3", 2', '"9/10"'))
    assert hn.load(file)[1:] == ([hn.fmpq(1, 10), hn.fmpq(-1, 1000), hn.fmpq(2)], hn.fmpq(9, 10))
    for c, a in (("0.1", '"1"'), ("1e3", '"1"'), ("NaN", '"1"'), ("true", '"1"'), ('"0.1"', "0.9")):
        file.write_text(text % (c, a))
        with pytest.raises(ValueError):
            hn.load(file)


# as printed by h2_neumann.py
PRINTED = {2: ("1.000391615183302383523605", "-1.173419271714891606312292", "0.007804539475867917348148952"),
           3: ("1.000286129452826398081374", "-1.174266203310415375702071", "0.002338976337696148247386809")}


@pytest.mark.parametrize("omega", PRINTED)
def test_fixed_vector(omega):
    terms, c, a = hn.load(DIR / "vectors" / f"h2-omega{omega}.json")
    out = hn.quantities(terms, c, a, log=lambda text: None)
    mean, error = vectors.sample(omega, 13)
    for name, digits, m, s in zip(("J", "E", "tau"), PRINTED[omega], mean, error):
        assert out[name].rad() < 1e-24
        assert abs(out[name] - hn.arb(digits)) < 1e-24
        assert abs(m - float(out[name])) < 4 * s
    assert float(out["E"]) > h2.EXACT
