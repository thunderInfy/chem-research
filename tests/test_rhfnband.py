"""Tests of experiments/rhfnband, the full-zone energy checker for N bands (notes/nband-zone.md, section 9).

The table experiments/rhfnband/conditions.md names, for every condition, the positive test and the forgery below.
A forgery is refused with the tag of the condition it breaks; `refused` asserts the tag.
"""

import json
import random
import shutil
import subprocess
import sys
import types
from contextlib import contextmanager
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb

TESTS = Path(__file__).resolve().parent
EXPERIMENTS = TESTS.parent / "experiments"
CODE = EXPERIMENTS / "rhfnband"


def module(path, name):
    made = types.ModuleType(name)
    made.__file__ = str(path)
    exec(compile(path.read_bytes(), str(path), "exec"), made.__dict__)
    return made


load = module(CODE / "load.py", "rhfnband_load")
LOADER = load.Loader()
crystal, zone, strips, check = (LOADER.get(name) for name in ("crystal", "zone", "strip", "check"))
make = module(CODE / "make.py", "rhfnband_make")
ref = module(TESTS / "test_nband_zone.py", "nband_zone_reference")
block = LOADER.get("rhfblock/kpoint.py")
HCP, SC, FCC = crystal.hcp(), crystal.sc(), crystal.fcc()


@contextmanager
def refused(tag, text=""):
    """The body raises NotProven with this tag. Every loader has its own class, so we compare its name."""
    with pytest.raises(Exception) as e:
        yield
    message = str(e.value)
    assert type(e.value).__name__ == "NotProven", repr(e.value)
    assert message.startswith(f"({tag}) ") and text in message, message


def rebuilt(c, A=None, operations=None):
    return crystal.Crystal("forged", c.block, c.lattice, A or c.A, list(operations or c.operations), c.B)


# ---------------------------------------------------------------------------------------------------------------
# 1. The crystal: metric, group, signs, forced zeros, symmetry of W


def test_crystals():
    for c in (HCP, SC, FCC):
        z = (Fr(1, 21), Fr(5, 21), Fr(3, 13)) if c is HCP else (Fr(1, 4), Fr(1, 8), Fr(3, 8))
        j, m, _ = c.point(z)
        G, t = c.lattice.waves(j, m, 20)
        c.kinetic(G, t, z)
        G, _ = c.lattice.waves((0, 0, 0), 12, 30)
        rep, sign, zero = c.symmetry(G)
        c.symmetric(G, sign * (1 - zero) * (rep[:, 0] * 7 + rep[:, 1] * 3 + rep[:, 2] + 5), "W")
    kp = LOADER.get("rhfhcp/kpoint.py")
    G, _ = kp.HCP.waves((0, 0, 0), 12, 100)
    for ours, theirs in zip(HCP.symmetry(G), kp.symmetry(G)):
        assert np.array_equal(np.asarray(ours), np.asarray(theirs))


def test_forged_operations():
    operations = list(HCP.operations)
    one = next(o for o in operations if o[0] == crystal.ONE)
    rebuilt(HCP)
    with refused("group", "not closed"):
        rebuilt(HCP, operations=[o for o in operations if o is not operations[-1] or o is one])
    with refused("group", "identity"):
        rebuilt(HCP, operations=[o for o in operations if o is not one])
    with refused("group", "twice"):
        rebuilt(HCP, operations=operations + operations[-1:])
    with refused("group", "determinant"):
        rebuilt(HCP, operations=operations + [(((0, 0, 0),) * 3, (0, 0, 0))])
    S, f = operations[-1]
    with refused("Z4a"):
        rebuilt(HCP, operations=operations[:-1] + [(S, (f[0], f[1], 1 - f[2]))])


def test_forged_metric():
    # The exchange of axes 1 and 2 with A = diag(1, 2, 1): every other test of the crystal passes.
    exchange = ((0, 1, 0), (1, 0, 0), (0, 0, 1))
    A = ((1, 0, 0), (0, 2, 0), (0, 0, 1))
    group = [(crystal.ONE, (0, 0, 0)), (exchange, (0, 0, 0))]
    rebuilt(SC, operations=group)
    rebuilt(SC, A, group[:1])
    with refused("Z4d"):
        rebuilt(SC, A, group)
    for A in (((1, 1, 0), (0, 1, 0), (0, 0, 1)), ((1, 0, 0), (0, 1, 0), (0, 0, -1))):
        with refused("Z4d-A"):
            rebuilt(SC, A, group[:1])
    # Another c/a: the operations stay isometries, and T_K of the imported code no longer belongs to A.
    A = tuple(map(tuple, HCP.A[:2])) + ((0, 0, Fr(1, 2)),)
    other = rebuilt(HCP, A)
    z = (Fr(1, 21), Fr(5, 21), Fr(3, 13))
    j, m, _ = HCP.point(z)
    G, t = HCP.lattice.waves(j, m, 20)
    with refused("Z4d-A"):
        other.kinetic(G, t, z)


def test_potential_and_its_forgeries():
    G, _ = HCP.lattice.waves((0, 0, 0), 12, 12)
    rep, sign, zero = HCP.symmetry(G)
    W = sign * (1 - zero) * (rep[:, 0] * 7 + rep[:, 1] * 3 + rep[:, 2] + 5)
    HCP.symmetric(G, W, "W")
    i = int(np.flatnonzero(zero == 0)[-1])
    changed = W.copy()
    changed[i] += 1
    with refused("sym-W", "symmetry"):
        HCP.symmetric(G, changed, "W")
    changed = W.copy()
    changed[np.flatnonzero(zero)[0]] = 1
    with refused("sym-W", "symmetry"):
        HCP.symmetric(G, changed, "W")
    with refused("sym-W", "union of orbits"):
        HCP.symmetric(np.delete(G, i, 0), np.delete(W, i), "W")
    with refused("sym-W", "twice"):
        HCP.symmetric(np.vstack([G, G[i:i + 1]]), np.append(W, W[i]), "W")
    for bad in (W.astype(complex), W.astype(float)):
        with refused("real-W"):
            HCP.symmetric(G, bad, "W")


# ---------------------------------------------------------------------------------------------------------------
# 2. The grid and its orbits


def test_grid():
    for c, group, m, d in ((HCP, ref.HCP, (6, 6, 4), (0, 0, 0)), (HCP, ref.HCP, (3, 3, 5), (0, 0, Fr(1, 2))),
                           (SC, [(S, 0) for S in crystal.cubic()], (5, 5, 5), (0, 0, 0))):
        grid = zone.Grid(c, m, d)
        # A second route: the orbits as sets of k modulo 1.
        orbits = set()
        for n in np.ndindex(*m):
            k = [(Fr(int(a)) + b) / s for a, b, s in zip(n, d, m)]
            images = [tuple(sum(k[i] * int(M[i][q]) for i in range(3)) for q in range(3)) for M, _ in group]
            assert {ref.form(c.A, x) for x in images} == {ref.form(c.A, k)}
            orbits.add(frozenset(tuple(x % 1 for x in image) for image in images))
        found = grid.find()
        assert sorted(w for _, w in found) == sorted(map(len, orbits))
        assert len({next(o for o in orbits if tuple(x % 1 for x in grid.z(n)) in o) for n, _ in found}) == len(found)
        assert sum(w for _, w in found) == m[0] * m[1] * m[2]
        grid.orbits(found)
    assert len(zone.Grid(HCP, (21, 21, 13)).find()) == 336


def test_forged_grid():
    with refused("Z4b"):
        zone.Grid(HCP, (6, 5, 4))
    with refused("Z4b", "(Z4c)"):
        zone.Grid(HCP, (1, 1, 1), (Fr(1, 4), 0, Fr(1, 4)))
    for m, d in (((0, 6, 4), (0, 0, 0)), ((6, 6, -4), (0, 0, 0)), ((6, 6, 4), (0, 0, 0.5)), ((6.0, 6, 4), (0, 0, 0))):
        with refused("grid+"):
            zone.Grid(HCP, m, d)


def test_forged_orbits():
    grid = zone.Grid(HCP, (6, 6, 4))
    good = [(tuple(n), w) for n, w in grid.find()]
    grid.orbits(good)
    big = max(range(len(good)), key=lambda i: good[i][1])
    n, w = good[big]
    image = next(i for i in sorted(grid.images(n)) if tuple(i) != n)
    with refused("orbit-2"):
        grid.orbits(good + [((6, 0, 0), 1)])                  # (0, 0, 0) once more, moved by a vector of the reciprocal lattice
    with refused("orbit-1"):
        grid.orbits(good + [((0, 0), 1)])
    with refused("orbit-2"):
        grid.orbits(good + [(tuple(image), w)])
    with refused("orbit-4"):
        grid.orbits(good[:big] + good[big + 1:])
    # One orbit missing and its weight given to another: the total is still right.
    rest = good[:big] + good[big + 1:]
    with refused("orbit-3"):
        grid.orbits([(rest[0][0], rest[0][1] + w)] + rest[1:])


# ---------------------------------------------------------------------------------------------------------------
# 3. Covering radii, finite lists, the polytope


def test_radii():
    for name, c in (("hcp", HCP), ("fcc", FCC)):
        A = ref.METRIC[name]
        assert zone.covering2(A) == ref.COVER[name]
    # Points of the cell never lie farther from the lattice than the radius; for a rectangular cell it is attained.
    rng = np.random.default_rng(5)
    near = np.array(list(np.ndindex(5, 5, 5))) - 2
    for A in (HCP.A, FCC.A, SC.A, ((1, 0, 0), (0, 2, 0), (0, 0, Fr(1, 3)))):
        a = np.array([[float(x) for x in row] for row in A])
        x = np.vstack([rng.random((400, 3)), [[0.5, 0.5, 0.5]]])
        d = x[:, None] - near[None]
        far = np.einsum("aij,jk,aik->ai", d, a, d).min(1).max()
        assert far <= float(zone.covering2(A)) + 1e-12
    assert zone.covering2(((1, 0, 0), (0, 2, 0), (0, 0, Fr(1, 3)))) == Fr(10, 12)


def direct(Q, z, bound, side=6):
    near = [tuple(map(int, n)) for n in np.array(list(np.ndindex(*(2 * side + 1,) * 3))) - side]
    return {n for n in near if ref.form(Q, [a + b for a, b in zip(n, z)]) <= bound}


def test_lists():
    for Q, z, bound in ((HCP.A, (Fr(1, 21), Fr(5, 21), Fr(3, 13)), 6), (SC.A, (0, 0, 0), 9),
                        (((2, 1, 0), (1, 2, 0), (0, 0, 3)), (Fr(1, 3), 0, Fr(1, 2)), 10)):
        n, p, den = zone.points(Q, z, bound)
        assert {tuple(x) for x in np.asarray(n).tolist()} == direct(Q, z, bound)
        assert zone.count(Q, z, bound) == len(n)
        assert all(Fr(int(y), den) == ref.form(Q, [a + b for a, b in zip(x, z)]) for x, y in zip(n.tolist(), p))
        zone.complete(Q, z, bound, n, p, den)


def test_forged_lists():
    z = (Fr(1, 21), Fr(5, 21), Fr(3, 13))
    n, p, den = zone.points(HCP.A, z, 6)
    n, p = np.asarray(n), np.asarray(p)
    with refused("count-K", "not complete"):
        zone.complete(HCP.A, z, 6, n[:-1], p[:-1], den)
    with refused("count-K", "twice"):
        zone.complete(HCP.A, z, 6, np.vstack([n[:-1], n[:1]]), np.append(p[:-1], p[0]), den)
    wrong = p.copy()
    wrong[3] += 1
    with refused("count-K", "wrong"):
        zone.complete(HCP.A, z, 6, n, wrong, den)
    # The sum over R: one vector missing.
    grid = zone.Grid(HCP, (21, 21, 13))
    n, p, den = zone.points(grid.dual, (0, 0, 0), Fr(2000))
    n, p = np.asarray(n), np.asarray(p)
    full = zone.lattice_sum(grid, Fr(1, 10), 2000)
    assert zone.lattice_sum(grid, Fr(1, 10), 2000, (n, p, den)).overlaps(full)
    with refused("count-R"):
        zone.lattice_sum(grid, Fr(1, 10), 2000, (n[1:], p[1:], den))
    with refused("count-R"):
        zone.lattice_sum(grid, Fr(1, 10), 2000, (np.vstack([n[1:], n[1:2]]), np.append(p[1:], p[1]), den))


def hcp_polytope():
    at, faces = ref.triangles()
    names = list(at)
    return [at[i] for i in names], [[names.index(i) for i in f] for f in faces]


def test_polytope():
    vertices, triples = hcp_polytope()
    zone.Polytope(vertices, triples, ref.METRIC["hcp"])
    # A star-shaped surface around 0 with inscribed radius 1: random unit vectors never leave it.
    A = np.array([[float(x) for x in row] for row in ref.INVERSE["hcp"]])                       # (Z13)
    V = np.array([[float(x) for x in v] for v in vertices])
    T = V[np.array(triples)]
    for x in np.random.default_rng(3).normal(size=(300, 3)):
        x /= np.sqrt(x @ A @ x)
        c = np.linalg.solve(T.transpose(0, 2, 1), np.repeat(x[None, :, None], len(T), 0))[:, :, 0]
        assert ((c > -1e-12).all(1) & (c.sum(1) <= 1 + 1e-12)).any()


def test_forged_polytope():
    A = ref.METRIC["hcp"]
    vertices, triples = hcp_polytope()
    with refused("T0", "empty"):
        zone.Polytope(vertices, [], A)
    with refused("T0", "twice"):
        zone.Polytope(vertices + vertices[:1], triples, A)
    with refused("T0", "no triple"):
        zone.Polytope(vertices + [tuple(2 * Fr(x) for x in vertices[0])], triples, A)
    with refused("T0", "three"):
        zone.Polytope(vertices, triples[:-1] + [triples[-1][:2]], A)
    with refused("T1"):
        zone.Polytope(vertices, triples[:-1], A)
    with refused("T1"):
        zone.Polytope(vertices, triples[:-1] + [triples[-1][::-1]], A)
    with refused("T2"):
        zone.Polytope(vertices, [t[::-1] for t in triples], A)
    # Every vertex 1/2 of itself: the surface is closed, and it cuts into the unit ball.
    with refused("T3"):
        zone.Polytope([tuple(Fr(x) / 2 for x in v) for v in vertices], triples, A)
    # An octahedron whose faces nearly touch the unit ball, and one of its vertices shortened by 1/1000.
    vertices, triples = make.eight()
    vertices = [tuple(x * Fr("1.7321") for x in v) for v in vertices]
    zone.Polytope(vertices, triples, SC.A)
    with refused("T3"):
        zone.Polytope([tuple(x * Fr(999, 1000) for x in vertices[0])] + vertices[1:], triples, SC.A)


# ---------------------------------------------------------------------------------------------------------------
# 4. The box, the aliasing sum, c_w and alpha, against small matrices and against the frozen fcc checker


def small_model(rng, n=7):
    """T (diagonal, float), a real symmetric convolution W, another one w, and (a, b) with a T - b <= T + W."""
    G = np.array(list(np.ndindex(5, 5, 5))) - 2
    q = G + rng.integers(-20, 21, 3) / 40
    G = G[np.argsort((q * q).sum(1), kind="stable")[:n]]
    q = q[np.argsort((q * q).sum(1), kind="stable")[:n]]

    def convolution(size):
        table = {(0, 0, 0): 0.0}
        value = lambda D: table.setdefault(max(D, tuple(-x for x in D)), size * rng.normal())
        return np.array([[value(tuple(int(x) for x in a - b)) for b in G] for a in G])

    T, W, w = (q * q).sum(1), convolution(0.4), convolution(1.0)
    a = 0.7
    b = -np.linalg.eigvalsh(np.diag((1 - a) * T) + W)[0] + 1e-9
    return q, T, W, w, a, b


def weight_of(T, w, t):
    """The least c with |<w>| <= c <T + t>, and a little more."""
    d = 1 / np.sqrt(T + t)
    return abs(np.linalg.eigvalsh(d[:, None] * w * d)).max() * (1 + 1e-9)


@pytest.mark.parametrize("rel", [0, 0.05])
def test_box(rel):
    rng, seen = np.random.default_rng(11), 0
    for _ in range(60):
        q, T, W, w, a, b = small_model(rng)
        t, h, eta = 1.0, 0.2, 0.3
        x, y = rng.normal(size=(2, 3))
        x, y = h * x / np.linalg.norm(x), eta * y / np.linalg.norm(y)
        c = rel / weight_of(T, w, t) * np.exp(2j * np.pi * rng.random())
        k = q + x + 1j * y
        ev = np.linalg.eigvals(np.diag((k * k).sum(1)) + W + c * w)
        mu = float(np.sort(ev.real)[2]) + 0.01
        bound = zone.box(Fr(h), Fr(a), Fr(b), Fr(mu), Fr(eta), Fr(rel), Fr(t))
        left = -b - eta**2 - rel * t - h**2 / (a - rel)
        inside = ev[ev.real <= mu]
        assert len(inside) and (abs(inside - (mu + left) / 2) <= float(bound)).all()
        seen += abs(inside.imag).max() > 0.1 * float(bound)
    assert seen > 5


def test_forged_box():
    good = dict(h=Fr(1, 10), a=Fr(1, 2), b=Fr(1), mu=Fr(0), eta=Fr(1, 10), rel=Fr(1, 100), t=Fr(1))
    zone.box(**good)
    for a in (Fr(1, 100), Fr(1, 200)):
        with refused("Z17", "a - rel"):
            zone.box(**(good | dict(a=a)))
    with refused("Z17", "below the box"):
        zone.box(**(good | dict(mu=Fr(-2))))
    with refused("rel"):
        zone.box(**(good | dict(rel=Fr(-1, 100))))
    grid = zone.Grid(HCP, (21, 21, 13))

    def use(reach=2000, eta=Fr(1, 10), **p):
        return zone.aliasing(grid, 2, (Fr(1, 2), Fr(1)), Fr(0), eta, reach, **p)

    use()
    use(rel=Fr(1, 100), t=Fr(1), c_w=Fr(1))
    with refused("eta>0"):
        use(eta=Fr(0))
    with refused("Z20"):
        use(reach=200)                                        # r < c_m
    with refused("Z18"):
        use(rel=Fr(1, 100))
    with refused("Z19"):
        use(rel=Fr(0), c_w=Fr(1))
    with refused("t>0"):
        use(rel=Fr(1, 100), t=Fr(0), c_w=Fr(1))


def test_scaling():
    """A_f and B in Ry for fcc at two lattice constants, u and 4 u: the formula of the frozen checker, whose R-sum is coarser in its tail."""
    old = module(EXPERIMENTS / "rhf3k" / "check.py", "rhf3k_frozen")
    q = lambda x: arb(x.numerator) / x.denominator
    grid = zone.Grid(FCC, (41, 41, 41))
    mu, b, a, eta, g = Fr(1, 7), Fr(3, 2), Fr(3, 5), Fr(13, 200), Fr(2, 3)                         # scaled
    for u in (arb("0.72"), arb("2.88")):
        model = SimpleNamespace(unit=u, m=41, pairs=1)
        for rel, t in ((Fr(0), Fr(1)), (Fr(1, 100), Fr(3, 2))):
            theirs = old.strip_sum(model, q(mu) * u, q(g) * u, q(a), q(b) * u, q(eta) * u.sqrt(), q(t) * u, q(rel))
            extra = (rel, t, Fr(1)) if rel else ()
            ours = zone.aliasing(grid, 1, (a, b), mu, eta, 40000, *extra) * (rel or 1)
            assert 0.99 < float(ours) * float(u) / float(theirs) < 1 + 1e-9


def test_lattice_sum_against_a_direct_sum():
    n = np.array(list(np.ndindex(41, 41, 41))) - 20
    for c, m in ((HCP, (3, 3, 2)), (FCC, (4, 4, 4)), (SC, (3, 3, 3))):
        grid = zone.Grid(c, m)
        dual = np.array([[float(x) for x in row] for row in grid.dual])
        length = 2 * np.pi * np.sqrt(np.einsum("ij,jk,ik->i", n, dual, n))
        total = np.exp(-0.3 * length[length > 0]).sum()
        for reach in (12, 40, 160):
            assert float(zone.lattice_sum(grid, Fr(3, 10), reach)) >= total * (1 - 1e-12)
        assert float(zone.lattice_sum(grid, Fr(3, 10), 160)) <= 1.001 * total


def test_weight():
    """(Z24) in Ry for fcc is the formula of the frozen checker; with our larger radius of the K-sum it is sharper."""
    old = module(EXPERIMENTS / "rhf3k" / "check.py", "rhf3k_frozen")
    u, kappa = Fr("0.72"), Fr("0.344")
    model = SimpleNamespace(unit=arb(72) / 100, kappa=arb(344) / 1000)
    grid = zone.Grid(FCC, (6, 6, 6))
    B = np.array(FCC.B)
    box = (np.array(list(np.ndindex(13, 13, 13))) - 6) @ B
    for n in ((0, 0, 0), (1, 2, 4)):
        k = tuple(sum((Fr(z) * int(B[i][j]) for i, z in enumerate(grid.z(n))), Fr(0)) for j in range(3))
        ts = [Fr(1), Fr(5, 2)]
        theirs = old.c_w_squared(model, k, [u * t for t in ts])
        same, ours = (zone.weight(grid, n, ts, Fr(8), Fr(r2), kappa / u) for r2 in (14**2, 400))
        for t, square in zip(ts, theirs):
            assert abs(float(same[t])**2 / float(u) / float(square) - 1) < 1e-6
            assert 0.9 < float(ours[t]) / float(same[t]) < 1
        # From below: a part of the sum for G = (1, 1, 1).
        T = [((box + shift + np.array([float(x) for x in k]))**2).sum(1) for shift in (0, 1)]
        assert (1 / ((T[0] + 1) * (T[1] + 1))).sum() / 3 * float(kappa / u) < float(ours[Fr(1)])**2


def test_forged_weight():
    grid, n, t = zone.Grid(HCP, (6, 6, 4)), (1, 2, 1), Fr(7, 10)

    def use(t=(t,), g0=Fr(4), r2=Fr(400), claims=None):
        return zone.weight(grid, n, list(t), g0, r2, Fr(1, 5), claims)

    c = use()[t]
    use(claims=dict([(t, c)]))
    with refused("Z24", "c_k <= c_w fails at k = (1, 2, 1)"):
        use(claims=dict([(t, c / Fr("1.0001"))]))
    with refused("t-4"):
        use(claims=dict([(t + 1, 10 * c)]))
    with refused("t-4"):
        zone.claim(dict([(t, c)]), t + 1)
    assert zone.claim(dict([(t, c)]), t) == c
    with refused("t>0"):
        use(t=(Fr(0),))
    with refused("Z23"):
        use(r2=Fr(6))
    listed = [v for v, _ in zone.short(HCP, Fr(4))]
    assert len(listed) == 16
    zone.short(HCP, Fr(4), listed)
    for wrong in (listed[1:], listed + [(0, 0, 1)], listed + [(3, 0, 0)]):                         # one missing, a forced zero, one too long
        with refused("Z24-0"):
            zone.short(HCP, Fr(4), wrong)


def test_alpha():
    """(Z12) on matrices: 2 |Tr w (P_X - P)| <= alpha for every w with |<w>| <= c_w <T + t>."""
    rng, largest, cases = np.random.default_rng(4), 0, 0
    for case in range(80):
        q, T, W, w, a, b = small_model(rng)
        N, t = 1 + case % 3, 0.8
        H = np.diag(T) + W
        ev, x = np.linalg.eigh(H)
        X = np.linalg.qr(x[:, :N] + 10.0**rng.uniform(-4, -1.2) * rng.normal(size=(len(T), N)))[0]
        ritz = np.linalg.eigvalsh(X.T @ H @ X)
        l, ubar, U, nu = ev[:N].sum() - 1e-12, ritz.sum() + 1e-12, ritz[-1] + 1e-12, ev[N] - 1e-12
        if U + 1e-3 > nu:
            continue
        bound = zone.alpha(Fr(l), Fr(ubar), Fr(U), Fr(nu), (Fr(a), Fr(b)), Fr(t), Fr(weight_of(T, w, t)))
        true = 2 * abs(np.trace(w @ (X @ X.T - x[:, :N] @ x[:, :N].T)))
        assert true <= float(bound)
        largest, cases = max(largest, true / float(bound)), cases + 1
    assert cases > 50 and largest > 0.02


def test_forged_alpha():
    good = dict(l=Fr(-1), ubar=Fr(-99, 100), U=Fr(-1, 2), nu=Fr(1, 2), pair=(Fr(1, 2), Fr(1)), t=Fr(1), c_w=Fr(1))
    zone.alpha(**good)
    for tag, change in (("a<1", dict(pair=(Fr(1), Fr(1)))), ("a<1", dict(pair=(Fr(0), Fr(1)))), ("g>0", dict(nu=Fr(-1, 2))), ("t>0", dict(t=Fr(0))),
                        ("e>=0", dict(l=Fr(-98, 100))), ("Z12", dict(U=Fr(-5), t=Fr(1, 10)))):
        with refused(tag):
            zone.alpha(**(good | change))


# ---------------------------------------------------------------------------------------------------------------
# 5. The density, its norms, and the sides of (Z27)


def trial(seed, c=HCP, z=(Fr(1, 21), Fr(5, 21), Fr(3, 13)), N=2, cut=6):
    rng = np.random.default_rng(seed)
    j, m, _ = c.point(z)
    G, _ = c.lattice.waves(j, m, cut)
    X = rng.integers(-900, 900, (len(G), N))
    P, _ = c.lattice.waves((0, 0, 0), 12, 9)
    rep, sign, zero = c.symmetry(P)
    W = sign * (1 - zero) * (1000 * rep[:, 0] + 77 * rep[:, 1] - 13 * rep[:, 2] + 5)
    return G, X, block.inverse(block.gram(X.astype(object), X.astype(object))), SimpleNamespace(G=P, W=W.astype(np.int64))


@pytest.mark.parametrize("name", ["hcp", "sc"])
def test_density(name):
    c, z = (HCP, (Fr(1, 21), Fr(5, 21), Fr(3, 13))) if name == "hcp" else (SC, (Fr(1, 4), Fr(1, 8), Fr(3, 8)))
    G, X, C, pot = trial(1, c, z)
    cutoff = zone.Cutoff(c, 10, dict())
    out = zone.density(cutoff, block, G, X, C, pot)
    # A second route: the double sum over pairs of waves.
    rho = dict()
    CX = [[sum(C[i][k] * int(x[k]) for k in range(2)) for i in range(2)] for x in X]
    for a in range(len(G)):
        for b in range(len(G)):
            D = tuple((G[a] - G[b]).tolist())
            rho[D] = rho.get(D, 0) + 2 * sum(int(X[a, i]) * CX[b][i] for i in range(2))
    assert rho[0, 0, 0] == 4
    norm = lambda D: ref.form(c.A, D)
    mean = [Fr(0)] * len(cutoff.orbits)
    for D, o, s in zip(cutoff.G.tolist(), cutoff.orbit.tolist(), cutoff.sign.tolist()):
        mean[o] += int(s) * rho.get(tuple(D), 0) / int(cutoff.sizes[o])
    for o, exact in enumerate(mean):
        assert abs(Fr(out["values"][o], 2**60) - (0 if cutoff.zero[o] else exact)) <= Fr(1, 2**61)
    outer = [(norm(D), v) for D, v in rho.items() if norm(D) > 10]
    far = sum(v**2 / r for r, v in outer)
    assert 0 < far <= out["far"] <= far * (1 + Fr(1, 10**12)) and out["outside"] == len(outer)
    assert sum(v**2 / r for r, v in outer if r <= 14) < far                                      # a tail cut at a second radius is too small
    # A third route: a float FFT.
    n, grids = 32, []
    for i in range(2):
        box = np.zeros((n, n, n))
        box[tuple((G % n).T)] = X[:, i]
        grids.append(np.fft.ifftn(box) * n**3)
    back = np.fft.fftn(2 * sum(float(C[i][k]) * grids[i] * grids[k].conj() for i in range(2) for k in range(2))) / n**3
    assert max(abs(back[tuple(x % n for x in D)] - float(v)) for D, v in rho.items()) < 1e-10
    # P = X' W X.
    W = dict(zip(map(tuple, pot.G.tolist()), pot.W.tolist()))
    table = np.array([[W.get(tuple((x - y).tolist()), 0) for y in G] for x in G], object)
    assert (np.array(out["P"], object) == X.astype(object).T @ table @ X.astype(object)).all()


def test_forged_columns():
    G, X, C, pot = trial(2)
    zone.columns(X, 2, G)
    for bad in (X[:, :1], np.hstack([X, X[:, :1]]), X.astype(complex), X.astype(float), X[:-1]):
        with refused("X-N"):
            zone.columns(bad, 2, G)


def test_forged_inverse():
    """C + E with Tr(E Gamma) = 0: rho~_0 = 2 N is still right, the density is wrong."""
    G, X, C, pot = trial(3)
    Gamma = block.gram(X.astype(object), X.astype(object))
    s = Fr(1, 10**20)
    wrong = [[Fr(C[0][0]) + s * Gamma[1][1], Fr(C[0][1])], [Fr(C[1][0]), Fr(C[1][1]) - s * Gamma[0][0]]]
    assert sum(wrong[i][k] * Gamma[i][k] for i in range(2) for k in range(2)) == 2
    cutoff = zone.Cutoff(HCP, 10, dict())
    zone.density(cutoff, block, G, X, C, pot)
    with refused("inverse"):
        zone.density(cutoff, block, G, X, wrong, pot)


def test_forged_cutoff():
    one = lambda G: dict([(G, Fr(1))])
    cutoff = zone.Cutoff(HCP, 10, dict())
    last = max(range(len(cutoff.orbits)), key=lambda i: cutoff.norm[i] if not cutoff.zero[i] else 0)
    G = cutoff.orbits[last]
    zone.Cutoff(HCP, 10, one(G))
    with refused("Z11-S"):
        zone.Cutoff(HCP, cutoff.norm[last] - Fr(1, 100), one(G))
    other = next(tuple(x) for x, o in zip(cutoff.G.tolist(), cutoff.orbit) if o == last and tuple(x) != G)
    with refused("Z11-S"):
        zone.Cutoff(HCP, 10, one(other))
    with refused("sym-W"):
        zone.Cutoff(HCP, 10, one(cutoff.orbits[int(np.flatnonzero(cutoff.zero)[0])]))


def test_distance():
    cutoff = zone.Cutoff(SC, 3, dict())
    n = len(cutoff.orbits)
    want = (float(cutoff.square([Fr(1, 10)] * n)) / 3 + 0.04)**0.5
    assert abs(float(zone.distance(cutoff, [Fr(1, 10)] * n, Fr(1, 5), Fr(1, 3))) - want) < 1e-12
    # Coefficients that lost nearly 2^-61 in the rounding: without the last term the bound is false.
    rounded = [Fr(3, 2**60)] * n
    true = zone.up(zone.ball(cutoff.square([x + Fr(99, 100 * 2**61) for x in rounded])).sqrt())
    assert zone.distance(cutoff, rounded, Fr(0), Fr(1), rounded=False) < true <= zone.distance(cutoff, rounded, Fr(0), Fr(1))


def test_enclosure():
    low, high = zone.enclosure(N=2, l=Fr(-3), ubar=Fr(-299, 100), A_f=Fr(1, 1000), D=(Fr(4), Fr(401, 100)), tau=Fr(1, 10**4), error=Fr(1, 100),
                               alpha_=Fr(1, 50), B=Fr(1, 200), unit=arb(3) / 2)
    assert abs(float(low) - 1.5 * (-6 - 0.002 - 2.005 - 0.0004)) < 1e-12
    assert abs(float(high) - 1.5 * (-5.98 + 0.002 - 2 + 0.04**2 / 2 + 0.0004)) < 1e-12


def test_sides():
    good = dict(N=2, l=Fr(-3), ubar=Fr(-3), A_f=Fr(0), D=(Fr(4), Fr(401, 100)), tau=Fr(0), error=Fr(0), alpha_=Fr(0), B=Fr(0), unit=arb(1))
    zone.enclosure(**good)
    with refused("D-side"):
        zone.enclosure(**(good | dict(D=(Fr(401, 100), Fr(4)))))
    with refused("e>=0"):
        zone.enclosure(**(good | dict(ubar=Fr(-31, 10))))
    x = arb(1) / 3
    assert zone.down(x) < Fr(1, 3) < zone.up(x)
    for bad in (arb(1) / 0, arb("nan")):
        with refused("up"):
            zone.up(bad)
