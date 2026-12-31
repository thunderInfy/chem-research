"""Tests of experiments/rhfnband, the full-zone energy checker for N bands (notes/nband-zone.md, section 9).

The table experiments/rhfnband/conditions.md names, for every condition, the positive test and the forgery below.
A forgery is refused with the tag of the condition it breaks; `refused` asserts the tag.
"""

import fcntl
import json
import os
import random
import shutil
import subprocess
import sys
import time
import types
from contextlib import contextmanager
from dataclasses import replace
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
    minus = lambda S: tuple(tuple(-x for x in row) for row in S)
    group = [(S, (0, 0, 0)) for S in (crystal.ONE, minus(crystal.ONE), exchange, minus(exchange))]
    rebuilt(SC, operations=group)
    rebuilt(SC, A, group[:2])
    with refused("Z4d"):
        rebuilt(SC, A, group)
    for A in (((1, 1, 0), (0, 1, 0), (0, 0, 1)), ((1, 0, 0), (0, 1, 0), (0, 0, -1))):
        with refused("Z4d-A"):
            rebuilt(SC, A, group[:2])
    # Another c/a: the operations stay isometries, and T_K of the imported code no longer belongs to A.
    A = tuple(map(tuple, HCP.A[:2])) + ((0, 0, Fr(1, 2)),)
    other = rebuilt(HCP, A)
    z = (Fr(1, 21), Fr(5, 21), Fr(3, 13))
    j, m, _ = HCP.point(z)
    G, t = HCP.lattice.waves(j, m, 20)
    with refused("Z4d-A"):
        other.kinetic(G, t, z)


def test_forged_inversion():
    # The proof uses rho_-G = rho_G and W_-G = W_G. Without x -> -x among the operations a table with one coefficient
    # changed at G and not at -G has every symmetry that is left: identity only, and the 24 rotations of the cube.
    G, _ = SC.lattice.waves((0, 0, 0), 12, 14)
    minus = tuple(tuple(-x for x in row) for row in crystal.ONE)
    rotations = [(S, f) for S, f in SC.operations if crystal.det(S) == 1]
    chosen = {S: {tuple((np.array((1, 2, 3)) @ np.array(M)).tolist()) for M in S} for S in ((crystal.ONE,), tuple(S for S, _ in rotations))}
    for S, orbit in chosen.items():
        W = np.array([5 + (tuple(g) in orbit) for g in G.tolist()], np.int64)
        assert 0 < (W - 5).sum() == len(orbit) and not any(tuple(-x for x in g) in orbit for g in orbit)
        images = [np.array(M) for M in S]
        table = {tuple(g): w for g, w in zip(G.tolist(), W.tolist())}
        assert all(table[tuple((g @ M).tolist())] == table[tuple(g.tolist())] for g in G for M in images)
        with refused("even", "x -> -x"):
            rebuilt(SC, operations=[(M, (0, 0, 0)) for M in S])
        with refused("sym-W", "symmetry"):
            SC.symmetric(G, W, "W")
    # The operation with a sign makes W and rho odd at some G. The signs obey the group law.
    with refused("even", "x -> -x"):
        rebuilt(SC, operations=[(crystal.ONE, (0, 0, 0)), (minus, (0, 0, 1))])
    rebuilt(SC, operations=[(crystal.ONE, (0, 0, 0)), (minus, (0, 0, 2))])


def test_every_table_is_even():
    # W is tested vector by vector; rho has one value per orbit, and G, -G are one orbit with one sign. At a forced zero,
    # where the value is 0, the sign is arbitrary.
    for c in (HCP, SC, FCC):
        G, _ = c.lattice.waves((0, 0, 0), 12, 40)
        (rep, sign, zero), (rep_, sign_, zero_) = c.symmetry(G), c.symmetry(-G)
        assert np.array_equal(rep, rep_) and np.array_equal(zero, zero_)
        assert np.array_equal(sign * (1 - zero), sign_ * (1 - zero_)) and (sign * (1 - zero)).any()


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
    # G = 0 alone. s(G) = s(0) - |G|, so it can fail alone only when the list of (Z24) is empty: below g_0 = 1 hcp has forced zeros only.
    assert zone.short(HCP, Fr(1)) == []
    c_K = 2 * float(grid.c)
    use(g0=Fr(1), r2=Fr((c_K * 1.001)**2))
    with refused("Z23", "s > 0 fails for G = (0, 0, 0)"):
        use(g0=Fr(1), r2=Fr((c_K * 0.999)**2))
    listed = [v for v, _ in zone.short(HCP, Fr(4))]
    assert len(listed) == 16
    zone.short(HCP, Fr(4), listed)
    for wrong in (listed[1:], listed + [(0, 0, 1)], listed + [(3, 0, 0)]):                         # one missing, a forced zero, one too long
        with refused("Z24-0"):
            zone.short(HCP, Fr(4), wrong)


def test_claim_of_the_generator():
    """make.hcp on a grid with fewer than 12 orbits: c_w is the largest c_k and 1 % more, with the kappa of the crystal."""
    kp = LOADER.get("rhfhcp/kpoint.py")
    grid = zone.Grid(HCP, (3, 3, 3))
    assert len(grid.find()) < 12
    (t, c), = make.hcp(LOADER, (3, 3, 3))["c_w"]
    omega = np.sqrt(2) * float(kp.A2)**1.5                                    # two atoms per cell; scaled by the unit 4 pi^2/a^2 twice: T and 1/|G|^2
    kappa = 8 * np.pi / omega / (4 * np.pi**2 / float(kp.A2))**2
    assert abs(float(Fr(c)) / largest_c(grid, Fr(4), Fr(400), Fr(kappa), Fr(t)) - 1.01) < 1e-4


def small_hcp():
    """The hcp certificate of make.py on 3 x 3 x 3, as a dict. The lists of R stop earlier: with the cut for 21 x 21 x 13 they are huge here."""
    data = make.hcp(LOADER, (3, 3, 3), c_w=0.83)
    return data | {"cuts": data["cuts"] | {"R_energy": "1000", "R_density": "1000"}}


def predicted(data, losses=(1e-3,)):
    return {x[0]: x[1:] for x in make.predict(LOADER, json.dumps(data).encode(), losses)}


def test_settled_values_of_the_generator():
    data = small_hcp()
    assert (data["energy"]["box"], data["density"]["box"], data["trial"]["pair"]) == ("low", "low", "low")
    assert Fr(data["density"]["rel"]) == Fr(3, 1000)
    assert Fr(data["pairs"]["low"]["a"]) == Fr(3, 10) and Fr(data["pairs"]["high"]["a"]) == Fr(7, 10)


def test_prediction_reads_the_certificate():
    """Each field of the file that the prediction depends on changes it, and only where it should."""
    data = small_hcp()
    _, A4, B2, alpha, width = predicted(data)["as written"]
    assert predicted(data)["as written"] == predicted(data)["low, a = 0.3"]
    for place, key, changes in (("energy", "box", (1, 0, 0)), ("density", "box", (0, 1, 0)), ("trial", "pair", (0, 0, 1))):
        other = predicted(data | {place: data[place] | {key: "high"}})["as written"]
        assert tuple(x > y for x, y in zip(other[1:4], (A4, B2, alpha))) == tuple(map(bool, changes)), place
        assert other[4] > width
    other = predicted(data | {"density": data["density"] | {"rel": "9/2500"}})["as written"]                             # 0.0036: B falls, about as 1/rel
    assert other[1] == A4 and other[3] == alpha and other[4] < width and abs(other[2] / B2 * 1.2 - 1) < 0.02


def test_prediction_by_hand():
    """(Z27) with (Z12), (Z17) to (Z19) written out in floats, on 3 x 3 x 3 and with a loss of 1 mRy per k-point. The sum over R is taken over a cube."""
    data, loss = small_hcp(), 1e-3
    f = lambda x: float(Fr(x))
    grid, u, N = zone.Grid(HCP, (3, 3, 3)), 4 * np.pi**2 / float(LOADER.get("rhfhcp/kpoint.py").A2), 2
    h, mu, c_w, t = float(grid.h), f(data["mu"]), f(data["c_w"][0][1]), f(data["density"]["t"])
    n = np.stack(np.meshgrid(*[np.arange(-14, 15)] * 3, indexing="ij"), -1).reshape(-1, 3)
    R = 2 * np.pi * np.sqrt(np.einsum("ni,ij,nj->n", n, np.array([[float(x) for x in row] for row in grid.dual]), n))
    for name, label in (("low", "low, a = 0.3"), ("high", "high, a = 0.7")):
        a, b = f(data["pairs"][name]["a"]), f(data["pairs"][name]["b"])

        def box_times_sum(eta, rel):
            left = a - rel
            real = mu + b + eta**2 + rel * t + h**2 / left
            R1 = (h + np.sqrt(h**2 + left * (mu + b + eta**2 + rel * t))) / left
            imaginary = 2 * eta * R1 + 2 * h * eta + rel * (R1**2 + t)
            return np.hypot(real / 2, imaginary) * np.exp(-eta * R[R > 0]).sum()
        A_f = N * box_times_sum(f(data["energy"]["eta"]), 0)
        B = c_w / 0.003 * N * box_times_sum(f(data["density"]["eta"]), 0.003)
        U, nu, e = f(data["U"]), f(data["nu"]), loss / u
        g, M = (nu - U) / 2, (nu + U) / 2 + b
        beta, tau_o = ((g + M) / a + t) / g, (M - g) / a + t
        alpha = 2 * c_w * (beta * e + 2 * np.sqrt(beta * tau_o * e))
        width = u * (2 * e + 4 * A_f + (alpha + 2 * B)**2 / 2)
        got = predicted(data, (loss,))[label]
        assert got == pytest.approx((loss, 4 * A_f * u, 2 * B * u**0.5, alpha * u**0.5, width), rel=1e-4)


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


def test_forged_size_of_columns():
    G, X, C, pot = trial(2)
    for bad in (-2**63, -2**40, 2**40, 2**63 - 1):                            # |-2^63| is -2^63 in int64
        Y = X.copy()
        Y[3, 1] = bad
        with refused("X-N", "too large"):
            zone.columns(Y, 2, G)
    for good in (1 - 2**40, 2**40 - 1):
        Y[3, 1] = good
        zone.columns(Y, 2, G)


def test_locate():
    G = np.array([(0, 0, 1), (2, -1, 0), (-3, 0, 0)])
    wanted = np.array([(2, -1, 0), (0, 0, 0), (0, 0, 1), (5, 5, 5)])
    assert zone.locate(G, wanted).tolist() == [1, -1, 0, -1]
    empty = zone.Cutoff(HCP, Fr(1, 4), dict()).G                              # no G but 0 in this ball
    assert len(empty) == 0 and zone.locate(empty, wanted).tolist() == [-1] * 4 and zone.locate(G, empty).tolist() == []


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


@pytest.mark.parametrize("N, low_, high_", [(2, -12.0111, -11.9652), (3, -12.0114, -11.9649)])
def test_enclosure(N, low_, high_):
    """By hand, times 3/2. At N = 3, where 2, N, 2N and N^2 differ: -6 - 0.002 - 2.005 - 0.0006 and -5.98 + 0.002 - 2 + 0.0008 + 0.0006."""
    low, high = zone.enclosure(N=N, l=Fr(-3), ubar=Fr(-299, 100), A_f=Fr(1, 1000), D=(Fr(4), Fr(401, 100)), tau=Fr(1, 10**4), error=Fr(1, 100),
                               alpha_=Fr(1, 50), B=Fr(1, 200), unit=arb(3) / 2)
    assert abs(float(low) - low_) < 1e-12 and abs(float(high) - high_) < 1e-12


class Ring:
    """A crystal of one dimension on a ring of six cells: the six k-points are the whole zone, so its energy is a finite sum and dense
    diagonalisation gives it. T = (n + k)^2, a fixed potential V and the Hartree term of N bands. Floats, no code of the checker."""
    SIZE, KAPPA, KS = 6, 0.4, np.arange(6) / 6

    def __init__(self, N):
        self.N, self.n = N, np.arange(-self.SIZE, self.SIZE + 1)
        self.G = np.arange(-2 * self.SIZE, 2 * self.SIZE + 1)
        self.difference = self.n[:, None] - self.n[None] + 2 * self.SIZE
        self.V = sum(v * (abs(self.G) == s) for s, v in ((1, -1.0), (2, 0.9), (3, 0.8)))
        self.f = np.where(self.G == 0, 0, self.KAPPA / np.maximum(self.G**2, 1))

    def square(self, rho):
        return float((self.f * rho**2).sum())

    def solve(self, rho, shift=0.0):
        """For the operator with the Hartree potential of rho: the sum of the N lowest levels at each k, the density of the projector P on
        them, and the energy of P from its definition 2 Tr (T + V) P + D(rho_P, rho_P)/2. shift: a constant added to V."""
        sums, density, energy, top, over = [], np.zeros(len(self.G)), 0.0, [], []
        for k in self.KS:
            bare = np.diag((self.n + k)**2) + self.V[self.difference] + shift * np.eye(len(self.n))
            levels, x = np.linalg.eigh(bare + (self.f * rho)[self.difference])
            top.append(levels[self.N - 1])
            over.append(levels[self.N])
            P = x[:, :self.N] @ x[:, :self.N].T
            sums.append(levels[:self.N].sum())
            density += 2 * np.bincount(self.difference.ravel(), P.ravel(), len(self.G)) / len(self.KS)
            energy += 2 * float((bare * P).sum()) / len(self.KS)
        assert max(top) + 0.05 < min(over)                                    # one mu for all k, so P is the minimiser for this operator
        return np.array(sums), density, energy + self.square(density) / 2

    def ground(self, shift=0.0):
        rho = np.zeros(len(self.G))
        for _ in range(200):
            sums, new, energy = self.solve(rho, shift)
            change, rho = abs(new - rho).max(), (rho + new) / 2
            if change < 1e-13:
                break
        assert change < 1e-12 and abs(rho[2 * self.SIZE] - 2 * self.N) < 1e-10
        return rho, sums, energy

    def ends(self, l, rho, **parts):
        given = dict(A_f=0, tau=0, error=0, alpha_=0, B=0) | parts
        D = Fr(self.square(rho))
        low, high = zone.enclosure(self.N, Fr(l), Fr(l), D=(D, D), unit=arb(1), **{name: Fr(x) for name, x in given.items()})
        return float(low), float(high)


@pytest.mark.parametrize("N", [2, 3])
def test_ends_of_the_enclosure_are_attained(N):
    """(Z26): with the density of the ground state both ends are its energy. With another rho and exact levels the upper end is the energy of
    the trial projector, also when |rho_P - rho| is split into |rho~ - rho|, alpha and 2B (three pieces of one segment)."""
    ring = Ring(N)
    rho, sums, energy = ring.ground()
    for end in ring.ends(sums.mean(), rho):
        assert abs(end - energy) < 1e-10
    other = rho * (1 + 0.4 * (ring.G % 2)) * (ring.G != 0)
    sums, density, trial = ring.solve(other)
    distance = ring.square(density - other)**0.5
    assert distance > 0.05 and trial > energy + 1e-4
    for parts in (dict(error=distance), dict(error=distance * 0.5, alpha_=distance * 0.3, B=distance * 0.1)):
        low, high = ring.ends(sums.mean(), other, **parts)
        assert low < energy and abs(high - trial) < 1e-10


@pytest.mark.parametrize("N", [2, 3])
def test_a_large_tail_needs_its_term(N):
    """The checker sees V, the crystal has V + w with |w| <= tau. For w = tau and w = -tau the energy moves by 2 N tau, onto an end; without
    the term it is outside."""
    ring, tau = Ring(N), 0.01
    rho, sums, _ = ring.ground()
    (low, high), (low_, high_) = ring.ends(sums.mean(), rho, tau=tau), ring.ends(sums.mean(), rho)
    down, up = ring.ground(-tau)[2], ring.ground(tau)[2]
    assert low - 1e-10 <= down < low_ - tau and high_ + tau < up <= high + 1e-10
    assert abs(low - down) < 1e-10 and abs(high - up) < 1e-10


@pytest.mark.parametrize("N", [2, 3])
def test_error_of_a_sampled_mean(N):
    """Levels at one of the six k-points only, and A_f = |integral of f - <f>|: the energy lies on one end. f is the sum over the N bands."""
    ring = Ring(N)
    rho, sums, energy = ring.ground()
    sampled = sums[0]
    A_f = abs(sums.mean() - sampled)
    assert A_f > 1e-3
    low, high = ring.ends(sampled, rho, A_f=A_f)
    assert min(abs(low - energy), abs(high - energy)) < 1e-10 and low - 1e-10 <= energy <= high + 1e-10
    low, high = ring.ends(sampled, rho)
    assert not low - 1e-4 <= energy <= high + 1e-4


def test_aliasing_counts_the_bands():
    """A_f and B carry the factor N. Independent value: N copies of one band that do not see each other have N times its aliasing error, here
    for W = -(cos x + cos y + cos z) and one k-point. (Z18) is far from sharp (a factor 84 here), so it takes many copies to see a missing N."""
    pair, grid = (Fr(97, 100), Fr(3)), zone.Grid(SC, (1, 1, 1))
    mu, eta, copies = Fr(-3, 4), Fr(2, 5), 200
    levels = lambda k, n=np.arange(-8, 9): np.linalg.eigvals(np.diag((n + k)**2) - 0.5 * (abs(n[:, None] - n[None]) == 1))
    # eta is allowed: on a mesh of k and of |y| <= eta one level of H(k + iy) lies left of mu and none near it.
    part = np.arange(9) / 8
    lines = np.array([[np.sort(levels(k + 1j * y * float(eta)).real)[:2] for k in np.arange(21) / 40] for y in part])
    top, low, second = lines[:, :, 0].max(1), lines[:, :, 0].min(1), lines[:, :, 1].min(1)
    inside = [(a, b, c) for a in range(9) for b in range(9) for c in range(9) if part[a]**2 + part[b]**2 + part[c]**2 <= 1]
    assert max(top[a] + top[b] + top[c] for a, b, c in inside) < mu - 0.1
    assert min(second[a] + low[b] + low[c] for a, b, c in inside) > mu + 0.1
    true = copies * abs(separable(-0.5)[0] - 3 * min(levels(0.0).real))
    one = zone.aliasing(grid, 1, pair, mu, eta, 400)
    assert one < true <= zone.aliasing(grid, copies, pair, mu, eta, 400)
    # N = 3 against N = 1: the ratio is 3 up to the rounding, which goes up to a multiple of 2^-80.
    for extra in ((), (Fr(1, 100), Fr(3, 2), Fr(1))):
        a, b = (zone.aliasing(zone.Grid(HCP, (6, 6, 4)), N, pair, mu, eta, 400, *extra) for N in (1, 3))
        assert abs(b - 3 * a) <= Fr(4, 2**80) and a > Fr(1, 10**6)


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


# ---------------------------------------------------------------------------------------------------------------
# 6. The strip


AT, FACES = ref.triangles()
NAMES = list(AT)


def ten(faces=FACES):
    return zone.Polytope([AT[i] for i in NAMES], [[NAMES.index(i) for i in f] for f in faces], HCP.A)


def strip_case(s, **p):
    """A model of tests/test_nband_zone.py as (point, family, free). Its z and X are integers over 8 and 256."""
    X = np.array([[int(256 * x) for x in r] for r in s["X"]])
    Xt = ref.transpose(X.tolist())
    C = ref.inverse(ref.matmul(Xt, X.tolist()))
    M = ref.matmul(Xt, ref.matmul(s["H_rat"], X.tolist()))
    Z = np.array([[int(8 * x) for x in z] for z in s["z"]])
    given = dict(A=HCP.A, Z=Z, L=8, X=X, C=C, M=M, delta=s["delta"], pairs=[(s["a"], s["b"])], nu=s["nu"], counted=X)
    point = strips.Point(**(given | {k: v for k, v in p.items() if k in given}))
    family = strips.Family("energy", s["mu"], s["h"], s["eta"], s["rel"], s["t"])
    return point, family, strips.Free(0, s["sigma"], s["omega"], s["r1_"], s["r1"], s["r2"])


def wide_model(seed, N, rel=Fr(0)):
    """The widest strip of the reference; eta is rounded down, so that eta^2 is rational and the r's stay valid."""
    s, rng = ref.model(seed, N)
    s["rel"] = Fr(rel)
    ref.widest(s, AT)
    s["eta"] = Fr(int(float(s["v"])**0.5 * 10**6), 10**6)
    return s, rng


def verdict(s, U=None):
    """None, or the tag of the condition that fails."""
    try:
        point, family, free = strip_case(s)
        strips.strip(point, family, ten(), free, s["mu"] - Fr(1, 2) if U is None else U)
    except Exception as e:
        assert type(e).__name__ == "NotProven", repr(e)
        return str(e)[1:].split(")")[0]


@pytest.mark.parametrize("N", [2, 3])
@pytest.mark.parametrize("rel", [0, Fr(1, 100)])
def test_strip_against_the_operator(N, rel):
    """The alphas are those of the reference, both choices of the parameters are accepted, and N levels stay left of mu in the strip."""
    for seed in (0, 1):
        s, rng = wide_model(seed, N, rel)
        point, family, free = strip_case(s)
        U = s["mu"] - Fr(1, 2)
        given = strips.strip(point, family, ten(), free, U)
        same = s | {"v": s["eta"]**2}
        assert (given["alpha_0"], given["alpha_1"]) == ref.blocks(same, (0, 0, 0))[3:5]
        chosen = strips.choose(point, family, ten())
        ours = strips.strip(point, family, ten(), chosen, U)
        assert ours["h r_1 + v r_2"] <= given["h r_1 + v r_2"] * Fr(1001, 1000)
        n, w = len(s["z"]), np.sqrt([float(ref.form(HCP.A, z) + s["t"]) for z in s["z"]])
        for x, y in zip(ref.directions(rng, 40), ref.directions(rng, 40)):
            E, C = (B + B.T for B in rng.normal(size=(2, n, n)))
            E *= float(s["delta"]) / np.linalg.norm(E, 2)
            C = float(rel) * np.exp(2j * np.pi * rng.random()) * w[:, None] * C / np.linalg.norm(C, 2) * w
            assert ref.levels_left(s, ref.floats(s["H_rat"]) + E, float(s["h"]) * x, 0.99 * float(s["eta"]) * y, 0.99 * C) == N


@pytest.mark.parametrize("rel", [0, Fr(1, 100)])
def test_forged_strip(rel):
    s, _ = wide_model(0, 2, rel)
    v, low = s["eta"]**2, Fr(9, 10)
    assert verdict(s) is None
    changes = [
        ({"rel": Fr(-1, 100)}, "rel"), ({"eta": Fr(0)}, "rel"), ({"h": Fr(0)}, "rel"), ({"t": Fr(0)}, "t>0"),
        ({"omega": Fr(0)}, "C1-sigma"), ({"sigma": Fr(11, 10)}, "C1-sigma"), ({"sigma": Fr(-1, 10)}, "C1-sigma"),
        ({"mu": s["nu"]}, "C1-mu"), ({"a": Fr(1)}, "C2"), ({"a": Fr(0)}, "C2"), ({"delta": Fr(-1, 100)}, "C1-delta"),
        ({"rel": s["a"]}, "C4-1"), ({"sigma": Fr(0)}, "C4-1"), ({"sigma": Fr(1)}, "C4-0"), ({"mu": s["mu"] - 10}, "C5"),
        ({"r1_": s["r1_"] * low}, "C6"), ({"r1_": 1 / s["h"]}, "C6-h"), ({"r1": s["r1"] * low}, "C7-1"), ({"r2": s["r2"] * low}, "C7-2"),
        ({"r2": (1 - s["h"] * s["r1"]) / v}, "C7-h"),                       # h r_1 + v r_2 = 1 exactly
    ]
    for change, tag in changes:
        assert verdict(s | change) == tag, change
    assert verdict(s, U=s["mu"]) == "C1-mu"                                 # U < mu is strict
    point, family, free = strip_case(s)
    with refused("pairs"):
        strips.strip(point, family, ten(), replace(free, pair=1), s["mu"] - 1)
    with refused("T1"):                                                     # a triangle missing: the list of the strip is a Polytope
        ten(FACES[1:])


def test_forged_strip_point():
    """The columns, their Gram matrix, its inverse and the metric that a Point takes."""
    s, _ = wide_model(1, 2)
    X = np.array([[int(256 * x) for x in r] for r in s["X"]])
    other = X.copy()
    other[0, 0] += 1
    with refused("C3"):
        strip_case(s, counted=other)
    with refused("C3"):
        strip_case(s, counted=X[:, :1])
    C = strip_case(s)[0].Gamma
    C = ref.inverse(C)
    with refused("inverse"):
        strip_case(s, C=ref.transpose([[C[0][0], C[0][1] + Fr(1, 10**12)], [C[1][0], C[1][1]]]))
    twice = np.stack([X[:, 0], X[:, 0]], 1)
    with refused("C1-gram"):
        strip_case(s, X=twice, counted=twice)
    with refused("Z4d-A"):
        strip_case(s, A=[[1, 0, 0], [0, 1, 0], [0, 0, -1]])


FREE = dict(z=[(0, 0, 0), (0, 0, 4)], X=[[Fr(1)], [Fr(0)]], H_rat=[[Fr(-1), Fr(0)], [Fr(0), Fr(6)]], a=Fr(1, 2), b=Fr(1), nu=Fr(5), delta=Fr(0),
            h=Fr(1, 50), eta=Fr(1, 10), rel=Fr(0), t=Fr(2), mu=Fr(-1), sigma=Fr(1, 2), omega=Fr(1), r1_=Fr(0), r1=Fr(0), r2=Fr(0))


@pytest.mark.parametrize("term, change, lost", [
    ("h^2", {}, Fr(1, 2500)),
    ("delta", {"h": Fr(1, 10**4), "delta": Fr(1, 50), "b": Fr(51, 50)}, Fr(1, 50) + Fr(1, 10**8)),
    ("rel", {"h": Fr(1, 10**4), "rel": Fr(1, 100)}, Fr(2, 100) + Fr(1, 10**8)),
])
def test_attained(term, change, lost):
    """One wave K = 0 at the level -1. In the strip, with this h, delta or rel, the level reaches -1 + lost. So the claim "left of mu" is true
    for mu just above and false for mu at 1/1.0001 of it: (C5) decides exactly there."""
    s = FREE | change
    assert verdict(s | {"mu": -1 + lost * Fr(10001, 10000)}) is None
    assert verdict(s | {"mu": -1 + lost}) == "C5"                           # strict
    assert verdict(s | {"mu": -1 + lost / Fr(10001, 10000)}) == "C5"
    x = np.array([0, 0, float(s["h"]) / (8 / 3)**0.5])
    H = ref.floats(s["H_rat"]) + float(s["delta"]) * np.eye(2)
    C = float(s["rel"]) * np.diag([2.0, 8.0])
    for factor, left in ((1.0001, 1), (1 / 1.0001, 0)):
        assert ref.levels_left(s | {"mu": -1 + float(lost) * factor}, H, x, np.zeros(3), C) == left


def test_attained_size_of_the_strip():
    """N = 1: the smallest r_1', r_1, r_2 are rational numbers. Each is accepted as it is and refused divided by 1.0001."""
    s, _ = wide_model(0, 1)
    sharp = s | {"v": s["eta"]**2}
    P0, Pv = (ref.blocks(sharp, (0, 0, 0))[i][0][0] for i in (1, 2))
    parts = [[M[0][0] for M in ref.blocks(sharp, v)[5:]] for v in AT.values()]
    sharp["r1_"], sharp["r1"] = (max(abs(N) for N, _ in parts) / P for P in (P0, Pv))
    assert min(max(abs(x) for x in part) for part in zip(*parts)) > 0
    sharp["r2"] = max(W for _, W in parts) / Pv * (1 + Fr(1, 10**12))       # ours rounds 1/(alpha_0 + alpha_1 T) up
    assert verdict(sharp) is None
    for name, tag in (("r1_", "C6"), ("r1", "C7-1"), ("r2", "C7-2")):
        assert verdict(sharp | {name: sharp[name] / Fr(10001, 10000)}) == tag


def test_attained_schur():
    """Two waves of equal diagonal, coupled by 1: for |y.K| > 1 both levels have the real part -|y|^2 < mu. No r_2 is accepted."""
    s = FREE | {"z": [(0, 0, 0), (0, 0, 16)], "X": [[Fr(1)], [Fr(-1)]], "H_rat": [[Fr(0), Fr(1)], [Fr(1), Fr(0)]], "a": Fr(1, 100), "b": Fr(3), "nu": Fr(1),
                "h": Fr(1, 10**5), "mu": Fr(0), "sigma": Fr(1, 20), "eta": Fr(1414, 10**4), "r1_": Fr(40), "r1": Fr(40), "r2": Fr(1000)}
    assert ref.levels_left(s, ref.floats(s["H_rat"]), np.zeros(3), np.array([0, 0, 0.99 * 0.1414 / (8 / 3)**0.5])) == 2
    assert verdict(s) == "C7-h"
    assert verdict(s | {"r2": Fr(49)}) == "C7-2"
    point, family, _ = strip_case(s)
    with refused("C7-h"):                                                   # nor does the free choice find one
        strips.strip(point, family, ten(), strips.choose(point, family, ten()), Fr(-1, 2))


def test_forms():
    """delta: a pair and nu are for H, M is for H_rat. The strip pays delta in P_0; a pair proven for H_rat has to be given with b + delta."""
    s, _ = wide_model(0, 2)
    assert verdict(s) is None
    assert verdict(s | {"delta": Fr(0)}) is None and verdict(s | {"delta": Fr(4)}) == "C5"
    given = strip_case(s)[0]
    more = strip_case(s | {"delta": s["delta"] + Fr(1, 7)})[0]
    f = strip_case(s)[1]
    difference = ref.add((1, given.P0(f, Fr(0))), (-1, more.P0(f, Fr(0))))
    assert difference == [[x / 7 for x in row] for row in given.Gamma]


# ---------------------------------------------------------------------------------------------------------------
# 7. Definite matrices


def determinant(M):
    """Leibniz, for a route without elimination."""
    if not M:
        return 1
    return sum((-1)**k * M[0][k] * determinant([r[:k] + r[k + 1:] for r in M[1:]]) for k in range(len(M)) if M[0][k])


def test_definite():
    """Against exact determinants: > 0 by the leading minors, >= 0 by all principal minors. A third of the matrices is singular."""
    rng = random.Random(5)
    seen = dict.fromkeys(("definite", "semidefinite", "indefinite"), 0)
    for case in range(240):
        n = rng.randint(1, 5)
        rank = n - (case % 3 == 0)
        B = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(rank)]
        M = [[sum(b[i] * b[k] for b in B) for k in range(n)] for i in range(n)]
        if case % 3 == 1:
            i = rng.randrange(n)
            M[i][i] -= rng.randint(1, 6)
        minors = [determinant([[M[i][k] for k in part] for i in part]) for part in ([i for i in range(n) if mask >> i & 1] for mask in range(1, 2**n))]
        strict = all(determinant([r[:k] for r in M[:k]]) > 0 for k in range(1, n + 1))
        weak = all(x >= 0 for x in minors)
        exact = [[Fr(x) for x in r] for r in M]
        assert strips.semidefinite(exact, strict=True) == strict and strips.semidefinite(exact) == weak
        assert bool(block.is_positive_definite(np.array(M, object))) == strict
        seen["definite" if strict else "semidefinite" if weak else "indefinite"] += 1
    assert min(seen.values()) > 30, seen
    with refused("semidef"):
        strips.semidefinite([[Fr(1), Fr(1)], [Fr(0), Fr(1)]])


# ---------------------------------------------------------------------------------------------------------------
# 8. Whole models: a copy of the checker with one more model, simple cubic, a given potential and the Hartree potential of rho

TOY = '''

# --- the toy of tests/test_rhfnband.py: simple cubic, a fixed potential on the shells `outer` and the Hartree potential of rho ---

def toy(table):
    from types import SimpleNamespace
    from flint import arb
    given = json.loads(table)
    block, crystal, kappa = LOADER.get("rhfblock/kpoint.py"), crystals.sc(), Fr(given["kappa"])
    rho = {tuple(map(int, name.split())): Fr(x) for name, x in given["rho"].items()}
    outer = {int(name): Fr(x) for name, x in given["outer"].items()}
    G = np.array([g for g in np.ndindex(9, 9, 9)]) - 4
    size = (G * G).sum(1)
    G, size = G[(size > 0) & (size <= 16)], size[(size > 0) & (size <= 16)].tolist()
    W = np.array([round(2**44 * (outer.get(s, 0) + kappa * rho.get(tuple(g), 0) / s)) for g, s in zip(crystal.symmetry(G)[0].tolist(), size)], np.int64)
    pot = SimpleNamespace(unit=arb(3) / 2, kappa=arb(3) / 2 * arb(kappa.numerator) / kappa.denominator, G=G, W=W, square=sum(int(x)**2 for x in W), rho=rho,
                          delta=Fr(1, 2**36), tau=Fr(1, 2**36))

    def solver(j, m, trial, N, kinetic=1.0):
        waves, t = block.SC.waves(j, m, trial)
        box = block.Box(block.SC, 2 * waves, G)
        at = box.at(waves)
        H = np.diag(t / m**2) + box.table(G, W)[at[:, None] - at[None] + box.zero] / 2.0**44
        return np.rint(np.linalg.eigh(H)[1][:, :N] * (2**30 - 8)).astype(np.int64)
    return Model("toy", given["N"], crystal, pot, solver, f"  - a toy crystal, simple cubic, kappa = {kappa};")


MODELS["toy"] = (crystals.sc, toy)
'''


@pytest.fixture(scope="module")
def root(tmp_path_factory):
    """The source files of the checker in a new directory, with the toy at the end of check.py."""
    root = tmp_path_factory.mktemp("rhfnband")
    for name in load.FILES:
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(EXPERIMENTS / name, root / name)
    path = root / "rhfnband" / "check.py"
    path.write_text(path.read_text() + TOY)
    return root


def table(N, kappa, outer, rho):
    return json.dumps(dict(N=N, kappa=str(kappa), outer={str(k): str(x) for k, x in outer.items()}, rho={" ".join(map(str, g)): str(x) for g, x in rho.items()})).encode()


def largest_c(grid, g0, waves, kappa, t=Fr(1)):
    return max(float(zone.weight(grid, n, [t], g0, waves, kappa)[t]) for n, _ in grid.find())


def one_dimension(V, points=64, size=12):
    """-d^2/dx^2 + 2 V cos x: mean, minimum and maximum over the zone of its three lowest bands. Float, no plane-wave cutoff that matters."""
    n = np.arange(-size, size + 1)
    H = [np.diag((n + k)**2.0) + V * (np.eye(len(n), k=1) + np.eye(len(n), k=-1)) for k in (np.arange(points) + 0.5) / points - 0.5]
    levels = np.array([np.linalg.eigvalsh(h)[:3] for h in H])
    return levels.mean(0), levels.min(0), levels.max(0)


def separable(V=-3.5):
    """W = 2V (cos x + cos y + cos z): the levels are sums of three levels of one dimension."""
    mean, low, high = one_dimension(V)
    return 3 * mean[0], 3 * high[0], 2 * low[0] + low[1]


def two_wells(V=-1.0, points=4, cut=26):
    """W = V on the shell |G|^2 = 2: two equal wells per cube, so two levels of the cube at k are the lowest ones of the body-centred
    lattice at k and k + (1, 1, 1). A dense float matrix for each, on a shifted grid."""
    g = np.array([x for x in np.ndindex(15, 15, 15)]) - 7
    g = g[g.sum(1) % 2 == 0]
    levels = []
    at = [(i + 0.5) / points for i in range(points // 2)]
    for k in ((a, b, c) for a in at for b in at for c in at if a >= b >= c):
        weight = {1: 1, 2: 3, 3: 6}[len(set(k))]
        for shift in (0, 1):
            q = ((g + np.array(k) + shift)**2).sum(1)
            G = g[q <= cut]
            H = np.diag(q[q <= cut]) + V * (((G[:, None] - G[None])**2).sum(2) == 2)
            levels.append([weight, *np.linalg.eigvalsh(H)[:2]])
    w, first, second = np.array(levels).T
    return 2 * (w @ first) / w.sum(), first.max(), second.min()


@pytest.mark.parametrize("N, known, shells, m, eta, count", [
    (1, separable, {1: -3.5}, 4, 0.3, dict(c=4, E=20, F=80)), (2, two_wells, {2: -1}, 4, 0.2, dict(c=4, E=20, F=80))])
def test_known_zone_integral(root, N, known, shells, m, eta, count, tmp_path):
    """Almost no Hartree term, and a potential whose zone integral another route gives. The enclosure contains it."""
    code = load.Loader(root=root).get("check")
    exact, top, over = known()
    exact *= 2 * 1.5
    kappa = Fr(1, 10**9)
    text = table(N, kappa, shells, {(1, 0, 0): Fr(1, 2)})
    grid = zone.Grid(SC, (m, m, m))
    c = largest_c(grid, Fr(2), Fr(400), kappa)
    size = {1: 6, 2: 12}
    b = sum(size[s] * abs(V) for s, V in shells.items()) + 1e-3
    cert = make.certificate("toy", N, grid, make.directions(SC, 1), mu=round(top + (over - top) * 0.35, 4), U=round(top + 0.05, 4), nu=round(over - 0.1, 4),
                            pairs=dict(p=(0.97, b, dict(by="norm"))), energy=(eta, "p"), density=(eta, 0.01, 1, "p"), trial=(1, "p"), c_w={1: c * 1.001},
                            cuts=dict(rho=30, g0=2, waves=400, R_energy=2000, R_density=2000, trial=30, count=count))
    make.write(tmp_path / "cert.json", cert)
    (tmp_path / "rho.json").write_bytes(text)
    job = code.Job(tmp_path / "cert.json", tmp_path / "rho.json")
    out = [json.loads(json.dumps(job.do(task, {}))) for task in job.cert.tasks()]
    ends = code.result(job.model, job.cert, job.cutoff, dict(p=out[0]), out[1:])
    assert ends["low_ry"] <= exact <= ends["high_ry"]
    assert ends["high_ry"] - ends["low_ry"] < dict(((1, 0.1), (2, 2.5)))[N]
    assert abs(3 * float(ends["ubar"]) - exact) < 0.01


# --- 9. a self-consistent toy from the certificate to the energy, through the command line --------------------------------------------------------

SHARED = pytest.mark.xdist_group("rhfnband")
WELLS, KAPPA = {1: Fr(-7, 2), 2: Fr(-3, 10)}, Fr(1, 5)


def self_consistent(m=6, cut=16):
    """Float: the lowest energy on a grid m, per cell, in scaled units, and its density up to |G|^2 = 16. No code of the checker but the
    grid. The Hartree sum is complete for these waves, so this is the energy of a trial state, up to the grid error of a fast sum."""
    grid = zone.Grid(SC, (m, m, m))
    ks = [(np.array([float(x) for x in grid.z(n)]), w / m**3) for n, w in grid.find()]
    n = int(cut**0.5) + 2
    g = np.array(list(np.ndindex(*(2 * n + 1,) * 3))) - n
    side, mid = 8 * n + 1, 4 * n
    base = np.array([side**2, side, 1])
    D = np.array(list(np.ndindex(*(side,) * 3))) - mid
    s2 = (D * D).sum(1)
    _, orbit, size = np.unique(np.sort(abs(D), 1) @ base, return_inverse=True, return_counts=True)
    outer = sum(float(v) * (s2 == s) for s, v in WELLS.items())
    f = np.where((s2 > 0) & (s2 <= 4 * cut), float(KAPPA) / np.maximum(s2, 1), 0)
    rho = np.where(s2 == 1, 1.8, np.where(s2 == 2, 1.5, 0))
    for _ in range(25):
        V, new, energy = outer + f * rho, np.zeros(len(D)), 0
        for k, w in ks:
            q = ((g + k)**2).sum(1)
            h, q = g[q <= cut], q[q <= cut]
            at = h @ base
            d = at[:, None] - at[None] + mid * base.sum()
            level, x = np.linalg.eigh(np.diag(q) + V[d])
            energy += 2 * w * level[0]
            new += 2 * w * np.bincount(d.ravel(), np.outer(x[:, 0], x[:, 0]).ravel(), len(D))
        new = np.bincount(orbit, new)[orbit] / size[orbit]
        change, energy, rho = abs(new - rho).max(), energy - (f * rho * rho).sum() / 2, new
        if change < 1e-10:
            break
    assert change < 1e-10
    return energy, {tuple(sorted((abs(int(x)) for x in d), reverse=True)): r for d, r, s in zip(D, rho, s2) if 0 < s <= 16}


def run(root, *args):
    p = subprocess.run([sys.executable, str(root / "rhfnband" / "check.py"), *map(str, args)], capture_output=True, text=True, timeout=300)
    return p.returncode, p.stdout, p.stderr


@pytest.fixture(scope="module")
def toy(root, tmp_path_factory):
    """The files of the toy; two results from a first run, the rest from a third one with --resume; and all of them from one run with its own log."""
    at = tmp_path_factory.mktemp("toy")
    energy, rho = self_consistent()
    rho = {tuple(int(x) for x in SC.symmetry(np.array([g]))[0][0]):
           Fr(round(r * 10**6), 10**6) for g, r in rho.items()}
    text = table(1, KAPPA, WELLS, rho)
    code = load.Loader(root=root).get("check")
    b = sum(abs(int(x)) for x in code.MODELS["toy"][1](text).pot.W) / 2**44 + 1e-6
    grid = zone.Grid(SC, (6, 6, 6))
    c = largest_c(grid, Fr(2), Fr(400), KAPPA)
    cert = make.certificate("toy", 1, grid, make.directions(SC, 1), mu=-13, U=-13.92, nu=-11.2, pairs=dict(p=(0.97, b, dict(by="norm"))),
                            energy=(0.3, "p"), density=(0.28, 0.01, 1, "p"), trial=(1, "p"), c_w={1: round(c * 1.001, 6)},
                            cuts=dict(rho=30, g0=2, waves=400, R_energy=400, R_density=400, trial=30, count=dict(c=4, E=17, F=67)))
    make.write(at / "cert.json", cert)
    (at / "rho.json").write_bytes(text)
    files = (at / "cert.json", "--rho", at / "rho.json", "--log", at / "log.jsonl")
    first = run(root, *files, "--only", "pair:p", "k:3")
    early = (at / "log.jsonl").read_bytes()
    second = run(root, *files)                                                # no --resume: refused
    untouched = (at / "log.jsonl").read_bytes() == early
    third = run(root, *files, "--resume")
    whole = run(root, *files[:3], "--log", at / "whole.jsonl")
    job = code.Job(at / "cert.json", at / "rho.json")
    lines = [json.loads(x) for x in (at / "log.jsonl").read_text().splitlines()]
    rows = {json.dumps(x["task"]): x["out"] for x in lines}
    n = len(job.cert.orbits)
    return SimpleNamespace(root=root, at=at, files=files, energy=1.5 * energy, code=code, job=job, first=first, second=second, untouched=untouched, third=third, whole=whole,
                           pairs=dict(p=rows['["pair", "p"]']), rows=[rows[f'["k", {i}]'] for i in range(n)], n=n)


@SHARED
def test_toy_end_to_end(toy):
    code, out, err = toy.first
    assert code == 1 and "PROVEN" not in out and "<= E <=" not in out, out + err
    assert out.splitlines()[-1] == (f"UNKNOWN: only 2 of {toy.n + 1} results (one for each pair (a, b) and each k-point) was asked for "
                                    "(2 computed in this run, 0 taken from the log): no enclosure")
    code, out, err = toy.second
    assert code != 0 and "(log)" in err and "use --resume" in err and toy.untouched and "<= E <=" not in out
    code, out, err = toy.whole
    assert code == 0, out + err
    for assumed in ("no exchange", "pseudopotential", "G = 0", "period"):
        assert assumed in out, assumed
    low, high = map(Fr, out.split("exactly: [")[1].split("]")[0].split(", "))
    assert low < Fr(toy.energy) - Fr(4, 1000) and Fr(toy.energy) < high and high - low < 2      # the waves above |k+G|^2 = 16 lower it by .003
    ends = toy.code.result(toy.job.model, toy.job.cert, toy.job.cutoff, toy.pairs, toy.rows)
    assert (ends["low_ry"], ends["high_ry"]) == (low, high)
    printed = out.split("PROVEN, given the assumptions above: ")[1].splitlines()[0]
    assert printed == f"{check.decimal(low, up=False)} <= E <= {check.decimal(high, up=True)} Ry per cell"
    code, out, err = toy.third                                                # the same numbers, and another verdict
    assert code == 1 and "PROVEN" not in out and f"2 of {toy.n + 1} results taken from the log" in out, out + err
    assert out.splitlines()[-2:] == [
        f"the enclosure below exactly: [{low}, {high}]",
        f"UNKNOWN: 2 of {toy.n + 1} results (one for each pair (a, b) and each k-point) were taken from the log, not computed in this run. Given the "
        f"assumptions above {printed}, but this rests on the log too: a changed result with a new checksum is not found"]


@SHARED
def test_the_origin_of_the_results_is_printed(toy):
    """The log is trusted: the assumptions say so, and the lines before the verdict count what was taken from it."""
    for (code, out, _), old in ((toy.whole, (0, 0)), (toy.third, (1, 1)), (run(toy.root, *toy.files, "--resume"), (1, toy.n))):
        assert "every result taken from the log was computed by this program" in " ".join(out.split())
        assert (code, "PROVEN" in out) == ((1, False) if any(old) else (0, True))
        assert out.splitlines()[-4:-2] == [f"from an existing log, not computed again: {old[0]} pairs, {old[1]} k-points",
                                           f"computed in this run: {1 - old[0]} pairs, {toy.n - old[1]} k-points"]


def answer(toy, capsys, log, *more):
    code = toy.code.main([*map(str, toy.files[:3]), "--log", str(log), *more])
    return code, capsys.readouterr().out


def forged_log(toy, path, change):
    """The log of the whole run, each line as `change` leaves it, with the checksum that anybody can compute."""
    lines = [json.loads(x) for x in (toy.at / "whole.jsonl").read_text().splitlines()]
    path.write_bytes(b"".join(sealed(toy.code, change(x)) for x in lines))


@SHARED
def test_an_energy_from_a_log_is_not_called_proven(toy, tmp_path, capsys):
    """Forged results pass the checksum and give a false interval. They cannot be told from true ones, so the verdict is UNKNOWN."""
    U = str(toy.job.cert.U)
    forged_log(toy, tmp_path / "log", lambda x: dict(x, out=dict(x["out"], l=U, ubar=U)) if x["task"][0] == "k" else x)
    code, text = answer(toy, capsys, tmp_path / "log", "--resume")
    low = Fr(text.split(" <= E <= ")[0].split()[-1])
    assert low > Fr(toy.energy)                                               # false: the lower end is above the energy of a trial state
    last = text.splitlines()[-1]
    assert code == 1 and "PROVEN" not in text and last.startswith(f"UNKNOWN: {toy.n + 1} of {toy.n + 1} results") and "rests on the log" in last


@SHARED
def test_a_task_named_twice_is_one_task(toy, tmp_path, capsys):
    """Also in two spellings. Each is computed and counted once."""
    log = tmp_path / "log"
    code, text = answer(toy, capsys, log, "--only", "k:3", "pair:p", "k:03", "k:+3", "k: 3", "pair:p", "k:3")
    assert len(log.read_bytes().splitlines()) == 2 and code == 1
    assert text.splitlines()[-1].startswith(f"UNKNOWN: only 2 of {toy.n + 1} results") and "(2 computed in this run, 0 taken from the log)" in text
    code, text = answer(toy, capsys, log, "--resume", "--only", "k:3", "k:003")
    assert code == 1 and "UNKNOWN: only 1 of " in text and "(0 computed in this run, 1 taken from the log)" in text
    for wrong in ("k:-1", "k:x", "k", "pair:q", f"k:{toy.n}"):
        assert answer(toy, capsys, log, "--resume", "--only", "k:3", wrong) == (1, "UNKNOWN: (cert) --only: no such task\n")


@SHARED
@pytest.mark.parametrize("change", [dict(task=["k", True]), dict(task=["k", "1"]), dict(task=["pair", 1]), dict(task=["k"]), dict(task="k1"), dict(task=["x", 1]),
                                    dict(cpu_ms="1"), dict(cpu_ms=True), dict(memory_mb="1\nPROVEN"), dict(memory_mb=None), dict(out=["l"]), dict(out=None)],
                         ids=json.dumps)
def test_log_rows_of_other_types_are_not_used(toy, tmp_path, change):
    forged_log(toy, tmp_path / "log", lambda x: dict(x, **change) if x["task"] == ["k", 1] else x)
    log = toy.code.Log(tmp_path / "log", toy.job.key, resume=True)
    log.file.close()
    assert (len(log.done), log.unused, log.get(["k", 1])) == (toy.n, 1, None)


@SHARED
def test_an_empty_result_in_the_log(toy, tmp_path, capsys):
    """It is there and wrong, not missing."""
    forged_log(toy, tmp_path / "log", lambda x: dict(x, out={}) if x["task"] == ["k", 1] else x)
    code, text = answer(toy, capsys, tmp_path / "log", "--resume")
    assert code == 1 and text.splitlines()[-1].startswith("UNKNOWN: (cert) result: the fields must be exactly")


FAKE = "x\nPROVEN, given the assumptions above: -9.00000000 <= E <= -8.99999999 Ry per cell\r\x1b[2K\u2028"


def is_escaped(text):
    assert r"x\nPROVEN" in text and "\nPROVEN" not in text and not set("\r\x1b\u2028") & set(text), text


@SHARED
def test_names_from_outside_are_escaped(toy, tmp_path, capsys):
    """No file name and no argument can begin a line of the output."""
    log = tmp_path / FAKE
    log.write_text("not empty\n")
    with pytest.raises(SystemExit) as e:
        answer(toy, capsys, log)
    is_escaped(str(e.value))
    with open(log, "rb") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        with pytest.raises(SystemExit) as e:
            answer(toy, capsys, log, "--resume")
        is_escaped(str(e.value))
    good, _, bad = contradiction(toy)
    log.write_bytes(b"".join([*good, bad]))
    capsys.readouterr()
    code, text = answer(toy, capsys, log, "--resume")
    assert code == 1 and text.splitlines()[-1].startswith("UNKNOWN: (log)")
    is_escaped(text)


@pytest.mark.parametrize("arguments", [("no " + FAKE, "--rho", "r", "--log", "l"), ("c", "--rho", "r", "--log", "l", FAKE)], ids=["file", "argument"])
def test_arguments_are_escaped(tmp_path, monkeypatch, capsys, arguments):
    monkeypatch.chdir(tmp_path)
    try:
        code = check.main(list(arguments))
    except SystemExit as e:
        code = e.code
    seen = capsys.readouterr()
    assert code in (1, 2)
    is_escaped(seen.out + seen.err)


@SHARED
@pytest.mark.parametrize("case", ["fields", "a<1", "A1"])
def test_names_in_the_certificate_are_escaped(toy, tmp_path, case):
    """The name of a pair is any string of the certificate, also half of a surrogate pair, which cannot be written as UTF-8. The last case is
    refused in the other process."""
    name, cert = "\udc80" + FAKE, json.loads((toy.at / "cert.json").read_text())
    pair = cert["pairs"].pop("p")
    cert["pairs"][name] = {"fields": {}, "a<1": dict(pair, a="1"), "A1": dict(pair, b="15")}[case]
    cert["energy"]["box"] = cert["density"]["box"] = cert["trial"]["pair"] = name
    (tmp_path / "cert.json").write_text(json.dumps(cert))
    code, out, err = run(toy.root, tmp_path / "cert.json", *toy.files[1:3], "--log", tmp_path / "log", "--only", "pair:" + name)
    assert code == 1 and "UNKNOWN" in out and r"\udc80x" in out and "INTERNAL" not in err, out + err
    is_escaped(out)


@SHARED
@pytest.mark.parametrize("kind", ["failed", "crashed"])
def test_answers_of_a_worker_are_escaped(toy, tmp_path, monkeypatch, capsys, kind):
    """The text of an error in the other process may hold a name from outside."""
    (tmp_path / "rhfnband").mkdir()
    (tmp_path / "rhfnband" / "check.py").write_text(f"""import json, sys
print(json.dumps(dict(key={toy.job.key!r})), flush=True)
for raw in sys.stdin:
    print(json.dumps(dict({kind}={FAKE!r}, task=json.loads(raw))), flush=True)
""")
    monkeypatch.setattr(toy.code.LOADER, "root", tmp_path)
    if kind == "failed":
        code, text = answer(toy, capsys, tmp_path / "log", "--only", "k:3")
        assert code == 1 and text.splitlines()[-1] == "UNKNOWN: 1 of 1 failed"
        is_escaped(text)
        return
    with pytest.raises(toy.code.Crashed) as e:
        answer(toy, capsys, tmp_path / "log", "--only", "k:3")
    is_escaped(str(e.value))
    is_escaped(capsys.readouterr().out)


@SHARED
def test_what_was_computed_is_printed(toy):
    """The description of this model, u and the versions of the key, before the assumptions; and the parts of the sum are no bounds."""
    out = toy.whole[1]
    head, rest = out.split("What is assumed, not proven:")
    assert head.splitlines() == ["What is computed:", f"  - a toy crystal, simple cubic, kappa = {KAPPA};", "  - unit of the scaled numbers: u = 1.5 Ry (rounded);",
                                 "  - versions, part of the key: " + ", ".join(f"{name} {x}" for name, x in toy.code.LOADER.versions.items()) + "."]
    assert set(toy.code.LOADER.versions) == {"python", "numpy", "scipy", "python-flint"} and "helium" not in out
    lines, ends = rest.splitlines(), toy.code.result(toy.job.model, toy.job.cert, toy.job.cutoff, toy.pairs, toy.rows)
    at = next(i for i, x in enumerate(lines) if x.startswith("Parts of the sum"))
    assert "approximate" in lines[at] and "NOT bounds" in lines[at]
    parts = [x for x in ends if not x.endswith("_ry")]
    assert lines[at + 1:at + 1 + len(parts)] == [f"  {x:6s} {float(ends[x]):+.10e}  (scaled, approximate, NOT a bound)" for x in parts]
    assert out.count("(scaled") == len(parts) == 9


def test_description_of_hcp_helium(monkeypatch):
    """The numbers are those of the objects that the computation reads: another value there gives another text."""
    kp = LOADER.get("rhfhcp/kpoint.py")
    text = check.about_hcp(kp, HCP, 2)
    for x in ("a^2 = 27.38 bohr^2 (a = 5.232590 bohr", "(c/a)^2 = 8/3", "2 atoms, 4 electrons, 2 doubly occupied bands", "per primitive cell of 2 atoms, in Ry",
              "Z = 2, r_loc = 0.2 bohr, C1 = -9.11202340 Ha, C2 = 1.69836797 Ha", "ion-ion (Ewald)", "at G = 0"):
        assert x in text, x
    monkeypatch.setattr(kp, "A2", Fr(30))
    monkeypatch.setitem(kp.q.HELIUM, "C1", "-9.5")
    changed = check.about_hcp(kp, SimpleNamespace(A=((1, 0, 0), (0, 1, 0), (0, 0, Fr(2, 5)))), 3)
    for x in ("a^2 = 30.0 bohr^2 (a = 5.477226 bohr", "(c/a)^2 = 5/2", "6 electrons, 3 doubly", "C1 = -9.5 Ha"):
        assert x in changed, x


def test_hcp_helium_describes_itself():
    """The model that the program builds: its text, and the same numbers in its potential and crystal."""
    model = check.MODELS["hcp-helium"][1](b'{"bits": 1, "description": "", "rho": {}}')
    kp = LOADER.get("rhfhcp/kpoint.py")
    assert model.about == check.about_hcp(kp, model.crystal, model.N)
    a = (arb(2738) / 100).sqrt()
    c = a * (arb(8) / 3).sqrt()
    assert model.pot.unit.overlaps(4 * arb.pi()**2 / a**2) and model.pot.omega.overlaps(arb(3).sqrt() / 2 * a**2 * c)
    assert {x: float(y.mid()) for x, y in model.pot.psp.items()} == {x: float(y) for x, y in kp.q.HELIUM.items()}


@SHARED
def test_wrong_number_of_bands_with_a_complete_log(toy, tmp_path):
    """No k-point is computed, so `one_k` does not see that the model has two bands and the certificate one."""
    given = json.loads((toy.at / "rho.json").read_bytes())
    (tmp_path / "rho.json").write_text(json.dumps(dict(given, N=2)))
    digest = lambda path: toy.code.hashlib.sha256(path.read_bytes()).hexdigest()
    key = load.Loader(root=toy.root).key(certificate=digest(toy.at / "cert.json"), rho=digest(tmp_path / "rho.json"))
    lines = [dict(json.loads(x), key=key) for x in (toy.at / "log.jsonl").read_text().splitlines()]
    for x in lines:
        x.pop("seal")
    (tmp_path / "log").write_text("".join(json.dumps(dict(x, seal=toy.code.seal(x))) + "\n" for x in lines))
    code, out, err = run(toy.root, toy.at / "cert.json", "--rho", tmp_path / "rho.json", "--log", tmp_path / "log", "--resume")
    assert code == 1 and "UNKNOWN: (X-N) " in out and "PROVEN" not in out, out + err


def test_printed_decimals():
    down, up = (lambda x: check.decimal(x, up=False)), (lambda x: check.decimal(x, up=True))
    assert (down(Fr(2, 3)), up(Fr(2, 3))) == ("0.66666666", "0.66666667")
    assert (down(Fr(-2, 3)), up(Fr(-2, 3))) == ("-0.66666667", "-0.66666666")
    assert (down(Fr(-1, 10**9)), up(Fr(-1, 10**9)), up(Fr(1, 10**9))) == ("-0.00000001", "0.00000000", "0.00000001")
    for x in (Fr(0), Fr(-5), Fr(-23, 4), Fr(123456789, 10**8)):
        assert down(x) == up(x) and Fr(up(x)) == x
    big = Fr(-10**20) - Fr(1, 3)                                              # a float would lose the decimals
    assert (down(big), up(big)) == (f"-{10**20}.33333334", f"-{10**20}.33333333")


def changed(row, **p):
    return json.loads(json.dumps({**row, **p}))


@SHARED
def test_forged_results(toy):
    """Results as a log could give them: every number is tested again when it enters the mean."""
    cert, model, cutoff, rows, N = toy.job.cert, toy.job.model, toy.job.cutoff, toy.rows, 1
    def end(rows=rows, pairs=toy.pairs):
        return toy.code.result(model, cert, cutoff, pairs, rows)
    end()
    def first(**p):
        return [changed(rows[0], **p), *rows[1:]]
    with refused("once"):                                                     # one orbit missing
        end(rows[:-1])
    with refused("once"):
        end([rows[0], rows[0], *rows[2:]])                                    # one twice, another missing
    with refused("once"):
        end([rows[1], rows[0], *rows[2:]])
    l, ubar = Fr(rows[0]["l"]), Fr(rows[0]["ubar"])
    with refused("order"):                                                    # e = ubar - l < 0
        end(first(l=str(ubar + Fr(1, 10**12))))
    with refused("order"):
        end(first(ubar=str(l - Fr(1, 10**12))))
    with refused("order"):
        end(first(l="-1000"))
    with refused("order"):
        end(first(ubar=str(cert.U + Fr(1, 100))))
    with refused("order"):
        end(first(F="-1/10"))
    with refused("order"):
        end(first(F="101"))
    at = next(i for i, zero in enumerate(cutoff.zero) if not zero and rows[0]["rho"][i])
    toy.code.read_row(rows[0], cert, cutoff, 0)
    with refused("order", "forced zero"):                                     # this crystal has none, so we declare one where rho~ is not 0
        toy.code.read_row(rows[0], cert, SimpleNamespace(orbits=cutoff.orbits, zero=np.arange(len(cutoff.orbits)) == at), 0)
    values = list(rows[0]["rho"])
    values[at] = 2 * N * 2**60 + 1
    with refused("order"):
        end(first(rho=values))
    with refused("cert"):
        end(first(rho=rows[0]["rho"][:-1]))
    c = [[t, str(cert.c_w[Fr(t)] + Fr(1, 10**9))] for t, _ in rows[0]["c"]]
    with refused("Z24"):
        end(first(c=c))
    with refused("Z24"):                                                      # c_w at another t
        end(first(c=[["2", rows[0]["c"][0][1]]]))
    with refused("cert"):
        end(first(c=[]))
    strip = rows[0]["strip"]
    with refused("both"):
        end(first(strip=dict(energy=strip["energy"])))
    with refused("C7-h"):
        end(first(strip=dict(strip, density=changed(strip["density"], far="1"))))
    ones = next(i for i, x in enumerate(rows) if set(x["n"]) & {0, 1})
    with refused("once"):                                                     # in Python [False, True] == [0, 1]
        end([changed(x, n=[bool(y) if y in (0, 1) else y for y in x["n"]]) if i == ones else x for i, x in enumerate(rows)])
    for wrong in (dict(pair="q"), dict(pair=0), dict(pair=["p"]), dict(sigma=1), dict(sigma=None), dict(omega="nan")):
        with refused("cert"):
            end(first(strip=dict(strip, energy=changed(strip["energy"], **wrong))))
    with refused("cert"):
        end(first(l=float(l)))
    with refused("cert"):
        end(first(more=1))
    with refused("A1"):
        end(pairs=dict())
    with refused("A1"):
        end(pairs=dict(p=dict(b=str(cert.pairs["p"].b + Fr(1, 10**9)))))


@SHARED
def test_weights_enter_every_mean(toy):
    """The mean of the rows with the weights of the orbits, each written out here."""
    cert, rows = toy.job.cert, toy.rows
    l, ubar, F, alpha, rho = toy.code.mean(cert, toy.job.cutoff, rows)
    w = [Fr(x, 216) for _, x in cert.orbits]
    assert sum(w) == 1 and len(set(w)) > 2
    assert l == sum(a * Fr(x["l"]) for a, x in zip(w, rows)) and ubar == sum(a * Fr(x["ubar"]) for a, x in zip(w, rows))
    F_mean = sum(a * Fr(x["F"]) for a, x in zip(w, rows))
    assert F_mean <= F < F_mean + Fr(1, 10**15)
    direct = [sum(a * x["rho"][i] for a, x in zip(w, rows)) / 2**60 for i in range(len(rows[0]["rho"]))]
    assert max(abs(float(Fr(x) - y)) for x, y in zip(rho, direct)) < 1e-15
    p = cert.trial_pair
    each = sum(a * zone.alpha(Fr(x["l"]), Fr(x["ubar"]), cert.U, cert.nu, (p.a, p.b), cert.trial_t, cert.c_w[cert.trial_t]) for a, x in zip(w, rows))
    assert abs(float(alpha - each)) < 1e-12


@SHARED
def test_log(toy, tmp_path):
    code, key, path = toy.code, toy.job.key, tmp_path / "log"
    good = (toy.at / "log.jsonl").read_bytes().splitlines(keepends=True)
    def read(data, key=key):
        path.write_bytes(data)
        log = code.Log(path, key, resume=True)
        log.file.close()
        return len(log.done), log.unused
    n = len(good)
    assert read(b"".join(good)) == (n, 0)
    assert read(b"".join(good) + good[0][:50]) == (n, 0) and path.read_bytes() == b"".join(good)              # a torn last line is cut off
    assert read(b"".join(good), "0" * 64) == (0, n)                           # another certificate, rho or code
    line = json.loads(good[1])
    assert line["task"][0] == "k"
    def again(line):
        line = dict(line)
        line.pop("seal")
        return (json.dumps(dict(line, seal=code.seal(line))) + "\n").encode()
    assert again(line) == good[1]
    for bad in (json.dumps(dict(line, out=dict(line["out"], l="-14"))).encode() + b"\n",                      # a number changed, old seal
                good[1].replace(b'"key"', b'"task": 1, "key"', 1), good[1].replace(b'"cpu_ms": ', b'"cpu_ms": 1.5e', 1), b"[]\n", b"nonsense\n",
                again(dict(line, more=1)), again(dict(line, cpu_ms=float("nan")))):
        assert bad != good[1] and read(bad) == (0, 1), bad[:80]
    path.write_bytes(b"x\n")
    with pytest.raises(SystemExit, match="use --resume"):
        code.Log(path, key)
    assert path.read_bytes() == b"x\n"
    empty = tmp_path / "empty"
    one = code.Log(empty, key)
    with pytest.raises(SystemExit, match="in use by another run"):            # one writer
        code.Log(empty, key)
    one.file.close()


def sealed(code, line, **change):
    """This line of a log with a change and a seal that fits."""
    line = {x: y for x, y in dict(line, **change).items() if x != "seal"}
    return (json.dumps(dict(line, seal=code.seal(line))) + "\n").encode()


def unlocked(path):
    with open(path, "rb") as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)                         # raises if another open file has the lock
    return True


def contradiction(toy):
    """The lines of the log, the place of one k-point in it, and a second line for this point, l = ubar = U, that `read_row` accepts."""
    good = (toy.at / "log.jsonl").read_bytes().splitlines(keepends=True)
    at = next(i for i, x in enumerate(good) if json.loads(x)["task"] == ["k", 4])
    line, U = json.loads(good[at]), str(toy.job.cert.U)
    out = dict(line["out"], l=U, ubar=U)
    toy.code.read_row(out, toy.job.cert, toy.job.cutoff, 4)
    return good, at, sealed(toy.code, line, out=out)


@SHARED
@pytest.mark.parametrize("place", ["first", "middle", "next", "last"])
def test_contradicting_log(toy, tmp_path, place):
    """Two valid lines with different results for one task: refused wherever the second one is. The file, its torn end included, stays."""
    good, at, bad = contradiction(toy)
    i = dict(first=0, middle=len(good) // 2, next=at + 1, last=len(good))[place]
    path, data = tmp_path / "log", b"".join([*good[:i], bad, *good[i:]]) + good[0][:50]
    path.write_bytes(data)
    with refused("log", '["k", 4]'):
        toy.code.Log(path, toy.job.key, resume=True)
    assert path.read_bytes() == data and unlocked(path)
    path.write_bytes(data.replace(bad, b""))                                  # without the line: the log of before, and the torn end is cut
    log = toy.code.Log(path, toy.job.key, resume=True)
    log.file.close()
    assert len(log.done) == len(good) and path.read_bytes() == b"".join(good)


@SHARED
def test_no_contradiction(toy, tmp_path):
    """The same result again, with another time or order of the names; and a different one of another key or with a bad seal, which is not used."""
    good, at, bad = contradiction(toy)
    path, line = tmp_path / "log", json.loads(good[at])
    for more, unused in ((good[at], 0), (sealed(toy.code, line, cpu_ms=1, memory_mb=2), 0), (sealed(toy.code, line, out=dict(reversed(line["out"].items()))), 0),
                         (sealed(toy.code, json.loads(bad), key="0" * 64), 1), (bad.replace(b'"cpu_ms": ', b'"cpu_ms": 1', 1), 1)):
        for data in (more + b"".join(good), b"".join(good) + more):
            path.write_bytes(data)
            log = toy.code.Log(path, toy.job.key, resume=True)
            log.file.close()
            assert (len(log.done), log.unused) == (len(good), unused) and log.get(["k", 4]) == line["out"] and path.read_bytes() == data


@SHARED
def test_contradiction_in_add(toy, tmp_path):
    good, at, bad = contradiction(toy)
    path, out, other = tmp_path / "log", json.loads(good[at])["out"], json.loads(bad)["out"]
    log = toy.code.Log(path, toy.job.key)
    log.add(["k", 4], out, 1.5, 100)
    log.add(["k", 4], out, 2.5, 200)                                          # the same result
    data = path.read_bytes()
    assert len(data.splitlines()) == 2
    with refused("log", '["k", 4]'):
        log.add(["k", 4], other, 1.5, 100)
    assert path.read_bytes() == data and unlocked(path)
    with pytest.raises(ValueError):                                           # the file is closed
        log.add(["k", 5], out, 1.5, 100)
    assert path.read_bytes() == data


@SHARED
@pytest.mark.parametrize("place", ["first", "last"])
def test_contradicting_log_on_the_command_line(toy, tmp_path, place):
    """The log of a whole run and one false line. First in the file, it gave a false enclosure when the first line of a task counted."""
    good, _, bad = contradiction(toy)
    path, data = tmp_path / "log", b"".join([bad, *good] if place == "first" else [*good, bad])
    path.write_bytes(data)
    code, out, err = run(toy.root, *toy.files[:3], "--log", path, "--resume")
    assert code == 1 and "UNKNOWN: (log) " in out, out + err
    assert str(path) in out and '["k", 4]' in out and "Start again with a new log" in out
    assert "PROVEN" not in out and "<= E <=" not in out and path.read_bytes() == data


WORKER = '''
import json, sys, time
from pathlib import Path
here = Path(__file__).parent
given = json.loads((here / "given.json").read_text())
(here / f"pid-{__import__('os').getpid()}").touch()
print(json.dumps({"key": given["key"]}), flush=True)
for raw in sys.stdin:
    task = json.loads(raw)
    if task == ["k", 5]:
        time.sleep(given["sleep"])
    try:
        (here / f"done-{task[1]}").touch(exist_ok=False)
        out = given["first"][str(task[1])]
    except FileExistsError:
        out = given["second"]
    print("nonsense" if out is None else json.dumps(dict(out=out, task=task, cpu="0.1", memory=1, clock={})), flush=True)
'''


@SHARED
@pytest.mark.parametrize("case", ["same", "contradiction", "nonsense"])
def test_contradiction_in_a_thread(toy, tmp_path, monkeypatch, capsys, case):
    """k:4 is twice in the list of tasks, which no certificate and no `--only` can do, so that there are two results for it. The processes are replaced by ones with given answers. What `log.add` refuses in the thread reaches the exit
    code, and the other process, which would sleep for a minute, is ended. So does any other exception in a thread."""
    good, at, bad = contradiction(toy)
    out, other = json.loads(good[at])["out"], json.loads(bad)["out"]
    here, path = tmp_path / "rhfnband", tmp_path / "log"
    here.mkdir()
    (here / "check.py").write_text(WORKER)
    (here / "given.json").write_text(json.dumps(dict(key=toy.job.key, sleep=0 if case == "same" else 60, first={"4": out, "5": toy.rows[5]},
                                                     second=dict(same=out, contradiction=other, nonsense=None)[case])))
    monkeypatch.setattr(toy.code.LOADER, "root", tmp_path)
    monkeypatch.setattr(toy.code.Certificate, "tasks", lambda self: [["k", 5], ["k", 4], ["k", 4]])
    start, args = time.monotonic(), [*map(str, toy.files[:3]), "--log", str(path), "--only", "k:5", "k:4"]
    if case == "nonsense":
        with pytest.raises(json.JSONDecodeError):
            toy.code.main(args)
    else:
        assert toy.code.main(args) == 1
    text = capsys.readouterr().out
    assert time.monotonic() - start < 50
    assert ("UNKNOWN: only 3 of 3 results" in text) == (case == "same") and ("UNKNOWN: (log) " in text) == (case == "contradiction") and "PROVEN" not in text
    assert len(path.read_bytes().splitlines()) == (3 if case == "same" else 1)
    pids = [int(x.name[4:]) for x in here.glob("pid-*")]
    assert pids
    for pid in pids:
        with pytest.raises(ProcessLookupError):                               # ended, and waited for
            os.kill(pid, 0)


@SHARED
def test_key_binds_what_was_read(toy, root, tmp_path):
    """A change of the certificate, of rho or of any source file gives another key."""
    keys = {toy.job.key}
    cert, rho = (toy.at / "cert.json").read_bytes(), (toy.at / "rho.json").read_bytes()
    for i, (a, b) in enumerate(((cert + b"\n", rho), (cert, rho + b"\n"))):
        (tmp_path / "c").write_bytes(a)
        (tmp_path / "r").write_bytes(b)
        keys.add(toy.code.Job(tmp_path / "c", tmp_path / "r").key)
        assert len(keys) == i + 2
    for name in load.FILES:
        other = load.Loader(root=root, read=dict(((name, (root / name).read_bytes() + b"\n# x\n"),)))
        keys.add(other.key(certificate=toy.code.hashlib.sha256(cert).hexdigest(), rho=toy.code.hashlib.sha256(rho).hexdigest()))
    assert len(keys) == 3 + len(load.FILES)


def test_loader(tmp_path, monkeypatch):
    """Every file is read once, the module comes from the bytes that were hashed, and no other file is loaded."""
    reads, real = [], Path.read_bytes
    def read_bytes(path):
        data = real(path)
        if path.suffix == ".py":
            reads.append(str(path))
            data += b"\nMARK = 7\n" if path.name == "zone.py" else b""
        return data
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    new = load.Loader()
    assert new.get("zone").MARK == 7 and not hasattr(zone, "MARK")
    new.get("check")
    new.get("rhfhcp/kpoint.py")
    assert len(reads) == len(set(reads)) == len(load.FILES)
    monkeypatch.undo()
    import hashlib
    path = EXPERIMENTS / "rhfnband" / "zone.py"
    digest = hashlib.sha256(path.read_bytes() + b"\nMARK = 7\n").hexdigest()
    assert digest in new.hashes.values() and digest not in load.Loader().hashes.values()
    other = tmp_path / "other.py"
    other.write_text("x = 1\n")
    with pytest.raises(Exception, match="is not in the list of source files"):
        new.spec("other", other)


@SHARED
def test_forged_certificate(toy):
    """One change each. The first group breaks a condition of the proof, the second the format."""
    text = (toy.at / "cert.json").read_text()
    Certificate, crystal = toy.code.Certificate, crystal_of(toy)
    Certificate(text.encode(), crystal)

    def forged(tag, change):
        cert = json.loads(text)
        change(cert)
        with refused(tag):
            Certificate(json.dumps(cert).encode(), crystal)

    def put(*path, to):
        def change(cert):
            for x in path[:-1]:
                cert = cert[x]
            cert[path[-1]] = to
        return change
    forged("C1-mu", put("mu", to="-14"))
    forged("C1-mu", put("nu", to="-13"))
    forged("a<1", put("pairs", "p", "a", to="1"))
    forged("a<1", put("pairs", "p", "a", to="0"))
    forged("pairs", put("energy", "box", to="q"))
    forged("pairs", put("trial", "pair", to="q"))
    forged("eta>0", put("energy", "eta", to="0"))
    forged("eta>0", put("density", "eta", to="-1"))
    forged("Z19", put("density", "rel", to="0"))
    forged("Z17", put("density", "rel", to="97/100"))
    forged("t>0", put("density", "t", to="0"))
    forged("t-4", put("trial", "t", to="2"))                                  # alpha_k needs c_w at ITS t
    forged("t-4", lambda c: c["c_w"].append(list(c["c_w"][0])))
    forged("T0", put("vertices", to=[]))
    forged("orbit-4", lambda c: c["orbits"].pop())
    forged("Z4b", put("grid", "d", to=["1/3", "0", "0"]))

    forged("cert", put("eta", to="1/4"))                                      # a second eta, mu or rel has no place
    forged("cert", put("density", "mu", to="-13"))
    forged("cert", put("energy", "rel", to="1/100"))
    forged("cert", put("c_w", 0, to=["1", "2", "1/100"]))
    forged("cert", lambda c: c.pop("U"))
    forged("cert", lambda c: c["cuts"].pop("g0"))
    forged("cert", put("mu", to=-13))
    forged("cert", put("mu", to=-13.0))
    forged("cert", put("mu", to="-13 "))
    forged("cert", put("mu", to="1/0"))
    forged("cert", put("mu", to="nan"))
    forged("cert", put("N", to=True))
    forged("cert", put("N", to="1"))
    forged("cert", put("N", to=0))
    forged("cert", put("cuts", "count", "c", to=0))                           # c = 0: no sum of squares at all
    forged("cert", put("cuts", "count", "F", to=16))
    forged("cert", put("cuts", "rho", to="-1"))
    forged("cert", put("pairs", "p", "proof", to=dict(by="trust")))
    for bad in (text.replace('"mu"', '"mu":"-13","mu"', 1), text[:-3], "[1]", text.replace('"N":1', '"N":NaN', 1)):
        assert bad != text
        with refused("cert"):
            Certificate(bad.encode(), crystal)


def crystal_of(toy):
    return toy.job.cert.grid.crystal


@SHARED
def test_forged_pair(toy):
    """(A1): b one part in a million below what the norm of W proves; and the other proof is tied to hcp."""
    job = toy.job
    W = sum(abs(int(x)) for x in job.model.pot.W)
    assert Fr(W, 2**44) <= Fr(toy.pairs["p"]["b"]) <= job.cert.pairs["p"].b
    def cert(**p):
        pair = replace(job.cert.pairs["p"], **p)
        return SimpleNamespace(pairs=dict(p=pair), N=1, nu=job.cert.nu, U=job.cert.U)
    toy.code.floor_of(job.model, cert(b=Fr(W, 2**44) + Fr(1, 10**6)), "p", {})
    with refused("A1"):
        toy.code.floor_of(job.model, cert(b=Fr(W, 2**44) * (1 - Fr(1, 10**6))), "p", {})
    with refused("A1", "rhfhcp"):
        toy.code.floor_of(job.model, cert(proof=dict(by="blocks", E=14, F=208, floor=Fr(1), c=1, s=1, part=Fr(1, 2))), "p", {})


@SHARED
def test_forged_point(toy):
    """One k-point with one input changed: the trial vectors, nu, U, mu, c_w."""
    code, job, clock = toy.code, toy.job, {}
    cert, model, cutoff = job.cert, job.model, job.cutoff
    index = 3

    def but(model=model, **p):
        new = SimpleNamespace(**{**vars(cert), **p})
        return code.one_k(model, new, index, cutoff, clock)
    assert json.loads(json.dumps(but())) == toy.rows[index]                   # the same answer as in the other process

    two = lambda j, m, trial, N, kinetic: model.solver(j, m, trial, 2, kinetic)
    with refused("X-N"):                                                      # N + 1 columns
        but(replace(model, solver=two))
    with refused("X-N"):
        but(replace(model, N=2))
    second = lambda j, m, trial, N, kinetic: model.solver(j, m, trial, 2, kinetic)[:, 1:]
    with pytest.raises(Exception, match="largest Ritz value|matrix not positive|U"):                         # the second level for the first
        but(replace(model, solver=second))
    levels = np.linalg.eigvalsh(dense(model, cert, index))
    with pytest.raises(Exception, match="matrix not positive"):               # nu above the level N + 1: the count fails
        but(nu=Fr(float(levels[1])) + Fr(1, 100))
    with pytest.raises(Exception, match="largest Ritz value|<= U|U"):         # U below the level N
        but(U=Fr(float(levels[0])) - Fr(1, 100))
    small = {t: c / 2 for t, c in cert.c_w.items()}
    with refused("Z24"):
        but(c_w=small)
    other = replace(cert.families[0], mu=(cert.nu + cert.U) / 2)              # mu' of section 4 in the strip: proves another statement,
    assert other.mu != cert.mu                                                # so the certificate has one mu for both families
    assert all(f.mu == cert.mu for f in cert.families)


def dense(model, cert, index):
    """Float: H at this k-point on the waves of the trial vectors."""
    j, m, _ = model.crystal.point(cert.grid.z(cert.orbits[index][0]))
    waves, t = model.crystal.lattice.waves(j, m, cert.trial)
    at = dict(zip(map(tuple, model.pot.G.tolist()), (model.pot.W / 2.0**44).tolist()))
    return np.diag(np.array(t, float) / m**2) + np.array([[at.get(tuple(g), 0) for g in row] for row in (waves[:, None] - waves[None]).tolist()])


def test_cross_check():
    """One X for the count and for the density: Tr(C M) from our convolutions must be the ubar of the imported code."""
    C, M, delta = [[Fr(1, 3), Fr(1, 7)], [Fr(1, 7), Fr(1, 2)]], [[Fr(2), Fr(-1)], [Fr(-1), Fr(5)]], Fr(1, 2**36)
    ubar = Fr(2, 3) - Fr(2, 7) + Fr(5, 2) + 2 * delta
    check.cross_check(C, M, delta, ubar)
    check.cross_check(C, M, delta, ubar + Fr(1, 2**51))
    for wrong in (Fr(1, 2**49), -Fr(1, 2**80)):
        with refused("X-two"):
            check.cross_check(C, M, delta, ubar + wrong)


# --- 10. helium of experiments/rhfpsp: one column in the fcc cell, four in the cube of four atoms ----------------------------------------------

folded = module(TESTS / "test_rhfblock_kpoint.py", "rhfnband_folded")


@pytest.fixture(scope="module")
def helium():
    """The model of tests/test_rhfblock_kpoint.py: the helium potential up to |G|^2 = 48, trial vectors up to 60. Its solutions at the four
    fcc points of one point of the cube, unfolded and mixed, are the four columns."""
    model = folded.Model()
    model.pot.tau = folded.r.above(model.pot.delta)                            # there is no tail here, and nothing below uses it
    return model


def point_of(helium, crystal, n, solver, N, m=24):
    """`one_k` at the grid point n, with the inputs of a certificate given directly. b, nu and U from floats, as proposals."""
    u = float(helium.pot.unit.mid())
    model = check.Model("helium", N, crystal, helium.pot, solver)
    grid = zone.Grid(crystal, (m, m, m))
    nu, U = Fr(helium.nu) / Fr(u), Fr(helium.top) / Fr(u)
    mu = U + (nu - U) * Fr(3, 10)
    pairs = [check.Pair(Fr(a), Fr(b) / Fr(u) + Fr(1, 10**4), None) for a, b in helium.pairs]
    cutoff = zone.Cutoff(crystal, 48, {g: x for g, x in ((g, Fr(x)) for g, x in helium.pot.rho.items()) if any(g)} if N == 1 else {})
    cert = SimpleNamespace(N=N, orbits=[(n, 1)], grid=grid, trial=60, count=dict(c=3, E=26, F=110), c_w={Fr(1): Fr(10)}, g0=Fr(3), waves=Fr(100),
                           polytope=zone.Polytope(*make.directions(crystal, 1), crystal.A), pairs=dict(zip("pq", pairs)), nu=nu, U=U,
                           families=(strips.Family("energy", mu, grid.h, Fr(1, 10), Fr(0), Fr(1)),
                                     strips.Family("density", mu, grid.h, Fr(1, 10), Fr(1, 100), Fr(1))))
    return check.one_k(model, cert, 0, cutoff, {}), cutoff, float(u)


@SHARED
@pytest.mark.parametrize("n", [(2, 4, 10), (0, 6, 8)])
def test_one_band_against_the_frozen_checker(helium, n):
    """N = 1, fcc: l and ubar overlap those of experiments/rhfpsp/kpoint.py, and the density is the same to its last digits. The far part is
    the same formula, with one more rounding up."""
    q, r = folded.q, folded.r
    grid = zone.Grid(FCC, (24, 24, 24))
    j, m, _ = FCC.point(grid.z(n))
    levels, vectors = np.linalg.eigh(folded.dense(helium.pot, r.FCC, j, m, 60)[1])
    x = np.rint(vectors[:, 0] * 2.0**30).astype(np.int64)
    row, cutoff, u = point_of(helium, FCC, n, lambda *a: x[:, None], 1)
    old = q.check(helium.pot, j, m, x, 60, pairs=helium.pairs, nu=helium.nu, U=helium.top, c=3, E=26, F=110)
    l, ubar = float(Fr(row["l"])) * u, float(Fr(row["ubar"])) * u
    assert l <= float(old["rayleigh"].upper()) and float(old["l"].lower()) <= ubar and l <= levels[0] * u <= ubar + 1e-12
    assert abs(l - float(old["l"].mid())) < 1e-6 and abs(ubar - float(old["rayleigh"].mid())) < 1e-9
    G, _ = r.FCC.waves(j, m, 60)
    values, far = q.density(helium.pot, G, x, sum(int(y)**2 for y in x))
    ours = dict(zip(cutoff.orbits, row["rho"]))
    for name, value in zip(helium.pot.orbits, values):
        assert abs(ours[cutoff.orbits[int(cutoff.orbit[zone.locate(cutoff.G, np.array([name]))[0]])]] - value) <= 1
    F = float(far)**0.5 / u**0.5
    assert F <= float(Fr(row["F"])) * (1 + 1e-12) and float(Fr(row["F"])) <= F * (1 + 1e-6)


@SHARED
def test_four_bands_against_four_points(helium):
    """N = 4, simple cubic: the sum of levels is that of four fcc points, and so is the density; it is 0 where fcc has no wave."""
    q, r = folded.q, folded.r
    row, cutoff, u = point_of(helium, SC, (10, 4, 2), lambda *a: helium.X, 4)
    total = helium.levels[:4].sum()
    assert float(Fr(row["l"])) * u <= total <= float(Fr(row["ubar"])) * u + 1e-9 and (float(Fr(row["ubar"])) - float(Fr(row["l"]))) * u < 0.05
    out = helium.check()                                                      # the block checker, at its own nu and U
    assert abs(float(Fr(row["ubar"])) * u - float(out["ubar"].mid())) < 1e-9
    four = []
    for k, x in zip(r.fcc_points(helium.j, helium.m), helium.single):
        G, _ = r.FCC.waves(k, helium.m, 60)
        four.append(q.density(helium.pot, G, x, sum(int(y)**2 for y in x))[0])
    want = np.array(four, object).sum(0)
    ours = dict(zip(cutoff.orbits, row["rho"]))
    for name, value in zip(helium.pot.orbits, want):
        at = cutoff.orbits[int(cutoff.orbit[zone.locate(cutoff.G, np.array([name]))[0]])]
        assert abs(ours.pop(at) - value) / 2**60 < 1e-8                       # the columns are rounded to 2^-30 when they are mixed
    mixed = [x for g, x in ours.items() if len(set(i % 2 for i in g)) > 1]
    assert len(mixed) > 10 and max(map(abs, mixed)) < 2**60 * 1e-8


@SHARED
def test_forged_count(helium):
    """The trial vectors of `one_k`: a column too few for the claimed N, two equal ones, vectors that span another space, false nu and U."""
    def solved(X):
        return point_of(helium, SC, (10, 4, 2), lambda *a: X, 4)
    with refused("X-N"):
        solved(helium.X[:, :3])
    equal = helium.X.copy()
    equal[:, 3] = equal[:, 0]
    with pytest.raises(Exception, match="Gram"):
        solved(equal)
    j, m = tuple(12 * x for x in (5, 2, 1)), 144
    _, vectors = np.linalg.eigh(folded.dense(helium.pot, folded.r.SC, j, m, 60)[1])
    fifth = np.rint(vectors[:, [0, 1, 2, 4]] * (2.0**30 - 8)).astype(np.int64)                                # level 5 for level 4
    with pytest.raises(Exception, match="largest Ritz value"):
        solved(fifth)
    true = helium.nu
    try:
        helium.nu = f"{helium.levels[4] + 1e-3:.6f}"
        with pytest.raises(Exception, match="matrix not positive"):           # nu above the level N + 1
            solved(helium.X)
    finally:
        helium.nu = true


@SHARED
def test_residual_reaches_outside_the_trial_waves(helium):
    """`products` of the imported code gives H X on every wave W reaches: more waves than X has, equal to a dense product in a larger set.
    Without the outer ones the lower end would be above the sum of the levels of a larger matrix."""
    r = folded.r
    j, m = (5, 2, 1), 12
    small, big = 8, 100
    G, _ = r.SC.waves(j, m, small)
    all_G, H = folded.dense(helium.pot, r.SC, j, m, big)
    index = zone.locate(all_G, G)
    levels, vectors = np.linalg.eigh(H[np.ix_(index, index)])
    N = 4
    X = np.rint(vectors[:, :N] * 2.0**30).astype(np.int64)
    out_G, t, v, y = r.products(helium.pot, r.SC, j, m, G, X)
    reach = zone.locate(all_G, out_G)
    inside = reach >= 0
    outside = np.array([tuple(g) not in set(map(tuple, G.tolist())) for g in out_G.tolist()])
    assert outside.sum() > 5 * len(G) and not v[outside].any() and (y[outside] != 0).any(1).all()
    dense = H[:, index] @ (X / 2.0**30)
    ours = np.array(y[inside] / (m * m * 2**44 * 2**30), float)
    assert abs(ours - dense[reach[inside]]).max() < 1e-8
    R = ours - (v[inside] / 2**30).astype(float) * levels[:N]
    far = outside[inside]
    assert abs(R[~far]).max() < 1e-7 < 1e-3 < abs(R[far]).max()               # the whole residual is outside the waves of X
    true = np.linalg.eigvalsh(H)[:N].sum()
    assert levels[:N].sum() > true + 1e-3                                     # so without it, l = ubar would be false
