"""The lemma of notes/gap-route-mesh-loss.md in rational numbers: on every cell of our meshes sum_i t_i |k_i - k|^2 is at most a quarter of the
squared longest edge, and at the middle of that edge it is equal to it. The wedges and the cells are those of the programs: gap_cells.py
(argon, units 2 pi / a) and check.py with core.py (helium, reduced coordinates and the metric of the crystal, units kappa)."""
import random
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from pathlib import Path

import pytest
from flint import ctx
from plain_imports import PlainImports

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
with PlainImports(EXPERIMENTS / "gaproute_bands"):
    import gap_cells as cells
with PlainImports(EXPERIMENTS / "gaproute"):
    import check
    import core

HALF = Fr(1, 2)
MESHES = (1, 2, 3, 5)
PRISMS = ((1, 1), (2, 1), (2, 3), (3, 2), (5, 3))


@pytest.fixture(autouse=True)
def precision():
    with ctx.workprec(128):
        yield


def plain(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def metric(cr):
    return lambda a, b: core.norm(cr, a, b)


FCC, HCP = metric(core.FCC), metric(core.HCP)
WEDGES = [(name, t, plain) for name, t in cells.WEDGES.items()] + [(f"helium {i}", t, FCC) for i, t in enumerate(core.FCC.wedges)]
EVERY = pytest.mark.parametrize("wedge, dot", [w[1:] for w in WEDGES], ids=[w[0] for w in WEDGES])


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def square(dot, a, b):
    return dot(minus(a, b), minus(a, b))


def mean(t, points):
    return tuple(sum(w * p[q] for w, p in zip(t, points, strict=True)) for q in range(len(points[0])))


def spread(dot, t, points):
    """sum_i t_i |k_i - k|^2 with k = sum_i t_i k_i."""
    k = mean(t, points)
    return sum(w * square(dot, p, k) for w, p in zip(t, points, strict=True))


def longest(dot, points):
    return max(square(dot, a, b) for a, b in combinations(points, 2))


def in_the_ball(dot, points):
    """The 1/4 test: the ball on the longest edge contains all corners."""
    a, b = max(combinations(points, 2), key=lambda e: square(dot, *e))
    c = mean((HALF, HALF), (a, b))
    return all(4 * square(dot, p, c) <= square(dot, a, b) for p in points)


def weights(rng, n):
    w = [Fr(rng.randrange(0, 50), rng.randrange(1, 50)) for _ in range(n - 1)] + [Fr(1, rng.randrange(1, 50))]
    return [x / sum(w) for x in w]


def steps(wedge):
    return [minus(b, a) for a, b in zip(wedge, wedge[1:])]


def triangles(m):
    """The m^2 triangles of the hcp wedge, in path order: the faces at height 0 of the cells of the simplex O, A, B, B + top."""
    (o, a, b), top = core.HCP.wedges[0], core.HCP.top
    found = [t[:3] for t in cells.kuhn((o, a, b, tuple(x + y for x, y in zip(b, top, strict=True))), m) if all(p[2] == 0 for p in t[:3])]
    assert len(found) == m * m
    return found


def prisms(m, mz):
    top = core.HCP.top
    for t in triangles(m):
        for j in range(mz):
            yield [tuple(x + Fr(j + up, mz) * y for x, y in zip(p, top, strict=True)) for up in (0, 1) for p in t]


# --- the two hypotheses: the order of the corners and the right angles -----------------------------------------------------------------

@EVERY
def test_the_steps_of_a_wedge_are_orthogonal(wedge, dot):
    assert all(dot(a, b) == 0 for a, b in combinations(steps(wedge), 2))


def test_the_steps_of_the_hcp_wedge_are_orthogonal():
    a, b = steps(core.HCP.wedges[0])
    assert HCP(a, b) == HCP(a, core.HCP.top) == HCP(b, core.HCP.top) == 0
    assert (HCP(a, a), HCP(b, b)) == (8, Fr(8, 3))           # 1/3 and 1/9 of (2 pi / a)^2, which is 24 kappa


# --- the lemma on the cells -------------------------------------------------------------------------------------------------------------

@EVERY
@pytest.mark.parametrize("m", MESHES)
def test_tetrahedra(wedge, dot, m):
    parts = cells.kuhn(wedge, m)
    long = longest(dot, wedge) / m**2
    assert len(parts) == m**3
    for t in parts:
        assert square(dot, t[0], t[3]) == longest(dot, t) == long    # the path ends at the far corner of a box
        assert all(dot(a, b) == 0 for a, b in combinations(steps(t), 2))
        assert in_the_ball(dot, t)
        assert spread(dot, (HALF, 0, 0, HALF), t) == long / 4         # attained


@pytest.mark.parametrize("m", MESHES)
def test_triangles(m):
    for t in triangles(m):
        assert HCP(*steps(t)) == 0                                    # the right angle is at the middle corner of the path
        assert square(HCP, t[0], t[2]) == longest(HCP, t) == Fr(32, 3) / m**2
        assert in_the_ball(HCP, t)
        assert spread(HCP, (HALF, 0, HALF), t) == longest(HCP, t) / 4


@pytest.mark.parametrize("m, mz", PRISMS)
def test_prisms_with_any_weights(m, mz):
    """The six corners lie on one sphere, so the weights need not be products of weights of the triangle and of the height."""
    rng = random.Random(m * 10 + mz)
    bound = Fr(32, 3) / (4 * m**2) + core.norm(core.HCP, core.HCP.top) / (4 * mz**2)
    for p in prisms(m, mz):
        c = mean((HALF, HALF), (p[0], p[5]))
        assert {square(HCP, x, c) for x in p} == {bound}
        assert spread(HCP, (HALF, 0, 0, 0, 0, HALF), p) == bound      # attained, and by weights that are no product
        t = weights(rng, 6)
        flat = spread(HCP, [t[i] + t[i + 3] for i in range(3)], p[:3])
        up = spread(HCP, (sum(t[:3]), sum(t[3:])), (p[0], p[3]))
        assert spread(HCP, t, p) == flat + up <= bound


def test_the_identity_and_the_bound_on_random_weights():
    rng = random.Random(1)
    sets = [(t, dot) for _, w, dot in WEDGES for t in cells.kuhn(w, 2)] + [(p, HCP) for p in prisms(2, 3)]
    for points, dot in sets:
        for _ in range(10):
            t, c = weights(rng, len(points)), tuple(Fr(rng.randrange(-90, 90), rng.randrange(1, 40)) for _ in range(3))
            s = spread(dot, t, points)
            assert sum(w * square(dot, p, c) for w, p in zip(t, points, strict=True)) == s + square(dot, mean(t, points), c)
            assert s == sum(t[i] * t[j] * square(dot, points[i], points[j]) for i, j in combinations(range(len(points)), 2))
            assert 4 * s <= (longest(dot, points) if len(points) == 4 else 4 * square(dot, points[0], mean((HALF, HALF), (points[0], points[5]))))


# --- these are the meshes of the programs, and their loss is 3/2 of it ------------------------------------------------------------------

@pytest.mark.parametrize("m", MESHES)
def test_argon_program(m):
    mesh = cells.mesh(m)
    assert mesh == {name: cells.kuhn(t, m) for name, t in cells.WEDGES.items()}
    ours = max(longest(plain, t) for parts in mesh.values() for t in parts) / 4
    assert ours == Fr(5, 16) / m**2 and cells.check(mesh) == Fr(3, 2) * ours


@pytest.mark.parametrize("m", MESHES)
def test_helium_program_fcc(m):
    for wedge in core.FCC.wedges:
        points, loss = check.mesh(core.FCC, wedge, m, 1)
        parts = cells.kuhn(wedge, m)
        assert points == {p for t in parts for p in t}
        assert (loss / core.FCC.kappa).contains(core.ball(Fr(3, 8) * max(longest(FCC, t) for t in parts)))


@pytest.mark.parametrize("m, mz", PRISMS)
def test_helium_program_hcp(m, mz):
    points, loss = check.mesh(core.HCP, core.HCP.wedges[0], m, mz)
    assert points == {x for p in prisms(m, mz) for x in p}
    old = Fr(32, 9) / m**2 + Fr(9, 16) / mz**2
    assert (loss / core.HCP.kappa).contains(core.ball(old))


# --- cells that must fail ---------------------------------------------------------------------------------------------------------------

def exceeds(dot, points, n=8):
    """Weights with denominator n at which the sum is above a quarter of the squared longest edge, or None."""
    long = longest(dot, points)
    for t in product(range(n + 1), repeat=3):
        if sum(t) <= n:
            w = [Fr(x, n) for x in (*t, n - sum(t))]
            if 4 * spread(dot, w, points) > long:
                return w
    return None


def test_a_regular_tetrahedron_has_three_eighths():
    t = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
    assert {square(plain, a, b) for a, b in combinations(t, 2)} == {2}
    assert not in_the_ball(plain, t) and exceeds(plain, t)
    assert spread(plain, [Fr(1, 4)] * 4, t) == Fr(3, 8) * 2


def test_a_wedge_in_a_wrong_order_fails():
    """The same body with its corners in another order, so that the steps are not orthogonal. For O L W K two of the 8 cells exceed a quarter."""
    o, l, k, w = cells.WEDGES["OLKW"]
    wrong = (o, l, w, k)
    assert any(plain(a, b) != 0 for a, b in combinations(steps(wrong), 2))
    bad = [t for t in cells.kuhn(wrong, 2) if not in_the_ball(plain, t)]
    assert len(bad) == 2 and all(exceeds(plain, t) for t in bad)
    assert not any(exceeds(plain, t) for t in cells.kuhn((o, l, k, w), 2))


def test_wrong_orders_that_keep_the_quarter():
    """The right angles are enough, not necessary. O K L W passes the 1/4 test but its edges are longer; O W K L is as good as ours."""
    o, l, k, w = cells.WEDGES["OLKW"]
    for wrong, long in ((o, k, l, w), Fr(19, 8)), ((o, w, k, l), Fr(5, 4)):
        parts = cells.kuhn(wrong, 2)
        assert all(in_the_ball(plain, t) for t in parts)
        assert max(longest(plain, t) for t in parts) == long / 4


def test_which_orders_are_right():
    """Of the 24 orders of each wedge only the one of the programs and its reverse have orthogonal steps."""
    for t in cells.WEDGES.values():
        good = [p for p in permutations(t) if all(plain(a, b) == 0 for a, b in combinations(steps(p), 2))]
        assert sorted(good) == sorted([t, t[::-1]])
