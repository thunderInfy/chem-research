"""The cells of the zone, in exact rational arithmetic (units 2 pi / a). `check` proves three things about a mesh:

1. The images of the region R = {x >= y >= z >= 0, x <= 1, x + y + z <= 3/2} under the 48 signed permutations and the reciprocal lattice
   (integer triples of equal parity) are all of space.
   Proof. Let y be a shortest element of k + lattice. |y| <= |y - G| gives y.G <= |G|^2 / 2; with G = (+-2, 0, 0) and its permutations
   |y_i| <= 1, with G = (+-1, +-1, +-1) |y_1| + |y_2| + |y_3| <= 3/2. A signed permutation S makes the components of y sorted and >= 0, and
   S maps the lattice to itself. The program checks that these G are in the lattice and that S keeps it (on a basis).
2. The three wedges cover R, and the m^3 cells of a wedge cover it (`tiles`, twice).
3. sum_i t_i |k_i - k|^2 <= L for k = sum_i t_i k_i in any cell, L = 3/8 of the largest squared edge.
   Proof. The sum equals sum_(i<j) t_i t_j |k_i - k_j|^2 (expand), and sum_(i<j) t_i t_j = (1 - sum t_i^2) / 2 <= (1 - 1/4) / 2.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

from gap_model import bounds, need

WEDGES = bounds.WEDGES
REGION = [((1, -1, 0), 0), ((0, 1, -1), 0), ((0, 0, 1), 0), ((-1, 0, 0), 1), ((-1, -1, -1), Fr(3, 2))]           # f.x + g >= 0


def det(a, b, c):
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def side(facet, x):
    """> 0 or < 0: on which side of the plane of the facet x lies."""
    a, b, c = facet
    return det(minus(b, a), minus(c, a), minus(x, a))


def planes(t):
    """The four half-spaces of a simplex, as (f, g) with f.x + g >= 0."""
    out = []
    for i in range(4):
        a, b, c = [t[j] for j in range(4) if j != i]
        u, v = minus(b, a), minus(c, a)
        f = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
        sign = 1 if side((a, b, c), t[i]) > 0 else -1
        f = tuple(sign * x for x in f)
        out.append((f, -sum(x * y for x, y in zip(f, a))))
    return out


def tiles(cells, faces, name):
    """Proves that the simplices `cells` cover the convex body P = {x: f.x + g >= 0 for (f, g) in faces}, which must have inner points.

    Checked: no f is 0 (0.x + 0 >= 0 would call every facet a part of the boundary); every cell has a volume and lies in P; every facet of a cell lies in the plane of a face of P, or is a facet of exactly two
    cells, which lie on opposite sides of it.
    Proof that this is enough. Let U be the union, a closed set, and suppose that an inner point x of P is not in U; then a ball around x
    is not either. Join a point y inside a cell to a point of that ball by a segment that meets no edge of any cell (almost all choices do:
    the edges are finitely many segments, and from y they are seen in a set of directions of measure zero). The segment lies inside P. The last point of the stretch from y
    that lies in U is on a cell's boundary, so inside a facet; that facet is not in a plane of P's boundary, since the point is an inner one;
    so it has a cell on both sides, and U contains a neighbourhood of the point. Contradiction. U is closed, so it contains all of P."""
    need(cells, f"{name}: no cells")
    need(all(any(f) for f, _ in faces), f"{name}: a half-space without a normal")
    seen = {}
    for t in cells:
        need(len(t) == 4 and side(t[1:], t[0]) != 0, f"{name}: a cell without volume")
        need(all(sum(a * b for a, b in zip(f, x)) + g >= 0 for x in t for f, g in faces), f"{name}: a cell outside")
        for i in range(4):
            facet = [t[j] for j in range(4) if j != i]
            seen.setdefault(tuple(sorted(facet)), []).append(t[i])
    for facet, others in seen.items():
        if any(all(sum(a * b for a, b in zip(f, x)) + g == 0 for x in facet) for f, g in faces):
            continue
        need(len(others) == 2 and side(facet, others[0]) * side(facet, others[1]) < 0, f"{name}: a facet inside with a cell on one side only")


def kuhn(t, m):
    """The m^3 cells of the simplex t: with x = t_0 + sum_i s_i (t_i - t_(i-1)), 1 >= s_1 >= s_2 >= s_3 >= 0, the steps of 1/m in s."""
    steps = [minus(t[i + 1], t[i]) for i in range(3)]
    out = []
    for p in product(range(m), repeat=3):
        for order in permutations(range(3)):
            path = [list(p)]
            for i in order:
                path.append(list(path[-1]))
                path[-1][i] += 1
            if all(m >= s[0] >= s[1] >= s[2] >= 0 for s in path):
                out.append(tuple(tuple(t[0][c] + sum(Fr(s[i], m) * steps[i][c] for i in range(3)) for c in range(3)) for s in path))
    return out


def mesh(m):
    """{name of the wedge: its cells}."""
    return {name: kuhn(t, m) for name, t in WEDGES.items()}


def check(cells):
    """Proves 1 to 3 for a mesh {wedge: cells} and returns L, in units of (2 pi / a)^2."""
    def inside(g):
        return len({x % 2 for x in g}) == 1
    need(all(inside(g) for s in product((1, -1), repeat=3) for g in (s, *permutations((2 * s[0], 0, 0)))), "the vectors that bound the zone")
    basis = ((1, 1, 1), (2, 0, 0), (0, 2, 0))                               # (0, 0, 2) = 2 (1, 1, 1) - (2, 0, 0) - (0, 2, 0)
    need(all(inside([s[i] * g[p[i]] for i in range(3)]) for g in basis for p in permutations(range(3)) for s in product((1, -1), repeat=3)),
         "the lattice does not have the symmetry of the cube")
    need(set(cells) == set(WEDGES), "a wedge is missing")
    tiles(list(WEDGES.values()), REGION, "the wedges in the irreducible region")
    for name, parts in cells.items():
        tiles(parts, planes(WEDGES[name]), f"the cells of {name}")
    return Fr(3, 8) * max(sum(x * x for x in minus(a, b)) for parts in cells.values() for t in parts for a, b in combinations(t, 2))
