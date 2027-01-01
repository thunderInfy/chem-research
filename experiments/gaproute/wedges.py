"""The wedges of the gap route and their images under the matrices T fill the zone once: a certificate in integers and fractions.

    uv run experiments/gaproute/wedges.py            for fcc and hcp helium; exit code 0 if both pass, 1 if not

core.shares tests the volume only. Here the place of the wedges is tested too, without the shape of the Brillouin zone, so what follows
does not use Lemmas 4 and 5 of notes/gap-route.md. It says nothing about v, s or H(k): that they have the symmetry is tested in core.py.

Coordinates are reduced, k = xi B, xi a row, so the reciprocal lattice is Z^3 and the torus R^3/Z^3 has volume 1. W_1 ... W_r are the wedges.

Theorem. Suppose that
(a) the T are integer matrices of determinant 1 or -1 with T M T^t = M (M the metric), pairwise different, and form a group;
(b) for all (i, T, n) other than (j, 1, 0), n in Z^3, the interiors of W_j and W_i T + n are disjoint;
(c) the volumes of all images W_i T, r times the order of the group in number, add up to 1.
Then every k is equivalent, modulo Z^3 and the group, to a point of a wedge, and for an integrable f on the torus with f(kT) = f(k) the mean
of f is the sum over i of share_i times the mean over W_i, share_i = volume of W_i times the order of the group.
Proof. T and its inverse map Z^3 to itself and keep volumes. Let W_i T + n and W_j S + m be different images. Apply S^-1: they become
W_i T S^-1 + (n - m) S^-1 and W_j, and T S^-1 is in the group. It is not (j, 1, 0) again, or the two would be equal. So by (b) all images with
all their translates have disjoint interiors. Hence each image goes into the torus without overlap (a polytope has a boundary of measure 0), and
the images have there the measure of their union, 1 by (c). The union is compact, so its complement is open, and it has measure 0: it is empty.
The mean: the integral over W_i T is that over W_i. []

(b) is decided by separating forms. A form f with f.x <= c on the corners of one polytope and f.x >= c on those of the other is a proof that the
interiors are disjoint; it is found by trying candidates, and only this inequality counts for a pass.
For a refusal: if the interiors of P and Q are disjoint, one of these candidates works: the normals of the faces of P and of Q, and the cross
products of an edge of P and an edge of Q. Proof. P - Q is a polytope with inner points, and 0 is not one of them (the inner points of P - Q
are the differences of inner points). So 0 lies on or beyond the plane of a face of P - Q. A face of P - Q, with outer normal f, is the face of P
where f is largest less the face of Q where f is smallest. Its dimension is 2, so either one of these is a face with normal f, or both are edges,
not parallel, and f is along their cross product. [] So "no candidate separates" means that the interiors meet.

Which n have to be tried. Let P lie in the box lo <= x <= hi and Q in the box lo' <= x <= hi', from the corners. If for one coordinate q
lo'_q + n_q >= hi_q or hi'_q + n_q <= lo_q, then the form x_q separates P and Q + n. So only the finitely many n with
lo_q - hi'_q < n_q < hi_q - lo'_q for q = 1, 2, 3 are left; each of them is tried.
"""
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import combinations, product
from math import floor, gcd, lcm

ONE = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


class Refused(Exception):
    """Nothing is shown. condition: "input", "a", "b" or "c" of the theorem; images: for "b" the two images (wedge, T, n) that overlap."""

    def __init__(self, condition, text, images=None):
        super().__init__(f"({condition}) {text}")
        self.condition, self.images = condition, images


def need(truth, condition, text):
    if not truth:
        raise Refused(condition, text)


@dataclass(frozen=True)
class Pair:
    """form . x <= bound on wedge j, form . x >= bound on (wedge i) T + n."""
    j: int
    i: int
    t: tuple
    n: tuple
    form: tuple
    bound: Fr


@dataclass(frozen=True)
class Certificate:
    order: int               # of the group
    images: int              # wedges times order
    shares: tuple            # volume of each wedge times order; the sum is 1
    pairs: tuple             # every (wedge, image, translate) whose boxes meet inside, with its form


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def minus(a, b):
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def cross(a, b):
    return a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]


def times(x, t):
    """The row x times the matrix t."""
    return tuple(x[0] * t[0][q] + x[1] * t[1][q] + x[2] * t[2][q] for q in range(3))


def matmul(s, t):
    return tuple(times(row, t) for row in s)


def direction(f):
    """The primitive integer vector along f, its first nonzero entry positive; None for 0."""
    g = gcd(*f)
    if g == 0:
        return None
    g = g if next(x for x in f if x) > 0 else -g
    return tuple(x // g for x in f)


class Body:
    """A tetrahedron (4 corners) or the prism over a triangle (3 corners and `top`), in integers: all coordinates times `scale`."""

    def __init__(self, wedge, top, scale):
        base = [tuple(int(x * scale) for x in p) for p in wedge]
        edges = [minus(q, p) for p, q in combinations(base, 2)]
        if top is None:
            self.corners = base
            self.six = abs(dot(minus(base[1], base[0]), cross(minus(base[2], base[0]), minus(base[3], base[0]))))       # 6 times the volume
            normals = [cross(minus(b, a), minus(c, a)) for a, b, c in combinations(base, 3)]
        else:
            up = tuple(int(x * scale) for x in top)
            self.corners = base + [tuple(x + y for x, y in zip(p, up)) for p in base]
            self.six = 3 * abs(dot(up, cross(edges[0], edges[1])))
            normals = [cross(edges[0], edges[1]), *(cross(e, up) for e in edges)]
            edges.append(up)
        self.edges, self.normals = edges, normals

    def image(self, t):
        """The body times T. The cross product of uT and vT is not that of u and v times T, so the normals come from the cofactors of T."""
        out = object.__new__(Body)
        cofactors = cross(t[1], t[2]), cross(t[2], t[0]), cross(t[0], t[1])
        out.corners, out.edges = [times(p, t) for p in self.corners], [times(e, t) for e in self.edges]
        out.normals, out.six = [times(f, cofactors) for f in self.normals], self.six
        return out

    def box(self):
        return [(min(c), max(c)) for c in zip(*self.corners)]


def candidates(p, q):
    """The normals of the faces of p and q, then the cross products of their edges, each direction once."""
    seen = set()
    for f in (*p.normals, *q.normals, *(cross(a, b) for a in p.edges for b in q.edges)):
        f = direction(f)
        if f and f not in seen:
            seen.add(f)
            yield f


def separate(p, q, forms, shift):
    """(f, c) with f.x <= c on p and f.x >= c on q + shift, or None if the interiors meet."""
    for f in forms:
        a, b, s = [dot(f, x) for x in p.corners], [dot(f, x) for x in q.corners], dot(f, shift)
        if max(a) <= min(b) + s:
            return f, max(a)
        if min(a) >= max(b) + s:
            return tuple(-x for x in f), -min(a)
    return None


def group_of(matrices, metric):
    """Condition (a). The matrices as tuples."""
    need(all(len(t) == 3 and all(len(r) == 3 and all(type(x) is int for x in r) for r in t) for t in (*matrices, metric)),
         "input", "a matrix that is not 3 by 3 with Python integers")
    group = [tuple(map(tuple, t)) for t in matrices]
    metric = tuple(map(tuple, metric))
    for t in group:
        need(dot(t[0], cross(t[1], t[2])) in (1, -1), "a", f"the determinant of {t} is not 1 or -1")
        need(matmul(matmul(t, metric), tuple(zip(*t))) == metric, "a", f"{t} does not preserve the metric")
    members = set(group)
    need(len(members) == len(group), "a", "a matrix occurs twice")
    need(ONE in members and all(matmul(s, t) in members for s in group for t in group), "a", "the matrices do not form a group")
    return group                # a finite set of invertible matrices that is closed under products has the inverses too


def certify(wedges, matrices, metric, top=None):
    """The Certificate that the theorem above applies, or Refused. wedges: 4 corners each, or 3 if `top` is given, and then the wedge is the
    triangle moved along the segment from 0 to top. Corners are fractions or integers. The first corner need not be 0."""
    size = 4 if top is None else 3
    need(wedges and all(len(w) == size for w in wedges), "input", f"each wedge needs {size} corners")
    points = [p for w in wedges for p in w] + ([] if top is None else [top])
    need(all(len(p) == 3 and all(type(x) in (int, Fr) for x in p) for p in points), "input", "a corner that is not three fractions")
    group = group_of(matrices, metric)
    scale = lcm(*(Fr(x).denominator for p in points for x in p))
    bodies = [Body(w, top, scale) for w in wedges]
    for i, body in enumerate(bodies):
        need(body.six > 0, "input", f"wedge {i} has no volume")

    images = [(i, t, body.image(t)) for i, body in enumerate(bodies) for t in group]
    pairs = []
    for j, p in enumerate(bodies):
        box = p.box()
        for i, t, q in images:
            ranges = [range(floor(Fr(lo - high, scale)) + 1, -floor(Fr(low - hi, scale))) for (lo, hi), (low, high) in zip(box, q.box())]
            forms = None
            for n in product(*ranges):
                if (i, t, n) == (j, ONE, (0, 0, 0)):
                    continue
                forms = list(candidates(p, q)) if forms is None else forms
                found = separate(p, q, forms, tuple(scale * x for x in n))
                if found is None:
                    raise Refused("b", f"wedge {j} overlaps the image of wedge {i} under T = {t} moved by {n}", ((j, ONE, (0, 0, 0)), (i, t, n)))
                pairs.append(Pair(j, i, t, n, found[0], Fr(found[1], scale)))

    shares = tuple(Fr(body.six * len(group), 6 * scale**3) for body in bodies)
    need(sum(shares) == 1, "c", f"the images have the volume {sum(shares)} and not 1")
    return Certificate(len(group), len(images), shares, tuple(pairs))


def of_crystal(core, cr):
    """The certificate for a Crystal of core.py, with the matrices of core.group. core.wedge_point and core.shares take the first corner of a
    wedge to be 0 without looking at it, so that is tested here: the wedges certified are then those over which the program integrates."""
    need(all(w[0] == (0, 0, 0) for w in cr.wedges), "input", "the first corner of a wedge is not 0")
    out = certify(cr.wedges, [t.tolist() for t in core.group(cr)], cr.metric, cr.top)
    need(list(out.shares) == core.shares(cr), "input", "the shares are not those of core.py")
    return out


def main():
    import core
    good = True
    for name, cr in core.CRYSTALS.items():
        try:
            x = of_crystal(core, cr)
        except Refused as why:
            good = False
            print(f"{name}: NOT SHOWN {why}")
            continue
        print(f"{name}: {len(cr.wedges)} wedges, {x.order} matrices T, {x.images} images, shares {', '.join(map(str, x.shares))}. "
              f"{len(x.pairs)} pairs of a wedge and a moved image have boxes that meet, each has a separating form. "
              "The images fill the zone once.")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
