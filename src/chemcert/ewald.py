"""The two constants that our certified crystal energies leave out, as balls that contain the exact values, in Hartree per cell.

  ewald_energy   the energy of point charges Z in a uniform neutralising background,
  psp_g0_energy  the finite rest of a local GTH potential at G -> 0.

The proofs of both tail bounds and of the second formula are in notes/energy-claims.md, sections 2 and 3. The Ewald formula itself is
taken as known. Lengths are in bohr. Floats choose where the sums are cut, and the bounds hold for any cut. Whether a lattice point is
inside a cut is decided with exact rationals: a lattice is given by its metric (the products of its basis vectors), which is rational for
our crystals although the basis vectors are not. Trusted: python-flint, and this file.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt, lcm
from numbers import Rational

from flint import arb, ctx, fmpq

PRECISION = 192


def exact(x):
    """A float is refused: 54.76 as a float is another number than 54.76."""
    if not isinstance(x, (Rational, str)):
        raise ValueError(f"a crystal needs exact numbers, not {x!r}")
    return Fraction(x)


@dataclass(frozen=True)
class Crystal:
    """Its numbers are kept as fractions. Two atoms on one site, up to a lattice vector, are refused."""
    kind: str
    metric: tuple  # a_i . a_j in bohr^2
    positions: tuple  # of the atoms, in units of the a_i

    def __post_init__(self):
        for name in ("metric", "positions"):
            object.__setattr__(self, name, tuple(tuple(map(exact, row)) for row in getattr(self, name)))
        if len({tuple(x % 1 for x in position) for position in self.positions}) < len(self.positions):
            raise ValueError("two atoms are on the same site")


def fcc(a_squared):
    a2 = exact(a_squared)
    metric = tuple(tuple(a2 * (2 if i == j else 1) / 4 for j in range(3)) for i in range(3))
    return Crystal("fcc", metric, ((Fraction(0),) * 3,))


def hcp(a_squared, c2_over_a2):
    a2 = exact(a_squared)
    metric = ((a2, -a2 / 2, Fraction(0)), (-a2 / 2, a2, Fraction(0)), (Fraction(0), Fraction(0), a2 * exact(c2_over_a2)))
    site = (Fraction(1, 3), Fraction(2, 3), Fraction(1, 4))
    return Crystal("hcp", metric, (site, tuple(-x for x in site)))


def ball(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def ends(x):
    """The two ends of a ball as fractions, rounded outward."""
    if not x.is_finite():
        raise ValueError(f"no finite bound: {x}")
    lower, upper = (end.man_exp() for end in (x.lower(), x.upper()))
    return tuple(Fraction(int(mantissa)) * Fraction(2)**int(exponent) for mantissa, exponent in (lower, upper))


def determinant(m):
    return sum(m[0][i] * (m[1][(i + 1) % 3] * m[2][(i + 2) % 3] - m[1][(i + 2) % 3] * m[2][(i + 1) % 3]) for i in range(3))


def inverse(m):
    """Of a symmetric matrix."""
    det = Fraction(determinant(m))

    def cofactor(i, j):
        (p, q), (r, s) = ((i + 1) % 3, (i + 2) % 3), ((j + 1) % 3, (j + 2) % 3)
        return m[p][r] * m[q][s] - m[p][s] * m[q][r]
    return tuple(tuple(cofactor(i, j) / det for j in range(3)) for i in range(3))


def square(metric, x):
    return sum(metric[i][j] * x[i] * x[j] for i in range(3) for j in range(3))


def volume(crystal):
    return ball(determinant(crystal.metric)).sqrt()


def cell_radius(metric):
    """The largest distance from the centre of the cell spanned by the basis to a point of it: half of its longest diagonal."""
    return ball(Fraction(max(square(metric, s) for s in product((1, -1), repeat=3)), 4)).sqrt()


def points(metric, shift, cut):
    """All (m, |m + shift|^2) with m in Z^3 and |m + shift| <= cut. The i-th coordinate of a vector x is at most |x| sqrt(dual[i][i])."""
    dual, ranges = inverse(metric), []
    for i in range(3):
        reach = isqrt(floor(cut**2 * dual[i][i])) + 1
        ranges.append(range(ceil(-reach - shift[i]), floor(reach - shift[i]) + 1))
    fine = lcm(*(Fraction(x).denominator for x in shift))  # integers from here on: (fine (m + shift)) and scale metric
    scale = lcm(*(Fraction(x).denominator for row in metric for x in row))
    whole, start, unit = [[int(scale * x) for x in row] for row in metric], [int(fine * x) for x in shift], scale * fine**2
    limit = floor(cut**2 * unit)
    for m in product(*ranges):
        q = square(whole, tuple(fine * x + d for x, d in zip(m, start)))
        if q <= limit:
            yield m, Fraction(q, unit)


def past(cut, rho):
    """s = cut - 2 rho, where the integrals of the tail bounds begin, and their factor (1 + rho/s)^2."""
    s = cut - 2 * rho
    if not s > 0:
        raise ValueError("the sum is cut too early for the bound of its tail")
    return s, (1 + rho / s)**2


def real_tail(metric, eta, cut):
    """At least the sum of erfc(eta |x|)/|x| over the points x with |x| > cut of any one translate of the lattice."""
    s, factor = past(ball(cut), cell_radius(metric))
    return 2 * arb.pi() / (ball(determinant(metric)).sqrt() * eta**2) * factor * (-(eta * s)**2).exp()


def reciprocal_tail(metric, eta, cut):
    """At least the sum of exp(-G^2/(4 eta^2))/G^2 over the reciprocal vectors with |G| > 2 pi cut."""
    s, factor = past(2 * arb.pi() * ball(cut), 2 * arb.pi() * cell_radius(inverse(metric)))
    cell = (2 * arb.pi())**3 / ball(determinant(metric)).sqrt()
    return 4 * arb.pi() / cell * factor * 2 * eta**2 / s * (-(s / (2 * eta))**2).exp()


def widened(total, tail):
    """A ball around [total, total + tail]."""
    return total.union(total + tail)


def real_sum(crystal, eta, cut):
    """The sum of erfc(eta r)/r over all pairs of atoms (i, j) and all lattice vectors, without r = 0, that is i = j and R = 0."""
    shells = Counter()
    for p, q in product(crystal.positions, repeat=2):
        shift = tuple(x - y for x, y in zip(p, q))
        shells.update(r2 for _, r2 in points(crystal.metric, shift, cut))
    del shells[0]
    total = arb(0)
    for r2, count in shells.items():
        r = ball(r2).sqrt()
        total += count * (eta * r).erfc() / r
    return widened(total, len(crystal.positions)**2 * real_tail(crystal.metric, eta, cut))


def structure(crystal, m):
    """|sum_i exp(i G tau_i)|^2 at G = 2 pi m."""
    phases = [sum(x * t for x, t in zip(m, position)) for position in crystal.positions]
    return sum((arb.cos_pi_fmpq(fmpq(2 * (p - q).numerator, (p - q).denominator)) for p, q in product(phases, repeat=2)), arb(0))


def reciprocal_sum(crystal, eta, cut):
    """The sum of |sum_i exp(i G tau_i)|^2 exp(-G^2/(4 eta^2))/G^2 over G != 0."""
    dual, total = inverse(crystal.metric), arb(0)
    for m, q in points(dual, (0, 0, 0), cut):
        if q:
            g2 = 4 * arb.pi()**2 * ball(q)
            total += structure(crystal, m) * (-g2 / (4 * eta**2)).exp() / g2
    return widened(total, len(crystal.positions)**2 * reciprocal_tail(crystal.metric, eta, cut))


def cuts(crystal, eta, reach):
    """Where to cut both sums so that their tails are about exp(-reach^2). Floats will do: the bounds hold for any cut."""
    real = 2 * float(cell_radius(crystal.metric)) + reach / float(eta)
    reciprocal = 2 * float(cell_radius(inverse(crystal.metric))) + reach * float(eta) / 3.14
    return Fraction(real), Fraction(reciprocal)


def ewald_energy(crystal, charge, eta="0.4", reach=7):
    """Ha per cell. The value does not depend on eta > 0; a small reach cuts the sums early and gives a wide ball."""
    eta, charge = Fraction(eta), Fraction(charge)
    if eta <= 0:
        raise ValueError("eta must be positive")
    with ctx.workprec(PRECISION):
        real_cut, reciprocal_cut = cuts(crystal, eta, reach)
        n, z, eta, omega = len(crystal.positions), ball(charge), ball(eta), volume(crystal)
        return (z**2 / 2 * real_sum(crystal, eta, real_cut)
                + 2 * arb.pi() / omega * z**2 * reciprocal_sum(crystal, eta, reciprocal_cut)
                - eta / arb.pi().sqrt() * n * z**2
                - arb.pi() * (n * z)**2 / (2 * omega * eta**2))


def psp_g0_energy(crystal, z, r_loc, c1, c2):
    """Ha per cell, for a neutral cell: (electrons per cell) (atoms per cell) alpha/volume, alpha = integral of V(r) + z/r."""
    with ctx.workprec(PRECISION):
        n, z, r, c1, c2 = len(crystal.positions), *map(ball, (z, r_loc, c1, c2))
        alpha = 2 * arb.pi() * z * r**2 + (2 * arb.pi()).sqrt()**3 * r**3 * (c1 + 3 * c2)
        return n * z * n * alpha / volume(crystal)
