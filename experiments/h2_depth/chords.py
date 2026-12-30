"""Lower bound for the minimum of E0(R) between two distances, from the concavity of R^2 E0(R), in fractions.

If L1 <= E0(R1) and L2 <= E0(R2), then E0(R) >= A x^2 + B x with x = 1/R on [R1, R2], where A + B R is the line through
(R1, R1^2 L1) and (R2, R2^2 L2). Proof: notes/h2-well-depth.md, P1 and P2.
"""
from fractions import Fraction


def line(p, q):
    """A and B for two points (R, L)."""
    (r1, l1), (r2, l2) = [(Fraction(r), Fraction(l)) for r, l in (p, q)]
    if not 0 < r1 < r2:
        raise ValueError("need 0 < R1 < R2")
    f1, f2 = r1 * r1 * l1, r2 * r2 * l2
    b = (f2 - f1) / (r2 - r1)
    return f1 - b * r1, b


def minimum(p, q):
    """The exact minimum of the chord bound over [R1, R2]."""
    a, b = line(p, q)
    ends = min(Fraction(p[1]), Fraction(q[1]))
    if a > 0 and 1 / Fraction(q[0]) < -b / (2 * a) < 1 / Fraction(p[0]):
        return min(ends, -b * b / (4 * a))
    return ends


def lowest(points):
    """The smallest chord minimum over neighbours, and where it is."""
    points = sorted(points)
    return min((minimum(p, q), p[0], q[0]) for p, q in zip(points, points[1:]))
