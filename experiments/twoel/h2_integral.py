"""The hardest kind of integral for H2, done as an interval version would do it, with its CPU time.

    I = int xi1^a eta1^b xi2^c eta2^d exp(-B (xi1 + xi2)) / (r12 (xi1^2 - eta1^2))
        over xi >= 1, |eta| <= 1 (both electrons) and the relative angle.

Neumann's series for 1/r12 stops at l = d, because eta2^d has no component beyond that. What is left
is one integral over xi1 of logarithms, exponentials and E1, which FLINT encloses (acb.integral).
The two cut-off ends are not bounded here, so the printed ball is not yet a full enclosure.

    uv run python experiments/twoel/h2_integral.py
"""

import time

from flint import acb, acb_poly, arb, ctx, fmpq, fmpq_poly

import h2

ctx.prec = 200
X = fmpq_poly([0, 1])


def legendre(n):
    p, q = fmpq_poly([1]), X
    for k in range(1, n + 1):
        p, q = q, ((2 * k + 1) * X * q - k * p) / (k + 1)
    return p


def second_kind(n):
    """W with Q_n = P_n L / 2 - W, L = log((x+1)/(x-1))."""
    p, q = fmpq_poly([0]), fmpq_poly([1])
    if n == 0:
        return p
    for k in range(1, n):
        p, q = q, ((2 * k + 1) * X * q - k * p) / (k + 1)
    return q


def moment(p):
    """int_{-1}^1 p"""
    return sum((2 * c / (k + 1) for k, c in enumerate(p.coeffs()) if k % 2 == 0), fmpq(0))


def quotient_moment(p):
    """M(x) = int_{-1}^1 (p(x) - p(y)) / (x^2 - y^2) dy for even p."""
    out = fmpq_poly([0])
    for n, c in enumerate(p.coeffs()):
        for j in range(0, n - 1, 2):
            out += c * fmpq(2, j + 1) * X ** (n - 2 - j)
    return out


def primitive(p, B):
    """g with d/dx (-exp(-Bx) g) = p exp(-Bx)"""
    g, term = fmpq_poly([0]), p / B
    while term != 0:
        g, term = g + term, term.derivative() / B
    return g


def singular_integral(a, b, c, d, B, R=fmpq(7, 5), ends=(-4, 150)):
    """I, by the substitution xi1 = 1 + exp(-y), y between the two ends."""
    B = fmpq(B)
    Bb = arb(B)
    parts = []
    for l in range(d + 1):
        P, W = legendre(l), second_kind(l)
        weight, N = moment(X ** d * P), X ** b * P
        if weight == 0 or (b + l) % 2:
            continue
        inner = X ** c * P
        g, h = primitive(inner, B), primitive(X ** c * W, B)
        plus, minus = divmod(g, X + 1), divmod(g, X - 1)
        rest = primitive(plus[0] - minus[0], B)
        polys = [acb_poly(p(X + 1)) for p in (P, W, N, quotient_moment(N), g, h, rest)]
        parts.append(((2 * l + 1) * weight, *polys, arb(g(fmpq(-1))), arb(g(fmpq(1)))))

    def integrand(y, analytic):
        x = (-y).exp()
        if analytic and not x.real > 0:
            return acb("nan")
        xi = 1 + x
        L = (2 + x).log() + y
        decay = (-Bb * xi).exp()
        e_plus = (-Bb).exp() ** -1 * acb.expint(Bb * (2 + x), 1)
        e_minus = (-Bb).exp() * acb.expint(Bb * x, 1)
        total = acb(0)
        for w, P, W, N, M, g, h, rest, gp, gm in parts:
            Px = P(x)
            Q = Px * L / 2 - W(x)
            eta1 = N(x) * L / xi - M(x)
            below = (-Bb).exp() * gm - decay * g(x)
            with_log = decay * g(x) * L + decay * rest(x) + gp * e_plus - gm * e_minus
            above = with_log / 2 - decay * h(x)
            total += arb(w) * eta1 * (Q * below + Px * above)
        return total * xi ** a * decay * x

    out = acb.integral(integrand, ends[0], ends[1], rel_tol=arb(2) ** -80, abs_tol=arb(2) ** -110).real
    return out * 2 / arb(R) * 2 * arb.pi()


def sampled(a, b, c, d, B, log2n=17, seed=5):
    """The same number from the sampling of h2.py, as an independent check."""
    np = h2.np
    r1, r2, w = h2.sample(log2n, seed)
    coords = []
    for r in (r1, r2):
        ra, rb = (np.linalg.norm(r - A, axis=1) for A in h2.NUCLEI)
        coords.append(((ra + rb) / h2.R, (ra - rb) / h2.R, 4 * ra * rb / h2.R ** 2))
    (x1, e1, D1), (x2, e2, D2) = coords
    f = x1 ** a * e1 ** b * x2 ** c * e2 ** d * np.exp(-float(B) * (x1 + x2)) / np.linalg.norm(r1 - r2, axis=1)
    return (w * f / (D1 ** 2 * D2)).sum() / ((h2.R / 2) ** 6 * 2 * np.pi)


def main():
    print(" a  b  c  d   value                      radius    by sampling   CPU s")
    for a, b, c, d in ((0, 0, 0, 0), (2, 2, 1, 2), (3, 3, 2, 3), (4, 6, 5, 4), (12, 12, 12, 12)):
        value, used = timed(a, b, c, d)
        print(f"{a:2d} {b:2d} {c:2d} {d:2d}   {float(value.mid()):.16e}  {float(value.rad()):.1e}   "
              f"{sampled(a, b, c, d, 2):.6e}  {used:.3f}", flush=True)
    # Terms with the same power c of xi2 and the same angular number m share one integral over xi1,
    # because their polynomials can be added first. Total degree <= 4 omega + 14, m <= omega + 1.
    # The time is measured at three values of c and interpolated (Simpson).
    print("\nomega  degree  integrals  CPU s at c = 0, half, all   CPU hours")
    for omega in (4,):
        top = 4 * omega + 14
        half = top // 2
        t = [timed(d % 2, d % 2, top - d, d)[1] for d in (top, half, 0)]
        count = (top + 1) * (omega + 2)
        mean = (t[0] + 4 * t[1] + t[2]) / 6
        print(f"{omega:4d}  {top:6d}  {count:9d}  {t[0]:8.1f} {t[1]:8.1f} {t[2]:8.1f}  {count * mean / 3600:12.2f}")


def timed(a, b, c, d):
    # Q_d is a difference of two numbers near x^d that leaves x^(-d-1), which costs 14 d bits at x = 55; the rest is reserve
    ctx.prec = 200 + 24 * d
    start = time.process_time()
    return singular_integral(a, b, c, d, 2), time.process_time() - start


if __name__ == "__main__":
    main()
