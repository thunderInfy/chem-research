"""Integrals of H2 for a fixed trial vector of James-Coolidge functions, each as ONE enclosed one-dimensional integral.

For u = sum over terms c (m,n,j,k,p) of [xi1^m xi2^n eta1^j eta2^k r12^p + (1 <-> 2)] exp(-a (xi1 + xi2)), with
rational c and a, this computes
    J = N/(4 pi^2 h^6),  E = (u, Hu)/N,  tau = int r12 |(H - E)u|^2 / N,      N = (u, u), h = R/2,
at R = 7/5 bohr. N is the integral of u^2 over d^3r1 d^3r2 in bohr; J is the same in the units below.
Derivation, bounds for the ends and results: notes/h2-integrals.md.

Units: lengths in R/2, rho = 2 r12/R; x = xi, y = eta, D = x^2 - y^2. An integral here means
    I = int dx1 dy1 dx2 dy2 (average over the relative angle) F exp(-B (x1 + x2)) [1 or 1/D1],   B = 2a,
so a six-dimensional integral over space is 4 pi^2 h^6 I (space_factor) with F containing D1 D2; J is the I of u^2.
F is a dict {q: polynomial in x1, y1, x2, y2}, meaning sum over q of polynomial * rho^q, q >= -1.

All algebra is exact (rational numbers); the last step is one call of FLINT's acb.integral plus the proven
bounds for the two ends. Every returned ball is a full enclosure, provided this code is right. What the bounds assume is
checked at run time, and a ball that is not finite or a J that may be zero raises an error.

    uv run python experiments/twoel/h2_neumann.py experiments/twoel/vectors/h2-omega3.json
"""

import json
import sys
import time
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial

import h2
from flint import Ordering, acb, acb_poly, arb, arb_poly, ctx, fmpq, fmpq_mpoly_ctx, fmpq_poly

RING = fmpq_mpoly_ctx.get(("x1", "y1", "x2", "y2"), Ordering.lex)
X1, Y1, X2, Y2 = RING.gens()
ZERO = RING.constant(0)
D1, D2 = X1 ** 2 - Y1 ** 2, X2 ** 2 - Y2 ** 2
S = X1 ** 2 + Y1 ** 2 + X2 ** 2 + Y2 ** 2 - 2 - 2 * X1 * Y1 * X2 * Y2     # rho^2 = S - 2 w1 w2 cos(phi)
V = (X1 ** 2 - 1) * (1 - Y1 ** 2) * (X2 ** 2 - 1) * (1 - Y2 ** 2)         # (w1 w2)^2
R = fmpq(7, 5)
X = fmpq_poly([0, 1])


def space_factor():
    """N/J = 4 pi^2 h^6, h = R/2: 2 pi for the common rotation, 2 pi for the average over the angle, h^3 per electron."""
    return 4 * arb.pi() ** 2 * (arb(R) / 2) ** 6


def finite(ball, name):
    if not ball.is_finite():
        raise ArithmeticError(f"no finite enclosure of {name}")
    return ball


# ---------------------------------------------------------------- polynomials times powers of rho

def times(f, g):
    out = {}
    for p, a in f.items():
        for q, b in g.items():
            out[p + q] = out.get(p + q, ZERO) + a * b
    return out


def plus(*fs):
    out = {}
    for f in fs:
        for q, a in f.items():
            out[q] = out.get(q, ZERO) + a
    return out


def scale(f, c, shift=0):
    return {q + shift: a * c for q, a in f.items()}


def swap(f):
    """Exchange of the electrons."""
    return {q: RING.from_dict({(c, d, a, b): v for (a, b, c, d), v in p.to_dict().items()}) for q, p in f.items()}


# ---------------------------------------------------------------- the trial function and H

def trial(terms, coefficients):
    """U with u = exp(-a (x1 + x2)) U; coefficients refer to powers of r12 in bohr."""
    parts = defaultdict(dict)
    for (m, n, j, k, p), c in zip(terms, coefficients, strict=True):
        part = parts[p]
        part[m, j, n, k] = part.get((m, j, n, k), fmpq(0)) + fmpq(c) * (R / 2) ** p
    f = {p: RING.from_dict(part) for p, part in parts.items()}
    return plus(f, swap(f))


def hamiltonian(U, a):
    """P with Hu = exp(-a (x1 + x2)) (P/D1 + swap(P)/D2), for symmetric U. P may contain rho^-1."""
    h = R / 2
    out = {}
    for p, g in U.items():
        gx = g.derivative("x1") - a * g
        gxx = gx.derivative("x1") - a * gx
        gy = g.derivative("y1")
        lap = (X1 ** 2 - 1) * gxx + 2 * X1 * gx + (1 - Y1 ** 2) * gy.derivative("y1") - 2 * Y1 * gy
        out = plus(out, {p: -lap / (2 * h * h) - 2 * X1 * g / h + D1 * g / (4 * h), p - 1: D1 * g / (2 * h)})
        if p:
            # the gradient of rho^2/2 along x1 and y1, times D1; w1 w2 cos(phi) = (S - rho^2)/2
            cross = X1 * gx - Y1 * gy
            along = (X1 ** 2 - 1) * (X1 - Y1 * X2 * Y2) * gx + (1 - Y1 ** 2) * (Y1 - X1 * X2 * Y2) * gy
            out = plus(out, scale({p - 2: 2 * p * (along - cross * S / 2) + p * (p + 1) * D1 * g, p: p * cross},
                                  -1 / (2 * h * h)))
    return {q: v for q, v in out.items() if v != 0}


# ---------------------------------------------------------------- one electron, one angular number

@lru_cache(None)
def legendre(n):
    if n < 2:
        return X ** n
    return ((2 * n - 1) * X * legendre(n - 1) - (n - 1) * legendre(n - 2)) / n


@lru_cache(None)
def second(n):
    """W with Q_n = P_n L/2 - W, L = log((x+1)/(x-1))."""
    if n < 2:
        return fmpq_poly([n])
    return ((2 * n - 1) * X * second(n - 1) - (n - 1) * second(n - 2)) / n


@lru_cache(None)
def radial(n, m):
    """p, w with p = (x^2-1)^m P_n^(m) and (x^2-1)^m Q_n^(m) = p L/2 - w; (m) is the m-th derivative."""
    P, W = legendre(n), second(n)
    for j in range(m):
        W = (X * X - 1) ** j * P + (X * X - 1) * W.derivative() - 2 * j * X * W
        P = P.derivative()
    return (X * X - 1) ** m * P, W


def kappa(n, m):
    return (-1) ** m * (2 * n + 1) * fmpq(factorial(n - m), factorial(n + m)) ** 2


def moment(p):
    """int_{-1}^1 p"""
    return sum((2 * c / (k + 1) for k, c in enumerate(p.coeffs()) if k % 2 == 0), fmpq(0))


@lru_cache(None)
def quotient_moment(n, m, b):
    """M(x) = int_{-1}^1 (f(x) - f(y))/(x^2 - y^2) dy for the even polynomial f = (1-y^2)^m P_n^(m) y^b."""
    f = ((-1) ** m * radial(n, m)[0] * X ** b).coeffs()
    out = [fmpq(0)] * max(len(f) - 1, 1)
    for k in range(2, len(f), 2):
        for j in range(0, k - 1, 2):
            out[k - 2 - j] += f[k] * fmpq(2, j + 1)
    return fmpq_poly(out)


def primitive(p, B):
    """g with int_x^oo p(t) exp(-B t) dt = exp(-B x) g(x)"""
    c = p.coeffs()
    out = [fmpq(0)] * len(c)
    carry = fmpq(0)
    for i in range(len(c) - 1, -1, -1):       # B g_i = p_i + (i + 1) g_(i+1)
        carry = out[i] = (c[i] + (i + 1) * carry) / B
    return fmpq_poly(out)


@lru_cache(None)
def inner(n, m, c, B):
    """The integrals over x2 of x2^c: g(1), g(-1) and s of the note."""
    p, w = radial(n, m)
    g, h = primitive(X ** c * p, B), primitive(X ** c * w, B)
    at1, at_1 = g(fmpq(1)), g(fmpq(-1))
    rest = primitive((g - at_1) // (X + 1) - (g - at1) // (X - 1), B)
    return at1, at_1, w * g + p * (rest / 2 - h)


# ---------------------------------------------------------------- reduction to one integral over x1

@lru_cache(None)
def angular(k, m):
    """G with rho^(2k) = sum over m of G (w1 w2)^m cos(m phi)."""
    out = ZERO
    for j in range(m, k + 1, 2):
        c = fmpq(comb(k, j) * (-2) ** j * comb(j, (j - m) // 2) * (1 if m == 0 else 2), 2 ** j)
        out += c * S ** (k - j) * V ** ((j - m) // 2)
    return out


def split(F):
    """F as (even part averaged over the angle, {m: H_m}), where F = even + sum_m H_m (w1 w2)^m cos(m phi)/rho."""
    even, odd = ZERO, defaultdict(lambda: ZERO)
    for q, p in F.items():
        if q < -1:
            raise ValueError("1/rho^2 does not reduce")
        if q % 2 == 0:
            even += p * angular(q // 2, 0)
        else:
            k = (q + 1) // 2
            for m in range(k + 1):
                odd[m] += p * angular(k, m)
    return even, {m: p for m, p in odd.items() if p != 0}


def row_poly(q):
    return fmpq_poly([q.get(i, 0) for i in range(max(q) + 1)])


class Reduced:
    """int_0^oo dt exp(-B t)/(1+t) { (L - E)(a2 L + a1) - b1 L - b0 + exp(-B t)(s1 L + s0) + E'(p1 L + p0) },
    L = log(1 + 2/t), E = E1(B t), E' = exp(2B) E1(B (t + 2)), and eight rational polynomials in x = 1 + t.
    It equals exp(2B) I."""

    NAMES = ("a2", "a1", "b1", "b0", "s1", "s0", "p1", "p0")

    def __init__(self, B):
        self.B = fmpq(B)
        self.k = {name: fmpq_poly([0]) for name in self.NAMES}
        self.last = {}               # m -> largest n with a nonzero contribution
        self.monomials = 0           # how many single integrals (monomial, m, n) were added up

    def add(self, F, over_D1=False):
        even, odd = split(F)
        self.add_even(even, over_D1)
        for m, H in odd.items():
            self.add_neumann(m, H, over_D1)
        return self

    def outer(self, n, m, b, over_D1):
        """x times the coefficients of L and of 1 in int dy1 (1-y^2)^m P_n^(m) y^b [1 or 1/D1]."""
        f = (-1) ** m * radial(n, m)[0] * X ** b
        if over_D1:
            return f, -X * quotient_moment(n, m, b)
        return fmpq_poly([0]), X * moment(f)

    def add_even(self, p, over_D1):
        rows = defaultdict(lambda: defaultdict(fmpq))
        for (a, b, c, d), v in p.to_dict().items():
            if (b + d) % 2:
                raise ValueError("the polynomial must be even in (y1, y2)")
            if b % 2 == 0:
                rows[b][a] += v * fmpq(2, d + 1) * primitive(X ** c, self.B)(fmpq(1))
        for b, row in rows.items():
            with_log, without = self.outer(0, 0, b, over_D1)
            self.k["b1"] -= with_log * row_poly(row)
            self.k["b0"] -= without * row_poly(row)

    def add_neumann(self, m, H, over_D1):
        """H (w1 w2)^m cos(m phi)/rho. The sum over n stops at m + (degree of H in y2)."""
        rows = defaultdict(list)
        for (a, b, c, d), v in H.to_dict().items():
            if (b + d) % 2:
                raise ValueError("the polynomial must be even in (y1, y2)")
            rows[c, b].append((a, d, v))
        top = max(d for row in rows.values() for _, d, _ in row)
        for n in range(m, m + top + 1):
            p, w = radial(n, m)
            nu = [moment((-1) ** m * p * X ** d) for d in range(top + 1)]
            both = defaultdict(lambda: [fmpq_poly([0]), fmpq_poly([0])])
            for (c, b), row in rows.items():
                if (n + m + b) % 2:
                    continue
                q = defaultdict(fmpq)
                for a, d, v in row:
                    if nu[d] != 0:
                        q[a] += v * nu[d]
                        self.monomials += 1
                if not q:
                    continue
                self.last[m] = n
                q = row_poly(q)
                with_log, without = self.outer(n, m, b, over_D1)
                both[c][0] += with_log * q
                both[c][1] += without * q
            sums = [[fmpq_poly([0]) for _ in range(3)] for _ in range(2)]
            for c, pair in both.items():
                for total, A in zip(sums, pair):
                    for i, factor in enumerate(inner(n, m, c, self.B)):
                        total[i] += factor * A
            kap = kappa(n, m)
            for i, (one, minus, s) in zip("10", sums):
                self.k["a2" if i == "1" else "a1"] += kap / 2 * p * one
                self.k["b" + i] += kap * w * one
                self.k["p" + i] += kap / 2 * p * minus
                self.k["s" + i] += kap * s

    # ------------------------------------------------------------ enclosure

    def size(self):
        """Sum over the eight polynomials of |coefficients|, as a polynomial in t."""
        shifted = [self.k[name](X + 1).coeffs() for name in self.NAMES]
        n = max(map(len, shifted))
        return arb_poly([sum((abs(arb(s[i])) for s in shifted if i < len(s)), arb(0)) for i in range(n)] or [0])

    def lower_end(self, delta, size):
        """Bound for the absolute value of the part from 0 to delta, delta at most 1/B, B at least 2/3 (note, section 4)."""
        if not (delta > 0 and delta <= 1 and delta * arb(self.B) <= 1 and self.B >= fmpq(2, 3)):
            raise ValueError("the bound near xi1 = 1 needs 0 < delta <= min(1, 1/B) and B >= 2/3")
        ell = (3 / delta).log()
        return size(delta) * delta * ((ell + 1) ** 2 + 1)

    def upper_end(self, T, size):
        """Bound for the absolute value of the part from T on, T at least 2 and 1/B (note, section 4)."""
        if not (self.B > 0 and T >= 2 and T * arb(self.B) >= 1):
            raise ValueError("the bound for large xi1 needs B > 0 and T >= max(2, 1/B)")
        carry, value = arb(0), arb(0)
        c, B = size.coeffs(), arb(self.B)
        for i in range(len(c) - 1, -1, -1):
            carry = (c[i] + (i + 1) * carry) / B
            value = value * T + carry
        return value * (-B * T).exp()

    def integrand(self):
        """The function of y to integrate, with x1 = 1 + exp(-y)."""
        polys = [acb_poly(self.k[name](X + 1)) for name in self.NAMES]
        B, e2B = arb(self.B), (2 * arb(self.B)).exp()

        def f(y, analytic):
            self.calls += 1
            t = (-y).exp()
            if analytic and not t.real > 0:
                return acb("nan")
            a2, a1, b1, b0, s1, s0, p1, p0 = (p(t) for p in polys)
            L = (2 + t).log() + y
            decay = (-B * t).exp()
            near, far = acb.expint(B * t, 1), e2B * acb.expint(B * (2 + t), 1)
            total = (L - near) * (a2 * L + a1) - b1 * L - b0 + decay * (s1 * L + s0) + far * (p1 * L + p0)
            return total * decay * t / (1 + t)

        return f

    def enclose(self, bits=110):
        """The integral as a ball with both ends included; absolute tolerance about 2^-bits. Sets self.info."""
        start = time.process_time()
        before = ctx.prec
        try:
            ctx.prec = 200
            size, B = self.size(), arb(self.B)
            # bits that can cancel: the largest value of the sum of absolute terms (sets the precision, not the proof)
            loss = max(float((abs(size(arb(t))) * (-B * t).exp() + 1).log() / arb(2).log())
                       for t in [2.0 ** (i / 4) for i in range(-20, 45)])
            ctx.prec = int(loss) + bits + 80
            size = self.size()
            goal = arb(2) ** -bits
            low, high = 40, fmpq(4)
            while not self.lower_end(arb(-low).exp(), size) < goal:
                low += 8
            while not self.upper_end(arb(high).exp(), size) < goal:
                high += fmpq(1, 4)
            ends = self.lower_end(arb(-low).exp(), size), self.upper_end(arb(high).exp(), size)
            self.calls = 0
            middle = acb.integral(self.integrand(), -arb(high), arb(low), rel_tol=goal, abs_tol=goal,
                                  eval_limit=10 ** 6).real
            out = finite(middle + sum(arb(0, e.upper()) for e in ends), "the integral")
            self.info = dict(prec=ctx.prec, loss=round(loss), low=low, high=float(high), lower_end=float(ends[0]),
                             upper_end=float(ends[1]), middle_radius=float(middle.rad()), calls=self.calls,
                             degree=max(p.degree() for p in self.k.values()), cpu=time.process_time() - start)
            return out
        finally:
            ctx.prec = before


def undo(value, B):
    """I from exp(2B) I."""
    before = ctx.prec
    ctx.prec = 300
    try:
        return value * (-2 * arb(fmpq(B))).exp()
    finally:
        ctx.prec = before


def integral(F, B, over_D1=False, bits=110):
    """I for F = {q: polynomial}."""
    return undo(Reduced(B).add(F, over_D1).enclose(bits), B)


def neumann_part(m, H, B, over_D1=False, bits=110):
    """The same for the integrand H (w1 w2)^m cos(m phi)/rho."""
    out = Reduced(B)
    out.add_neumann(m, H, over_D1)
    return undo(out.enclose(bits), B)


# ---------------------------------------------------------------- J, E, tau

def residual_parts(P):
    """rho |P/D1 + P'/D2|^2 D1 D2, P' = swap(P), as a list of (F, over_D1)."""
    # by symmetry 2 rho P^2 D2/D1 + 2 rho P P'
    return [(scale(times(P, P), 2 * D2, 1), True), (scale(times(P, swap(P)), 2, 1), False)]


def quantities(terms, coefficients, a, log=print, bits=110):
    """J = N/space_factor(), (u, Hu)/N, tau as balls. Five integrals: of 1 and H, and of rho times 1, H, H^2."""
    a = fmpq(a)
    clock = [time.process_time()]

    def lap(text):
        clock.append(time.process_time())
        log(f"  {text}: {clock[-1] - clock[-2]:.1f} s")
        return clock[-1] - clock[-2]

    U = trial(terms, coefficients)
    P = hamiltonian(U, a)
    UU, UP = times(U, U), times(U, P)
    UPD = scale(UP, 2 * D2)
    jobs = {"1": [(scale(UU, D1 * D2), False)], "H": [(UPD, False)],
            "r": [(scale(UU, D1 * D2, 1), False)], "rH": [(scale(UPD, 1, 1), False)],
            "rHH": residual_parts(P)}
    lap("products")
    value, info = {}, {}
    for name, parts in jobs.items():
        red = Reduced(2 * a)
        for F, over in parts:
            red.add(F, over)
        algebra = lap(f"{name}: reduction")
        value[name] = red.enclose(bits)
        lap(f"{name}: integral")
        info[name] = red.info | {"algebra": round(algebra, 2), "last": red.last, "monomials": red.monomials}
        log(f"    {info[name]}")
    before = ctx.prec
    ctx.prec = 300
    J = value["1"]                     # all five carry the factor exp(4a), which cancels in E and tau
    if not J > 0:
        raise ArithmeticError("the enclosure of J is not certainly positive")
    E = value["H"] / J
    tau = arb(R) / 2 * (value["rHH"] - 2 * E * value["rH"] + E * E * value["r"]) / J
    ctx.prec = before
    return dict(J=finite(undo(J, 2 * a), "J"), E=finite(E, "E"), tau=finite(tau, "tau"), info=info,
                cpu=clock[-1] - clock[0])


def refuse(token):
    raise ValueError(f"{token}: write decimals as strings, a bare JSON number would pass through binary floating point")


def exact(x):
    """A rational number from a string (decimal or p/q) or an integer."""
    if type(x) not in (str, int):
        raise ValueError(f"{x!r} is neither a string nor an integer")
    return fmpq(*Fraction(x).as_integer_ratio())


def load(path):
    with open(path) as f:
        data = json.load(f, parse_float=refuse, parse_constant=refuse)
    return [tuple(t) for t in data["terms"]], [exact(x) for x in data["coefficients"]], exact(data["a"])


def main(paths):
    for path in paths:
        terms, c, a = load(path)
        print(f"{path}: {len(terms)} functions, a = {a}", flush=True)
        out = quantities(terms, c, a, log=lambda s: print(s, flush=True))
        for name in ("J", "E", "tau"):
            print(f"  {name:3s} = {out[name].str(25)}   radius {float(out[name].rad()):.1e}")
        width = 1000 * (float(out["E"]) - h2.weighted_bound(float(out["E"]), float(out["tau"])))
        print(f"  width with the float constants of h2.py: {width:.4f} mHa")
        print(f"  CPU {out['cpu']:.1f} s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
