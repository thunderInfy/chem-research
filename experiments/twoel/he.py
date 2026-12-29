"""Float estimate for helium: upper bound, variance, Temple and Lehmann-Maehly bounds.

Trial functions exp(-a s) s^i t^(2j) u^k with i + 2j + k <= omega, where s = r1 + r2,
t = r2 - r1, u = r12. Hartree units, nucleus of infinite mass.

H f = N / (u (s^2 - t^2)) with N a polynomial times the exponential, and the volume element is
2 pi^2 u (s^2 - t^2) ds dt du on 0 <= t <= u <= s. So every entry of <f|g>, <f|Hg>, <Hf|Hg> is a
finite sum of the two integrals below: rational numbers, log 2 and pi^2.

This is an estimate, not a certificate: the numbers are computed with many digits, and the radii
that FLINT carries along are ignored.

    uv run python experiments/twoel/he.py
"""

from functools import lru_cache
import time

from flint import arb, arb_mat, ctx

ctx.prec = 400

EXACT = arb("-2.90372437703411959831")  # literature value, for comparison only
RHO_PROVEN = arb(-5) / 2                 # levels -4, -5/2 of H without 1/r12
RHO_BAZLEY = arb("-2.1655")              # Bazley 1960, from the abstract; not re-derived here


def basis(omega):
    return [(i, 2 * j, k) for n in range(omega + 1) for k in range(n + 1)
            for j in range((n - k) // 2 + 1) for i in [n - k - 2 * j]]


def add(p, key, c):
    if c:
        p[key] = p.get(key, 0) + c


def times_volume(p):
    """p * u (s^2 - t^2)"""
    q = {}
    for (i, j, k), c in p.items():
        add(q, (i + 2, j, k + 1), c)
        add(q, (i, j + 2, k + 1), -c)
    return q


def kinetic(i, j, k):
    """N of -1/2 (Lap_1 + Lap_2) on e^{-s} s^i t^j u^k, without the exponential."""
    # derivatives in s of e^{-s} s^i, as {power: coefficient}
    d1 = {i: -1}
    add(d1, i - 1, i)
    d2 = {i: 1}
    add(d2, i - 1, -2 * i)
    add(d2, i - 2, i * (i - 1))
    q = {}

    def full(a, b, c, v):          # term v s^a t^b u^c, times u (s^2 - t^2)
        add(q, (a + 2, b, c + 1), v)
        add(q, (a, b + 2, c + 1), -v)

    for a, v in d2.items():
        full(a, j, k, -v)
    full(i, j - 2, k, -j * (j - 1))
    full(i, j, k - 2, -k * (k + 1))
    for a, v in d1.items():
        add(q, (a + 1, j, k + 1), -4 * v)                 # -4 s f_s / (s^2-t^2)
        add(q, (a + 1, j, k + 1), -2 * k * v)             # -2 s (u^2-t^2) f_su / (u (s^2-t^2))
        add(q, (a + 1, j + 2, k - 1), 2 * k * v)
    add(q, (i, j, k + 1), 4 * j)                          # +4 t f_t / (s^2-t^2)
    add(q, (i + 2, j, k - 1), -2 * j * k)                 # -2 t (s^2-u^2) f_tu / (u (s^2-t^2))
    add(q, (i, j, k + 1), 2 * j * k)
    return {key: c for key, c in q.items() if c}


def potential(i, j, k, z=2):
    """N of -z/r1 - z/r2 + 1/r12."""
    return {(i + 1, j, k + 1): -4 * z, (i + 2, j, k): 1, (i, j + 2, k): -1}


@lru_cache(None)
def radial(n):
    return arb(n).gamma() / arb(2) ** n


@lru_cache(None)
def plain(b, c):
    """int_0^1 dt int_t^1 du t^b u^c, c >= 0"""
    return (arb(1) / (b + 1) - arb(1) / (b + c + 2)) / (c + 1)


@lru_cache(None)
def singular(b, c):
    """int_0^1 dt int_t^1 du t^b u^c / (1 - t^2), c >= -1"""
    if c == -1:                      # sum over n of 1/(b+1+2n)^2; b is even here
        return arb.pi() ** 2 / 8 - sum((arb(1) / m ** 2 for m in range(1, b + 1, 2)), arb(0))
    half = arb(1) / 2
    return half * ((half * (b + c + 2)).digamma() - (half * (b + 1)).digamma()) / (c + 1)


def pair(p, q, sing):
    """int p q e^{-2s}, over the triangle; divided by u (s^2 - t^2) if sing."""
    total = {}
    for (a, b, c), v in p.items():
        for (d, e, f), w in q.items():
            add(total, (a + d, b + e, c + f), v * w)
    out = arb(0)
    for (a, b, c), v in total.items():
        if sing:
            out += v * radial(a + b + c) * singular(b, c - 1)
        else:
            out += v * radial(a + b + c + 3) * plain(b, c)
    return out


class Matrices:
    """Matrices at a = 1; for another a, kinetic scales with a^2 and potential with a."""

    def __init__(self, omega):
        self.basis = basis(omega)
        n = len(self.basis)
        f = [{b: 1} for b in self.basis]
        fv = [times_volume(p) for p in f]
        t = [kinetic(*b) for b in self.basis]
        v = [potential(*b) for b in self.basis]
        self.S = self._fill(n, lambda i, j: pair(f[i], fv[j], False))
        self.T = self._fill(n, lambda i, j: pair(f[i], t[j], False))
        self.V = self._fill(n, lambda i, j: pair(f[i], v[j], False))
        self.TT = self._fill(n, lambda i, j: pair(t[i], t[j], True))
        self.VV = self._fill(n, lambda i, j: pair(v[i], v[j], True))
        self.TV = self._fill(n, lambda i, j: pair(t[i], v[j], True) + pair(v[i], t[j], True))

    def _fill(self, n, entry):
        m = arb_mat(n, n)
        scale = [1 / pair({b: 1}, times_volume({b: 1}), False).sqrt() for b in self.basis]
        for i in range(n):
            for j in range(i + 1):
                m[i, j] = m[j, i] = (entry(i, j) * scale[i] * scale[j]).mid()
        return m

    def at(self, a):
        a = arb(a)
        return self.S, a ** 2 * self.T + a * self.V, a ** 4 * self.TT + a ** 3 * self.TV + a ** 2 * self.VV


def form(m, x):
    return (x.transpose() * m * x)[0, 0].mid()


def mid(x):
    return arb_mat(x.nrows(), 1, [e.mid() for e in x.entries()])


def nearest(A, B, shift, steps=8):
    """Eigenpair of A x = l B x nearest to shift, by inverse iteration."""
    n = A.nrows()
    x = arb_mat(n, 1, [1] * n)
    inv = arb_mat(n, n, [e.mid() for e in (A - shift * B).inv().entries()])
    for _ in range(steps):
        x = mid(inv * (B * x))
        x = mid(x * (1 / max(abs(e) for e in x.entries())))
    return (form(A, x) / form(B, x)).mid(), x


def bounds(S, H, HH, rhos):
    """Upper bound, variance, and for every rho the Temple and Lehmann-Maehly bounds."""
    e, x = nearest(H, S, arb("-2.91"), 60)
    norm = form(S, x)
    var = form(HH, x) / norm - e ** 2
    out = []
    for rho in rhos:
        temple = e - var / (rho - e)
        # l1 >= rho + kappa, kappa the eigenvalue of (H-rho)^2 against (H-rho) next to temple-rho
        kappa, _ = nearest(HH - 2 * rho * H + rho ** 2 * S, H - rho * S, temple - rho, 40)
        out.append((temple, rho + kappa))
    return e, var, out


def condition(S):
    n = S.nrows()
    eye = arb_mat(n, n, [int(i == j) for i in range(n) for j in range(n)])
    low, _ = nearest(S, eye, arb(0), 40)
    x = arb_mat(n, 1, [1] * n)
    for _ in range(100):
        x = mid(S * x)
        x = mid(x * (1 / max(abs(e) for e in x.entries())))
    return form(S, x) / form(eye, x) / low


def best_scale(m, lo=1.6, hi=3.2, steps=14):
    """Exponent with the lowest energy, by golden section."""
    def energy(a):
        S, H, _ = m.at(a)
        return nearest(H, S, arb("-2.91"), 30)[0]
    g = 0.6180339887498949
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    e1, e2 = energy(x1), energy(x2)
    for _ in range(steps):
        if e1 < e2:
            hi, x2, e2 = x2, x1, e1
            x1 = hi - g * (hi - lo)
            e1 = energy(x1)
        else:
            lo, x1, e1 = x1, x2, e2
            x2 = lo + g * (hi - lo)
            e2 = energy(x2)
    return round((lo + hi) / 2, 3)


def main(omegas=(1, 2, 3, 4, 5, 6, 7)):
    print("widths in mHa; T = Temple, L = Lehmann-Maehly; rho = -2.5 (proven) and -2.1655 (Bazley)")
    print("omega   n  a      upper bound        error     variance  T(-2.5)   L(-2.5)   T(-2.17)  L(-2.17)  cond(S)  s")
    for omega in omegas:
        start = time.process_time()
        m = Matrices(omega)
        a = best_scale(m)
        S, H, HH = m.at(a)
        e, var, lows = bounds(S, H, HH, (RHO_PROVEN, RHO_BAZLEY))
        assert all(low < EXACT < e for pair_ in lows for low in pair_)
        widths = [float(1000 * (e - low)) for pair_ in lows for low in pair_]
        print(f"{omega:4d} {len(m.basis):4d}  {a:5.3f}  {float(e):.12f}  {float(e - EXACT):.1e}  {float(var):.2e}  "
              + "  ".join(f"{w:.2e}" for w in widths)
              + f"  {float(condition(S)):.0e}  {time.process_time() - start:.0f}", flush=True)


if __name__ == "__main__":
    main()
