"""Fourier coefficients for the two primitive cells in model-definition.md.

The table request does not define h. I take h_G to mean the multiplier
8*pi/(Omega*|G|^2) in D. All bounds on vectors are in |G|^2/pi^2,
including both arguments to partial and tail. vectors includes zero if
eligible. Sums omit zero (the dropped coefficient), and use inner < norm2
<= outer for the finite part. tail returns a point rounded up, not an
enclosure of the unknown sum from both sides.

Python-flint was not importable in the working environment. The program
uses arb at 192 bits if available (that path was not run here). Otherwise
it uses the tested 192-bit integer intervals below. Indexing, phases modulo a
turn and comparisons to cutoffs are exact. Rounding is enclosed throughout
the coefficients, finite sums and remainder estimate. Decimal strings,
integers and Fractions are suitable inputs. Use a rational approximation
for an irrational cutoff such as 56^2/pi^2.

The reciprocal forms, search box and infinite bound are justified below
and in the function comments. The arithmetic checks, volume, symmetry,
cutoff comparisons and independent real-space comparison are finite tests.
The real-space comparison at an ion uses a split into two Gaussian widths
to handle the Coulomb term and removes the mean explicitly. Its truncation
errors are not certified. It is not used in the bound.
"""

from fractions import Fraction as F
from math import isqrt
from operator import index

PREC = 192


def _frac(x):
    if isinstance(x, float):
        raise TypeError("use an exact cutoff or constant")
    return F(x)


try:
    from flint import arb, ctx
except ImportError:
    ctx = None

    def _shift(x, k):
        return x << k if k >= 0 else x >> -k

    def _ball(lo, hi, e):
        # [lo, hi] * 2^e. Right shift floors even for negative integers.
        k = PREC - max(lo.bit_length(), hi.bit_length())
        b = object.__new__(arb)
        b.lo = _shift(lo, k)
        b.hi = -_shift(-hi, k)
        b.e = e - k
        return b

    def _align(a, b):
        # Limit shifts when one addend is extremely small.
        e = max(min(a.e, b.e), max(a.e, b.e) - PREC - 8)
        if a.is_zero():
            e = b.e
        if b.is_zero():
            e = a.e
        return (_shift(a.lo, a.e-e), -_shift(-a.hi, a.e-e),
                _shift(b.lo, b.e-e), -_shift(-b.hi, b.e-e), e)

    def _exp(n, e):
        if not n:
            return arb(1)
        # x = |n| 2^(e-k) <= 1/8. Use k guard bits for k squarings.
        k = max(0, n.bit_length() + e + 3)
        p = PREC + k + 16
        u = 1 << p
        x = _shift(abs(n), p + e - k)
        y = -_shift(-abs(n), p + e - k)
        a = b = lo = hi = u
        j = 0
        while b > 1:
            j += 1
            a = a*x // (u*j)
            b = -(-b*y // (u*j))
            lo += a
            hi += b
        # Subsequent term ratios <= 1/8, so the rest is below one unit.
        hi += 1
        if n < 0:
            lo, hi = u*u // hi, -(-u*u // lo)
        e = -p
        for _ in range(k):
            lo, hi = lo*lo, hi*hi
            s = hi.bit_length() - p
            lo, hi, e = lo >> s, -(-hi >> s), 2*e + s
        return _ball(lo, hi, e)

    def _atan_inv(m):
        u = 1 << (PREC + 16)
        d, j, sign = m, 1, 1
        lo = hi = 0
        while d*j <= u:
            lo += sign*u // (d*j)
            hi -= -sign*u // (d*j)
            d, j, sign = d*m*m, j+2, -sign
        # Alternating error at most the first omitted term.
        return _ball(lo-1, hi+1, -PREC-16)

    def _decimal(n, e, digits, up):
        if not n:
            return "0"
        if abs(e) > 12000:
            return f"{n}*2^({e})"
        a, b = n << max(e, 0), 1 << max(-e, 0)
        k = len(str(abs(a))) - len(str(b))
        if abs(a)*10**max(-k, 0) < b*10**max(k, 0):
            k -= 1
        s = digits-1-k
        a, b = a*10**max(s, 0), b*10**max(-s, 0)
        z = -(-a // b) if up else a // b
        t = str(abs(z))
        return ("-" if z < 0 else "") + t[0] + "." + t[1:] + "e" + str(len(t)-1-s)

    class arb:
        """Closed dyadic interval with a shared binary exponent."""
        __slots__ = ("lo", "hi", "e")

        def __new__(cls, x=0):
            if isinstance(x, cls):
                return x
            if isinstance(x, int):
                return _ball(x, x, 0)
            f = _frac(x)
            a, b = f.numerator, f.denominator
            k = max(0, PREC + b.bit_length() - a.bit_length())
            return _ball((a << k)//b, -((-a << k)//b), -k)

        @staticmethod
        def pi():
            # tan(4 atan(1/5)) = 120/119, subtracting atan(1/239)
            # gives an angle in (0, pi/2) with tangent 1.
            return 16*_atan_inv(5) - 4*_atan_inv(239)

        def lower(self):
            return _ball(self.lo, self.lo, self.e)

        def upper(self):
            return _ball(self.hi, self.hi, self.e)

        def mid(self):
            n = self.lo + self.hi
            return _ball(n, n, self.e-1)

        def rad(self):
            n = self.hi - self.lo
            return _ball(n, n, self.e-1).upper()

        def is_zero(self):
            return self.lo == self.hi == 0

        def is_exact(self):
            return self.lo == self.hi

        def overlaps(self, other):
            a, b, c, d, _ = _align(self, arb(other))
            return a <= d and c <= b

        def contains(self, other):
            a, b, c, d, _ = _align(self, arb(other))
            return a <= c and d <= b

        def __lt__(self, other):
            a, b, c, d, _ = _align(self, arb(other))
            return b < c

        def __le__(self, other):
            a, b, c, d, _ = _align(self, arb(other))
            return b <= c

        def __gt__(self, other):
            return arb(other) < self

        def __ge__(self, other):
            return arb(other) <= self

        def __eq__(self, other):
            return self.is_exact() and arb(other).is_exact() and self.overlaps(other)

        def __neg__(self):
            return _ball(-self.hi, -self.lo, self.e)

        def __abs__(self):
            if self.lo >= 0:
                return self
            if self.hi <= 0:
                return -self
            return _ball(0, max(-self.lo, self.hi), self.e)

        def __add__(self, other):
            a, b, c, d, e = _align(self, arb(other))
            return _ball(a+c, b+d, e)

        __radd__ = __add__

        def __sub__(self, other):
            return self + (-arb(other))

        def __rsub__(self, other):
            return arb(other) + (-self)

        def __mul__(self, other):
            b = arb(other)
            v = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
            return _ball(min(v), max(v), self.e+b.e)

        __rmul__ = __mul__

        def __truediv__(self, other):
            b = arb(other)
            if b.lo <= 0 <= b.hi:
                raise ZeroDivisionError("interval contains zero")
            u = 1 << (2*PREC)
            return self * _ball(u//b.hi, -(-u//b.lo), -2*PREC-b.e)

        def __rtruediv__(self, other):
            return arb(other) / self

        def __pow__(self, n):
            n = index(n)
            if n < 0:
                return 1 / self**(-n)
            a, b = arb(1), self
            while n:
                if n & 1:
                    a *= b
                n >>= 1
                if n:
                    b *= b
            return a

        def sqrt(self):
            if self.lo < 0:
                raise ValueError("negative square root")
            k = PREC + ((self.e-PREC) % 2)
            a, b = self.lo << k, self.hi << k
            return _ball(isqrt(a), isqrt(b-1)+1 if b else 0, (self.e-k)//2)

        def exp(self):
            a = _exp(self.lo, self.e)
            if self.is_exact():
                return a
            b = _exp(self.hi, self.e)
            lo, _, _, hi, e = _align(a, b)
            return _ball(lo, hi, e)

        def str(self, n=30):
            a = _decimal(self.lo, self.e, n, False)
            b = _decimal(self.hi, self.e, n, True)
            return a if a == b else "[" + a + ", " + b + "]"

        __repr__ = str

else:
    ctx.prec = PREC


def _real(q):
    f = _frac(q)
    return arb(f.numerator) / f.denominator


pi = arb.pi()
r = _real("0.2")
Z = 2
c1, c2 = _real("-9.11202340"), _real("1.69836797")
a2 = F("27.38")
height2 = 8*a2/3
vol = {"fcc": F("101.306"), "hcp": F("202.612")}
atoms = {"fcc": 1, "hcp": 2}
unit = {"fcc": 2/a2, "hcp": 1/(6*a2)}
scale = {k: _real(2/v) for k, v in vol.items()}
step = {k: pi*pi*_real(u) for k, u in unit.items()}

# The positive radial bracket is A/t^2 + B + D*t^2, t = |G|.
A = 4*pi*Z
gauss = (2*pi).sqrt()**3 * r**3
B = gauss*(-c1-3*c2)
D = gauss*c2*r*r
root3 = arb(3).sqrt()


def _kind(kind):
    if kind not in unit:
        raise ValueError("expected fcc or hcp")
    return kind


def _form(kind, x, y, z):
    # fcc: G/pi = (sum(g)*(1,1,1) - 2*g)/3.7.
    # hcp: invert the plane Gram matrix a^2 [[1,-1/2],[-1/2,1]]
    # and use 4*z^2/c^2 in the perpendicular direction.
    if kind == "fcc":
        return 4*(x*x+y*y+z*z) - (x+y+z)**2
    return 32*(x*x+x*y+y*y) + 9*z*z


def norm2(kind, g):
    """Exact |G|^2/pi^2."""
    x, y, z = map(index, g)
    return unit[_kind(kind)] * _form(kind, x, y, z)


def _phase(kind, x, y, z):
    if kind == "fcc":
        return 1
    # The two positions give opposite phases in turns, +/- m/12.
    # Encode +/- sqrt(3) by +/- 3 in the table for 2 cos(m*pi/6).
    m = (4*x + 8*y + 3*z) % 12
    return (2, 3, 1, 0, -1, -3, -2, -3, -1, 0, 1, 3)[m]


def _factor(m):
    return root3 if m == 3 else -root3 if m == -3 else arb(m)


def _mode(kind, g):
    x, y, z = map(index, g)
    n = _form(_kind(kind), x, y, z)
    if not n:
        raise ValueError("G must be nonzero")
    return step[kind]*n, _factor(_phase(kind, x, y, z))


def _radial(kind, u):
    return scale[kind] * (-u/50).exp() * (A/u + B + D*u)


def potential(kind, g):
    """Real Fourier coefficient in Ry."""
    u, s = _mode(kind, g)
    return -_radial(kind, u)*s


def coulomb(kind, g):
    """Multiplier of |f_G|^2 in D."""
    u, _ = _mode(kind, g)
    return scale[kind]*4*pi/u


def _floor(q):
    return q.numerator // q.denominator


def _modes(kind, bound):
    limit = _floor(bound/unit[_kind(kind)])
    if limit < 0:
        return
    # 2*pi*|g_i| = |a_i.G| <= |a_i|*|G|, so g_i^2 <= |a_i|^2*bound/4.
    # Both first axes have length squared a2. For each such pair solve
    # the remaining inequality exactly, using in fcc
    # 3*form = (3*z-x-y)^2 + 8*(x^2-x*y+y^2).
    m = isqrt(_floor(a2*bound/4))
    for x in range(-m, m+1):
        for y in range(-m, m+1):
            if kind == "fcc":
                h = 3*limit - 8*(x*x-x*y+y*y)
                if h < 0:
                    continue
                d = isqrt(h)
                lo, hi = (x+y-d+2)//3, (x+y+d)//3
            else:
                h = limit - 32*(x*x+x*y+y*y)
                if h < 0:
                    continue
                hi = isqrt(h//9)
                lo = -hi
            for z in range(lo, hi+1):
                yield x, y, z, _form(kind, x, y, z)


def vectors(kind, bound):
    """Iterate once over every g with norm2(kind, g) <= bound."""
    for x, y, z, _ in _modes(kind, _frac(bound)):
        yield x, y, z


def _groups(kind, inner, outer):
    start = max(0, _floor(inner/unit[_kind(kind)]))
    counts = {}
    if outer > inner:
        for x, y, z, n in _modes(kind, outer):
            if n > start:
                s = abs(_phase(kind, x, y, z))
                if s:
                    key = n, s
                    counts[key] = counts.get(key, 0) + 1
    return counts


def partial(kind, inner, outer):
    """Enclose sum |V_G| for inner < norm2 <= outer, excluding G = 0."""
    counts = _groups(kind, _frac(inner), _frac(outer))
    total = arb(0)
    for (n, s), count in counts.items():
        total += _radial(kind, step[kind]*n)*_factor(s)*count
    return total


def _rest(kind, outer):
    R = pi*_real(outer).sqrt()
    q = (1+1/R)**4 * (-(2*R+1)/50).exp()
    if not q < 1:
        raise ValueError("insufficient precision to certify the shell ratio")
    first = 135*(R+_real("4/3"))**2 * atoms[kind] * _radial(kind, R*R)
    return first/(1-q)


def tail(kind, inner, outer):
    """Upper endpoint for sum |V_G| over norm2 > inner.

    Require outer >= inner and outer >= 11, so R = pi*sqrt(outer) > 10
    (for example pi > 31/10). The finite sum includes its outer edge.

    Every nonzero reciprocal difference H has |H.a_i| >= 2*pi for
    some i. All |a_i| < 9, so |H| > 2/3. Open balls of radius 1/3
    about reciprocal points are disjoint. For s = R+j, j = 0,1,...,
    the balls for s < |G| <= s+1 lie between radii s-1/3 and s+4/3.
    Dividing volumes bounds their count by
        27*((s+4/3)^3 - (s-1/3)^3) <= 135*(s+4/3)^2
    since the derivative of x^3 on this interval is at most 3*(s+4/3)^2.

    The structure factor has modulus at most the number n of ions.
    A, B, D above are positive since C1+3*C2 < 0 and C2 > 0. At t=|G|,
    |V_G| is bounded by
        f(t) = (2*n/Omega)*exp(-t^2/50)*(A/t^2 + B + D*t^2).
    The first two terms with the exponential decrease for t>0. The last
    has derivative proportional to 2*t*(1-t^2/50)*exp(-t^2/50), negative
    for t >= R. Thus shell j costs at most M(s) = 135*(s+4/3)^2*f(s).

    In M(s+1)/M(s) the count bound grows by at most (1+1/s)^2.
    Each positive term in the bracket grows by at most the same factor.
    Hence the ratio is at most (1+1/s)^4*exp(-(2*s+1)/50), decreasing
    in s because both factors decrease. Its value q at R is below 1
    since (11/10)^4 < 1+21/50+(21/50)^2/2 < exp(21/50).
    Sum M(R)/(1-q) for all the remaining shells. All operations including
    the final addition enclose rounding, then take the upper endpoint.
    """
    inner, outer = _frac(inner), _frac(outer)
    if outer < inner or outer < 11:
        raise ValueError("need outer >= inner and outer >= 11")
    return (partial(kind, inner, outer) + _rest(kind, outer)).upper()


def _check(ok, label):
    if not ok:
        raise AssertionError(label)


def _test_arithmetic():
    if ctx is not None:
        print("Using python-flint at", ctx.prec, "bits")
        return

    def covers(b, lo, hi):
        u = F(2)**b.e
        _check(b.lo*u <= lo <= hi <= b.hi*u, "interval containment")
        _check((b.hi-b.lo)*u*2**170 <= max(abs(lo), abs(hi)), "interval width")

    for a in (F(-7, 3), F(0), F(11, 17), F(2)**-400, F(2)**350):
        for b in (F(-3, 11), F(7, 2), F(2)**-600):
            x, y = arb(a), arb(b)
            for value, q in ((x+y, a+b), (x-y, a-b), (x*y, a*b), (x/y, a/b)):
                covers(value, q, q)
    for q in (F(0), F(2), F(3, 17), F(2)**-601):
        b = arb(q).sqrt()
        u = F(2)**b.e
        _check(0 <= (b.lo*u)**2 <= q <= (b.hi*u)**2, "sqrt")
        _check(b.hi-b.lo <= 4, "sqrt width")

    # pi/4 = atan(1/2) + atan(1/3), via tangent addition.
    p = 4*sum(F((-1)**j, (2*j+1)*m**(2*j+1))
              for m in (2, 3) for j in range(120))
    covers(pi, p, p+F(1, 2**236))
    # Independently sum exp(1). The remaining tail is below 1/70!.
    term = total = F(1)
    for j in range(1, 71):
        term /= j
        total += term
    for j in (1, 5, 64):
        lo, hi = total**j, (total+term)**j
        covers(arb(j).exp(), lo, hi)
        covers(arb(-j).exp(), 1/hi, 1/lo)
    print("Integer intervals at", PREC, "bits passed rational arithmetic, sqrt, pi and exp checks")


def _test_basis(kind):
    # The fcc basis gives Gram diagonal 2*(3.7)^2 and off-diagonal (3.7)^2.
    # For the hexagonal basis the plane off-diagonal is -a^2/2.
    if kind == "fcc":
        d = F("3.7")**2
        gram = ((2*d, d, d), (d, 2*d, d), (d, d, 2*d))
    else:
        gram = ((a2, -a2/2, 0), (-a2/2, a2, 0), (0, 0, height2))
    (a, b, c), (_, d, e), (_, _, f) = gram
    adj = ((d*f-e*e, c*e-b*f, b*e-c*d),
           (c*e-b*f, a*f-c*c, b*c-a*e),
           (b*e-c*d, b*c-a*e, a*d-b*b))
    det = sum(x*y for x, y in zip(gram[0], adj[0]))
    _check(det == vol[kind]**2, "Gram determinant")
    print(kind, "volume =", vol[kind], "bohr^3, verified from basis")

    bound = F(2)
    radius = isqrt(_floor(max(a2, height2)*bound/4))
    box = range(-radius, radius+1)
    expected = set()
    for x in box:
        for y in box:
            for z in box:
                g = (x, y, z)
                q = 4*sum(g[i]*adj[i][j]*g[j] for i in range(3) for j in range(3))/det
                _check(q == norm2(kind, g), "inverse Gram form")
                if q <= bound:
                    expected.add(g)
    got = list(vectors(kind, bound))
    _check(expected == set(got) and len(got) == len(expected), "enumeration")
    q = norm2(kind, (1, 0, 0))
    _check((1, 0, 0) in vectors(kind, q), "closed outer edge")
    _check(partial(kind, q, q).is_zero(), "open inner edge")
    print(kind, "reciprocal form and enumeration passed")


def _test_symmetry(kind):
    # Sum phases independently using successive 30 degree rotations.
    roots = []
    a, b = arb(1), arb(0)
    for _ in range(12):
        roots.append((a, b))
        a, b = (root3*a-b)/2, (a+root3*b)/2
    count = 0
    total = arb(0)
    for x, y, z in vectors(kind, 3):
        if not (x or y or z):
            continue
        g = (x, y, z)
        v = potential(kind, g)
        total += abs(v)
        m = 4*(x+2*y) + 3*z
        phases = (0,) if kind == "fcc" else (m, -m)
        re = sum(roots[j % 12][0] for j in phases)
        im = sum(roots[j % 12][1] for j in phases)
        u = pi*pi*_real(norm2(kind, g))
        _check(im.contains(0) and abs(im) < _real("1e-48"), "real structure factor")
        _check(v.overlaps(-re*_radial(kind, u)), "real V")
        _check((coulomb(kind, g)*u*_real(vol[kind])).overlaps(8*pi), "Coulomb")
        _check(v.overlaps(potential(kind, (-x, -y, -z))), "inversion")
        # Reciprocal plane axes meet at 60 degrees, so b1 -> b2,
        # b2 -> b2-b1. In fcc a cubic permutation permutes basis indices.
        rot = (y, z, x) if kind == "fcc" else (-y, x+y, z)
        _check(abs(v).overlaps(abs(potential(kind, rot))), "point symmetry")
        count += 1
    _check(partial(kind, 0, 3).overlaps(total), "grouped sum")
    print(kind, "reality, inversion, |V| symmetry, Coulomb and grouping passed for", count, "vectors")


def _test_tail(kind):
    for outer in (10, 49):
        try:
            tail(kind, 50 if outer == 49 else 0, outer)
        except ValueError:
            continue
        raise AssertionError("invalid outer cutoff accepted")
    results = []
    for outer in (234, 274, 318):
        t = tail(kind, 50, outer)
        results.append(t)
        print(kind, f"tail(50, {outer}) =", t.str(24), " rest bound", _rest(kind, F(outer)).str(8))
    for t in results:
        _check(abs(t-results[-1]) < _real("1e-12")*results[-1], "tail stability")
    print(kind, "tail stability passed, relative change below 1e-12")


def _test_site(kind):
    """Compare V(t_1) with a mixed real/reciprocal sum at the same site.

    For a Gaussian width w > r retain -4*pi*Z exp(-w^2*u/2)/u in
    reciprocal space, u = |G|^2. Before the factor 2, the rest at distance
    d from an ion is
      -Z [erf(d/(sqrt(2)*r))-erf(d/(sqrt(2)*w))]/d
      + exp(-d^2/(2*r^2))*(C1+C2*d^2/r^2).
    This follows by integrating the normalized Gaussian charge in spheres
    and differentiating the Gaussian transform for the polynomial term.
    The first term at zero is its limit. Subtract the mean of this short
    part using its transform at u=0, expanding the exponential difference
    to first order. Only the on-site image is retained. Other sites have
    d^2 >= 27.38, so even the wider Gaussian has exponent below -85.
    For hcp, between layers the minimum squared plane offset is a^2/3
    and the vertical separation is at least c/2.

    In both Fourier sums pair G and -G. At the first site the extra
    cosine equals S/n, so the combined weight per vector is S^2/n.
    Cut both sums at norm2=318. This comparison is only a numerical test.
    """
    w = _real("2/5")
    n = atoms[kind]
    site = 2*(c1-Z*(2/pi).sqrt()*(1/r-1/w))
    mean = scale[kind]*n*(-2*pi*Z*(w*w-r*r)+gauss*(c1+3*c2))
    direct = site-mean
    fourier = arb(0)
    for (j, s), count in _groups(kind, F(0), F(318)).items():
        u = step[kind]*j
        weight = _factor(s)**2*count/n
        fourier -= weight*_radial(kind, u)
        direct -= weight*scale[kind]*4*pi*Z*(-w*w*u/2).exp()/u
    err = abs(fourier-direct)
    print(kind, "V at first ion, Fourier", fourier.str(26), "mixed", direct.str(26))
    print(kind, "absolute difference", err.str(8))
    _check(err < _real("1e-20"), "real-space comparison")


def _table(kind):
    print(kind, "g    V_G (Ry)    h_G = 8*pi/(Omega*|G|^2)")
    for g in ((1, 0, 0), (1, 1, 0), (1, -1, 0), (1, 0, 1), (0, 0, 2),
              (2, 1, -1), (3, 0, 2), (3, 2, 2), (1, -3, 3), (4, -2, 2)):
        print(g, potential(kind, g).str(26), coulomb(kind, g).str(26))


if __name__ == "__main__":
    _test_arithmetic()
    for crystal in ("fcc", "hcp"):
        _test_basis(crystal)
        _test_symmetry(crystal)
        _test_tail(crystal)
        _test_site(crystal)
        _table(crystal)
    print("All self-tests passed.")
