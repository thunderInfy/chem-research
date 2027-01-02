"""Proved bounds for the curvature constant C2 of GTH projectors: silicon, sodium, and argon as a check. Proof: notes/no-gap-curvature.md.

    python3 -I experiments/nogap_curvature/curvature.py

C2 is a number with d^2/dt^2 <f, V_nl(k + t xi) f> <= C2 |f|^2 for every k, every unit xi and every f. Units Ry and bohr.
Standard library only; every number that decides is an integer or a fraction. Anything that fails raises Refused. The first version of
this program was the script at the end of experiments/nogap_float/attack.md; the shells, the tail and the matrix test are ours.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

BOHR = Q("0.529177210903")                                      # angstrom per bohr
TINY = Q(1, 10**15)                                             # square roots are rounded to multiples of this
SHELLS = 16                                                     # |d|^2 <= 16 step^2 is summed, the rest is in `tail`
POWERS = (0, 1, 2)                                              # of z: Z_0, Z_1, Z_2


class Refused(Exception):
    """Nothing is proved."""


def need(condition, text):
    if not condition:
        raise Refused(text)


def bcc(n):
    """Bcc lattice in units a/2."""
    return len({x % 2 for x in n}) == 1


def fcc(n):
    """Fcc lattice in units a/2."""
    return sum(n) % 2 == 0


def diamond(n):
    """Differences d from an atom of silicon to all others, in units a/4: the lattice, and the lattice moved by (1, 1, 1)."""
    return (all(x % 2 == 0 for x in n) and sum(n) % 4 == 0) or (all(x % 2 for x in n) and sum(n) % 4 == 3)


# s and p radius, h11, h12, h22 of s, h11 of p in Hartree (GTH-PADE); step and the test that an integer vector is a difference of atoms;
# C2 proved from above, and a number that the largest curvature exceeds at every k and xi
CASES = {
    "si": dict(radii=("0.42273813", "0.48427842"), h=("5.90692831", "-1.26189397", "3.25819622", "2.72701346"),
               step=Q("10.26") / 4, member=diamond, upper="2.04246", lower="2.042437"),
    "na": dict(radii=("0.66110390", "0.85711928"), h=("1.84727135", "-0.22540903", "0.58200362", "0.47113258"),
               step=Q("4.2906") / BOHR / 2, member=bcc, upper="1.38603", lower="1.38509"),
    "ar": dict(radii=("0.31738081", "0.35161921"), h=("10.24948699", "-2.16984522", "5.60251627", "4.97880101"),
               step=Q("10.04") / 2, member=fcc, upper="1.9124496", lower="1.9124495"),
}


# --- rounding ---------------------------------------------------------------------------------------------------------------------------

def root_down(x):
    """sqrt(x) - TINY < root_down(x) <= sqrt(x)."""
    return Q(isqrt(x.numerator * 10**30 // x.denominator), 10**15)


def root_up(x):
    return root_down(x) + TINY


def exp_up(x):
    """At least exp(-x), for x >= 0: one over a partial sum of exp(x), everything rounded down."""
    need(x >= 0, "exp_up: negative argument")
    unit = 10**40
    x = x.numerator * 10**9 // x.denominator                    # in units 1e-9
    term = total = unit
    for n in range(1, 400):
        term = term * x // (n * 10**9)
        total += term
    return Q(unit, total)


# --- the fifteen columns of one atom ----------------------------------------------------------------------------------------------------
# Column i = 5 j + c is z^j times projector c: constant C, polynomial, Gaussian of radius r. Groups: the three p columns go together.

GROUPS = [(j, g) for j in POWERS for g in range(3)]
WEIGHTS = (10, 10, 1, 1, 1, 50, 10, 10, 1)                      # any positive numbers give a proof; these give small allowances
SQUARE = {(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1}
POLYNOMIALS = ({(0, 0, 0): 1}, SQUARE, {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1})
DEGREES = (0, 2, 1)
GROUP = (0, 1, 2, 2, 2)


class Atom:
    def __init__(self, radii, h, step, member, flip=1, hartree=2):
        s, p = map(Q, radii)
        self.r = (s, s, p)
        self.C2 = (Q(1), 4 / (15 * s**4), 2 / p**2)             # squares of the constants C
        self.h = [hartree * flip * Q(x) for x in h]             # Ry
        self.step, self.member = step, member

    def factors(self, a, b):
        """t, v and the square of the constant in front, for the product of two Gaussians of the groups a and b."""
        u, w = self.r[a]**2, self.r[b]**2
        t = u + w
        return u, w, t, u * w / t, (2 * self.r[a] * self.r[b] / t)**3 * self.C2[a] * self.C2[b]


def moment(n, b, v):
    """E |X|^(2n) for a normal X in R^3 with variance v in each coordinate and |mean|^2 = b."""
    total, term = Q(0), Q(1)                                    # term = binom(n, i) v^i (2n+1)(2n-1)...(2n-2i+3)
    for i in range(n + 1):
        total += term * b**(n - i)
        term = term * v * (2 * (n - i) + 1) * (n - i) / (i + 1)
    return total


def centred(atom, i, k):
    """Integral of column i times column k on the same atom, as (sign, its square); the sign is 0 or 1."""
    (ji, ci), (jk, ck) = divmod(i, 5), divmod(k, 5)
    *_, v, front = atom.factors(GROUP[ci], GROUP[ck])
    total = Q(0)
    for (m, x), (n, y) in product(POLYNOMIALS[ci].items(), POLYNOMIALS[ck].items()):
        powers = [a + b for a, b in zip(m, n)]
        powers[2] += ji + jk
        if any(a % 2 for a in powers):
            continue
        value = Q(x * y) * v**(sum(powers) // 2)
        for a in powers:
            for odd in range(1, a, 2):
                value *= odd
        total += value
    return total > 0, front * total**2


def overlap(atom, a, b, y):
    """Bound for the block of overlaps of two groups on atoms at distance sqrt(y)."""
    (ja, ga), (jb, gb) = a, b
    u, w, t, v, front = atom.factors(ga, gb)
    fa = moment(DEGREES[ga] + ja, u**2 * y / t**2, v)
    fb = moment(DEGREES[gb] + jb, w**2 * y / t**2, v)
    return exp_up(y / (2 * t)) * root_up(front * fa * fb)


def tail(atom, a, b, last):
    """Bound for the sum of the overlaps over all d with |d|^2 >= (last + 1) step^2."""
    (ja, ga), (jb, gb) = a, b
    *_, t, v, front = atom.factors(ga, gb)
    k, s = last + 1, atom.step**2
    ratio = Q(k + 1, k)**6 * exp_up(s / (2 * t))
    need(ratio <= Q(1, 2), "tail: no geometric series")
    size = root_up(front * (k * s + 9 * v)**(DEGREES[ga] + ja + DEGREES[gb] + jb))
    return 2 * 27 * k**2 * size * exp_up(k * s / (2 * t))


def shells(member, last=SHELLS):
    """{n: number of integer vectors d with |d|^2 = n and member(d)}, 0 < n <= last."""
    out, m = {}, isqrt(last)
    for d in product(range(-m, m + 1), repeat=3):
        n = sum(x * x for x in d)
        if 0 < n <= last and member(d):
            out[n] = out.get(n, 0) + 1
    return dict(sorted(out.items()))


def allowances(atom, counts=None):
    """One number per column: the Gram matrix of all atoms lies between the repeated matrix of one atom -/+ their diagonal."""
    counts = shells(atom.member) if counts is None else counts
    out = []
    for a, wa in zip(GROUPS, WEIGHTS):
        total = 15 * TINY                                       # rounding of the 15 entries of the row in `gram`
        for b, wb in zip(GROUPS, WEIGHTS):
            near = sum(c * overlap(atom, a, b, n * atom.step**2) for n, c in counts.items())
            total += (near + tail(atom, a, b, SHELLS)) * wb / wa
        out.append(Q(-(-total.numerator * 10**16 // total.denominator), 10**16))
    return [out[3 * j + GROUP[c]] for j in POWERS for c in range(5)]


# --- the matrix test --------------------------------------------------------------------------------------------------------------------

def gram(atom):
    """One atom, each entry less than TINY below the integral."""
    out = [[Q(0)] * 15 for _ in range(15)]
    for i, k in product(range(15), repeat=2):
        sign, square = centred(atom, i, k)
        out[i][k] = root_down(square) if sign else Q(0)
    return out


def middle(atom):
    """M with V'' = Z M Z*: 2h between Z_1 and Z_1, -h between Z_0 and Z_2."""
    h11, h12, h22, hp = atom.h
    h = [[h11, h12, 0, 0, 0], [h12, h22, 0, 0, 0], [0, 0, hp, 0, 0], [0, 0, 0, hp, 0], [0, 0, 0, 0, hp]]
    factor = {(1, 1): 2, (0, 2): -1, (2, 0): -1}
    return [[factor.get((i // 5, k // 5), 0) * Q(h[i % 5][k % 5]) for k in range(15)] for i in range(15)]


def times(a, b):
    return [[sum(x * y for x, y in zip(row, column)) for column in zip(*b)] for row in a]


def positive(matrix):
    """Is the symmetric matrix positive definite? Elimination without exchange of rows."""
    a = [row[:] for row in matrix]
    n = len(a)
    for i in range(n):
        if a[i][i] <= 0:
            return False
        for j in range(i + 1, n):
            f = a[j][i] / a[i][i]
            for k in range(i + 1, n):
                a[j][k] -= f * a[i][k]
    return True


def shifted(G, diagonal, sign):
    return [[x + (sign * diagonal[i] if i == k else 0) for k, x in enumerate(row)] for i, row in enumerate(G)]


def test_matrix(G, M, x):
    """x G - G M G."""
    B = times(times(G, M), G)
    return [[x * g - b for g, b in zip(*rows)] for rows in zip(G, B)]


def accepts(atom, x, counts=None):
    """True if C2 = x is proved."""
    x = Q(x)
    G = shifted(gram(atom), allowances(atom, counts), 1)
    return x >= 0 and positive(G) and positive(test_matrix(G, middle(atom), x))


def exceeded(atom, x):
    """True if at every k and xi some f has <f, V'' f> > x |f|^2."""
    x = Q(x)
    G = shifted(gram(atom), allowances(atom), -1)
    K = test_matrix(G, middle(atom), x)
    # if K + 1e-12 is not positive definite, some v has v*Kv <= -1e-12 |v|^2 < 0; a K that is only singular does not pass
    return x >= 0 and positive(G) and not positive(shifted(K, [Q(1, 10**12)] * 15, 1))


def atom(name, **changes):
    case = {k: v for k, v in CASES[name].items() if k not in ("upper", "lower")}
    return Atom(**{**case, **changes})


def main():
    for name, case in CASES.items():
        need(accepts(atom(name), case["upper"]), f"{name}: C2 = {case['upper']} is not proved")
        need(exceeded(atom(name), case["lower"]), f"{name}: {case['lower']} is not shown to be too small")
        print(f"{name}: shells {shells(case['member'])}, largest allowance {float(max(allowances(atom(name)))):.3g}")
        print(f"    C2 = {case['upper']} Ry bohr^2 is proved; C2 = {case['lower']} would be too small")


if __name__ == "__main__":
    main()
