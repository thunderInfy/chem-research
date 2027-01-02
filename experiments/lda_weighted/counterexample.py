"""The gap alone does not make P the global minimiser: sign of one energy difference in exact rational arithmetic.

    uv run experiments/lda_weighted/counterexample.py

Cubic cell of side 1, one electron pair, P_k = the constant function, so rho = 2. In the frame exp(ikx), at every k, H_k is diagonal in the plane
waves: 0 for G = 0, e = (11/9) c 2^(1/3) + 8/100 for the 38 waves G = 2 pi (6j, +-8, 0), |j| <= 9, and |G+k|^2/2 > 4 for all others. This is
T + V_k with V_k bounded and of finite rank up to a constant. The competitor fills the same function at every k (M = 19):
    S = D(6x) sqrt(2) cos(16 pi y),     D(x) = M^(-1/2) sum over |j| <= 9 of exp(2 pi i j x).
Its density is 2 |D(6x)|^2 (1 + cos 32 pi y), and
    E(S) - E(P) = 2e + hartree - c 2^(4/3) (X Y - 1),   X = int |D|^(8/3),   Y = int (1 + cos 2 pi y)^(4/3).
Bounds used, all rational: 314/100 < pi < 22/7;  X >= 2 M^(1/3) int_0^1 (sin(pi t)/(pi t))^(8/3) dt, from sin(pi x) <= pi x;
Y = 2^(4/3) int_0^1 cos(pi t/2)^(8/3) dt; right-hand sums of these falling functions; Taylor polynomials that lie below sin and cos.
"""
from fractions import Fraction as Fr

PI_LOW, PI_HIGH = Fr(314, 100), Fr(22, 7)
C_LOW, C_HIGH = Fr(738, 1000), Fr(740, 1000)                                   # c = (3/4)(3/pi)^(1/3), checked below
M = 19


def root3(x, digits=12):
    """A rational just below the cube root of x >= 0."""
    n = 10**digits
    target = x.numerator * n**3 // x.denominator
    low, high = 0, max(1, n * (int(x) + 1)) + 1
    while high - low > 1:
        mid = (low + high) // 2
        low, high = (mid, high) if mid**3 <= target else (low, mid)
    return Fr(low, n)


def power(x):
    """A rational below x^(8/3)."""
    return root3(max(x, Fr(0))) ** 8


def integrals(bins=256):
    """Lower bounds of X and Y."""
    a = b = Fr(0)
    for j in range(1, bins + 1):
        u = PI_HIGH * Fr(j, bins)
        v = u / 2
        a += power(1 - u**2 / 6 + u**4 / 120 - u**6 / 5040)
        b += power(1 - v**2 / 2 + v**4 / 24 - v**6 / 720)
    two = root3(Fr(16))                                                        # 2^(4/3)
    return 2 * root3(Fr(M)) * a / bins, two * b / bins


def hartree():
    """Upper bound of D(delta, delta) / 2."""
    total = Fr(0)
    for i in range(1 - M, M):
        for j, b in ((0, 4), (2, 1), (-2, 1)):
            if i or j:
                total += (1 - Fr(abs(i), M)) ** 2 * b / ((6 * i) ** 2 + (8 * j) ** 2)
    return total / (2 * PI_LOW)


def upper_bound(bins=256):
    """A rational above E(S) - E(P), in Hartree."""
    two_low = root3(Fr(2))
    two_high = two_low + Fr(1, 10**11)
    assert two_high**3 > 2
    # c^3 = 81 / (64 pi), so the bounds of c follow from those of pi
    assert C_LOW**3 < Fr(81, 64) / PI_HIGH and C_HIGH**3 > Fr(81, 64) / PI_LOW
    e = Fr(11, 9) * C_HIGH * two_high + Fr(8, 100)
    X, Y = integrals(bins)
    assert X * Y > 1
    return 2 * e + hartree() - C_LOW * 2 * two_low * (X * Y - 1)


if __name__ == "__main__":
    X, Y = integrals()
    print(f"X > {float(X):.5f}, Y > {float(Y):.5f}, XY > {float(X * Y):.5f}, Hartree term < {float(hartree()):.5f}")
    print(f"E(S) - E(P) < {float(upper_bound()):.5f} Ha (exact sign: {'negative' if upper_bound() < 0 else 'not decided'})")
