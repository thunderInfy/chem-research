"""Exact-arithmetic checks behind three statements of notes/lda-lower-bound.md.

They come from the second blind attack (experiments/lda_modified_gap/attack2.md), two of them as scripts
printed there, rewritten here so that each says what it proves. Everything that decides a sign is an
integer or a Fraction. Each check has a mutation: a changed constant for which the proof must not go through.

1. Section 14, "weights alone do not give a global minimum": the energy difference is below -0.236 Ha.
2. Section 15, "the shares need not fall as k grows": the least hole share of one crystal is at most 0.354 d/nu
   at k = 8/9 and above 0.3557 d/nu at k = 1.
3. Section 16, "gap and aufbau do not give a local minimum": a second variation is negative.
"""

from fractions import Fraction as Fr

import numpy as np


def arctan_inverse(n, terms):
    """Lower and upper bound of arctan(1/n): two consecutive partial sums of an alternating series."""
    sums = [Fr(0)]
    for j in range(terms):
        sums.append(sums[-1] + Fr((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)))
    return min(sums[-2:]), max(sums[-2:])


def pi_bounds():
    """pi = 16 arctan(1/5) - 4 arctan(1/239)."""
    low5, high5 = arctan_inverse(5, 12)
    low239, high239 = arctan_inverse(239, 4)
    return 16 * low5 - 4 * high239, 16 * high5 - 4 * low239


PI_LOW, PI_HIGH = pi_bounds()

# d = c rho^(1/3) at rho = 2 (one pair per unit volume), c = (3/4)(3/pi)^(1/3), so d^3 = 81/(32 pi).
D_LOW = Fr(9305, 10000)


def test_constants():
    assert Fr(314159, 100000) < PI_LOW < PI_HIGH < Fr(355, 113)
    assert D_LOW**3 < Fr(81, 32) / PI_HIGH


# 1. Section 14 ---------------------------------------------------------------------------------------------


def moment_low(m, terms, cube_root_low):
    """A lower bound of I_m = integral over (0,1) of |m^(-1/2) sum_{j<m} exp(2 pi i j x)|^(8/3).

    With Z = |sum/m|^2 in [0,1], I_m = m^(4/3) times the integral of Z^(4/3), and
    Z^(4/3) = (1 - U)^(4/3) = 1 - (4/3) U + (2/9) U^2 + ..., U = 1 - Z. From U^2 on every coefficient is
    positive, so a partial sum is a lower bound. The integral of U^n is the constant Fourier coefficient of a
    trigonometric polynomial with rational coefficients; `power` holds m^(2n) U^n.
    """
    assert cube_root_low**3 < m and terms >= 2
    power, scale, coefficient, total = [1], 1, Fr(1), Fr(1)
    for n in range(1, terms + 1):
        product = power
        for _ in range(2):  # times (1 + z + ... + z^(m-1)), twice: this is m^2 Z up to a shift
            running, sums = 0, []
            for i in range(len(product) + m - 1):
                running += product[i] if i < len(product) else 0
                running -= product[i - m] if i >= m else 0
                sums.append(running)
            product = sums
        new = [-p for p in product]
        for i, p in enumerate(power):
            new[i + m - 1] += m * m * p
        power, scale = new, scale * m * m
        coefficient *= Fr(3 * n - 7, 3 * n)
        total += coefficient * Fr(power[len(power) // 2], scale)
    assert total > 0
    return m * cube_root_low * total


def hartree_high():
    """Upper bound of D(delta,delta)/2 for 38 equal plane waves at 2 pi (6i, 16j, 0), i < 19, j < 2."""
    total = Fr(0)
    for i in range(-18, 19):
        for j in (-16, 0, 16):
            if i or j:
                total += Fr((19 - abs(i)) ** 2 * (1 if j else 4), 361 * (36 * i * i + j * j))
    return total / (2 * PI_LOW)


def section_14_high(linear, overlap_low):
    """Upper bound of Delta E = linear + Hartree + 2d(20/9 - I_19 I_2).

    The constant function, at level 0, is replaced by one of 38 waves at level e = (11/9) d + 0.08. The linear
    part is 2e = (22/9) d + 4/25 and the exchange part -2d (I_19 I_2 - 1); 22/9 + 2 = 2 * 20/9.
    """
    bracket = Fr(20, 9) - overlap_low
    assert bracket < 0  # only then is a lower bound of d the right one to insert
    return linear + hartree_high() + 2 * D_LOW * bracket


def test_section_14_energy_is_lower():
    overlap = moment_low(19, 256, Fr(2668401, 10**6)) * moment_low(2, 32, Fr(1259921, 10**6))
    assert overlap > Fr(24632, 10000)
    assert hartree_high() < Fr(5161, 100000)
    assert section_14_high(Fr(4, 25), overlap) < Fr(-236, 1000)
    # Mutation: levels higher by 0.12 Ha each. The same bound then proves nothing.
    assert not section_14_high(Fr(4, 25) + Fr(24, 100), overlap) < 0
    # Mutation: one row of 19 waves instead of two rows. The exchange gain no longer covers 20/9.
    assert not moment_low(19, 64, Fr(2668401, 10**6)) > Fr(20, 9)


# 2. Section 15 ---------------------------------------------------------------------------------------------
# One flat occupied level at 0, constant density, nu_h = nu. The least admissible hole share is
# (d/nu) sup_a h_k(a)/a. With q^2 = 1-a and |G| = q r (r <= q) the quotient is at most
#     [h(q-r) - k q^2 r^2 - g_k(r^2)] / (1-q^2),   h(s) = s^(8/3) - (4/3)s^2 + 1/3,
# and equal to it for the best choice of signs. Here g_k(t) is given by t = A w + 3w^2 + w^3,
# g = (2/3)A w^2 + (8/3)w^3 + w^4, A = 3 - 8/(3k).


def quotient_at_most(bound, finest=4096):
    """Prove that the quotient at k = 8/9 is at most `bound` for 0 <= r <= q <= 0.995, by halving boxes.

    On a box, h is taken at the smallest q-r, where it is largest, the two costs at the lower corner and 1-q^2
    at the upper q. s^(8/3) <= rest is tested as s^8 <= rest^3. g >= 0.47 r^3 is proved in the test below.
    """
    boxes = [(0, 0, 1)]
    while boxes:
        i, j, n = boxes.pop()
        q, r = Fr(i, n), Fr(j, n)
        if j > i or q > Fr(199, 200):
            continue
        s = max(Fr(i - j - 1, n), Fr(0))
        q_high = Fr(i + 1, n)
        rest = (
            bound * (1 - q_high**2) + Fr(8, 9) * q**2 * r**2 + Fr(47, 100) * r**3
            + Fr(4, 3) * s**2 - Fr(1, 3)
        )
        if rest >= 0 and rest**3 >= s**8:
            continue
        if n == finest:
            return False
        boxes += [(a, b, 2 * n) for a in (2 * i, 2 * i + 1) for b in (2 * j, 2 * j + 1)]
    return True


def quotient_low_at_one(q, r, w_high):
    """Lower bound of the quotient at k = 1 (A = 1/3), for q - r = 1/10."""
    assert q - r == Fr(1, 10)
    assert w_high / 3 + 3 * w_high**2 + w_high**3 > r**2  # so the true w is below w_high
    assert Fr(2, 1000) ** 3 < Fr(1, 10) ** 8  # 0.1^(8/3) > 0.002
    h = Fr(2, 1000) - Fr(4, 3) * Fr(1, 100) + Fr(1, 3)
    g = Fr(2, 9) * w_high**2 + Fr(8, 3) * w_high**3 + w_high**4
    return (h - q**2 * r**2 - g) / (1 - q**2)


def test_least_hole_share_can_rise_with_k():
    low = Fr(354, 1000)
    # k = 8/9, where A = 0: r^2 = w^2 (3+w) and g = w^3 (8/3+w). g >= 0.47 r^3 is
    # (8/3+w)^2 >= 0.47^2 (3+w)^3, concave in w >= 0 (second derivative 2 - 6*0.47^2*(3+w) < 0), so the ends
    # of 0 <= w <= 0.6 suffice; r <= 1 gives w < 0.6.
    assert 3 * Fr(6, 10) ** 2 + Fr(6, 10) ** 3 > 1 and 2 - 18 * Fr(47, 100) ** 2 < 0
    for w in (Fr(0), Fr(6, 10)):
        assert (Fr(8, 3) + w) ** 2 >= Fr(47, 100) ** 2 * (3 + w) ** 3
    # q >= 0.995, so a <= 0.01: Lemma 5 gives at most (8/9)a + (8/3) r - 0.47 r^3/a <= 8/900 + (8/3) r - 47 r^3,
    # whose largest value is 8/900 + (16/9) r* with r*^2 = (8/3)/141.
    assert 1 - Fr(995, 1000) ** 2 <= Fr(1, 100)
    assert (low - Fr(8, 900)) ** 2 > Fr(16, 9) ** 2 * Fr(8, 423)
    # all other q
    assert quotient_at_most(low)
    # k = 1, one point
    high = quotient_low_at_one(Fr(41, 100), Fr(31, 100), Fr(13, 100))
    assert high > Fr(3557, 10000) > low
    # Mutation: a bound that is too small is not proved.
    assert not quotient_at_most(Fr(35, 100))


# 3. Section 16 ---------------------------------------------------------------------------------------------


def second_variation_high(l, gap):
    """Upper bound of 2 gap + 8/(pi l^2) - (16/9) d, the coefficient of angle^2 in the energy."""
    return 2 * gap + 8 / (PI_LOW * l**2) - Fr(16, 9) * D_LOW


def test_gap_and_aufbau_do_not_give_a_local_minimum():
    assert second_variation_high(4, Fr(1, 4)) < Fr(-99, 100)
    # Mutations: a wider gap, or a wave long enough for the Hartree term to stop it.
    assert not second_variation_high(4, Fr(1)) < 0
    assert not second_variation_high(1, Fr(1, 4)) < 0


def test_second_variation_formula():
    """Floats: the coefficient agrees with the energy itself, rotated by a small angle."""
    l, gap, angle = 4, 0.25, 1e-3
    c = 0.75 * (3 / np.pi) ** (1 / 3)
    x = (np.arange(4096) + 0.5) / 4096
    wave = np.sqrt(2) * np.cos(2 * np.pi * l * x)
    density = 2 * (np.cos(angle) + np.sin(angle) * wave) ** 2
    change = density - 2
    spectrum = np.fft.rfft(change) / len(x)
    n = np.arange(1, len(spectrum))
    hartree = np.sum(2 * np.abs(spectrum[1:]) ** 2 * 4 * np.pi / (2 * np.pi * n) ** 2) / 2
    exchange = -c * np.mean(density ** (4 / 3) - 2 ** (4 / 3) - (4 / 3) * 2 ** (1 / 3) * change)
    energy = 2 * gap * np.sin(angle) ** 2 + hartree + exchange
    exact = 2 * gap + 8 / (np.pi * l**2) - (16 / 9) * c * 2 ** (1 / 3)
    assert abs(energy / angle**2 - exact) < 1e-4
