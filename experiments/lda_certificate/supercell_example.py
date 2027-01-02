"""Arithmetic of the supercell example in notes/lda-certificate.md, section 4 (from attack.md, section 6).

Unit cube, one pair in the constant wave, density 2. In H the constant wave has level 0, the waves
2 pi (spacing j, 0, 0) with 1 <= j <= waves have the level `level`, every other wave keeps its kinetic energy.
In the supercell of L^3 cubes (L odd) one pair moves from a packet psi of occupied waves to psi S, S a sum of
those `waves` waves. The energy changes by at most linear + Hartree - gain. None of the bounds depends on L.

Integers and fractions only; pi enters through a lower and an upper bound. Hartree units.
Run: uv run experiments/lda_certificate/supercell_example.py
"""

from fractions import Fraction as Fr

WAVES = 10**15
LEVEL = Fr(2)
SPACING = 10
NU = Fr(1, 4)  # the Fermi level of the example; also the margin kappa_P, as the occupied level is 0
KAPPA = Fr(1, 2)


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


def margin_holds(level, nu=NU, kappa=KAPPA):
    """level - nu - (8/9) c 2^(1/3) >= kappa. The cube of (8/9) c 2^(1/3) is 16/(9 pi), as c^3 = 81/(64 pi)."""
    room = level - nu - kappa
    return room > 0 and room**3 >= Fr(16, 9) / PI_LOW


def linear_cost(level=LEVEL):
    """Two electrons go from level 0 to `level`."""
    return 2 * level


def hartree_high(spacing=SPACING):
    """Upper bound of half the Coulomb energy of the density change, per supercell.

    The coefficients are at most 2/L^3. Cluster h (h = +-1, +-2, ...) has at most 8 L^3 of them, at |G| >= 2 pi (spacing-1)|h|.
    So the sum is at most (1/2) L^3 (8 L^3) (2/L^3)^2 4 pi / (2 pi (spacing-1))^2 times sum 1/h^2 = pi^2/3.
    """
    return Fr(16, 3) * PI_HIGH / (spacing - 1) ** 2


def peak_low(waves=WAVES):
    """F >= (2/pi)^8 waves for |x_1| <= 1/(2 spacing waves), |x_2|, |x_3| <= 1/2, where the density is 2F."""
    return (2 / PI_HIGH) ** 8 * waves


def gain_cubed_low(waves=WAVES, spacing=SPACING):
    """Lower bound of the cube of the exchange gain c 2^(4/3) (1/2) F^(4/3) times the volume 1/(spacing waves).

    The factor 1/2 needs F^(4/3) - 4F/3 + 1/3 >= F^(4/3)/2, which holds for F >= (8/3)^3.
    """
    peak = peak_low(waves)
    if peak < Fr(8, 3) ** 3:
        return Fr(0)
    return Fr(81, 64) / PI_HIGH * 2**4 * peak**4 / (2 * spacing * waves) ** 3


def main():
    other = PI_LOW**2 / 2  # the least kinetic energy of a wave other than the constant one, over the zone
    print("margins on the empty waves hold:", margin_holds(LEVEL) and margin_holds(other))
    print(f"linear cost {linear_cost()}, Hartree at most {float(hartree_high()):.4f}")
    print(f"gain^3 at least {float(gain_cubed_low()):.5g}, above 75^3 = {75**3}: {gain_cubed_low() > 75**3}")
    print("energy change below -70:", linear_cost() + hartree_high() - 75 < -70)


if __name__ == "__main__":
    main()
