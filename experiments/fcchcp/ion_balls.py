"""Encloses the ion-ion energy per atom of fcc and ideal hcp at our density, and their difference, in balls (python-flint). Ry, bohr.

Theory and proofs: notes/ion-ion.md. Two routes: Ewald's formula (5) with the tails of its section 3, from src/chemcert/ewald.py, and for
the difference the plane-by-plane sum (6) with the tail (7), which has no split parameter. Both are printed and must overlap.

    uv run experiments/fcchcp/ion_balls.py
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from chemcert import ewald  # noqa: E402

Z = 2
FCC_A2, HCP_A2, HCP_C2 = Fr("54.76"), Fr("27.38"), Fr(8, 3)  # a^2 in bohr^2, a^2 in bohr^2, (c/a)^2
ETAS = ("0.3", "0.4", "0.6")                                 # 1/bohr
FLOAT = Fr("98.19101")                                       # micro-Ry, the float value known before
RADIUS = Fr(1, 10**12)                                       # Ry, the largest radius we accept
ASSUMES = """assumptions:
  point charges Z = 2 at fixed sites, in a uniform background that makes the cell neutral; the energy is the limit of screened interactions
  fcc with a = 7.4 bohr; hcp with a^2 = 27.38 bohr^2 and (c/a)^2 = 8/3; the volume per atom is the same, 101.306 bohr^3
  the proofs in notes/ion-ion.md and notes/energy-claims.md section 2, on paper; python-flint and FLINT; Python
not included: the electrons. This does not say which structure helium has."""


class Bad(Exception):
    """Two values that must agree do not, or a ball is too wide."""


def fcc_hexagonal(a2):
    """fcc in the hexagonal cell of 3 atoms, layers ABC; a2 is the squared distance of neighbours."""
    third = Fr(1, 3)
    metric = ((a2, -a2 / 2, 0), (-a2 / 2, a2, 0), (0, 0, 6 * a2))
    return ewald.Crystal("fcc, 3 layers", metric, ((0, 0, 0), (third, 2 * third, third), (2 * third, third, 2 * third)))


def cubic(kind, a2):
    """Simple cubic (1 atom) or body-centred cubic (2 atoms) in the cube."""
    half = Fr(1, 2)
    metric = tuple(tuple(a2 if i == j else 0 for j in range(3)) for i in range(3))
    return ewald.Crystal(kind, metric, {"sc": ((0, 0, 0),), "bcc": ((0, 0, 0), (half,) * 3)}[kind])


def volume2(crystal):
    """The square of the volume per atom, a fraction."""
    return Fr(ewald.determinant(crystal.metric)) / len(crystal.positions)**2


def per_atom(crystal, eta="0.4", reach=7):
    """The ion-ion energy in Ry per atom, a ball: (5), doubled, over the number of atoms."""
    with ctx.workprec(ewald.PRECISION):
        return 2 * ewald.ewald_energy(crystal, Z, eta, reach) / len(crystal.positions)


def planes(a2, shells=10, tail=True):
    """(6) with the tail (7): I_hcp/2 - I_fcc in Ry per atom for layers with neighbours at distance sqrt(a2)."""
    with ctx.workprec(ewald.PRECISION):
        pi, a = arb.pi(), ewald.ball(a2).sqrt()
        area, distance, total = a**2 * arb(3).sqrt() / 2, a * ewald.ball(Fr(2, 3)).sqrt(), arb(0)
        for i in range(-shells, shells + 1):
            for j in range(-shells, shells + 1):
                if (i - j) % 3:
                    g = 4 * pi / a * ewald.ball(Fr(i * i + i * j + j * j, 3)).sqrt()
                    q = (-g * distance).exp()
                    total += (q**2 / (1 - q**2) - q**3 / (1 - q**3)) / g
        x = (-4 * pi * distance / a).exp()
        rest = 4 * a / pi * x**(shells + 1) / (1 - x)**2
        return 6 * pi * Z**2 / area * (ewald.widened(total, rest) if tail else total)


def same(name, x, y):
    if not x.overlaps(y):
        raise Bad(f"{name}: {x} and {y} do not overlap")


def narrow(name, x):
    lower, upper = ewald.ends(x)
    if upper - lower > 2 * RADIUS:
        raise Bad(f"{name}: the ball is wider than 2e-6 micro-Ry: {x}")
    return lower, upper


def enclose():
    """{"fcc", "hcp", "difference"}: ends in Ry per atom as fractions, after every comparison between routes. Raises Bad otherwise."""
    fcc, hcp, hexagonal = ewald.fcc(FCC_A2), ewald.hcp(HCP_A2, HCP_C2), fcc_hexagonal(FCC_A2 / 2)
    if not volume2(fcc) == volume2(hcp) == volume2(hexagonal) == Fr("101.306")**2:
        raise Bad("the volumes per atom differ")

    def energy(crystal):
        """At each eta, compared before the next crystal is computed."""
        balls = []
        for eta in ETAS:
            balls.append(per_atom(crystal, eta))
            same(f"{crystal.kind}, eta {ETAS[0]} and {eta}", balls[0], balls[-1])
        return balls[1]

    one, two = energy(fcc), energy(hcp)
    with ctx.workprec(ewald.PRECISION):
        difference = two - one
    layers = planes(HCP_A2)
    same("the difference from Ewald's sums and plane by plane", difference, layers)
    same("fcc in the cells of 1 and 3 atoms", one, energy(hexagonal))
    return {"fcc": narrow("fcc", one), "hcp": narrow("hcp", two), "difference": narrow("difference", difference),
            "planes": narrow("plane by plane", layers)}


def agrees(ends, stated, unit):
    """Is the stated decimal within one unit of its last digit of the whole interval?"""
    return stated - unit <= ends[0] and ends[1] <= stated + unit


def decimal(x, digits, up):
    """A fraction with this many decimals, rounded up or down."""
    n = x * 10**digits
    n = -(-n.numerator // n.denominator) if up else n.numerator // n.denominator
    whole, part = divmod(abs(n), 10**digits)
    return f"{'-' if n < 0 else ''}{whole}.{part:0{digits}d}"


def main(out=print):
    out(ASSUMES)
    try:
        found = enclose()
    except (Bad, ValueError) as e:
        out(f"NO RESULT  {e}")
        return 1
    for name, label in (("fcc", "I_fcc, 1 atom per cell"), ("hcp", "I_hcp/2, 2 atoms per cell")):
        out(f"{label}: [{decimal(found[name][0], 18, False)}, {decimal(found[name][1], 18, True)}] Ry per atom")
    for name, label in (("difference", "Ewald"), ("planes", "plane by plane")):
        low, high = (10**6 * x for x in found[name])
        out(f"I_hcp/2 - I_fcc, {label}: [{decimal(low, 12, False)}, {decimal(high, 12, True)}] micro-Ry per atom")
    out(f"agreed: eta = {', '.join(ETAS)} per bohr; fcc in the cells of 1 and 3 atoms; Ewald and plane by plane")
    if not agrees([10**6 * x for x in found["difference"]], FLOAT, Fr(1, 10**5)):
        out(f"STOP  the float value {float(FLOAT)} micro-Ry known before is not in its last digit")
        return 1
    out(f"the float value known before, {float(FLOAT)} micro-Ry, agrees in its printed digits")
    return 0


if __name__ == "__main__":
    sys.exit(main())
