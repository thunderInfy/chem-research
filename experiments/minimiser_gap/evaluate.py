"""Constants of notes/minimiser-from-interval.md for fcc argon, fcc helium and hcp helium, in balls.

Takes the two ends of the energy and the bounds of the trial operator from the records on main; computes everything else from the
lattice and the potential alone. It does not run the certificates again: what the records say is an input here.

    python -I evaluate.py            print the table
    python -I evaluate.py --write    write results.json too
"""
import json
import sys
from collections import Counter
from dataclasses import dataclass
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal
from fractions import Fraction as Fr
from pathlib import Path

from flint import arb, ctx, fmpq

ctx.prec = 128
HERE = Path(__file__).resolve().parent
RECORDS = HERE.parent
PI = arb.pi()


def ball(x):
    return arb(fmpq(x.numerator, x.denominator)) if isinstance(x, Fr) else arb(x)


def above(x):
    """The exact upper end of a ball."""
    if not x.is_finite():
        raise ValueError("not a number")
    return x.upper()


def below(x):
    return -above(-x)


@dataclass(frozen=True)
class Crystal:
    """|G|^2 = kappa N(g) for integers g; n pairs of electrons and `atoms` ions per cell of volume omega."""
    name: str
    kind: str
    edge2: Fr            # the square of the cubic edge (fcc) or of a (hcp), bohr^2
    omega: Fr
    atoms: int
    n: int
    Z: int
    r: Fr
    C1: Fr               # Ha, like C2
    C2: Fr
    heat: Fr             # t_0 of Lemma 3: any positive number is allowed
    nonlocal_blocks: tuple = ()     # symmetric blocks of h; only their sign is used
    bound: int = 4000               # the finite sums take N(g) <= bound; the potential must have died out there

    @property
    def kappa(self):
        return 4 * PI**2 / ball(self.edge2) if self.kind == "fcc" else PI**2 / (6 * ball(self.edge2))

    def norm(self, g):
        if self.kind == "fcc":
            a, b, c = -g[0] + g[1] + g[2], g[0] - g[1] + g[2], g[0] + g[1] - g[2]
            return a * a + b * b + c * c
        return 32 * (g[0] * g[0] + g[0] * g[1] + g[1] * g[1]) + 9 * g[2] * g[2]

    def phase(self, g):
        """Twelfths of a turn modulo 12, up to sign: the structure factor is atoms * cos of it."""
        if self.kind == "fcc":
            return 0
        t = (4 * g[0] + 8 * g[1] + 3 * g[2]) % 12
        return min(t, 12 - t)

    @property
    def cell_radius(self):
        """Half the sum of the lengths of the basis vectors: no point of the cell centred at 0 is farther away."""
        units = 3 * arb(3).sqrt() / 2 if self.kind == "fcc" else (2 * arb(32).sqrt() + 3) / 2
        return units * self.kappa.sqrt()

    def reach(self, bound):
        """Integers with |g_i| <= reach contain all N(g) <= bound: g_i is the product of G with a basis vector a_i of the lattice over
        2 pi, so g_i^2 <= |G|^2 max|a_i|^2/(4 pi^2) = bound * (1/2 for fcc; at most 1/9 for hcp)."""
        r = 0
        while (2 if self.kind == "fcc" else 9) * r * r <= bound:
            r += 1
        return r


FCC_AR = Crystal("ar", "fcc", Fr("10.04")**2, Fr("10.04")**3 / 4, 1, 4, 8, Fr("0.4"), Fr("-7.1"), Fr(0), Fr(1),
                 (((Fr("10.24948699"), Fr("-2.16984522")), (Fr("-2.16984522"), Fr("5.60251627"))), ((Fr("4.97880101"),),)))
FCC_HE = Crystal("fcc", "fcc", Fr("7.4")**2, Fr("7.4")**3 / 4, 1, 1, 2, Fr("0.2"), Fr("-9.11202340"), Fr("1.69836797"), Fr(1, 2))
HCP_HE = Crystal("hcp", "hcp", Fr("27.38"), Fr("202.612"), 2, 2, 2, Fr("0.2"), Fr("-9.11202340"), Fr("1.69836797"), Fr(1, 2), bound=16000)
CRYSTALS = (FCC_AR, FCC_HE, HCP_HE)


def positive_semidefinite(block):
    """Sylvester for 1 x 1 and 2 x 2."""
    if len(block) == 1:
        return block[0][0] >= 0
    (a, b), (c, d) = block
    return b == c and a > 0 and a * d - b * c > 0


class Sums:
    """Upper bounds of the lattice sums over G != 0. Finite part N(g) <= bound, and a tail: if phi decreases, the sum over |G| > R is at
    most omega/(8 pi^3) times the integral of 4 pi (r + rho)^2 phi(r) over r > R - 2 rho, rho = cell_radius."""

    def __init__(self, cr, bound=None):
        bound = bound or cr.bound
        self.cr, m = cr, cr.reach(bound)
        count = Counter()
        for a in range(-m, m + 1):
            for b in range(-m, m + 1):
                for c in range(-m, m + 1):
                    size = cr.norm((a, b, c))
                    if 0 < size <= bound:
                        count[size, cr.phase((a, b, c))] += 1
        self.stars = [(cr.kappa * size, phase, times) for (size, phase), times in sorted(count.items())]
        norms = Counter()
        for (size, _), times in count.items():
            norms[size] += times
        self.norms = [(cr.kappa * size, times) for size, times in sorted(norms.items())]
        self.R = (cr.kappa * bound).sqrt()
        self.rho = cr.cell_radius
        self.start = self.R - 2 * self.rho
        if not self.start > 0:
            raise ValueError("the bound is too small")
        self.h = 8 * PI / ball(cr.omega)             # h_G = h/|G|^2
        self.fourth = self.tail_fourth()

    def tail_fourth(self):
        """Of 1/|G|^4."""
        a, rho = self.start, self.rho
        return ball(self.cr.omega) / (2 * PI**2) * (1 / a + rho / a**2 + rho**2 / (3 * a**3))

    def tail_gauss(self, c):
        """Of exp(-c |G|^2): the integral of r^2 exp(-c r^2) over r > a is at most (a/(2c) + 1/(4 c^2 a)) exp(-c a^2)."""
        a = self.start
        return ball(self.cr.omega) / (2 * PI**2) * (1 + self.rho / a)**2 * (a / (2 * c) + 1 / (4 * c * c * a)) * (-c * a * a).exp()

    def sigma4(self):
        """Sum of h_G/|G|^2."""
        return above(self.h * (sum((times / g2**2 for g2, times in self.norms), arb(0)) + self.fourth))

    def S(self, p2):
        """Sum of h_G min(1, 4 p^2/|G|^2)."""
        four = 4 * above(p2)
        total = sum((times / g2 * min(arb(1), above(four / g2)) for g2, times in self.norms), arb(0))
        return above(self.h * (total + four * self.fourth))

    def local(self):
        """Sum of |V_G|."""
        cr = self.cr
        r, c1, c2 = ball(cr.r), ball(cr.C1), ball(cr.C2)
        cube = (2 * PI)**arb("1.5") * r**3
        total = arb(0)
        for g2, phase, times in self.stars:
            q2 = g2 * r * r
            factor = abs((PI * phase / 6).cos()) * cr.atoms
            total += times * factor * abs((-q2 / 2).exp() * (-4 * PI * cr.Z / g2 + cube * (c1 + c2 * (3 - q2))))
        a2 = self.start**2
        q2 = a2 * r * r
        if not q2 > 1:                               # (3 + q^2) exp(-q^2/4) decreases for q^2 > 1
            raise ValueError("the bound is too small")
        largest = 4 * PI * cr.Z / a2 + cube * (abs(c1) + abs(c2) * (3 + q2))
        # exp(-q^2/2)(...) <= largest * exp(-q0^2/4) * exp(-q^2/4), q0 at the start
        total += cr.atoms * largest * (-q2 / 4).exp() * self.tail_gauss(r * r / 4)
        return above(2 / ball(cr.omega) * total)

    def depth(self):
        """g_-: minus the periodic Coulomb kernel is at most this."""
        t = ball(self.cr.heat)
        total = sum((times / g2 * (-t * g2).exp() for g2, times in self.norms), arb(0))
        return above(self.h * (t + total + self.tail_gauss(t) / self.start**2))

    def L2_form(self, p2, parts=(1, 2, 3, 4, 6, 9, 16, 30)):
        """Second route: [sum_G (|G|^2+alpha^2)^-2 / omega]^(1/2) (p^2 + alpha^2) sqrt(8 pi)/|G_min|, the least over some alpha^2."""
        best = None
        for part in parts:
            a2 = above(p2) / part
            lattice = 1 / a2**2 + sum((times / (g2 + a2)**2 for g2, times in self.norms), arb(0)) + self.fourth
            x = above((lattice / ball(self.cr.omega)).sqrt() * (p2 + a2) * (8 * PI / self.norms[0][0]).sqrt())
            best = x if best is None or x < best else best
        return best


def records(cr, folder=RECORDS):
    """(lower, upper, upper bound of level n, lower bound of level n+1, rounding of the potential): levels of the trial operator, all k."""
    if cr.name == "ar":
        r = json.loads((folder / "gaproute_bands/results/ar-fine-join.json").read_text())
        gap = r["trial_gap"]["w0"]                   # the operator with the full potential of s: no rounding
        return Fr(r["lower"]), Fr(r["upper"]), ball(Fr(gap["lambda_4_at_most"])), ball(Fr(gap["lambda_5_at_least"])), arb(0)
    r = json.loads((folder / f"gaproute/results/{cr.name}.json").read_text())
    tau = above(ball(Fr(r["tau"])) * (1 + arb(2)**-40))      # a decimal of a float is rounded
    return Fr(r["lower"]), Fr(r["upper"]), -arb(r["mu"]) / (1 + arb(r["eps"])), ball(Fr(r["beta"])), tau


def evaluate(cr, record=None, bound=None):
    """Every constant of the note for one crystal: {name: ball}, upper or lower ends as the note says."""
    lower, upper, top, bottom, tau = record or records(cr)
    w = ball(upper - lower)
    if not w > 0:
        raise ValueError("the interval is empty")
    if not all(positive_semidefinite(b) for b in cr.nonlocal_blocks):
        raise ValueError("V_nl is not >= 0: add a bound of its negative part to K")
    s = Sums(cr, bound)
    V, depth, sigma4 = s.local(), s.depth(), s.sigma4()
    K = above(V + 2 * cr.n * depth)
    low, high = below(bottom - tau), above(top + tau)        # levels of the operator with V + W_s itself
    root = (2 * w).sqrt()

    def shift(t):
        return above(root * s.S(t + K).sqrt())

    if not high + K > 0:
        raise ValueError("Theorem 4 needs a level above -K")
    down = shift(low)
    t = above(high + 2 * shift(high))
    if not t > high + shift(t):
        raise ValueError("no fixed point found")
    for _ in range(6):                                       # every t with t > high + shift(t) is a bound
        new = above(high + shift(t) * (1 + arb(2)**-20))
        if not new > high + shift(new):
            break
        t = new
    top_star, bottom_star = above(t), below(low - down)
    g = below(bottom_star - top_star)
    if not g > 0:
        raise ValueError("no gap is left")
    n = cr.n
    bounded = above(2 * ((2 * n * w / g).sqrt() + w / g))
    c = 2 * (bottom_star + K + 1) / g
    kinetic = above(2 * (2 * (c * w / 2 * n * (top_star + K + 1)).sqrt() + c * w / 2))
    p2 = above(low + K)
    return {"w": w, "density_distance": above(root), "sum_V": V, "depth": depth, "K": K, "sigma4": sigma4,
            "a": above(root), "b": above(root * sigma4),
            "p2": p2, "form_coulomb_min": above(root * s.S(p2).sqrt()), "form_coulomb_linear": above(root * 2 * (sigma4 * p2).sqrt()),
            "form_L2": above(root * s.L2_form(p2)),
            "trial_top": high, "trial_bottom": low, "trial_gap": below(low - high),
            "top": top_star, "bottom": bottom_star, "gap": g, "states_HS2": above(w / g), "bounded_A": bounded, "kinetic_A": kinetic}


LOWER_ENDS = ("trial_bottom", "trial_gap", "bottom", "gap")


def decimal(x, up, digits=6):
    """A decimal on the safe side of the exact end x."""
    man, exp = (above(x) if up else below(x)).man_exp()
    q = Fr(int(man)) * Fr(2)**int(exp)
    return str(Context(prec=digits, rounding=ROUND_CEILING if up else ROUND_FLOOR).divide(Decimal(q.numerator), Decimal(q.denominator)))


def table(values):
    return {name: {key: decimal(x, key not in LOWER_ENDS) for key, x in v.items()} for name, v in values.items()}


def main():
    t = table({cr.name: evaluate(cr) for cr in CRYSTALS})
    for key in t["ar"]:
        print(f"{key:20s}" + "".join(f"{t[c.name][key]:>16s}" for c in CRYSTALS))
    if "--write" in sys.argv[1:]:
        (HERE / "results.json").write_text(json.dumps(t, indent=1) + "\n")


if __name__ == "__main__":
    main()
