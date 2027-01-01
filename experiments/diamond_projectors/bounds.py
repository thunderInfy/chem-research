"""Two bounds for the separable GTH projectors of diamond, in balls (python-flint). Proofs: notes/gap-route-projectors-diamond.md.

    uv run python experiments/diamond_projectors/bounds.py            print the tables
    uv run python experiments/diamond_projectors/bounds.py --write    and write record.json next to this file

curvature()       C2 with d^2/dt^2 <f, V_nl(k + t xi) f> <= C2 |f|^2 for every k, every unit xi, every f        (Theorem 1)
g.error(w, d, K)  e with |V_nl(k) - V~(k)| <= e for every k of the wedge w, Taylor degree d, waves |G| <= K      (Theorem 2)
g.split(w, d, K)  another bound of the same kind, kept and omitted rows apart                                      (Theorem 2')

`g` is a private copy of the argon program, ../gaproute_projectors/bounds.py, with the constants of diamond. What depends on the second atom is
written here and put into that copy: `norm2`, `tail` and `shell_tail`. The wedges, the mesh, the Gamma functions, the Cholesky factorisation and
the rules that make e out of those three numbers are the argon ones, unchanged. The argon functions that hold for argon only raise Bad in the copy.
The argon file and other imports of it are not touched.

Units Ry and bohr. Every number that enters a bound is an integer, a fraction or a ball; the two floats of the argon program remain (the guess
of an eigenvalue, which a Cholesky factorisation then proves, and the CPU time).
"""
import functools
import importlib.util
import json
import sys
import time
from fractions import Fraction as Fr
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("projector_bounds_for_diamond", HERE.parent / "gaproute_projectors" / "bounds.py")
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)
arb, ball, upper, need, Bad = g.arb, g.ball, g.upper, g.need, g.Bad

ATOMS, BANDS, TARGET = 2, 4, Fr(1, 10**10)                         # atoms per cell; occupied bands n; the target for 4 n e, Ry
g.A = Fr("3.566810") / Fr("0.529177210903")                        # the lattice constant in angstrom over the bohr radius
R, H = Fr("0.30455321"), 2 * Fr("9.52284179")                      # GTH-PADE-q4 of carbon: one s projector, h in Ry; no p projector
g.CHANNELS = ((0, R, ((H / 2,),)),)                                # in Hartree, as the argon program wants it
g.BANDS = BANDS
WEIGHTS = tuple(Fr(j, 32) for j in range(8, 32))                   # alpha = s / (2 r^2) for these s < 1: each of them gives a valid bound


def same(alpha):
    """sigma >= sum over the lattice vectors R != 0 of exp(-alpha |R|^2 / 2): terms of one atom with its own images."""
    return g.shells((-ball(alpha * g.A**2 / 4)).exp())


def between(alpha):
    """sigma' >= sum over D = R + r_a - r_b, a != b, of exp(-alpha |D|^2 / 2). |D|^2 = (8j + 3) a^2 / 16, j = 0, 1, ...: 4 vectors for j = 0,
    at most 16 j + 8 for j >= 1 (Lemma 1')."""
    t = (-ball(alpha * g.A**2 / 4)).exp()
    need(t < 1, "the images do not decay")
    return upper((-ball(3 * alpha * g.A**2 / 32)).exp() * (4 + 16 * t / (1 - t)**2 + 8 * t / (1 - t)))


def least(values):
    out, *rest = values
    for x in rest:
        out = out.min(x)
    return upper(out)


def spread(f, h, images):
    """>= |sum over the displacements| for two functions centred on their own atoms: images(alpha) N(f) N(h) with the best of the alphas."""
    alphas = [s / (2 * R * R) for s in WEIGHTS]
    return least([arb(upper(images(x) * (g.inner(f, f, x) * g.inner(h, h, x)).sqrt())) for x in alphas])


def moment(power):
    """z^power p, with p the projector about its own atom."""
    return g.times_z(g.projector(0, 0, 0, R), power)


# --- Theorem 1 ------------------------------------------------------------------------------------------------------------------------------

def top_level(B):
    """As the argon function, which adds 1e-8 to its guess; the balls between the two atoms are wider than that. Here the step is doubled until
    the Cholesky factorisation, which is the proof, goes through."""
    n = B.nrows()
    guess = g.top_level(g.arb_mat(n, n, [B[i, j].mid() for i in range(n) for j in range(n)]))
    for step in range(20):
        level = guess + Fr(2**step, 10**8)
        try:
            g.cholesky(g.arb_mat(n, n, [(ball(level) if i == j else arb(0)) - B[i, j] for i in range(n) for j in range(n)]))
            return level
        except Bad:
            pass
    raise Bad("no level found")


def gram():
    """The real form [[Re, -Im], [Im, Re]] of Z* Z, Z = (Z_0, Z_1, Z_2) with one column for each atom: 12 x 12 balls that hold it for every k.
    Index: (real or imaginary part, atom, power of z)."""
    f = [moment(j) for j in range(3)]
    own = [[spread(x, y, same) for y in f] for x in f]
    other = [[spread(x, y, between) for y in f] for x in f]
    index = list(product(range(2), range(ATOMS), range(3)))
    return g.arb_mat(12, 12, [(g.inner(f[i], f[j]) if (c, a) == (c1, a1) else arb(0)) + arb(0, (own if a == a1 else other)[i][j])
                              for c, a, i in index for c1, a1, j in index])


def curvature():
    """C2 for all k and all xi at once."""
    M = [[arb(0)] * 12 for _ in range(12)]
    for i, j, c in g.TERMS:
        for block in range(4):
            M[3 * block + i][3 * block + j] += c * ball(H)
    low = g.cholesky(gram())
    return top_level(low.transpose() * g.arb_mat(M) * low)


# --- Theorem 2: the three numbers that the second atom changes --------------------------------------------------------------------------------

def norm2(power=0, factor=1, weighted=True):
    """>= max over all k of || B(k) ||^2, B the two columns of factor * z^power * p, times h^(1/2) if weighted."""
    f = moment(power)
    return upper(factor * factor * (g.inner(f, f) + spread(f, f, same) + spread(f, f, between)) * (ball(H) if weighted else 1))


def density(y):
    """Phi(y) = |F(q)|^2 at |q|^2 = y, for one atom."""
    return 8 * arb.pi() * arb.pi().sqrt() * ball(R)**3 * (-ball(R * R) * y).exp()


def tail(reach, weighted=True):
    """>= || the rows |G| > reach of P(k) h^(1/2) ||^2 for every k of the wedges (Lemma 2)."""
    y = ball(reach) - g.farthest()
    need(y > 0, "the sphere does not contain the zone")
    y = y * y
    b = 3 / (2 * y)
    need(b < ball(R * R), "the tail does not decrease yet")
    images = g.shells((-ball(g.A**2 / 8) / b).exp())
    total = ATOMS * density(y) * (b * y).exp() * (ball(H) if weighted else 1)
    return upper(total * (1 + images) / (8 * arb.pi() * arb.pi().sqrt() * b * b.sqrt()))


def shell_tail(reach, far=36):
    """The same, shell by shell up to `far`, and tail(far) beyond."""
    need(ball(reach) > g.farthest() and reach < far, "the sphere does not contain the zone, or is too large")
    counts, total = g.shell_counts(far), arb(0)
    for n in range(len(g.shell_counts(reach)), len(counts)):
        if counts[n]:
            G = g.unit() * arb(n).sqrt()
            total += counts[n] * ATOMS * ball(H) * (density((G - g.farthest())**2) + density(G * G)) / 2
    return upper(total / g.omega() + tail(far))


# --- the private copy: what is replaced, and what may not be called ---------------------------------------------------------------------------

def refuse(name):
    def call(*_, **__):
        raise Bad(f"{name} of the argon program does not hold for diamond")
    return call


def scalar(w, d, reach, rounding=0, rows=None, rule=g.scalar):
    """As the argon function, whose default for `rows` is the argon tail, bound when that file was read."""
    return rule(w, d, reach, rounding, rows or g.tail)


def room(w, d, reach, target=TARGET, rule=g.room):
    return rule(w, d, reach, target)


@functools.cache
def counted(A, reach, rule=g.shell_counts):
    """A is in the key: the counts depend on the lattice constant."""
    return rule(reach)


NOT_FOR_DIAMOND = ("curvature", "columns", "images", "density", "size_of", "largest", "small_enough", "lower", "excluded", "omitted", "tables", "main")
for name in NOT_FOR_DIAMOND:
    assert callable(getattr(g, name))
    setattr(g, name, refuse(name))
del g.ALPHA
g.norm2, g.tail, g.shell_tail, g.scalar, g.room = norm2, tail, shell_tail, scalar, room
g.shell_counts = lambda reach: counted(g.A, reach)


def split(d, reach):
    return g.most(g.split(w, d, reach) for w in g.WEDGES)


def passes(x):
    x, target = 4 * BANDS * arb(x), ball(TARGET)
    need(x < target or x > target, "too close to the target to decide")
    return bool(x < target)


def least_room(d, reach):
    """The room for rounding by Theorem 2 and by Theorem 2', each the smallest over the wedges and proved to be positive: digits() prints |x|."""
    rooms = [g.room(w, d, reach) for w in g.WEDGES]
    need(all(x > 0 for pair in rooms for x in pair), "no room for rounding")
    return [-g.most(-pair[i] for pair in rooms) for i in (0, 1)]


# --- the symmetry ---------------------------------------------------------------------------------------------------------------------------

def symmetry(atoms):
    """{translation t: number of operations} over the 48 signed permutations T with T r_a = r_pi(a) + t modulo the lattice, and the number of
    those with 2t a lattice vector, so that chi(G) = exp(-i G.t) is a sign for every G. Lengths in a / 8, so in integers; t modulo a."""
    def lattice(v):
        return all(x % 4 == 0 for x in v) and sum(v) % 8 == 0
    found, signs = {}, 0
    for order, sign in product(permutations(range(3)), product((1, -1), repeat=3)):
        image = [tuple(s * r[i] for s, i in zip(sign, order)) for r in atoms]
        for pi in permutations(range(len(atoms))):
            t = tuple(x - y for x, y in zip(image[0], atoms[pi[0]]))
            if all(lattice([x - y - z for x, y, z in zip(image[a], atoms[pi[a]], t)]) for a in range(len(atoms))):
                t = tuple(x % 8 for x in t)
                found[t] = found.get(t, 0) + 1
                signs += lattice([2 * x for x in t])
                break
    return found, signs


BOND, SITE = ((1, 1, 1), (-1, -1, -1)), ((0, 0, 0), (2, 2, 2))     # the origin at the middle of a bond, or at an atom


# --- the tables -----------------------------------------------------------------------------------------------------------------------------

CHOICE = (11, 28)                                                  # (d, K_p), see section 5 of the note


def tables():
    digits, C2 = g.digits, curvature()
    f = moment(0)
    out = {"a, bohr (rounded up)": digits(ball(g.A), 12), "C2": digits(ball(C2), 8), "norm of P h^(1/2)": digits(arb(norm2()).sqrt(), 6),
           "pairs, norm of P: same atom, two atoms": [digits(spread(f, f, same)), digits(spread(f, f, between))],
           "k_max": digits(g.farthest()), "rho": {w: digits(g.unit() * ball(g.centre(w)[1]).sqrt()) for w in g.WEDGES}, "mesh": []}
    for m in range(1, 9):
        L = g.most(g.chord(w, m) for w in g.WEDGES)
        out["mesh"].append({"m": m, "cells": 3 * m**3, "points": g.points(m), "L": digits(L), "loss (1 + C2/2) L": digits((1 + ball(C2) / 2) * L)})
    out["Taylor, |G| <= 36"] = []
    for d in range(6, 14):
        e = [g.error(w, d, 36) for w in g.WEDGES]
        f = moment(d + 1)
        pairs = spread(f, f, between) / g.inner(f, f)
        out["Taylor, |G| <= 36"].append({"d": d, "e": digits(g.most(x["e"] for x in e)), "e_P": digits(g.most(x["e_P"] for x in e)),
                                         "4 n e": digits(16 * g.most(x["e"] for x in e)), "two atoms, relative to the integral": digits(pairs)})
    out["tail of P h^(1/2)"] = {str(r): digits(arb(tail(r)).sqrt()) for r in (20, 22, 24, 26, 28, 30)}
    out["smallest whole K_p that passes, by each theorem"] = []
    for d in (10, 11, 12):
        row = {"d": d}
        for name, rule in (("Theorem 2", g.worst), ("Theorem 2'", split)):
            r = next(r for r in range(18, 36) if passes(rule(d, r)))
            row[name] = {"K_p": r, "waves": g.waves(r), "4 n e": digits(16 * rule(d, r)), "4 n e at K_p - 1": digits(16 * rule(d, r - 1))}
        out["smallest whole K_p that passes, by each theorem"].append(row)
    d, K = CHOICE
    out["choice"] = {"d": d, "K_p": K, "waves": g.waves(K), "e, Theorem 2": digits(g.worst(d, K)), "4 n e, Theorem 2": digits(16 * g.worst(d, K)),
                     "e, Theorem 2'": digits(split(d, K)), "4 n e, Theorem 2'": digits(16 * split(d, K)),
                     "room for rounding, Theorems 2 and 2'": [digits(x, down=True) for x in least_room(d, K)]}
    out["symmetry"] = {name: {"operations": sum(found.values()), "with chi a sign": signs, "translations mod a, in a/8": sorted(map(list, found))}
                       for name, (found, signs) in (("origin at the middle of a bond", symmetry(BOND)), ("origin at an atom", symmetry(SITE)))}
    return out


def main(words):
    if words not in ([], ["--write"]):
        raise SystemExit(__doc__)
    begin = time.process_time()
    g.ctx.prec = g.PREC
    out = tables()
    out["CPU s"] = round(time.process_time() - begin, 1)
    text = json.dumps(out, indent=1)
    print(text)
    if words:
        (HERE / "record.json").write_text(text + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
