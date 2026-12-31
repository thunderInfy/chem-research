"""Two bounds for the separable GTH projectors of fcc argon, in balls (python-flint). Proofs: notes/gap-route-projectors.md.

    uv run python experiments/gaproute_projectors/bounds.py            print the tables
    uv run python experiments/gaproute_projectors/bounds.py --write    and write record.json next to this file

curvature()       C2 with d^2/dt^2 <f, V_nl(k + t xi) f> <= C2 |f|^2 for every k, every unit xi, every f        (Theorem 1)
error(w, d, K)    e with |V_nl(k) - V~(k)| <= e for every k of the wedge w, Taylor degree d, waves |G| <= K      (Theorem 2)

Units Ry and bohr. Every number that enters a bound is a fraction or a ball; the one float (the guess in `top_level`) is verified in balls.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from flint import arb, arb_mat, ctx, fmpq  # noqa: E402

PREC = 192
A, BANDS = Fr("10.04"), 4                                       # lattice constant of the cubic cell, bohr; occupied bands
# (l, r_l in bohr, h in Hartree): GTH-PADE-q8 of argon, as in ../rhfnonlocal/estimate.py
CHANNELS = ((0, Fr("0.31738081"), ((Fr("10.24948699"), Fr("-2.16984522")), (Fr("-2.16984522"), Fr("5.60251627")))),
            (1, Fr("0.35161921"), ((Fr("4.97880101"),),)))
# V'' = sum of c |z^i p> h <z^j p| over the terms (i, j, c): each derivative of a projector is a factor -iz
TERMS = ((1, 1, 2), (2, 0, -1), (0, 2, -1))
L, X, W, K, U = ((Fr(1, 2),) * 3, (Fr(1), Fr(0), Fr(0)), (Fr(1), Fr(1, 2), Fr(0)), (Fr(3, 4), Fr(3, 4), Fr(0)), (Fr(1), Fr(1, 4), Fr(1, 4)))
O = (Fr(0),) * 3
WEDGES = {"OLKW": (O, L, K, W), "OLUW": (O, L, U, W), "OXUW": (O, X, U, W)}                   # in units of 2 pi / a


class Bad(Exception):
    """Nothing is proved."""


def need(condition, text):
    if not bool(condition):
        raise Bad(text)


def ball(x):
    return arb(fmpq(x.numerator, x.denominator)) if isinstance(x, Fr) else arb(x)


def upper(x):
    need(x.is_finite(), "not a number")
    return x.abs_upper()


def unit():
    return 2 * arb.pi() / ball(A)


def omega():
    return ball(A)**3 / 4


# --- functions in real space: polynomial times exp(-|x|^2 / (2 r^2)) ----------------------------------------------------------------------

def half_gamma(n):
    """Gamma(n / 2)."""
    return arb.gamma_fmpq(fmpq(n, 2))


def projector(l, i, m, r):
    """The normalised GTH projector (i = 0 or 1): (r, {(a, b, c): coefficient of x^a y^b z^c})."""
    n = 2 * l + 4 * i + 3                                                   # integral of |x|^(2l + 4i) exp(-x^2 / r^2): Gamma(n/2) r^n / 2
    c = (2 / (ball(r)**n * half_gamma(n))).sqrt()
    c *= (arb(2 * l + 1) / (4 * arb.pi())).sqrt()                           # Y_00, or Y_1m = sqrt(3 / 4 pi) x_m / |x|
    e = [0, 0, 0]
    if l:
        e[m] = 1
    if i == 0:
        return r, {tuple(e): c}
    return r, {tuple(e[b] + 2 * (a == b) for b in range(3)): c for a in range(3)}


def columns():
    """The projectors with the matrix h (Ry) that joins them: [(l, m, i, function)], and h as a list of lists of fractions."""
    out = [(l, m, i, projector(l, i, m, r)) for l, r, h in CHANNELS for m in range(2 * l + 1) for i in range(len(h))]
    H = [[2 * dict((c[0], c[2]) for c in CHANNELS)[l][i][j] if (l, m) == (l1, m1) else Fr(0) for l1, m1, j, _ in out] for l, m, i, _ in out]
    return out, H


def times_z(f, power):
    return f[0], {(a, b, c + power): x for (a, b, c), x in f[1].items()}


def inner(f, g, alpha=0):
    """Integral of f g exp(2 alpha |x|^2) over R^3, a product of Gamma functions for each pair of monomials."""
    beta = ball(1 / (2 * f[0]**2) + 1 / (2 * g[0]**2) - 2 * alpha)
    need(beta > 0, "the weight grows too fast")
    total = arb(0)
    for p, x in f[1].items():
        for q, y in g[1].items():
            s = [i + j for i, j in zip(p, q)]
            if not any(i % 2 for i in s):
                total += x * y * half_gamma(s[0] + 1) * half_gamma(s[1] + 1) * half_gamma(s[2] + 1) / beta.sqrt()**(sum(s) + 3)
    return total


ALPHA = 1 / (4 * max(r for _, r, _ in CHANNELS)**2)


def shells(t):
    """>= the sum of t^(j) over the lattice vectors R != 0, |R|^2 = j a^2 / 2: at most 57 j^2 of them for each j."""
    need(2 * t < 1, "the images do not decay")
    return upper(57 * t * (1 + t) / (1 - t)**3)


def images():
    """sigma >= sum over R != 0 of exp(-alpha |R|^2 / 2) (Lemma 1)."""
    return shells((-ball(ALPHA * A * A / 4)).exp())


# --- Theorem 1 ------------------------------------------------------------------------------------------------------------------------------

def cholesky(G):
    """Lower triangular with L L^T = G for every symmetric matrix in the ball matrix G; Bad unless all of them are positive definite."""
    n = G.nrows()
    out = arb_mat(n, n)
    for j in range(n):
        d = G[j, j] - sum((out[j, k] * out[j, k] for k in range(j)), arb(0))
        need(d > 0, "not positive definite")
        out[j, j] = d.sqrt()
        for i in range(j + 1, n):
            out[i, j] = (G[i, j] - sum((out[i, k] * out[j, k] for k in range(j)), arb(0))) / out[j, j]
    return out


def top_level(B):
    """A fraction above the largest eigenvalue of every symmetric matrix in B: a guess in floats, then proved by a Cholesky factorisation."""
    n = B.nrows()
    guess = np.linalg.eigvalsh(np.array([[float((B[i, j] + B[j, i]).mid()) / 2 for j in range(n)] for i in range(n)]))[-1]
    level = Fr(math.ceil(guess * 10**8) + 1, 10**8)
    cholesky(arb_mat(n, n, [(ball(level) if i == j else arb(0)) - B[i, j] for i in range(n) for j in range(n)]))
    return level


def curvature():
    """C2 for all k and all xi at once."""
    cols, h = columns()
    p, sigma = len(cols), images()
    f = [times_z(c[3], power) for power in range(3) for c in cols]
    size = [inner(x, x, ALPHA).sqrt() for x in f]
    G = arb_mat(3 * p, 3 * p, [inner(x, y) + arb(0, upper(sigma * size[i] * size[j])) for i, x in enumerate(f) for j, y in enumerate(f)])
    M = [[arb(0)] * (3 * p) for _ in range(3 * p)]
    for a, b, c in TERMS:
        for i in range(p):
            for j in range(p):
                M[a * p + i][b * p + j] += c * ball(h[i][j])
    low = cholesky(G)
    return top_level(low.transpose() * arb_mat(M) * low)


# --- Theorem 2 ------------------------------------------------------------------------------------------------------------------------------

def largest(S, h):
    """>= the largest eigenvalue of h^(1/2) S h^(1/2), for h, S >= 0 of size 1 or 2."""
    need(all(h[i][i] > 0 for i in range(len(h))), "h is not positive")
    if len(h) == 1:
        return upper(S[0][0] * h[0][0])
    need(h[0][0] * h[1][1] - h[0][1] * h[1][0] > 0, "h is not positive")
    trace = sum(S[i][j] * h[j][i] for i in range(2) for j in range(2))
    det = (S[0][0] * S[1][1] - S[0][1] * S[1][0]) * (h[0][0] * h[1][1] - h[0][1] * h[1][0])
    return upper((trace + arb(upper(trace * trace - 4 * det)).sqrt()) / 2)


def remainder(d, distance):
    """|exp(-iy) - its Taylor polynomial of degree d| <= |y|^(d+1) / (d+1)!, y = distance * z: (power of z, factor)."""
    return d + 1, distance**(d + 1) / math.factorial(d + 1)


def norm2(power=0, factor=1, weighted=True):
    """>= max over all k of || B(k) ||^2, B the columns of the functions factor * z^power * p_i, times h^(1/2) if weighted."""
    best, sigma = arb(0), images()
    for l, r, h in CHANNELS:
        f = [times_z(projector(l, i, 2, r), power) for i in range(len(h))]
        S = [[inner(x, y) + sigma * inner(x, y, ALPHA) for y in f] for x in f]
        w = [[2 * ball(x) for x in row] for row in h] if weighted else [[arb(i == j) for j in range(len(h))] for i in range(len(h))]
        best = best.max(largest(S, w))
    return upper(factor * factor * best)


def tail(reach, weighted=True):
    """>= || the rows |G| > reach of P(k) h^(1/2) ||^2 for every k of the wedges."""
    farthest = max(sum(x * x for x in k) for w in WEDGES.values() for k in w)
    y = ball(reach) - unit() * ball(farthest).sqrt()
    need(y > 0, "the sphere does not contain the zone")
    y, total = y * y, arb(0)
    b = 3 / (2 * y)
    images_of_b = shells((-ball(A * A / 8) / b).exp())
    for l, r, h in CHANNELS:
        r2, x = ball(r * r), ball(r * r) * y
        if l == 0:
            need(x > 3 and 2 * r2 / (x - 3) < r2 - b, "the tail does not decrease yet")
            value = 32 * ball(r)**3 * (1 + 4 * (3 - x) * (3 - x) / 15) / (4 * arb.pi())
            size = largest([[arb(1), arb(0)], [arb(0), arb(1)]], [[2 * ball(z) for z in row] for row in h])
        else:
            need(1 / y < r2 - b, "the tail does not decrease yet")
            value = 64 * ball(r)**5 / 3 * y * 3 / (4 * arb.pi())
            size = 2 * ball(h[0][0])
        total += value * arb.pi()**2 * arb.pi().sqrt() * (b * y - x).exp() * (size if weighted else 1)
    # sum over G of exp(-b |G+k|^2) <= omega (pi / b)^(3/2) (1 + images) / (2 pi)^3; the omega cancels that of |P|^2
    return upper(total * (1 + images_of_b) / (8 * arb.pi() * arb.pi().sqrt() * b * b.sqrt()))


def centre(w):
    """The centroid or the midpoint of an edge, whichever is nearest to its farthest corner; and that squared distance."""
    t = WEDGES[w]
    options = [tuple(sum(x) / 4 for x in zip(*t))] + [tuple((x + y) / 2 for x, y in zip(a, b)) for a, b in combinations(t, 2)]
    return min(((c, max(sum((x - y)**2 for x, y in zip(c, k)) for k in t)) for c in options), key=lambda z: z[1])


def error(w, d, reach):
    """{e, and its parts} for one wedge."""
    distance = unit() * ball(centre(w)[1]).sqrt()
    power, factor = remainder(d, distance)
    delta = arb(upper(norm2(power, factor) + tail(reach))).sqrt()
    return {"e": upper(delta * (2 * arb(norm2()).sqrt() + delta)), "delta": upper(delta),
            "near": upper(arb(norm2(power, factor)).sqrt()), "tail": upper(arb(tail(reach)).sqrt()),
            "e_P": upper(arb(norm2(power, factor, False) + tail(reach, False)).sqrt())}


def worst(d, reach):
    return max((error(w, d, reach)["e"] for w in WEDGES), key=float)


def small_enough(d, reach, target=Fr(1, 10**8)):
    return bool(4 * BANDS * worst(d, reach) < ball(target))


# --- the tables -------------------------------------------------------------------------------------------------------------------------------

def chord(w, m):
    """>= the loss max sum t_i |k_i - k|^2 of the cells of the Kuhn subdivision of a wedge into m^3 (gap-route.md, section 5)."""
    t = WEDGES[w]
    E = [[x - y for x, y in zip(t[i + 1], t[i])] for i in range(3)]
    sums = [sum(sum(E[i][a] for i in S)**2 for a in range(3)) for n in (1, 2, 3) for S in combinations(range(3), n)]
    return upper(ball(Fr(3, 8) * max(sums) / m**2) * unit() * unit())


def points(m):
    """Number of different mesh points of the three wedges."""
    seen = set()
    for t in WEDGES.values():
        E = [[(x - y) / m for x, y in zip(t[i + 1], t[i])] for i in range(3)]
        seen |= {tuple(sum(n[i] * E[i][a] for i in range(3)) for a in range(3)) for n in
                 ((i, j, k) for i in range(m + 1) for j in range(i + 1) for k in range(j + 1))}
    return len(seen)


def waves(reach):
    """Number of G with |G| <= reach."""
    most = float((ball(reach) / unit())**2)                                  # a count for the tables, in floats
    n = np.arange(-int(most**0.5) - 1, int(most**0.5) + 2)
    x, y, z = np.meshgrid(n, n, n, indexing="ij")
    return int(((x * x + y * y + z * z <= most) & ((x - y) % 2 == 0) & ((x - z) % 2 == 0)).sum())


def digits(x, n=4):
    """A decimal >= x, with n digits."""
    x = Fr(int((q := arb(x).abs_upper().fmpq()).p), int(q.q))
    if x == 0:
        return "0"
    e = math.floor(math.log10(x)) - n + 1
    return f"{float(math.ceil(x / Fr(10)**e) * Fr(10)**e):.{n - 1}e}"


def tables():
    C2 = curvature()
    norm = [arb(norm2(j, 1, False)).sqrt() for j in range(3)]
    size = max(largest([[arb(i == j) for j in range(len(h))] for i in range(len(h))], [[2 * ball(x) for x in row] for row in h])
               for _, _, h in CHANNELS)
    out = {"C2": digits(ball(C2), 8), "C2 by the formula with three norms": digits(size * (2 * norm[2] * norm[0] + 2 * norm[1] * norm[1])),
           "norm of h": digits(size), "norms of P, P', P''": [digits(x) for x in norm], "norm of P h^(1/2)": digits(arb(norm2()).sqrt()),
           "images (sigma)": digits(images()),
           "mesh": [{"m": m, "cells": 3 * m**3, "points": points(m), "L": digits(max((chord(w, m) for w in WEDGES), key=float)),
                     "loss (1 + C2/2) L": digits((1 + ball(C2) / 2) * max((chord(w, m) for w in WEDGES), key=float))} for m in range(1, 7)],
           "distance from the centre": {w: digits(unit() * ball(centre(w)[1]).sqrt()) for w in WEDGES}}
    rows = []
    for d in range(4, 13):
        e = {w: error(w, d, 32) for w in WEDGES}
        big = max(e, key=lambda w: float(e[w]["e"]))
        rows.append({"d": d, "e": {w: digits(e[w]["e"]) for w in WEDGES}, "e_P": digits(e[big]["e_P"]), "4 n e": digits(16 * e[big]["e"])})
    out["Taylor, |G| <= 32"] = rows
    out["tail of P h^(1/2)"] = {str(r): digits(arb(tail(r)).sqrt()) for r in (20, 22, 24, 26, 28, 32)}
    d = next(d for d in range(4, 20) if small_enough(d, 40))
    out["smallest d with 4 n e < 1e-8"] = d
    out["smallest whole sphere"] = []
    for n in (d, d + 1, d + 2):
        r = next(r for r in range(18, 41) if small_enough(n, r))
        out["smallest whole sphere"].append({"d": n, "K_p": r, "waves": waves(r), "4 n e": digits(16 * worst(n, r))})
    return out


def main(words):
    begin = time.process_time()
    ctx.prec = PREC
    out = tables()
    out["CPU s"] = round(time.process_time() - begin, 1)
    text = json.dumps(out, indent=1)
    print(text)
    if words == ["--write"]:
        (Path(__file__).resolve().parent / "record.json").write_text(text + "\n")
    elif words:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
