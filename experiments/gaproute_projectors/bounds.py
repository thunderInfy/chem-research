"""Two bounds for the separable GTH projectors of fcc argon, in balls (python-flint). Proofs: notes/gap-route-projectors.md.

    uv run python experiments/gaproute_projectors/bounds.py            print the tables
    uv run python experiments/gaproute_projectors/bounds.py --write    and write record.json next to this file

curvature()       C2 with d^2/dt^2 <f, V_nl(k + t xi) f> <= C2 |f|^2 for every k, every unit xi, every f        (Theorem 1)
error(w, d, K)    e with |V_nl(k) - V~(k)| <= e for every k of the wedge w, Taylor degree d, waves |G| <= K      (Theorem 2)

split(w, d, K)    another bound of the same kind: shells summed one by one, kept and omitted rows apart               (Theorem 2')
lower(d)          a number that |V_nl(k) - V~(k)| exceeds at one k, whatever K is: why d = 0 to 7 are not enough       (Lemma 3)
omitted(K)        a number that |V_nl(W) - V~(W)| exceeds for every V~ without the rows |G| > K: why K = 23.6 is not enough     (Lemma 4)
room(w, d, K)     how much rounding of the coefficients of P~ the two bounds e leave below the target (section "Rounding" of the note)

Units Ry and bohr. Every number that enters a bound is an integer, a fraction or a ball, and maxima are taken in balls. Two floats remain:
the guess of an eigenvalue in `top_level`, which a Cholesky factorisation in balls then proves, and the CPU time.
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


def most(values):
    """The maximum, as a ball."""
    out, *rest = values
    for x in rest:
        out = out.max(x)
    return out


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


def farthest():
    """The largest |k| in the wedges."""
    return unit() * ball(max(sum(x * x for x in k) for w in WEDGES.values() for k in w)).sqrt()


def density(l, r, y, b=0):
    """Phi_l(y) exp(b y): the sum of |F(q)|^2 over the columns of channel l at |q|^2 = y."""
    x = ball(r * r) * y
    value = 32 * ball(r)**3 * (1 + 4 * (3 - x) * (3 - x) / 15) / (4 * arb.pi()) if l == 0 else 64 * ball(r)**5 / 3 * y * 3 / (4 * arb.pi())
    return value * arb.pi()**2 * arb.pi().sqrt() * (b * y - x).exp()


def size_of(h):
    """>= the norm of the block h in Ry."""
    n = len(h)
    return largest([[arb(i == j) for j in range(n)] for i in range(n)], [[2 * ball(z) for z in row] for row in h])


def tail(reach, weighted=True):
    """>= || the rows |G| > reach of P(k) h^(1/2) ||^2 for every k of the wedges."""
    y = ball(reach) - farthest()
    need(y > 0, "the sphere does not contain the zone")
    y, total = y * y, arb(0)
    b = 3 / (2 * y)
    images_of_b = shells((-ball(A * A / 8) / b).exp())
    for l, r, h in CHANNELS:
        r2, x = ball(r * r), ball(r * r) * y
        if l == 0:
            need(x > 3 and 2 * r2 / (x - 3) < r2 - b, "the tail does not decrease yet")
        else:
            need(1 / y < r2 - b, "the tail does not decrease yet")
        total += density(l, r, y, b) * (size_of(h) if weighted else 1)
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
    return most(error(w, d, reach)["e"] for w in WEDGES)


def small_enough(d, reach, target=Fr(1, 10**8)):
    return bool(4 * BANDS * worst(d, reach) < ball(target))


# --- Theorem 2': the shells near the sphere one by one, and kept and omitted rows apart -------------------------------------------------------

def shell_counts(reach):
    """[number of G with |G|^2 = n (2 pi / a)^2 for n = 0, 1, ... while |G| <= reach]: triples of integers of equal parity, n in integers."""
    last = ((ball(reach) / unit())**2).floor().unique_fmpz()
    need(last is not None, "a shell too close to the sphere")
    last = int(last)
    side = math.isqrt(last)
    n = np.arange(-side, side + 1)
    x, y, z = np.meshgrid(n, n, n, indexing="ij")
    square = (x * x + y * y + z * z)[((x - y) % 2 == 0) & ((x - z) % 2 == 0)]
    return [int(c) for c in np.bincount(square[square <= last], minlength=last + 1)]


def waves(reach):
    """Number of G with |G| <= reach."""
    return sum(shell_counts(reach))


def shell_tail(reach, far=32):
    """As tail(reach): shell by shell up to `far`, and tail(far) beyond. With G and -G together, one of |G + k|, |G - k| is >= |G|."""
    y = ball(reach) - farthest()
    need(y > 0, "the sphere does not contain the zone")
    for l, r, _ in CHANNELS:                                                # so density(l, r, .) decreases from there on
        need(ball(r * r) * y * y > (5 if l == 0 else 1), "the tail does not decrease yet")
    counts, total = shell_counts(far), arb(0)
    for n in range(len(shell_counts(reach)), len(counts)):
        if counts[n]:
            G = unit() * arb(n).sqrt()
            total += counts[n] * sum(size_of(h) * (density(l, r, (G - farthest())**2) + density(l, r, G * G)) for l, r, h in CHANNELS) / 2
    return upper(total / omega() + tail(far))


def near_part(w, d):
    """sqrt(A): >= || D h^(1/2) || on the kept rows."""
    return arb(upper(norm2(*remainder(d, unit() * ball(centre(w)[1]).sqrt())))).sqrt()


def split(w, d, reach, rounding=0):
    """e from the norm of the 2 x 2 matrix of the block norms: kept rows a = near (2 |P| + near), between them |P| sqrt(T), omitted T.
    rounding: a bound of || (rounded P~ - P~) h^(1/2) || for all k, for a rounded P~ that is 0 on the omitted rows too."""
    near = near_part(w, d) + ball(rounding)
    P2, T = arb(norm2()), arb(shell_tail(reach))
    a = near * (2 * P2.sqrt() + near)
    return upper((a + T + ((a - T)**2 + 4 * P2 * T).sqrt()) / 2)


def scalar(w, d, reach, rounding=0, rows=tail):
    """e of Theorem 2 with delta + rounding for delta; rows = shell_tail puts T of Theorem 2' for B."""
    delta = arb(upper(near_part(w, d)**2 + rows(reach))).sqrt() + ball(rounding)
    return upper(delta * (2 * arb(norm2()).sqrt() + delta))


def room(w, d, reach, target=Fr(1, 10**8)):
    """(x, y), balls: 4 n e < target for scalar(.., rounding) if rounding < x, for split(.., rounding) if rounding < y. Negative: no room."""
    eps, P2 = ball(target / (4 * BANDS)), arb(norm2())
    T, near = arb(shell_tail(reach)), near_part(w, d)
    need(T < eps, "the omitted rows alone are too much")

    def most_delta(z):                                                      # the root of delta (2 |P| + delta) = z
        return z / ((P2 + z).sqrt() + P2.sqrt())
    return most_delta(eps) - arb(upper(near**2 + tail(reach))).sqrt(), most_delta(eps - P2 * T / (eps - T)) - near


# --- Lemma 3: degrees that no sphere can save ---------------------------------------------------------------------------------------------------

def lower(d):
    """(x, y), balls: at k = 0, with the Taylor centre W / 2, |V_nl - V~| >= x if every |G| <= 8 (2 pi / a) is kept, and >= y if K_p is smaller."""
    r, h = CHANNELS[1][1], 2 * ball(CHANNELS[1][2][0][0])
    g = (ball(r) * unit())**2
    C = 2 * g * h * (2 * arb.pi().sqrt() * ball(r))**3 / omega()            # the p_z part of V_nl(0) is C l l' exp(-g (N + N') / 2)
    ff = vv = fv = arb(0)
    for i in range(-8, 9):
        for j in range(-8, 9):
            for l in range(-8, 9):
                N = i * i + j * j + l * l
                if N > 64 or (i - j) % 2 or (i - l) % 2:
                    continue
                f = l * (-g * N / 2).exp()
                # exp(-g |G + (1-t) W/2|^2 / 2) in powers of t up to d, at t = 1: q' = g (8i + 4j + 5 - 5t) q / 16
                before, term = arb(0), l * (-g * (16 * N + 16 * i + 8 * j + 5) / 32).exp()
                v = term
                for t in range(d):
                    before, term = term, g / (16 * (t + 1)) * ((8 * i + 4 * j + 5) * term - 5 * before)
                    v += term
                ff, vv, fv = ff + f * f, vv + v * v, fv + f * v
    return C * (ff * vv - fv * fv).sqrt(), 64 * C * (-64 * g).exp()


def excluded(d, target=Fr(1, 10**8)):
    return all(bool(4 * BANDS * x > ball(target)) for x in lower(d))


# --- Lemma 4: a sphere that no polynomial can save --------------------------------------------------------------------------------------------

def omitted(reach, upto=25):
    """A ball x with |V_nl(W) - V~| >= x for every V~ whose rows reach < |G| <= upto are 0. From the s projectors alone."""
    r, h = CHANNELS[0][1], [[2 * ball(x) for x in row] for row in CHANNELS[0][2]]
    t, loss = ball(Fr(3, 5)).sqrt(), Fr(1, 10**16)                          # t = <p_1, p_2>, and 1 - t is the smallest eigenvalue of S
    need(images() * sum(inner(c[3], c[3], ALPHA) for c in columns()[0]) < ball(loss) * (1 - t), "the images are too large")
    b = [(2 * t - 1) / (5 - 4 * t).sqrt(), (2 - t) / (5 - 4 * t).sqrt()]    # S >= b b^T
    c = [h[i][0] * b[0] + h[i][1] * b[1] for i in range(2)]
    first, last = len(shell_counts(reach)), len(shell_counts(upto)) - 1
    side = math.isqrt(last)
    i, j, l = np.meshgrid(*[np.arange(-side, side + 1)] * 3, indexing="ij")
    N = i * i + j * j + l * l
    use = ((i - j) % 2 == 0) & ((i - l) % 2 == 0) & (N >= first) & (N <= last)
    squares, times = np.unique((4 * N + 8 * i + 4 * j + 5)[use], return_counts=True)            # 4 |G + W|^2 in units of (2 pi / a)^2
    total, scale = arb(0), (ball(r) * unit())**2 / 4
    for n, count in zip(squares.tolist(), times.tolist()):
        x = scale * n
        total += count * (c[0] + 2 * (3 - x) / arb(15).sqrt() * c[1])**2 * (-x).exp()
    return ((1 - ball(loss)) * (2 * arb.pi().sqrt() * ball(r))**3 / omega() * total).sqrt()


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


def digits(x, n=4, down=False):
    """A decimal >= |x| with n digits, or <= |x| if down: the exact ceiling or floor, written from the integer."""
    q = (arb(x).abs_lower() if down else arb(x).abs_upper()).fmpq()
    p, q = int(q.p), int(q.q)
    if p == 0:
        return "0"
    e = len(str(p)) - len(str(q)) - n + 1                                    # or one less
    if Fr(p, q) < Fr(10)**(e + n - 1):
        e -= 1
    x = Fr(p, q) / Fr(10)**e
    m = math.floor(x) if down else math.ceil(x)
    if m == 10**n:
        m, e = m // 10, e + 1
    return f"{str(m)[0]}.{str(m)[1:]}e{e + n - 1:+03d}"


def tables():
    C2 = curvature()
    norm = [arb(norm2(j, 1, False)).sqrt() for j in range(3)]
    size = most(size_of(h) for _, _, h in CHANNELS)
    out = {"C2": digits(ball(C2), 8), "C2 by the formula with three norms": digits(size * (2 * norm[2] * norm[0] + 2 * norm[1] * norm[1])),
           "norm of h": digits(size), "norms of P, P', P''": [digits(x) for x in norm], "norm of P h^(1/2)": digits(arb(norm2()).sqrt()),
           "images (sigma)": digits(images()),
           "mesh": [{"m": m, "cells": 3 * m**3, "points": points(m), "L": digits(most(chord(w, m) for w in WEDGES)),
                     "loss (1 + C2/2) L": digits((1 + ball(C2) / 2) * most(chord(w, m) for w in WEDGES))} for m in range(1, 7)],
           "distance from the centre": {w: digits(unit() * ball(centre(w)[1]).sqrt()) for w in WEDGES}}
    rows = []
    for d in range(4, 13):
        e = {w: error(w, d, 32) for w in WEDGES}
        rows.append({"d": d, "e": {w: digits(e[w]["e"]) for w in WEDGES}, "e_P": digits(most(x["e_P"] for x in e.values())),
                     "4 n e": digits(16 * most(x["e"] for x in e.values()))})
    out["Taylor, |G| <= 32"] = rows
    out["tail of P h^(1/2)"] = {str(r): digits(arb(tail(r)).sqrt()) for r in (20, 22, 24, 26, 28, 32)}
    d = next(d for d in range(4, 20) if small_enough(d, 40))
    out["smallest d with 4 n e < 1e-8"] = d
    out["smallest whole sphere"] = []
    for n in (d, d + 1, d + 2):
        r = next(r for r in range(18, 41) if small_enough(n, r))
        out["smallest whole sphere"].append({"d": n, "K_p": r, "waves": waves(r), "4 n e": digits(16 * worst(n, r))})
    out["other spheres"] = [{"d": n, "K_p": str(r), "waves": waves(r), "4 n e": digits(16 * worst(n, r))} for n, r in ((8, Fr("23.6")), (9, 28))]
    # below: added after the reading (reading.md)
    out["Theorem 2', shells summed to 32"] = [{"d": n, "K_p": 25, "waves": waves(25), "4 n e": digits(16 * most(split(w, n, 25) for w in WEDGES))}
                                             for n in (8, 9)]
    low = [lower(n) for n in range(8)]
    out["4 n |V_nl - V~| at k = 0 is at least"] = {"K_p >= 8 (2 pi / a)": {n: digits(16 * x[0], down=True) for n, x in enumerate(low)},
                                                   "K_p smaller, every d": digits(16 * low[0][1], down=True)}
    out["degrees excluded"] = [n for n in range(9) if excluded(n)]
    # below: added after the second reading (reading2.md)
    out["rounding of the coefficients"] = [
        {"d": 8, "K_p": 25, "scalar rule, no rounding, 4 n e": digits(16 * most(scalar(w, 8, 25) for w in WEDGES)),
         "the same with T for B": digits(16 * most(scalar(w, 8, 25, 0, shell_tail) for w in WEDGES)),
         "room by the block rule": digits(-most(-room(w, 8, 25)[1] for w in WEDGES), down=True),
         "block rule, rounding 2e-13, 4 n e": digits(16 * most(split(w, 8, 25, Fr(2, 10**13)) for w in WEDGES))},
        {"d": 9, "K_p": 28, "room by the scalar rule": digits(-most(-room(w, 9, 28)[0] for w in WEDGES), down=True)}]
    out["4 n |V_nl - V~| at k = W without the rows 23.6 < |G| <= 25 is at least"] = digits(16 * omitted(Fr("23.6")), down=True)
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
