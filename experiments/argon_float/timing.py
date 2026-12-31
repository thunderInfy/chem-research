"""Time per quadrature point of the checker of ../gaproute (its own loops, balls of 128 bits), without and with projector columns.

    uv run python experiments/argon_float/timing.py R D POINTS [REPEATS]      r columns, Taylor degree d, points of one slice
    uv run python experiments/argon_float/timing.py gram FAMILIES             the exact inner products of the setup, one chunk of waves
    uv run python experiments/argon_float/timing.py whole R                   check.integrals in one piece, as a test of the sum of its parts

The numbers in the matrices are random with full mantissas: only the shapes matter here, and nothing is proved or checked. Without
projectors a slice is what check.integrals does: the frame, core.small_forms, check.squares and the density. The projectors of argon are five
columns, each a polynomial of total degree <= D in kappa = k - centre, P(kappa) = sum over monomials kappa^s P_s. They add, per slice:

    overlaps     b(kappa) = P* U c, from the (monomials x 5, r) inner products <P_s, u>
    cross        P* H_loc U c, H_loc(k) u = (P u + sum_a z_a g_a u + t u): the products <P u, P_s>, <g_a u, P_s> are first combined into
                 one polynomial of degree <= D + 2 in kappa, so this is one more product with (monomials of degree D + 2) x 5 rows
    square       P* P, a 5 x 5 matrix of degree 2 D, 15 entries; then b* h (P* P) h b
    sums         M += b* h b, |HU|^2 += 2 Re cross* h b + b* h (P* P) h b

The polynomials P* U and P* H_loc U are evaluated at a point before they meet c, so that part does not grow with the number of bands.
Everything is timed in CPU seconds of one thread.
"""
import json
import math
import os
import sys
import time
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gaproute"))

import numpy as np  # noqa: E402

import check  # noqa: E402
import core  # noqa: E402
from flint import arb, arb_mat  # noqa: E402

COLUMNS, BANDS, RESULTS = 5, 4, Path(__file__).resolve().parent / "timing.json"
RNG = np.random.default_rng(5)


def number():
    """A ball with a full mantissa and a small radius, as after a product."""
    return arb(int(RNG.integers(1, 1 << 62))) / 3 * core.half_power(62)


def matrix(rows, columns):
    pool = [number() for _ in range(997)]
    return arb_mat(rows, columns, [pool[(i * 7 + j * 13) % 997] for i in range(rows) for j in range(columns)])


def monomials(degree):
    return math.comb(degree + 3, 3)


def powers(kappa, degree):
    """The rows of monomials of total degree <= degree at the points."""
    out = []
    for x in kappa:
        p = [[arb(1)] for _ in x]
        for a in range(3):
            for _ in range(degree):
                p[a].append(p[a][-1] * x[a])
        out.append([p[0][i] * p[1][j] * p[2][l] for i in range(degree + 1) for j in range(degree + 1 - i) for l in range(degree + 1 - i - j)])
    return out


def times_bands(values, bands, r):
    """values: (points, COLUMNS r), the matrix X(kappa) = <P(kappa), ..> at every point. X c_j for every band: [j][COLUMNS p + a]."""
    e, count = values.entries(), values.nrows()
    split = [arb_mat(count, r, [x for p in range(count) for x in e[(p * COLUMNS + a) * r:(p * COLUMNS + a + 1) * r]]) for a in range(COLUMNS)]
    out = []
    for c in bands:
        dots = [core.row_dots(x, c) for x in split]
        out.append([dots[a][p] for p in range(count) for a in range(COLUMNS)])
    return out


def base(gr, bands, z):
    pairs, s, m = core.small_forms(core.FCC, gr, bands, z)
    check.squares(gr, bands, z, s, m)
    return pairs, s, m


def density(bands, s, r):
    """The density loop of check.integrals, with weights 1."""
    n, count, total = len(bands), bands[0].nrows(), arb_mat(r, r)
    for a in range(n):
        for b in range(n):
            f = [(2 if a == b else 0) - s[min(a, b), max(a, b)][p] for p in range(count)]
            e = bands[a].entries()
            total += arb_mat(count, r, [e[p * r + c] * f[p] for p in range(count) for c in range(r)]).transpose() * bands[b]
    return total


def into_m(b, h, p):
    """b* h b for the pairs i <= j, and h b."""
    n = len(b)
    hb = [[sum((h[i][j] * b[k][COLUMNS * p + j] for j in range(COLUMNS)), arb(0)) for i in range(COLUMNS)] for k in range(n)]
    return [[sum((b[i][COLUMNS * p + a] * hb[j][a] for a in range(COLUMNS)), arb(0)) for j in range(i, n)] for i in range(n)], hb


def projectors(bands, kappa, overlap, cross, square, h, d):
    """What the projectors add to M and |HU|^2, by points. The polynomials are evaluated once per point, for all bands: (points,
    monomials) x (monomials, 5 r). cross None: M only, as on the Chebyshev points of check.frame_bounds."""
    count, r = len(kappa), bands[0].ncols()
    b = times_bands(arb_mat(powers(kappa, d)) * overlap, bands, r)
    if cross is None:
        return [(m, None) for m, _ in (into_m(b, h, p) for p in range(count))]
    x = times_bands(arb_mat(powers(kappa, d + 2)) * cross, bands, r)
    double = powers(kappa, 2 * d)
    big = arb_mat(double) * square                                            # (points, 15)
    where = {}
    for i in range(COLUMNS):
        for j in range(i, COLUMNS):
            where[i, j] = where[j, i] = len(set(where.values()))
    out = []
    for p in range(count):
        m, hb = into_m(b, h, p)
        q = arb(0)
        for n in range(len(bands)):
            q += 2 * sum((x[n][COLUMNS * p + a] * hb[n][a] for a in range(COLUMNS)), arb(0))
            q += sum((hb[n][i] * big[p, where[i, j]] * hb[n][j] for i in range(COLUMNS) for j in range(COLUMNS)), arb(0))
        out.append((m, q))
    return out


def clock(f, *x):
    begin = time.process_time()
    out = f(*x)
    return time.process_time() - begin, out


def main(r, d, count, repeats=3):
    square = matrix(r, r)
    gr = core.Grams(square, square, [square] * 3, square, [square] * 3, {(i, j): square for i in range(3) for j in range(i, 3)})
    bands = [matrix(count, r) for _ in range(BANDS)]
    z = [tuple(number() for _ in range(4)) for _ in range(count)]
    kappa = [tuple(number() for _ in range(3)) for _ in range(count)]
    overlap, high = matrix(monomials(d), COLUMNS * r), matrix(monomials(d + 2), COLUMNS * r)
    pp, h = matrix(monomials(2 * d), 15), [[number() for _ in range(COLUMNS)] for _ in range(COLUMNS)]
    times = {k: [] for k in ("forms", "density", "projectors", "small forms", "projectors in M", "frame")}
    frame = core.Frame(RNG.normal(size=(11, 9, 7, BANDS, r)))                 # degrees 10-8-6; two slices
    axes = [[number() for _ in range(n)] for n in (2, 28, 24)]
    for _ in range(repeats):                                                  # in turn, so that the load of the machine hits all alike
        t, (_, s, _) = clock(base, gr, bands, z)
        times["forms"].append(t)
        times["density"].append(clock(density, bands, s, r)[0])
        times["projectors"].append(clock(projectors, bands, kappa, overlap, high, pp, h, d)[0])
        times["small forms"].append(clock(core.small_forms, core.FCC, gr, bands, z)[0])
        times["projectors in M"].append(clock(projectors, bands, kappa, overlap, None, None, h, d)[0])
        times["frame"].append(clock(lambda: list(frame.slices(axes)))[0] * count / (2 * 28 * 24))
    ms = {k: [round(1000 * x / count, 3) for x in sorted(v)] for k, v in times.items()}
    best = {k: v[0] for k, v in ms.items()}
    without = best["forms"] + best["density"] + best["frame"]
    row = {"r": r, "d": d, "points": count, "ms per point, each repeat": ms, "without projectors": without,
           "factor": round(1 + best["projectors"] / without, 3)}
    keep(f"r = {r}, d = {d}, {count} points", row)


def keep(key, row):
    print(json.dumps({key: row}), flush=True)
    data = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    data[key] = row
    RESULTS.write_text(json.dumps(data, indent=1) + "\n")


def setup(families):
    """core.gram, the exact inner products, for so many vectors on one chunk of 8192 waves: CPU s, to be scaled with families^2 x waves."""
    x = RNG.integers(-1 << 57, 1 << 57, size=(families, core.CHUNK))
    seconds = clock(core.gram, (lambda sl: x[:, sl], core.CHUNK), RNG)[0]
    keep(f"gram of {families} vectors", {"CPU s for 8192 waves": round(seconds, 2)})


def whole(r):
    """check.integrals itself, without projectors, on a frame of degrees 1-1-1 in one wedge: 7^3 points."""
    square = matrix(r, r)
    gr = core.Grams(square, square, [square] * 3, square, [square] * 3, {(i, j): square for i in range(3) for j in range(i, 3)})
    seconds = clock(check.integrals, core.FCC, core.FCC.wedges[0], gr, core.Frame(RNG.normal(size=(2, 2, 2, BANDS, r))))[0]
    keep(f"check.integrals, r = {r}, 343 points", {"ms per point": round(1000 * seconds / 343, 2)})


if __name__ == "__main__":
    if sys.argv[1] == "whole":
        whole(int(sys.argv[2]))
    elif sys.argv[1] == "gram":
        setup(int(sys.argv[2]))
    else:
        main(*map(int, sys.argv[1:]))
