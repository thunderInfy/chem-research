"""M, rho_min and R of (H1) in ../../notes/lda-certificate.md for a trial frame with one band, at every k and every x. Crystal fcc.

    uv run python experiments/lda_certificate/ratio.py FRAME.xz P.json --out OUT.json

M = sup 2 P_k(x,x)/rho(x). P = U S^-1 U*, S = 1 + F, |F| <= eps. The argument, for one band:

1. In the cube coordinates t of a wedge, P_k(x,x) = |psi(t,x)|^2/S with psi(t,x) = sum_j c_j(t) phi_j(x), phi_j(x) = Omega^(-1/2) sum_G u_jG e^(iG.x). The phase
   e^(ik.x) does not change the modulus. S >= 1 - eps. At the other k, P_k(x,x) is a value P_k'(x',x') with k' in a wedge, and rho(x') = rho(x): the frame is
   continued by the group of the crystal. So the supremum over k in the wedges and x in the whole cell is the supremum.

2. No grid in k. c is a polynomial in t. With b_1, b_2, ... its coefficients in the product Bernstein basis of the cube, psi(t,x) is a mean of the numbers
   b_i.phi(x) with weights >= 0 and sum 1. So |psi(t,x)| <= max_i |b_i.phi(x)| for every t in the cube.

3. Between the points of an m^3 grid in x: on a small cube of the grid f_i = b_i.phi differs from its trilinear interpolation by at most
   bend_i = (4 pi^2/(8 m^2)) Omega^(-1/2) sum_G (g_1^2 + g_2^2 + g_3^2) |sum_j b_ij u_jG|        (point 1 of cuberoot.py, for a complex function),
   and the interpolation is a mean of the 8 corner values. So |f_i| <= (largest |f_i| of all i at the corners) + max_i bend_i.

4. Below: p of cuberoot.py with |p^3 - rho~| <= d_max. On the same small cube p >= (least corner value) - bend_p, and rho >= rho~ >= p^3 - d_max (section 5 of the
   note: 0 <= rho - rho~ <= eps^2 rho, for eps < 1). Each small cube gives 2 (top of |psi|)^2/((1 - eps)(p^3 - d_max)), and M is at most the largest of them.
   x -> -x: u and c are real, so phi_j(-x) is the conjugate of phi_j(x); p is even. Half of the cubes are enough.

5. The corner values are binary64, by three products of real matrices for each column. Rounding: all products and sums written out, a computed value is a sum over G
   of products of u_jG, three entries of tables of cos and sin and, at the end, b_ij, each term with at most N factors (1 + delta), |delta| <= 2^-53, N the number of
   additions and multiplications it goes through. This holds for every order of summation, with and without fused operations, but not for a Strassen product: assumed
   of the library, as in (A1) to (A5) of ../gaproute_bands/gap_floats.py. A complex product of three factors has 4 real terms in its real and in its imaginary part,
   and the entries of the tables are off by at most 2^-52. So each part is off by at most 4 l ((1 + 2^-52)^3 (1 + 2^-53)^N - 1), l = sum_G |u_jG|
   (with b: sum_j |b_ij| l_j; b itself is off by at most 2^-52 (1 + |b_ij|) after rounding). The program requires this to be below ERROR and then allows ERROR.

The result needs eps, which this program does not compute: it is given (EPS), and the record is conditional on |F| <= EPS. The margin record discharges it.
rho_min >= p_min^3 - d_max and R^3 <= (p_max^3 + d_max)/(1 - eps^2) are for the true density rho of P.
"""
import argparse
import hashlib
import json
import os
import resource
import sys
import time
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import check  # noqa: E402
import core  # noqa: E402
import cuberoot  # noqa: E402
import margin  # noqa: E402
import numpy as np  # noqa: E402
import residual_bound  # noqa: E402
from core import arb, arb_mat, ball, fmpq, half_power, need, upper  # noqa: E402

PROGRAM = "experiments/lda_certificate/ratio.py"
STATEMENT = "M, rho_min and R of (H1) of notes/lda-certificate.md for this trial frame, at every k and every x; nothing about the ground state"
EPS = Fr(1, 10000)
ERROR = 1e-9
CODE = ("ratio.py", "margin.py", "cuberoot.py", "cuberoot_input.py", "residual_bound.py", "../gaproute/check.py", "../gaproute/core.py")


def code():
    return {Path(x).name: hashlib.sha256((HERE / x).read_bytes()).hexdigest() for x in CODE}


# --- k: Bernstein coefficients ------------------------------------------------------------------------------------------------------------

def bernstein(d):
    """Fractions, (d+1) x (d+1): column n holds the Bernstein coefficients of degree d on [-1, 1] of the Chebyshev polynomial T_n."""
    t = [[1], [-1, 2]]                                       # T_n(2s - 1) in powers of s
    while len(t) <= d:
        new = [0] * (len(t[-1]) + 1)
        for i, x in enumerate(t[-1]):
            new[i] -= 2 * x
            new[i + 1] += 4 * x
        for i, x in enumerate(t[-2]):
            new[i] -= x
        t.append(new)
    return [[sum((Fr(comb(k, i), comb(d, i)) * t[n][i] for i in range(min(k, n) + 1)), Fr(0)) for n in range(d + 1)] for k in range(d + 1)]


def hull(frame):
    """Floats b (rows: the Bernstein coefficients, columns: the columns of u), off by at most 2^-52 (1 + |b|)."""
    need(frame.ndim == 5 and frame.shape[3] == 1, "this program is for one band")
    values, sizes = [arb(float(x)) for x in frame[:, :, :, 0, :].ravel()], [*frame.shape[:3], frame.shape[4]]
    for axis in range(3):
        d = sizes[axis]
        values = check.along(values, arb_mat(d, d, [ball(x) for row in bernstein(d - 1) for x in row]), sizes, axis)
    out = np.array([float(x.mid()) for x in values])
    need(all(abs(x - arb(float(y))) <= half_power(52) * (1 + abs(float(y))) for x, y in zip(values, out, strict=True)), "a Bernstein coefficient is not sharp")
    return out.reshape(-1, sizes[3])


# --- x: values on the grid ---------------------------------------------------------------------------------------------------------------------

class Waves:
    """sum_G a_G e^(2 pi i g.j/m) at the grid points with 0 <= j_1 <= m/2, all j_2 and j_3, as two real arrays."""

    def __init__(self, g, m):
        need(type(m) is int and m > 0 and m % 2 == 0, "the grid size is not a positive even integer")
        self.m, self.box, self.g = m, core.Box.of(g), g
        table = np.array([(float(arb.cos_pi_fmpq(fmpq(2 * j, m)).mid()), float(arb.sin_pi_fmpq(fmpq(2 * j, m)).mid())) for j in range(m)])
        self.trig = []
        for reach, rows in zip(self.box.reach, (m // 2 + 1, m, m), strict=True):
            at = np.outer(np.arange(rows), np.arange(-int(reach), int(reach) + 1)) % m
            self.trig.append((table[at, 0], table[at, 1]))
        self.steps = sum(int(s) + 1 for s in self.box.shape)            # s products and sums, and one sum of the two halves, in each direction

    def __call__(self, a):
        s1, s2, s3 = self.box.shape
        (c1, d1), (c2, d2), (c3, d3) = self.trig
        full = np.zeros(s1 * s2 * s3)                                   # Box.fill is for integers
        full[self.box.index(self.g)] = a
        a = full.reshape(s1, s2 * s3)
        re, im = (x @ a for x in (c1, d1))
        re, im = (x.reshape(-1, s2, s3) for x in (re, im))
        re, im = c2 @ re - d2 @ im, d2 @ re + c2 @ im
        return re @ c3.T - im @ d3.T, im @ c3.T + re @ d3.T


def rounding(size, steps):
    """Point 5: an upper bound of the error of a real or an imaginary part. size: the sum of the moduli."""
    return upper(4 * ball(size) * ((1 + half_power(52))**4 * (1 + half_power(53))**steps - 1))


def corners(x, pick):
    """The largest or least of the 8 corners of each small cube with j_1 < m/2."""
    x = pick(x[:-1], x[1:])
    for axis in (1, 2):
        x = pick(x, np.roll(x, -1, axis=axis))
    return x


def whole_sum(row):
    """The sum of |x| over integers in an array, as a Python integer."""
    return sum(abs(x) for x in row.tolist())


def top_of_orbitals(waves, u, frames):
    """For Omega^(1/2) |psi|: (squares on the grid, >= max_i |b_i.phi|^2 but for the rounding error, bend, allowance for rounding)."""
    bs = [hull(f) for f in frames]
    sizes = [Fr(whole_sum(row), 2**core.U_BITS) for row in u]
    length = max(sum((Fr(abs(x)) * s for x, s in zip(row, sizes, strict=True)), Fr(0)) for b in bs for row in b.tolist())
    error = rounding(length, waves.steps + len(u) + 2) + half_power(51) * ball(length + sum(sizes))      # the second term: b is rounded
    need(error <= ERROR, f"the rounding error {error.str(3)} is over the allowance")
    columns = np.ldexp(u.astype(np.float64), -core.U_BITS)
    parts = [waves(row) for row in columns]
    re, im = (np.array([p[k].ravel() for p in parts]) for k in (0, 1))
    square, bend = np.zeros(re.shape[1]), 0.0
    weights = (waves.g * waves.g).sum(axis=1).astype(np.float64)
    for b in bs:
        for i in range(0, len(b), 40):
            x, y = b[i:i + 40] @ re, b[i:i + 40] @ im
            square = np.maximum(square, (x * x + y * y).max(axis=0))
        # the product b u is off by at most 2^-46 |b||u|, and b by 2^-52 (1 + |b|). Then a sum of 10^5 terms >= 0: factor 1 + 2^-30
        size = np.abs(b @ columns) + 2.0**-45 * ((np.abs(b) + 2.0**-6) @ np.abs(columns))
        bend = max(bend, float((size @ weights).max()))
    return square.reshape(parts[0][0].shape), upper(arb(bend) * (1 + half_power(30)) * arb.pi()**2 / (2 * waves.m**2)), arb(ERROR) * 2


# --- all together -----------------------------------------------------------------------------------------------------------------------

def prove(path, hint, *, m=128, eps=EPS, rho=None):
    """The bounds as exact numbers. hint: the file of p. rho: (density, digest) for a test only, then nothing is proved."""
    data, sha = check.load(path)
    cr, nq, _, g, _, u, _, frames = check.read(data)
    need(cr is core.FCC and all(f.shape[3] == 1 for f in frames), "this program is for fcc and one band")
    need(isinstance(eps, Fr) and 0 <= eps < 1, "eps is not a fraction in [0, 1)")
    need(core.largest(u) < 1 << 53 and len(g) < 10**5, "a column is too large")
    read, p_sha = residual_bound.read_hint(hint)
    gp, _, a = residual_bound.polynomial(cr, read, nq)
    need(core.largest(a) < 1 << 53, "p: a coefficient is not exact in binary64")
    proved = rho is None
    rho, rho_sha = margin.density_of(data, sha) if proved else rho
    need(rho.pairs == 1 and rho.cr is cr, "the density is not that of one pair in this crystal")
    # steps 1 and 2 of cuberoot.prove: p between its bounds, |p^3 - rho~| <= d_max
    low, high, between = cuberoot.bounds_of_p(gp, a, m)
    square, cube = cuberoot.powers(cr, gp, a)
    cuberoot.need_powers(gp, a, square, cube)
    cuberoot.need_even(rho.g, rho.n, "rho~")
    _, d, sup = cuberoot.difference(cube, rho)
    d_max = upper(ball(Fr(sum(abs(x) for x in d))) * half_power(3 * cuberoot.P_BITS) + ball(sup))
    rho_low = (low**3 - d_max).lower()
    need(rho_low > 0, "rho > 0 is not proved")
    # p on the grid, in floats with an allowance
    waves = Waves(gp, m)
    need(rounding(Fr(whole_sum(a), 2**cuberoot.P_BITS), waves.steps + 2) <= ERROR, "the rounding error of p is over the allowance")
    values, _ = waves(np.ldexp(a.astype(np.float64), -cuberoot.P_BITS))
    least = corners(values, np.minimum) - float((between + 2 * ERROR).upper())
    below = least**3 - float(d_max.upper())
    need(least.min() > 1e-3 and below.min() > 0, "rho > 0 is not proved on the grid")
    # psi on the grid
    squares, bend, error = top_of_orbitals(Waves(g, m), u, frames)
    top = np.sqrt(corners(squares, np.maximum)) + float((bend + error).upper())
    ratio = top * top / below
    need(np.isfinite(ratio).all() and (least**3 / below).max() < 1e3, "the last differences cancel")
    at = np.unravel_index(int(np.argmax(ratio)), ratio.shape)
    # the operations since the grid values: ten roundings. least > 10^-3 and p < 10 make the first difference good to 2^-38, the second loses a factor 10^3 at most.
    # So each ratio is good to 1 + 2^-25
    need(high < 10, "p is too large for the count of the last roundings")
    most = upper(2 * arb(float(ratio[at])) * (1 + half_power(25)) / (ball(cr.omega) * (1 - ball(eps))))
    return {"sha": sha, "rho_sha": rho_sha, "p_sha": p_sha, "eps": eps, "grid": m, "M": most, "rho_low": rho_low, "p_min": low, "p_max": high,
            "root": upper(((high**3 + d_max) / (1 - ball(eps)**2)).root(3)), "between": between, "d_max": d_max, "bend": upper(bend / ball(cr.omega).sqrt()),
            "cell": [int(x) for x in at], "proved": proved, "float_M": float((2 * squares / (float(cr.omega) * values**3)).max()), "float_rho_min": float(values.min()**3)}


def sample(path, hint, m=24, steps=(9, 7, 5)):
    """Float, for comparison: the largest 2 P_k(x,x)/p(x)^3 on grids in k and x. Own code for the values: no Bernstein basis, a fast Fourier transform."""
    data, _ = check.load(path)
    cr, nq, _, g, _, u, _, frames = check.read(data)
    gp, _, a = residual_bound.polynomial(cr, residual_bound.read_hint(hint)[0], nq)

    def on(g, v):
        x = np.zeros((m,) * 3, dtype=complex)
        np.add.at(x, tuple((g % m).T), v)
        return np.fft.ifftn(x).ravel() * m**3
    p, u = on(gp, a * 2.0**-cuberoot.P_BITS).real, u * 2.0**-core.U_BITS
    phi, s, best = np.array([on(g, x) for x in u]), u @ u.T, 0.0
    for f in frames:
        v = f[:, :, :, 0, :]
        for count in steps:                                  # the first axis is consumed each time, the new one goes to the third place
            t = np.cos(np.pi * np.arange(count) / (count - 1))
            v = np.moveaxis(np.tensordot(np.polynomial.chebyshev.chebvander(t, v.shape[0] - 1), v, 1), 0, 2)
        c = v.reshape(-1, len(u))
        one = np.abs(c.astype(complex) @ phi)**2 / np.einsum("ij,jk,ik->i", c, s, c)[:, None]
        best = max(best, float((2 * one / (float(cr.omega) * p**3)).max()))
    return best


def record(out, found):
    need(out.get("proved") is True, "this result proves nothing: no record")
    up, down = cuberoot.up, cuberoot.down
    use = resource.getrusage(resource.RUSAGE_SELF)
    return {"program": PROGRAM, "statement": STATEMENT, "units": "bohr", "frame_sha256": out["sha"], "density_sha256": out["rho_sha"], "p_sha256": out["p_sha"],
            "proved": True, "conditional_on": [f"|F| <= {out['eps']}"], "eps_assumed": str(out["eps"]),
            "bounds": {"M_upper": up(out["M"], 5), "rho_min_lower": down(out["rho_low"], 5), "R_upper": up(out["root"], 6)},
            "parts": {"p_min_lower": down(out["p_min"], 5), "p_max_upper": up(out["p_max"], 6), "p_between_grid_points": up(out["between"], 3),
                      "d_max_upper": up(out["d_max"], 4), "orbital_between_grid_points": up(out["bend"], 3), "grid": out["grid"], "worst_small_cube": out["cell"]},
            "float": {"M, grids in k and x": round(found, 4), "M with the Bernstein coefficients, grid in x": round(out["float_M"], 4),
                      "rho_min": float(f"{out['float_rho_min']:.5g}")},
            "cpu_seconds": round(use.ru_utime + use.ru_stime), "peak_GB": round(use.ru_maxrss / 1e6, 2), "program_sha256": code()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("frame")
    parser.add_argument("p")
    parser.add_argument("--grid", type=int, default=128)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    start = time.time()
    out = prove(args.frame, args.p, m=args.grid)
    text = json.dumps(record(out, sample(args.frame, args.p)), indent=1)
    Path(args.out).write_text(text + "\n")
    print(text, f"\n{time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
