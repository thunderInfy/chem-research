"""Checks a certificate for an ignition delay whose error bound lives in a moving frame. Never imports the search.

    uv run python experiments/vign1/check_frame.py CERTIFICATE.json MECHANISM THERMO [--jobs 2]

Claim: for the mechanism and thermo files with the given SHA-256, read as printed, the reactor model of reactor.py and the
initial state in the certificate, the temperature stays below T0 + rise (rise > 0) on [0, a] and is above it at b. So it reaches
T0 + rise for the first time in [a, b].

The certificate holds a chain of polynomials p(t) from t = 0; a cut of each piece into subintervals; on each subinterval a matrix
polynomial P(s) of degree 4, s in [-1, 1]; a positive diagonal S; and the tube |x_i - p_i| <= rho_i, by the rule in `boxes`.
With e = x - p = S P z, d = p' - f(p) and J~ = S^-1 J S, as long as x is in the tube,

    z' = P^-1 (J~ P - P') z - P^-1 S^-1 d,    J~ averaged over the segment from p to x.

Checked, each subinterval being split into equal parts:

  1. the cuts cover every piece without a gap or an overlap (integers);
  2. on the tube the temperature is in the NASA range of every declared species, and f and J are bounded;
  3. P is invertible; M is above that matrix on the diagonal, and above its absolute value elsewhere, for J~ at every point of the
     tube, so also for its average; g >= |P^-1| S^-1 |d|, all over the part;
  4. w > 0, linear on each of the steps that divide the part, has w' > M w + g at both ends of each step, and does not fall between
     steps. There are STEPS equal ones; where no w is found, a step is halved, up to HALVINGS times. In integers, they cover the part;
  5. where p jumps, and at t = 0, w grows at least by |P^-1| S^-1 |jump|. P itself has no jumps: it is given by its values at five
     points of each subinterval, exact numbers, and the last one is the first one of the next subinterval;
  6. S |P| w < rho, strictly, over each part.

Before that, reactor.py tests in exact fractions that the heat capacity of the gas at the start is positive.

Then |z| <= w, and x is in the tube, as far as the pieces go (notes/validated-ignition.md, section 2). With |T - p_T| <= the
bound of 6: T < T0 + rise on [0, a] and T > T0 + rise at b.

Every bound is computed in ball arithmetic. NumPy holds upper bounds as doubles, rounded up, and proposes V (near P^-1) and w,
which are then checked. Everything else in the certificate is only a choice: a bad one is rejected or gives a wider bound.

Each file is read once, and its hash, what is checked and what is printed come from the same bytes (chemcert.source). So nothing is
assumed about the files staying as they are during the run.

Trusted: this file, reactor.py, check.py (`Model`, the readers of the problem), chemcert.mechanism, chemcert.reader, chemcert.source,
chemcert.outward, some helpers and constants of chemcert.check and chemcert.balance_check; python-flint; Python; and that NumPy
stores and returns the doubles it is given, small ones too (gradual underflow).

Exit codes: 0 VERIFIED, 1 UNKNOWN, 2 wrong usage or a file that cannot be opened, 3 internal error, also in a worker process, or if one
of them dies."""
import argparse
import base64
import contextlib
import json
import lzma
import math
import multiprocessing
import os
import sys
import time
import traceback
from fractions import Fraction
from math import comb
from multiprocessing.connection import wait
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from chemcert.source import Source, imports, one_line, run, say  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
with imports(__name__):
    import numpy as np
    from flint import arb, arb_mat, arb_poly, arb_series, ctx, fmpq, fmpq_mat

    from chemcert.check import Rejected, exact, require
    import check as single
    from check import FINE, Model, ball, dyadic, reactor_of, shifted, subinterval

BITS = 96  # for M
ORDER = 10  # of the Taylor expansion of J
INVERSE = 8  # degree of V
STEPS = 8  # linear steps of w on a part, before any is halved
HALVINGS = 12  # a step is at least 2^-12 of that
DEGREE = 4  # of P
DEEPEST = 60  # a subinterval is at least 2^-60 of its piece
SPLITS = 4  # the defect is bounded on up to 2^4 pieces of a part
FAILURES = (*single.FAILURES, EOFError, lzma.LZMAError)


class Crashed(Exception):
    """A process of `in_order` broke, and not by one of FAILURES: an internal error, not a finding about the certificate."""


# --- Matrix polynomials in balls ---

def matrix(rows):
    return arb_mat([[arb(v) for v in row] for row in rows])


def up(x):
    """A float that is not below the ball x."""
    require(x.is_finite(), "a bound that is not finite")
    return np.nextafter(float(x.upper()), np.inf)


def ups(m):
    """`up` of each entry, as an array."""
    return np.array([up(v) for v in m.entries()]).reshape(m.nrows(), m.ncols())


def absolute(m):
    return arb_mat(m.nrows(), m.ncols(), [abs(v).upper() for v in m.entries()])


def product(a, b):
    """Coefficients of the product of two matrix polynomials."""
    out = [None] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] = u * v if out[i + j] is None else out[i + j] + u * v
    return out


def to_chebyshev(coefficients):
    """The sums of `coefficients` (numbers or matrices) that multiply T_0, T_1, ...: s^k is the sum over j <= k/2 of
    2^(1-k) C(k, j) T_(k-2j), and half of that for T_0. The weights are dyadic, so exact."""
    out = [0 * coefficients[0] for _ in coefficients]
    for k, c in enumerate(coefficients):
        for j in range(k // 2 + 1):
            out[k - 2 * j] = out[k - 2 * j] + c * arb((comb(k, j), 1 - k if 2 * j < k else -k))
    return out


def ranges(coefficients):
    """For each entry of a matrix polynomial on [-1, 1]: the middle c_0 and the bound sum |c_k|, k > 0, of the distance from it."""
    first, *rest = [m.entries() for m in to_chebyshev(coefficients)]
    spread = [sum((abs(v) for v in vs), arb(0)) for vs in zip(*rest)] if rest else [arb(0)] * len(first)
    return first, spread


def largest(coefficients):
    n, m = coefficients[0].nrows(), coefficients[0].ncols()
    return arb_mat(n, m, [(abs(c) + d).upper() for c, d in zip(*ranges(coefficients))])


# --- J~ along the path and in the tube ---

def series(jacobian, x, size, cap):
    """The coefficients of J~ along x (lists of coefficients), as `cap` matrices."""
    ctx.cap = cap
    try:
        rows = jacobian([arb_series(row[:cap]) for row in x])
    except (ArithmeticError, ValueError) as error:  # a denominator, or the argument of a logarithm, contains 0
        raise Rejected(f"J is not bounded: {error}") from error
    out = []
    for row in rows:
        for v in row:
            require(not isinstance(v, arb_series) or v.prec == cap, "a series lost terms")
    for k in range(cap):
        out.append(arb_mat([[(v[k] if isinstance(v, arb_series) else v if k == 0 else arb(0)) * size[j] / size[i]
                             for j, v in enumerate(row)] for i, row in enumerate(rows)]))
        require(all(v.is_finite() for v in out[-1].entries()), "J is not bounded")
    return out


def remainder(jacobian, x, size, order):
    """Bounds of the coefficient `order` of the series of J~ about any point of [-1, 1]."""
    around = arb_poly([arb(0, 1), 1])
    return absolute(series(jacobian, [arb_poly(row)(around).coeffs() for row in x], size, order + 1)[order])


def boxes(x, floor, width):
    """The tube: for each variable a ball with every x_i(s), and rho_i = width max(|x_i| on [-1, 1], floor_i), rounded up."""
    out = []
    for row, low in zip(x, floor):
        first, *rest = to_chebyshev(row)
        value = first + arb(0, up(sum((abs(v) for v in rest), arb(0))))
        out.append((value, up(arb(width) * arb(max(up(abs(value)), low)))))
    return out


def tube(jacobian, box, size):
    """Bounds of |J~(y) - J~(x(s))| for y in the tube: coefficient 1 of the series is the derivative of J~ along y - x(s), here for
    every direction and every point of the tube at once (mean value theorem)."""
    return absolute(series(jacobian, [[value + arb(0, rho), arb(0, rho)] for value, rho in box], size, 2)[1])


# --- M ---

def inverse_polynomial(p, degree):
    """Float coefficients of a polynomial near P^-1. A proposal."""
    nodes = np.cos(np.pi * (np.arange(degree + 1) + 0.5) / (degree + 1))
    values = np.linalg.inv(np.tensordot(np.vander(nodes, len(p), increasing=True), p, 1))
    return np.tensordot(np.linalg.inv(np.vander(nodes, increasing=True)), values, 1)


def frame_bounds(jacobian, x, p, half, size, tubes, order=ORDER, degree=INVERSE):
    """Upper bounds for s in [-1, 1], as arrays: M for x(s) and every y in the tube, for each of `tubes` (from `boxes`; None: only
    x(s)); |P|; |P^-1|. Also a dict with the sizes of the parts of M.

    jacobian: rows of J from a list of arb_series. x[i]: coefficients of x_i, balls. p[k]: coefficients of P, matrices of balls. half:
    half of the length in seconds, size: the diagonal of S, balls. Raises Rejected if it cannot.

    J~(x(s)) = sum of J_k s^k for k < order, plus s^order times the coefficient `order` of the series about some s in [-1, 1]. V (J~ P
    - P') without that remainder is a polynomial: its coefficients are computed, so that what cancels has cancelled, and only then is
    each entry bounded. E = I - V P is bounded in the same way. If |E| < 1 in the row-sum norm, P is invertible, P^-1 = (I - E)^-1 V, and
    |(I - E)^-1| <= (I - |E|)^-1. The remainder, and J~ in the tube minus J~ on x(s), are bounded by |V| |.| |P|."""
    saved = ctx.prec, ctx.cap
    ctx.prec = BITS
    try:
        n = len(x)
        identity = matrix(np.eye(n))
        v = [matrix(m) for m in inverse_polynomial(np.array([[[float(c) for c in row] for row in m.tolist()] for m in p]), degree)]
        inner = product(series(jacobian, x, size, order), p)
        for k in range(1, len(p)):
            inner[k - 1] = inner[k - 1] - k * p[k] / half
        middle, spread = ranges(product(v, inner))
        error = [-m for m in product(v, p)]
        error[0] = error[0] + identity
        error, v, p = largest(error), largest(v), largest(p)
        norm = max(up(sum((error[i, j] for j in range(n)), arb(0))) for i in range(n))
        require(norm < 0.5, "V is not close to the inverse of P")
        inverse = absolute((identity - error).inv())  # nonnegative, and above |(I - E)^-1|
        rest = v * remainder(jacobian, x, size, order) * p
        polynomial = arb_mat(n, n, [abs(a) + b for a, b in zip(middle, spread)])
        extra = rest + inverse * (error * (polynomial + rest))
        plain = [(a if k % (n + 1) == 0 else abs(a)) + b + c for k, (a, b, c) in enumerate(zip(middle, spread, extra.entries()))]
        plain = arb_mat(n, n, plain)
        found = [ups(plain if box is None else plain + inverse * (v * tube(jacobian, box, size) * p)) for box in tubes]
        return found, ups(p), ups(inverse * v), dict(error=norm, remainder=ups(rest).max(), extra=ups(extra).max())
    finally:
        ctx.prec, ctx.cap = saved


# --- P: its values at s = -1, -1/2, 0, 1/2, 1 of each subinterval, integers / 2^bits ---

def pack(nodes):
    """Text for an integer array (nodes, n, n): differences from node to node, their bytes sorted by weight, compressed."""
    steps = np.diff(nodes, axis=0, prepend=0)
    planes = np.frombuffer(steps.astype("<i8").tobytes(), np.uint8).reshape(-1, 8).T.tobytes()
    return base64.b64encode(lzma.compress(planes, preset=9)).decode()


def unpack(text, count, n):
    """The array of `pack`. b64decode and the decompressor let some additions pass and not others (AAAA after the end, but not after a
    "="), so the text has to be what b64encode gives, of one compressed stream with nothing after it."""
    require(type(text) is str, "the frames are not a text")
    compressed, size, unpacker = base64.b64decode(text, validate=True), 8 * count * n * n, lzma.LZMADecompressor()
    require(base64.b64encode(compressed).decode() == text, "the frames are not in the usual form of base64")
    data = unpacker.decompress(compressed, max_length=size + 1)
    require(unpacker.eof and not unpacker.unused_data and len(data) == size, "the frames do not have the right size")
    planes = np.frombuffer(data, np.uint8).reshape(8, -1).T
    return np.cumsum(np.frombuffer(planes.tobytes(), "<i8").reshape(count, n, n), axis=0)


POINTS = [fmpq(2 * i - DEGREE, DEGREE) for i in range(DEGREE + 1)]
INTERPOLATION = fmpq_mat([[s**k for k in range(DEGREE + 1)] for s in POINTS]).inv()


def frame_on(nodes, bits, u, parts):
    """Coefficients of P in s in [-1, 1] on part u of `parts` of a subinterval, from its values at the five points."""
    middle, scale = fmpq(2 * u + 1 - parts, parts), fmpq(1, parts)
    shift = fmpq_mat([[comb(k, i) * middle**(k - i) * scale**i if k >= i else 0 for k in range(DEGREE + 1)]
                      for i in range(DEGREE + 1)])
    weights = shift * INTERPOLATION
    values = [arb_mat([[arb((int(v), -bits)) for v in row] for row in m]) for m in nodes]
    return [sum((arb(weights[k, i]) * m for i, m in enumerate(values[1:], 1)), arb(weights[k, 0]) * values[0])
            for k in range(DEGREE + 1)]


# --- The certificate ---

class Chain:
    """What the certificate says about p, the cuts, S, the tube and P, with its form checked."""

    def __init__(self, certificate, n):
        tick, order, exponents = certificate["tick"], certificate["order"], certificate["e"]
        single.check_tick(tick)
        require(type(order) is int and 1 <= order <= 60, "order")
        size, floor, width, aim = (certificate[key] for key in ("size", "floor", "tube", "aim"))
        require(len(exponents) == len(size) == len(floor) == n, "number of variables")
        require(all(type(v) is float and math.isfinite(v) for v in (*size, *floor, width, aim)), "a number that is not finite")
        require(min(size) > 0 and min(floor) >= 0 and width > 0 and aim > 0, "S, the floor, the tube or the aim")
        self.n, self.tick, self.order, self.width, self.floor, self.aim = n, tick, order, width, floor, aim
        self.size = [arb(v) for v in size]
        self.lengths, self.polynomials, self.where = [], [], []  # where: piece, position / 2^-60, depth, parts
        for number, piece in enumerate(certificate["pieces"]):
            length, rows = piece["length"], piece["p"]
            require(type(length) is int and length > 0 and len(rows) == n, f"piece {number}: length or number of variables")
            require(all(0 < len(row) <= 200 for row in rows), f"piece {number}: the degree")
            self.lengths.append(length)
            self.polynomials.append([arb_poly([dyadic(c, e) for c in row]) for row, e in zip(rows, exponents)])
            position = 0
            for depth, parts in piece["cuts"]:
                require(type(depth) is int and 0 <= depth <= DEEPEST and type(parts) is int and 0 < parts <= 1024
                        and parts & (parts - 1) == 0, f"piece {number}: a cut")
                step = 1 << (DEEPEST - depth)
                require(position % step == 0, f"piece {number}: a subinterval that is not a dyadic part")
                self.where.append((number, position, depth, parts))
                position += step
            require(position == 1 << DEEPEST, f"piece {number}: the subintervals do not cover it")
        require(self.where, "no pieces")
        self.bits = certificate["frames"]["bits"]
        require(type(self.bits) is int and 0 <= self.bits <= 62, "the bits of P")
        self.nodes = unpack(certificate["frames"]["data"], DEGREE * len(self.where) + 1, n)

    def part(self, k, u):
        """Piece, j, parts: part u of subinterval k is part j of `parts` equal parts of that piece."""
        piece, position, depth, parts = self.where[k]
        return piece, (position >> (DEEPEST - depth)) * parts + u, parts << depth

    def time_width(self, piece):
        return dyadic(self.lengths[piece], self.tick)


def place(chain, k, u=None):
    piece, position, depth, _ = chain.where[k]
    begin = (sum(chain.lengths[:piece]) + chain.lengths[piece] * position / 2**DEEPEST) / 2**chain.tick
    return f"subinterval {k}" + ("" if u is None else f", part {u}") + f" (piece {piece}, t = {begin:.4e} s)"


def bounded(function):
    """J from f(x) -> (f, J), when f is bounded too."""
    def jacobian(x):
        f, rows = function(x, True)
        for v in f:
            finite = v.is_finite() if isinstance(v, arb) else all(v[k].is_finite() for k in range(ctx.cap))
            require(finite, "f is not bounded")
        return rows
    return jacobian


def defect(model, chain, piece, j, parts, unit, depth=SPLITS):
    """Upper bounds of |d| on that part, in S; split while the bound times the length of the piece is above aim `unit`."""
    polynomials, width = chain.polynomials[piece], chain.time_width(piece)
    middle, half = subinterval(j, parts)
    d = model.defect(polynomials, shifted(polynomials, middle), middle, half, width, chain.order)
    if depth and any(float(v * width) > chain.aim * u for v, u in zip(d, unit)):
        return np.maximum(*(defect(model, chain, piece, i, 2 * parts, unit, depth - 1) for i in (2 * j, 2 * j + 1)))
    return np.array([up(v / s) for v, s in zip(d, chain.size)])


def local(model, chain, k):
    """For each part of subinterval k, upper bounds as doubles: M, |P|, |P^-1|, S^-1 |d|, and rho; the largest p_T; whether p_T rises."""
    out = []
    for u in range(chain.where[k][3]):
        try:
            ctx.prec = FINE
            piece, j, parts = chain.part(k, u)
            middle, half = subinterval(j, parts)
            x = [p(arb_poly([middle, half])).coeffs() or [arb(0)] for p in chain.polynomials[piece]]
            box = boxes(x, chain.floor, chain.width)
            hottest = box[0][0] + arb(0, box[0][1])
            single.check_temperature(model, hottest)
            p = frame_on(chain.nodes[DEGREE * k:DEGREE * k + DEGREE + 1], chain.bits, u, chain.where[k][3])
            (m,), shape, inverse, _ = frame_bounds(bounded(model.at.f), x, p, half * chain.time_width(piece), chain.size, [box])
            d = defect(model, chain, piece, j, parts, [rho / chain.width for _, rho in box])
            out.append(dict(m=m, shape=shape, inverse=inverse, d=d, rho=np.array([rho for _, rho in box]), top=up(box[0][0]),
                            rises=bool(arb_poly(x[0]).derivative()(arb(0, 1)) > 0)))
        except (Rejected, ArithmeticError, ValueError) as error:
            raise Rejected(f"{place(chain, k, u)}: {error}") from error
    return out


def euler(a, d, left, h):
    """w at both ends of a step with slope > a w + d at both. The slope is the one asked for at the right end, or a larger number
    `given` where the left end asks for more. A fast variable that is asked to jump gets a larger left end instead. A proposal, with
    a margin of 1e-9 of each term and 1e-15 of w over h, twice that where it is easy, so that rounding does not matter."""
    n = len(a)
    fast = -h * np.diag(a) > 1
    stiff = np.maximum(-h * np.diag(a), 1)
    left = np.maximum(left, h * d / stiff)
    fixed, given, wide = np.zeros(n, bool), np.zeros(n), a + 2e-9 * abs(a)
    for _ in range(200):
        rounding = 1e-15 * left / h
        right = np.linalg.solve(np.eye(n) - h * np.where(fixed[:, None], 0, wide), left + h * np.where(fixed, given, d * (1 + 2e-9) + 2 * rounding))
        ask_left, ask_right = (a @ w + d + 1e-9 * (abs(a) @ w + d) + rounding for w in (left, right))
        slope = (right - left) / h
        jump = fast & (ask_left > slope)
        low = np.where(fixed, np.maximum(ask_left, ask_right) > slope, ~fast & (ask_left > slope))
        if not jump.any() and not low.any():
            return left, right
        given = np.where(low, np.maximum(ask_left, ask_right) + 1e-9 * (abs(a) @ right + d) + rounding, given)
        fixed |= low
        left = np.where(jump, left * (1 + 1e-6) + (ask_left - slope) * h * (1 + stiff) / stiff**2, left)
    raise Rejected("no bound found on a subinterval")


def column(values):
    return arb_mat([[arb(float(v))] for v in values])


class Margins(dict):
    """The tightest place of each kind of check. Information for the reader; no check uses it."""

    def note(self, name, value, where, sign=1):
        if name not in self or sign * value < sign * self[name][0]:
            self[name] = float(value), where


def march(chain, start, results, target, a, b):
    """Steps 4 to 6 and the event, for the bounds of `local` of all subintervals in order. Returns the margins."""
    now, last, reached, margins = 0, start, False, Margins()
    w = column([0] * chain.n)
    ctx.prec = FINE
    for k, parts in enumerate(results):
        piece, position, *_ = chain.where[k]
        polynomials, length = chain.polynomials[piece], chain.lengths[piece]
        for u, row in enumerate(parts):
            here = place(chain, k, u)
            _, j, count = chain.part(k, u)
            m, inverse = matrix(row["m"]), matrix(row["inverse"])
            if j == 0:  # p may jump
                if piece:
                    now += chain.lengths[piece - 1]
                jump = column([up(abs(p(arb(0)) - x) / s) for p, x, s in zip(polynomials, last, chain.size)])
                last = [p(arb(1)) for p in polynomials]
                before, w = w, w + inverse * jump
                margins.note("jumps of p: largest part of w", max(float(1 - v / t) if t > 0 else 0 for v, t in zip(before.entries(), w.entries())),
                             here, -1)
            g = inverse * column(row["d"])
            bound = np.array([up(v) for v in g.entries()])
            widest, position, depth, taken = np.zeros(chain.n), 0, 0, 0  # position: in units of the smallest step
            while position < STEPS << HALVINGS:
                h = chain.time_width(piece) / ((count * STEPS) << depth)
                left = np.array([up(v) for v in w.entries()])
                try:
                    left, right = euler(row["m"], bound, left * (1 + 1e-12) + 1e-300, float(h))
                except (Rejected, ValueError) as error:  # a proposal is missing: try half the step
                    depth += 1
                    require(depth <= HALVINGS, f"{here}: {error}")
                    continue
                ends = column(left), column(right)
                require(all(v > 0 for side in ends for v in side.entries()), f"{here}: a bound that is not positive")
                require(all(v >= t for v, t in zip(ends[0].entries(), w.entries())), f"{here}: w falls, or does not cover the jump of p")
                slope = (ends[1] - ends[0]) * (1 / h)
                for side in ends:  # the right-hand side is linear in t on the step, so its largest value is at an end
                    ask = m * side + g
                    for i in range(chain.n):
                        require(slope[i, 0] > ask[i, 0], f"{here}: the bound {i} of z grows too slowly")
                        margins.note("w' - M w - g over |w'| + |M w + g|: smallest",
                                     float((slope[i, 0] - ask[i, 0]) / (abs(slope[i, 0]) + abs(ask[i, 0]))), here)
                widest = np.maximum(widest, np.maximum(left, right))
                w = ends[1]
                position, taken = position + (1 << (HALVINGS - depth)), taken + 1
                while depth and position % (1 << (HALVINGS - depth + 1)) == 0:  # both halves are done: back to the longer step
                    depth -= 1
            require(position == STEPS << HALVINGS, f"{here}: the steps of w do not cover the part")
            margins.note("steps of w on one part: most", taken, here, -1)
            error = [s * v for s, v in zip(chain.size, (matrix(row["shape"]) * column(widest)).entries())]
            for i, (v, rho) in enumerate(zip(error, row["rho"])):
                require(v < arb(float(rho)), f"{here}: variable {i} may leave the tube")
                margins.note("bound of |x - p| over the tube: largest", float(v) / rho, f"variable {i}, {here}", -1)
            # the temperature on [0, a] and at b; times in units of a tick / count
            begin, end = now * count + j * length, now * count + (j + 1) * length
            if begin < a * count:
                top = arb(float(row["top"]))
                if row["rises"]:  # largest at the right end
                    top = polynomials[0](ball(Fraction(min(end, a * count) - now * count, length * count)))
                require(top + error[0] < target, f"{here}: T0 + rise may be reached before a")
                margins.note("T0 + rise - T - its bound on [0, a], K: smallest", float(target - top - error[0]), here)
            if begin <= b * count <= end and not reached:
                at_b = polynomials[0](ball(Fraction(b - now, length)))
                require(at_b - error[0] > target, f"{here}: T0 + rise may not be reached at b")
                margins["T - its bound - T0 - rise at b, K"] = float(at_b - error[0] - target), here
                margins["bound of |T - p_T| at b, K"] = float(error[0]), here
                reached = True
    require(reached, "the pieces end before b")
    return margins


def _work(function, numbers, reader, writer):
    """One of the processes of `in_order`. A failure is its last message: Rejected, or Crashed for an error that is not one of FAILURES."""
    reader.close()
    for k in numbers:
        try:
            result = function(k)
        except (Rejected, *FAILURES) as error:
            writer.send(Rejected(single.reason(error)))
            return
        except Exception as error:
            crashed = Crashed(f"subinterval {k}: {error!r}")
            crashed.add_note("In the worker process:\n" + "".join(traceback.format_exception(error)))
            writer.send(crashed)
            return
        writer.send(result)


def in_order(function, count, jobs):
    """function(0), ..., function(count - 1), computed by `jobs` processes. Raises Rejected or Crashed in the turn of a k that failed,
    and Crashed as soon as a process has died. That shows because each has a pipe of its own, and nobody else holds the end it writes
    to: the pipe ends. (multiprocessing.Pool would wait for ever.)"""
    context, processes, owed, done = multiprocessing.get_context("fork"), [], {}, {}
    try:
        for i in range(min(jobs, count)):
            reader, writer = context.Pipe(duplex=False)
            numbers = range(i, count, jobs)
            process = context.Process(target=_work, args=(function, numbers, reader, writer), daemon=True)
            process.start()
            writer.close()  # before the next process starts, which would inherit it
            processes.append(process)
            owed[reader] = list(reversed(numbers))
        for k in range(count):
            while k not in done:
                for reader in wait(list(owed)):
                    try:
                        result = reader.recv()
                    except (EOFError, OSError) as error:
                        raise Crashed(f"a process died before it finished subinterval {owed[reader][-1]}") from error
                    done[owed[reader].pop()] = result
                    if not owed[reader] or isinstance(result, (Rejected, Crashed)):
                        del owed[reader]
            result = done.pop(k)
            if isinstance(result, (Rejected, Crashed)):
                raise result
            yield result
    finally:
        for process in processes:
            process.terminate()
        for process in processes:
            process.join()


def examine(model, certificate, target, jobs=1):
    """All checks after the reading of the problem. model: `at.f`, `start`, `t_low`, `t_high`, `defect`, as Model of check.py."""
    chain = Chain(certificate, len(model.start))
    a, b = certificate["a"], certificate["b"]
    require(type(a) is int and type(b) is int and 0 <= a <= b, "the interval [a, b]")
    require(jobs >= 1, "the number of processes")
    count = len(chain.where)
    if jobs == 1:
        return march(chain, model.start, (local(model, chain, k) for k in range(count)), target, a, b)
    with contextlib.closing(in_order(lambda k: local(model, chain, k), count, jobs)) as results:
        return march(chain, model.start, results, target, a, b)


def check(certificate, mechanism, thermo, jobs=1):
    """The interval [a, b] in seconds, as Fractions, and the margins. mechanism, thermo: each a Source. Raises Rejected."""
    try:
        single.check_form(certificate, "check_frame.py")
        problem = certificate["problem"]
        model = Model(reactor_of(problem, mechanism, thermo))
        rise = exact(problem["rise"], "rise")
        require(rise > 0, "rise is not positive: T0 + rise is reached at the start")
        margins = examine(model, certificate, ball(Fraction(problem["t0"]) + rise), jobs)
        return Fraction(certificate["a"], 2**certificate["tick"]), Fraction(certificate["b"], 2**certificate["tick"]), margins
    except FAILURES as error:
        raise Rejected(f"{type(error).__name__}: {error}") from error


def decimal(x, digits, upward):
    """A decimal with `digits` digits after the point, not below (upward) or not above the Fraction x >= 0."""
    if x == 0:
        return "0"
    power = math.floor(math.log10(x.numerator) - math.log10(x.denominator)) - 1  # at most the decimal exponent
    while x >= Fraction(10)**(power + 1):
        power += 1
    scaled = x / Fraction(10)**(power - digits)
    n = -(-scaled.numerator // scaled.denominator) if upward else scaled.numerator // scaled.denominator
    text = str(n)  # one digit more if it was rounded up to a power of 10; the exponent takes care of it
    return f"{text[0]}.{text[1:]}e{power - digits + len(text) - 1:+03d}"


def main():
    parser = argparse.ArgumentParser()
    for name in ("certificate", "mechanism", "thermo"):
        parser.add_argument(name)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    begin = time.perf_counter()
    try:
        sources = [Source.read(path) for path in (args.certificate, args.mechanism, args.thermo)]
        certificate = json.loads(sources[0].text)
        a, b, margins = check(certificate, *sources[1:], args.jobs)
    except (Rejected, *FAILURES) as error:
        say(f"UNKNOWN: rejected, {single.reason(error)}")
        return 1
    problem, digits = certificate["problem"], 3
    while digits < 60 and Fraction(1, 10**digits) > (b - a) / b / 10:
        digits += 1
    ends = decimal(a, digits, False), decimal(b, digits, True)
    width = Fraction(ends[1]) - Fraction(ends[0])  # of the interval as printed, so not below that of [a, b]
    cuts = [cut for piece in certificate["pieces"] for cut in piece["cuts"]]
    spent = time.process_time(), sum(os.times()[2:4])
    tightest = "\n".join(f"    {name} {value:.2e}, {where}" for name, (value, where) in margins.items())
    # One text, printed when all of it exists: an error on the way must not leave a verdict on stdout. The texts of the certificate and the
    # names of the files go through one_line, so none of them can add a line that looks like a verdict.
    first = one_line(f"VERIFIED: from {problem['t0']} K, {problem['pressure']} Pa, {problem['moles']}, T first reaches T0 + {problem['rise']} K in")
    print(f"{first}\n  [{a.numerator}/{a.denominator}, {b.numerator}/{b.denominator}] s, that is\n  "
          f"[{ends[0]}, {ends[1]}] s, width {decimal(width, 2, True)} s\n"
          f"  {len(certificate['pieces'])} pieces, {len(cuts)} subintervals, {sum(parts for _, parts in cuts)} parts, "
          f"{time.perf_counter() - begin:.0f} s, {sum(spent):.0f} CPU s\n"
          "  The tightest place of each kind of check. These are plain doubles, for information, and not certified:\n"
          f"{tightest}\n{single.describe_inputs(*sources)}")
    return 0


if __name__ == "__main__":
    run(main)
