"""Does the bound of frames.py survive when its matrix M is enclosed instead of sampled? No checker, no proof of anything about x.

    uv run python experiments/vign1/enclose.py {turn,h2,gri30-c2,gri30} [--all] [--limit 0.1]

An error is written e = S P(t) z, S a fixed diagonal scaling and P a polynomial frame. |z| grows at most like z' = M z, with M
above the comparison matrix of A = P^-1 (J~ P - P'), J~ = S^-1 J(x) S, at every time of a subinterval and every x in a tube.

Rigorous, in ball arithmetic: M, for the float coefficients of x(t), P(t) and the float S and length that are given to `enclose`.
Not rigorous: that x(t) is near the solution (it is fitted to a float trajectory, and its defect is not looked at), and the growth,
a float product of exp(length M). So nothing here is a statement about the true solution or about an ignition delay.

How, with s in [-1, 1] on the subinterval:
  1. J~(x(s)) = sum of J_k s^k for k < order, plus s^order times the coefficient `order` of the series about ANY s in [-1, 1]
     (Taylor's theorem, entry by entry).
  2. V(s), a float polynomial near P^-1. V (J~ P - P') without the remainder is a polynomial in s: its coefficients are computed, so
     that what cancels has cancelled, and only then is each entry bounded, by the sum of its Chebyshev coefficients.
  3. E = I - V P is bounded in the same way; A = (I - E)^-1 V (J~ P - P'), and |(I - E)^-1| <= (I - |E|)^-1 if |E| < 1 in norm.
  4. The remainder, and J~ in the tube minus J~ on x(s), are bounded by |V| |.| |P|. The second is the derivative of J~ along any
     direction in the tube, at any point of the tube (mean value theorem), from a series of two terms.

The tube is |x_i - x_i(s)| <= r max(|x_i(s)| on the subinterval, |x_i| at the reference time of frames.py); for T that is r T.
With --parts, "the subinterval" is here and above the part.

What a checker would have to add:
  - Joins. M says nothing about them. x(t) is fitted on each subinterval by itself and jumps at the ends, and the two polynomials P
    that meet there agree with the same float Q only up to rounding. z must be multiplied by a bound of |P_new^-1 P_old| and the
    jump of x added to the error; `growth` does neither.
  - Parts. `split` computes the coefficients on each part in floats. The parts cover [-1, 1] exactly, but their x and P are not
    exactly those of the whole, so neighbours differ by rounding at the common end. Either the certificate holds the polynomials of
    the parts, and each common end is a join as above, or the shift has to be done in balls. Lengths are rounded floats too.
  - The NASA range. J uses for each species the polynomial that holds at T0, and `enclose` does not check that T stays there."""
import argparse
import multiprocessing
import os
import time
from math import comb

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from flint import arb, arb_mat, arb_poly, arb_series, ctx  # noqa: E402
from numpy.polynomial import chebyshev  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import frames  # noqa: E402
from check import ball  # noqa: E402
from chemcert.check import Rejected, require  # noqa: E402
from growth import comparison  # noqa: E402
from scaling import CASES, case_reactor, trajectory  # noqa: E402

BITS = 96
ORDER = 10  # of the Taylor expansion of J
INVERSE = 8  # degree of V
FIT = 8  # degree of x
WIDTHS = (0, 1e-10, 1e-8, 1e-7)


def matrix(rows):
    return arb_mat([[arb(v) for v in row] for row in rows])


def up(x):
    """A float that is not below the ball x."""
    require(x.is_finite(), "a bound that is not finite")
    return np.nextafter(float(x.upper()), np.inf)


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
    """The sums of `coefficients` (numbers or matrices) that multiply T_0, T_1, ... The weights are dyadic, so floats are exact."""
    out = [0 * coefficients[0] for _ in coefficients]
    for k, c in enumerate(coefficients):
        for i, w in enumerate(chebyshev.poly2cheb([0] * k + [1])):
            if w:
                out[i] = out[i] + c * arb(float(w))
    return out


def ranges(coefficients):
    """For each entry of a matrix polynomial on [-1, 1]: the middle c_0 and the bound sum |c_k|, k > 0, of the distance from it."""
    first, *rest = [m.entries() for m in to_chebyshev(coefficients)]
    spread = [sum((abs(v) for v in vs), arb(0)) for vs in zip(*rest)] if rest else [arb(0)] * len(first)
    return first, spread


def largest(coefficients):
    n, m = coefficients[0].nrows(), coefficients[0].ncols()
    return arb_mat(n, m, [(abs(c) + d).upper() for c, d in zip(*ranges(coefficients))])


def series(jacobian, x, size, cap):
    """The coefficients of J~ along x (lists of coefficients), as `cap` matrices."""
    ctx.cap = cap
    try:
        rows = jacobian([arb_series(row[:cap]) for row in x])
    except (ArithmeticError, ValueError) as error:  # a denominator, or the argument of a logarithm, contains 0
        raise Rejected(f"J is not bounded: {error}") from error
    n, out = len(rows), []
    for row in rows:
        for v in row:
            require(not isinstance(v, arb_series) or v.prec == cap, "a series lost terms")
    for k in range(cap):
        out.append(arb_mat([[(v[k] if isinstance(v, arb_series) else v if k == 0 else arb(0)) * size[j] / size[i]
                             for j, v in enumerate(row)] for i, row in enumerate(rows)]))
        require(all(v.is_finite() for v in out[-1].entries()), "J is not bounded")
    assert out[0].nrows() == n
    return out


def remainder(jacobian, x, size, order):
    """Bounds of the coefficient `order` of the series of J~ about any point of [-1, 1]."""
    around = arb_poly([arb(0, 1), 1])
    return absolute(series(jacobian, [arb_poly(row)(around).coeffs() for row in x], size, order + 1)[order])


def tube(jacobian, x, size, floor, width):
    """Bounds of |J~(y) - J~(x(s))| for |y_i - x_i(s)| <= width max(|x_i| on [-1, 1], floor_i)."""
    box = []
    for row, low in zip(x, floor):
        first, *rest = to_chebyshev(row)
        value = first + arb(0, up(sum((abs(v) for v in rest), arb(0))))
        w = arb(width) * arb(max(up(abs(value)), low))
        move = arb(0, up(w))
        box.append([value + move, move])
    return absolute(series(jacobian, box, size, 2)[1])


def inverse_polynomial(p, degree):
    """Float coefficients of a polynomial near P^-1."""
    nodes = np.cos(np.pi * (np.arange(degree + 1) + 0.5) / (degree + 1))
    values = np.linalg.inv(np.tensordot(np.vander(nodes, len(p), increasing=True), p, 1))
    return np.tensordot(np.linalg.inv(np.vander(nodes, increasing=True)), values, 1)


def enclose(jacobian, x, p, half, size, floor, widths=WIDTHS, order=ORDER, degree=INVERSE):
    """M for each width, float matrices, and a dict with the sizes of the parts (times 1/s, norms). All arguments are exact floats.

    jacobian: rows of J from a list of arb_series. x[i], p[k]: coefficients of x_i and coefficient matrices of P, in s. half: half
    of the length in seconds. size: the diagonal of S. floor: see `tube`. Raises Rejected if it cannot."""
    saved = ctx.prec, ctx.cap
    ctx.prec = BITS
    try:
        n = len(x)
        x, size = [[arb(float(c)) for c in row] for row in x], [arb(float(v)) for v in size]
        v = [matrix(m) for m in inverse_polynomial(p, degree)]
        p = [matrix(m) for m in p]
        slope = [k * m / arb(float(half)) for k, m in enumerate(p)][1:]
        inner = product(series(jacobian, x, size, order), p)
        for k, m in enumerate(slope):
            inner[k] = inner[k] - m
        middle, spread = ranges(product(v, inner))
        error = [-m for m in product(v, p)]
        error[0] = error[0] + matrix(np.eye(n))
        error, v, p = largest(error), largest(v), largest(p)
        norm = max(up(sum((error[i, j] for j in range(n)), arb(0))) for i in range(n))
        require(norm < 0.5, "V is not close to the inverse of P")
        inverse = absolute((matrix(np.eye(n)) - error).inv())  # nonnegative, and above |(I - E)^-1|
        rest = v * remainder(jacobian, x, size, order) * p
        polynomial = arb_mat(n, n, [abs(a) + b for a, b in zip(middle, spread)])
        extra = rest + inverse * (error * (polynomial + rest))
        plain = [a + b if k % (n + 1) == 0 else abs(a) + b for k, (a, b) in enumerate(zip(middle, spread))]
        plain = [a + b for a, b in zip(plain, extra.entries())]
        found = []
        for width in widths:
            more = inverse * (v * tube(jacobian, x, size, floor, width) * p) if width else arb_mat(n, n)
            found.append(np.array([up(a + b) for a, b in zip(plain, more.entries())]).reshape(n, n))
        return found, dict(error=norm, remainder=max(map(up, rest.entries())), extra=max(map(up, extra.entries())))
    finally:
        ctx.prec, ctx.cap = saved


def sampled(jacobian, x, p, half, size, points):
    """The comparison matrices of A at the points s, in floats. jacobian: from a list of floats to rows."""
    out = []
    for s in points:
        powers = s ** np.arange(max(len(p), x.shape[1]))
        slope = np.arange(1, len(p)) * powers[:len(p) - 1] / half
        frame = np.tensordot(powers[:len(p)], p, 1)
        j = np.array(jacobian(list(x @ powers[:x.shape[1]]))) / size[:, None] * size
        out.append(comparison(np.linalg.solve(frame, j @ frame - np.tensordot(slope, p[1:], 1))))
    return np.array(out)


def frame_polynomial(q):
    """Coefficients in s of the polynomial through matrices at equally spaced points of [-1, 1]."""
    return np.tensordot(np.linalg.inv(np.vander(np.linspace(-1, 1, len(q)), increasing=True)), q, 1)


def split(x, p, parts):
    """x and P on `parts` equal parts of [-1, 1], again in s in [-1, 1]. In floats: the new polynomials are what is enclosed."""
    def move(c, middle):  # along the first axis
        n = len(c)
        t = np.array([[comb(k, i) * middle ** (k - i) / parts**i if k >= i else 0 for k in range(n)] for i in range(n)])
        return np.tensordot(t, c, 1)
    return [(move(x.T, m).T, move(p, m)) for m in (2 * np.arange(parts) + 1) / parts - 1]


# A frame that turns by an angle x_0(t), rates 1 and -fast: A = diag(1, -fast) in the exact frame R(x_0).
def turning(fast, speed):
    """J = R diag(1, -fast) R^T + speed K for floats or series; K is the generator of the turn."""
    def jacobian(x):
        if isinstance(x[0], arb_series):
            s, c = x[0].sin(), x[0].cos()
        else:
            s, c = np.sin(x[0]), np.cos(x[0])
        gap = 1 + fast
        return [[c * c * gap - fast, s * c * gap - speed], [s * c * gap + speed, s * s * gap - fast]]
    return jacobian


def turn_case(fast, speed, middle, half, degree=4):
    """Arguments of `enclose` for the turn: x = (angle, 1), P through the exact frame at degree + 1 points."""
    angles = speed * (middle + half * np.linspace(-1, 1, degree + 1))
    c, s = np.cos(angles), np.sin(angles)
    x = np.array([[speed * middle, speed * half], [1.0, 0.0]])
    return x, frame_polynomial(np.moveaxis(np.array([[c, -s], [s, c]]), -1, 0)), half, np.ones(2), np.ones(2)


def turn():
    print("turn: exact M = diag(1, -fast). Turn by 2 speed half in a subinterval; the largest error of an entry of M times its length")
    print(f"{'fast half':>10} {'speed half':>10} {'sampled':>9} " + " ".join(f"{f'r={r:g}':>9}" for r in WIDTHS))
    points = np.linspace(-1, 1, 33)
    for fast in (1e1, 1e3, 1e5):
        for speed in (0.05, 0.2):
            arguments = turn_case(fast, speed, 0.5, 1.0)
            jacobian, exact = turning(fast, speed), np.diag([1.0, -fast])
            found, _ = enclose(jacobian, *arguments)
            near = sampled(jacobian, *arguments[:4], points).max(0)
            print(f"{fast:10g} {speed:10g} " + " ".join(f"{2 * np.abs(m - exact).max():9.2e}" for m in (near, *found)))


def fitted(edges, solution, size, degree):
    """Coefficients of x on each subinterval, and the largest distance from the trajectory, over size."""
    def nodes(m):
        return np.cos(np.pi * (np.arange(m) + 0.5) / m)
    fit = np.linalg.pinv(np.vander(nodes(2 * degree + 2), degree + 1, increasing=True))
    test = np.vander(np.linspace(-1, 1, 41), degree + 1, increasing=True)
    x, off = [], []
    for a, b in zip(edges, edges[1:]):
        def at(s):
            return solution(np.clip((a + b) / 2 + (b - a) / 2 * s, 0, None)).T / size
        c = fit @ at(nodes(2 * degree + 2))
        off.append(np.abs(test @ c - at(np.linspace(-1, 1, 41))).max(0))
        x.append((c * size).T)
    return dict(x=np.array(x), off=np.array(off))


class Problem:
    """One of the cases of scaling.py with the frames and the subintervals of frames.py."""

    def __init__(self, case, limit, start=360, degree=4):
        self.reactor = case_reactor(case)
        data, sources = frames.prepare(case)
        self.data = frames.subdivided(case, data, sources, limit, start, degree)
        self.degree = degree
        self.edges, self.size = self.data.times[::8], np.exp(self.data.logs["fixed"][0])
        # x at the reference time; for T the data hold 1 K instead, and T itself is always larger
        self.floor = np.where(np.arange(len(self.size)) == 0, 0.0, self.data.first)
        self.sources = [*sources, limit, start, degree, fitted, FIT, trajectory]
        fit = frames.kept(f"{case}-fit-{limit}-{start}-{degree}", self.sources,
                          lambda: fitted(self.edges, trajectory(self.reactor, 1e-9, 1e-14).sol, self.size, FIT))
        self.x, self.off = fit["x"], fit["off"]
        self.exact, self.floats = self.reactor.at(ball), self.reactor.at(float)

    def __len__(self):
        return len(self.edges) - 1

    def arguments(self, k):
        nodes = 8 * k + np.arange(0, 9, 8 // self.degree)
        p = frame_polynomial(self.data.frames["fixed"][nodes])
        return self.x[k], p, (self.edges[k + 1] - self.edges[k]) / 2

    def diagonal(self, k):
        """Rates of the frame at node k: the diagonal of Q^T J~ Q (that of K is 0)."""
        q = self.data.frames["fixed"][k]
        return np.einsum("ji,jk,ki->i", q, self.data.scaled(k, self.size), q)

    def crossings(self, fast=1e6):
        """Subintervals in which two rates of the frame, both faster than `fast`, change their order; the fastest first."""
        found = {}
        before = self.diagonal(0)
        for k in range(len(self)):
            now = self.diagonal(8 * k + 8)
            a, b = before[:, None] - before, now[:, None] - now
            rate = np.minimum(np.minimum(-before[:, None], -before), np.minimum(-now[:, None], -now))
            crossed = rate[(a * b < 0) & (rate > fast)]
            if len(crossed):
                found[k] = crossed.max()
            before = now
        return sorted(found, key=found.get, reverse=True)

    def measure(self, k, parts=1):
        """For subinterval k: M sampled as in frames.py, M sampled on x(t), M enclosed for each of WIDTHS, |I - V P|, the
        remainder, CPU seconds. The enclosure is the largest over equal parts of the subinterval; NaN if it is refused."""
        x, p, half = self.arguments(k)
        old = self.data.inside(8 * k, 8 * k + 8, "fixed", self.degree)
        near = sampled(lambda v: self.floats.f(v, True)[1], x, p, half, self.size, np.linspace(-1, 1, 9)).max(0)
        begin = time.process_time()
        try:
            runs = [enclose(lambda v: self.exact.f(v, True)[1], u, v, half / parts, self.size, self.floor)
                    for u, v in ([(x, p)] if parts == 1 else split(x, p, parts))]
            found = np.max([r[0] for r in runs], axis=0)
            error, rest = (max(r[1][key] for r in runs) for key in ("error", "remainder"))
        except Rejected as reason:
            print(f"subinterval {k}, {parts} part(s): refused, {reason}", flush=True)
            found, error, rest = np.full((len(WIDTHS), *near.shape), np.nan), np.nan, np.nan
        return dict(old=old, near=near, found=found, error=error, remainder=rest, seconds=time.process_time() - begin)


def follow(problem, nodes):
    """Q that follows J of the polynomials x(t), J known at `nodes` points of each subinterval and linear between them."""
    steps = np.arange(nodes) / nodes
    times = np.append((problem.edges[:-1, None] + np.diff(problem.edges)[:, None] * steps).ravel(), problem.edges[-1])
    points = [row @ (2 * s - 1) ** np.arange(FIT + 1) for row in problem.x for s in steps] + [problem.x[-1].sum(1)]
    js = np.array([problem.floats.f(list(v), True)[1] for v in points], dtype=float)
    return dict(times=times, js=js, q=frames.moving_frame(times, js, np.tile(problem.data.logs["fixed"][0], (len(times), 1))))


class Followed(Problem):
    """The same x(t), but Q follows J of x(t); in frames.py Q follows a J that is linear between the nodes of another grid. This Q
    turns faster at some times, so the rule of frames.py is applied again: a subinterval is halved while the largest rate of the
    sampled M times its length is above the limit, as far as `nodes` (8, 16, 32, ... in each of the old subintervals) allow."""

    def __init__(self, case, limit, nodes):
        super().__init__(case, limit)
        self.sources = [*self.sources, follow, nodes]
        a = frames.kept(f"{case}-followed-{limit}-{nodes}", self.sources, lambda: follow(self, nodes))
        self.sources += [Followed, rate]
        logs = np.tile(self.data.logs["fixed"][0], (len(a["times"]), 1))
        fine = frames.Data(a["times"], a["js"], {"fixed": logs}, {"fixed": a["q"]}, self.data.first, self.data.last)
        kept, xs = [], []

        def halve(i, j, x):
            gain = rate(fine.inside(i, j, "fixed", self.degree)) * (fine.times[j] - fine.times[i])
            if gain > limit and j - i > 8:
                left, right = (u for u, _ in split(x, np.zeros((1, 1, 1)), 2))
                halve(i, (i + j) // 2, left)
                halve((i + j) // 2, j, right)
            else:
                if gain > limit:
                    print(f"still above the limit: {fine.times[i]:.3e} s, {gain:.3f}")
                kept.extend(range(i, j, (j - i) // 8))
                xs.append(x)
        for k, x in enumerate(self.x):
            halve(nodes * k, nodes * (k + 1), x)
        kept.append(len(fine.times) - 1)
        self.data = frames.Data(fine.times[kept], fine.js[kept], {"fixed": logs[kept]}, {"fixed": fine.frames["fixed"][kept]},
                                fine.first, fine.last)
        self.x, self.edges = np.array(xs), self.data.times[::8]


def rate(m):
    return np.linalg.eigvals(m).real.max()


def _measure(job):
    return PROBLEM.measure(*job)


def measured(problem, name, jobs, parts):
    """`measure` for each of the subintervals `jobs`, on 2 processes; stored in out/ as in frames.py."""
    def run():
        with multiprocessing.get_context("fork").Pool(2) as pool:
            rows = list(pool.imap(_measure, [(k, parts) for k in jobs]))
        return {key: np.array([row[key] for row in rows]) for key in rows[0]}
    code = [matrix, up, absolute, product, to_chebyshev, ranges, largest, series, remainder, tube, inverse_polynomial, enclose, sampled,
            frame_polynomial, split, comparison, Problem]
    rows = frames.kept(f"{name}-{parts}", [*problem.sources, *code, BITS, ORDER, INVERSE, WIDTHS, [int(k) for k in jobs], parts], run)
    return {k: {key: v[i] for key, v in rows.items()} for i, k in enumerate(jobs)}


def growth(problem, ms):
    """log10 of the growth, as in Data.follow."""
    data, q = problem.data, problem.data.frames["fixed"]
    z = frames.Growth(q[0].T / problem.size * data.first)
    for m, h in zip(ms, np.diff(problem.edges)):
        z.times(*frames.metzler_expm(h * m))
    return z.value(problem.size[:, None] / data.last[:, None] * q[-1])


def shares(problem, before, after):
    """What each subinterval adds to the natural logarithm of the growth when its M changes from before[k] to after[k], to first
    order: the mean over the subinterval of h y (after - before) z / y z, from its two ends; z is what arrives at a time and y
    what the rest of the way makes of it. The scales of y and z cancel."""
    q, lengths = problem.data.frames["fixed"], np.diff(problem.edges)
    es = [frames.metzler_expm(h * m)[0] for m, h in zip(before, lengths)]
    z = [np.abs(q[0].T / problem.size * problem.data.first).sum(1)]
    for e in es:
        z.append(e @ z[-1] / (e @ z[-1]).max())
    back = np.abs(problem.size[:, None] / problem.data.last[:, None] * q[-1])
    y = [back[np.argmax(back @ z[-1])]]
    for e in es[::-1]:
        y.append(y[-1] @ e / (y[-1] @ e).max())
    y = y[::-1]
    return np.array([h * sum(v @ (n - m) @ u / (v @ u) for v, u in ((y[k], z[k]), (y[k + 1], z[k + 1]))) / 2
                     for k, (h, m, n) in enumerate(zip(lengths, before, after))])


def main():
    global PROBLEM
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=["turn", *CASES])
    parser.add_argument("--all", action="store_true", help="all subintervals, and the growth; otherwise the hard ones")
    parser.add_argument("--limit", type=float, default=0.1, help="of the rule \"halved\" in frames.py")
    parser.add_argument("--nodes", type=int, default=0, help="Q follows J of x(t), known at so many points of each subinterval "
                        "(8, 16, ...); 0: Q of frames.py")
    parser.add_argument("--parts", type=int, default=1, help="a power of 2: split a subinterval into up to so many parts, for the "
                        "enclosure only, while its excess is above --excess")
    parser.add_argument("--excess", type=float, default=0.005)
    args = parser.parse_args()
    if args.case == "turn":
        return turn()
    PROBLEM = problem = Followed(args.case, args.limit, args.nodes) if args.nodes else Problem(args.case, args.limit)
    lengths = np.diff(problem.edges)
    print(f"{len(problem)} subintervals, {lengths.min():.1e} to {lengths.max():.1e} s; x of degree {FIT}, P of degree "
          f"{problem.degree}, J to order {ORDER}, V of degree {INVERSE}")
    print(f"distance of x(t) from the trajectory, over the largest value: at most {problem.off.max():.1e}, median over the "
          f"subintervals {np.median(problem.off.max(1)):.1e}", flush=True)
    gain = np.array([rate(problem.data.inside(8 * k, 8 * k + 8, "fixed", problem.degree)) for k in range(len(problem))]) * lengths
    groups = {"near t = 0": list(range(5)), "largest rate": np.argsort(-gain)[:10].tolist()}
    crossing = problem.crossings()
    groups["crossing"] = [k for k in crossing if k not in sum(groups.values(), [])][:10]
    print(f"{len(crossing)} subintervals where two rates above 1e6 /s cross", flush=True)
    jobs = list(range(len(problem))) if args.all else sorted(sum(groups.values(), []))
    name = f"{args.case}-enclosed-{args.limit}-{args.nodes}-{'all' if args.all else 'hard'}"

    def line(k, row):
        ms = [row["old"], row["near"], *row["found"]]
        rates = " ".join(f"{rate(m) * lengths[k]:9.4f}" if np.isfinite(m).all() else f"{'refused':>9}" for m in ms)
        return f"{k:5} {problem.edges[k]:10.3e} {lengths[k]:9.2e} {rates} {((row['found'][0] - row['near']) * lengths[k]).max():9.1e} " \
               f"{row['error']:9.1e} {row['remainder'] * lengths[k]:9.1e} {row['seconds']:6.1f}"
    rows, redo, parts, total, last = {}, jobs, 1, 0.0, {}
    while redo and parts <= args.parts:
        found = measured(problem, name, redo, parts)
        rows.update(found)
        last.update({k: row["seconds"] for k, row in found.items()})
        seconds = sum(row["seconds"] for row in found.values())
        total += seconds
        over = {k: (rate(row["found"][0]) - rate(row["near"])) * lengths[k] if np.isfinite(row["found"]).all() else np.inf
                for k, row in rows.items()}
        if args.all:
            part = shares(problem, [rows[k]["near"] for k in jobs], [rows[k]["found"][0] for k in jobs])
            print(f"\nshares of the enclosure in ln(growth), first order: sum {part.sum():.3f}, largest {np.nanmax(part):.3f}")
            over = {k: max(v, np.nan_to_num(part[k], nan=np.inf)) for k, v in over.items()}
        print(f"\nup to {parts} part(s): {len(redo)} subintervals enclosed, {seconds / len(redo):.2f} CPU s each, {seconds:.0f} s; "
              f"{sum(np.isinf(v) for v in over.values())} refused")
        print("largest rate of M times the length; then, times the length, the largest excess of an entry (r = 0) over the sampled one")
        print(f"{'':5} {'start / s':>10} {'length':>9} {'frames.py':>9} {'sampled':>9} " + " ".join(f"{f'r={r:g}':>9}" for r in WIDTHS)
              + f" {'excess':>9} {'|I-VP|':>9} {'remainder':>9} {'CPU s':>6}")
        for title, group in {**groups, "largest excess": sorted(over, key=over.get, reverse=True)[:5]}.items():
            print(title)
            for k in group:
                print(line(k, rows[k]))
        below = min((row["found"][0] - row["near"]).min() / np.abs(row["near"]).max() for row in rows.values())
        print(f"smallest excess of an entry (r = 0) over the sampled one, over the largest entry: {below:.1e} "
              "(negative: the sampled M is in floats; far below -1e-13: an error)")
        print(f"excess = that of the largest rate times the length, or the share if larger, r = 0: sum {sum(over.values()):.3f}; "
              "above 0.05, 0.02, 0.01, 0.005, 0.002: " + ", ".join(str(sum(v > x for v in over.values())) for x in (0.05, 0.02, 0.01, 0.005, 0.002)))
        if not args.all:
            print(f"estimated for all {len(problem)}: {seconds / len(redo) * len(problem):.0f} CPU s")
        elif np.isfinite(list(over.values())).all():
            columns = {"frames.py": [rows[k]["old"] for k in jobs], "sampled": [rows[k]["near"] for k in jobs],
                       **{f"r={w:g}": [rows[k]["found"][i] for k in jobs] for i, w in enumerate(WIDTHS)}}
            print("growth: " + ", ".join(f"{key} {10**growth(problem, ms):.4g}" for key, ms in columns.items()), flush=True)
        redo, parts = [k for k in redo if over[k] > args.excess], 2 * parts
    print(f"\nCPU for the enclosures: {total:.0f} s with the tries, {sum(last.values()):.0f} s when the parts are known")


if __name__ == "__main__":
    main()
