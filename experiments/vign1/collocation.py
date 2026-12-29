"""A polynomial path x(t) close to the solution of a stiff ignition problem, with a small defect p' - f(p). Untrusted search code:
nothing here says how far x(t) is from the solution; closing.py estimates that.

    uv run python experiments/vign1/collocation.py {h2,gri30-c2,gri30,gri30-10atm} [--degree 16] [--tolerance 1e-22]

Piece after piece from t = 0, each a polynomial in s = (t - start) / length on [0, 1] that starts at the last value of the one
before and satisfies p' = f(p) at the Radau points (the right end is one of them). Newton's method with the Jacobian at every
node and one float LU of the whole system; the residual is evaluated with 160 bits, so the LU decides how fast the iteration
converges and not how far. Coefficients are integers / 2^e with one e per variable for the whole path: the value at s = 1 is then
exactly a multiple of 2^-e, the next piece starts there, and there is no jump at any joint. The only rounding is that of T and the
reactants at t = 0; the radicals are exactly 0 there.

Step length: the defect at s = 0 and at two points between nodes (in the middle and at the end), times the length, over
max(|x_i|, floor_i) has to be below the tolerance for each variable. s = 0 alone is not enough: there, as at the nodes, a fast
variable is in balance with the slow ones, and between them it is off by the error of the interpolation, times its fast rate. floor_i is |x_i| at the reference time of frames.py: the tube
of enclose.py is measured in the same way. For T it is 400 K.

Pieces are appended to a file in out/, and an interrupted run goes on from there."""
import argparse
import hashlib
import inspect
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from flint import arb, arb_mat, arb_poly, ctx  # noqa: E402
from numpy.polynomial import legendre  # noqa: E402
from scipy.linalg import lu_factor, lu_solve  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from chemcert.check import Rejected  # noqa: E402
from check import FINE, Model, ball, dyadic, reason, shifted, subinterval  # noqa: E402
from frames import OUT, START, equal_steps  # noqa: E402
from scaling import CASES, case_reactor, trajectory  # noqa: E402
from search import TICK, middle_of, nearest, verdict  # noqa: E402

BITS = 150  # of the largest value of a variable
LINEAR = 300  # bits for the matrices of the interpolation


class Batch(np.ndarray):
    """Floats at several points at once, for the functions of reactor.py: a comparison holds if it holds at every point."""

    def __gt__(self, other):
        return bool((np.asarray(self) > other).all())

    def __lt__(self, other):
        return bool((np.asarray(self) < other).all())

    def exp(self):
        return np.exp(self)

    def log(self):
        return np.log(self)


def batch(function, points):
    """f and J at the rows of `points`, as arrays (points, n) and (points, n, n). An ArithmeticError for overflow, 0/0 and a result
    that is not finite, as for floats at a single point (numpy alone only warns); underflow is allowed."""
    points = np.asarray(points)
    m, t = len(points), points[:, 0]
    where = f"f and J in floats at {m} states at once, T = {t.min():.2f} to {t.max():.2f} K"
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
            f, rows = function([np.array(v).view(Batch) for v in points.T], True)
    except ArithmeticError as error:
        raise ArithmeticError(f"{where}: {error}") from None
    f = np.array([np.broadcast_to(np.asarray(v), m) for v in f]).T
    jacobians = np.moveaxis(np.array([[np.broadcast_to(np.asarray(v), m) for v in row] for row in rows]), -1, 0)
    for name, values in ("f", f), ("J", jacobians):
        for k, *entry in np.argwhere(~np.isfinite(values))[:1]:
            raise ArithmeticError(f"{where}: {name}[{', '.join(map(str, entry))}] = {values[(k, *entry)]} at T = {t[k]:.2f} K")
    return f, jacobians


def radau(degree):
    """The Radau points in (0, 1], the last one 1, as floats. They need not be exact: the matrices belong to these floats."""
    c = np.zeros(degree + 1)
    c[-1], c[-2] = 1, -1
    roots = np.sort(legendre.legroots(c).real)
    return np.append((roots[:-1] + 1) / 2, 1.0)


class Rule:
    """For p with p(0) = x0 and values Y at the nodes: p' at the nodes is slopes (Y - x0), p'(0) is first (Y - x0), and the
    coefficients of s, s^2, ... are powers (Y - x0)."""

    def __init__(self, degree):
        saved, ctx.prec = ctx.prec, LINEAR
        self.nodes = radau(degree)
        c = [arb(float(v)) for v in self.nodes]
        self.powers = arb_mat([[v**k for k in range(1, degree + 1)] for v in c]).inv()
        self.slopes = arb_mat([[k * v**(k - 1) for k in range(1, degree + 1)] for v in c]) * self.powers
        self.first = arb_mat([[self.powers[0, j] for j in range(degree)]])
        at = [(arb(float(a)) + arb(float(b))) / 2 for a, b in zip(self.nodes, self.nodes[1:])]
        self.between = [(arb_mat([[v**i for i in range(1, degree + 1)]]) * self.powers,
                         arb_mat([[i * v**(i - 1) for i in range(1, degree + 1)]]) * self.powers) for v in (at[degree // 2 - 1], at[-1])]
        self.floats = np.array([[float(self.slopes[i, j]) for j in range(degree)] for i in range(degree)])
        ctx.prec = saved


def middles(m):
    return arb_mat(m.nrows(), m.ncols(), [v.mid() for v in m.entries()])


class Failed(Exception):
    """collocate found nothing for this step; the message is the reason."""


def collocate(rule, exact, floats, x0, h, guess, size, tolerance, iterations=8):
    """Y - x0 at the nodes (arb_mat) and p'(0) for the step h (arb) from x0 (arbs), or Failed if the iteration does not get the
    residual times h below `tolerance` size. exact: x -> f for arbs. floats: rows of points -> (f, J)."""
    s, n, step = len(rule.nodes), len(x0), float(h)
    start = np.array([float(v) for v in x0])
    unit = np.tile(size, s)

    def factor(jacobians):
        m = np.kron(rule.floats, np.eye(n))
        for k, j in enumerate(jacobians):
            m[k * n:k * n + n, k * n:k * n + n] -= step * j / size[:, None] * size
        return lu_factor(m)

    y, last = np.array(guess), np.inf
    for _ in range(15):
        try:
            f, jacobians = floats(y)
        except (ArithmeticError, ValueError) as error:
            raise Failed(reason(error)) from None
        if not (np.isfinite(f).all() and np.isfinite(jacobians).all()):
            raise Failed("f or J in floats is not finite")
        lu = factor(jacobians)
        change = lu_solve(lu, ((step * f - rule.floats @ (y - start)).ravel()) / unit)
        y = y + (change * unit).reshape(s, n)
        now = np.abs(change).max()
        if now < 1e-10 or now > last / 2 and now < 1e-6:
            break
        if now > 10 * last or not np.isfinite(now):
            raise Failed(f"Newton's method in floats diverges, relative change {now:.1e} after {last:.1e}")
        last = now
    else:
        raise Failed(f"Newton's method in floats does not converge, relative change {now:.1e}")
    rise = arb_mat(s, n, [arb(float(v)) - x for row in y for v, x in zip(row, x0)])
    last = np.inf
    for _ in range(iterations):
        try:
            f = arb_mat([[middle_of(v) for v in exact([rise[k, i] + x0[i] for i in range(n)])] for k in range(s)])
        except ArithmeticError as error:
            raise Failed(f"f in balls: {reason(error)}") from None
        residual = middles(rule.slopes * rise - f * h)
        r = np.array([float(v) for v in residual.entries()]) / unit
        now = np.abs(r).max()
        if now < tolerance:
            return rise, [(v / h).mid() for v in (rule.first * rise).entries()]
        if not np.isfinite(now):
            raise Failed("the residual in balls is not finite")
        if not now < last / 2 and now > 1e-8:
            raise Failed(f"the residual in balls does not get smaller, {now:.1e} after {last:.1e}")
        last = min(now, last)
        change = -lu_solve(lu, r) * unit
        rise = middles(rise + arb_mat(s, n, [arb(float(v)) for v in change]))
    raise Failed(f"the residual in balls is still {now:.1e} after {iterations} iterations")


class Chain:
    """Pieces dict(length, p) with one list of exponents e: x_i = sum of p[i][k] s^k / 2^e[i], length in units of 2^-TICK s."""

    def __init__(self, exponents, pieces):
        self.e, self.pieces = exponents, pieces
        self.starts = [0]
        for piece in pieces:
            self.starts.append(self.starts[-1] + piece["length"])
        self.polynomials = {}

    def __len__(self):
        return len(self.pieces)

    def of(self, k):
        if k not in self.polynomials:
            self.polynomials[k] = [arb_poly([dyadic(c, e) for c in row]) for row, e in zip(self.pieces[k]["p"], self.e)]
        return self.polynomials[k]

    def width(self, k):
        return dyadic(self.pieces[k]["length"], TICK)

    def jumps(self):
        """The largest |jump| at each joint, exact integers in units of 2^-e."""
        return [max(abs(sum(a) - b[0]) for a, b in zip(u["p"], v["p"])) for u, v in zip(self.pieces, self.pieces[1:])]

    def times(self):
        return np.array([float(Fraction(t, 2**TICK)) for t in self.starts])

    def part(self, k, j, parts):
        """Float coefficients on part j of `parts` of piece k, in s in [-1, 1]."""
        middle, half = subinterval(j, parts)
        rows = [p(arb_poly([middle, half])) for p in self.of(k)]
        return np.array([[float(p[c]) for c in range(len(self.pieces[k]["p"][0]))] for p in rows])

    def defect(self, model, k, j, parts, order):
        """Upper bounds of |x_i' - f_i(x)| on that part, by Model.defect."""
        middle, half = subinterval(j, parts)
        p = self.of(k)
        saved, ctx.prec = ctx.prec, FINE
        try:
            return np.array([float(v) for v in model.defect(p, shifted(p, middle), middle, half, self.width(k), order)]) * (1 + 1e-15)
        finally:
            ctx.prec = saved

    def delay(self, target):
        """The time at which T = target in the last piece, as an arb."""
        p = self.of(len(self) - 1)[0]
        slope, s = p.derivative(), arb(1)
        for _ in range(12):
            s = (s - (p(s) - target) / slope(s)).mid()
        return dyadic(self.starts[-2], TICK) + s * self.width(len(self) - 1)


def solve(exact, floats, start, guess, size, floor, done, degree=16, tolerance=1e-22, bits=BITS, first=1e-12, target=None, end=None,
          stored=(), keep=lambda piece: None, longest=np.inf):
    """The path from `start` (arbs) at t = 0 until the first variable passes `target` (arb), or until the time `end` (float).

    guess: times -> array (n, times), roughly the solution. size: the largest values; floor: see the top. done: how a failure is
    described. stored: pieces of an earlier run; keep: called with every new piece."""
    rule = Rule(degree)
    exponents = [int(bits - np.frexp(v)[1]) for v in size]
    pieces, h = list(stored), pieces_step(stored, first)
    now = sum(p["length"] for p in pieces)
    x = [sum(row) for row in pieces[-1]["p"]] if pieces else [nearest(v * arb((1, e))) for v, e in zip(start, exponents)]
    slope, shrink, final, cause = None, 0, False, "none, the first step was too short"
    stop = None if end is None else int(end * 2**TICK)
    if pieces and (now == stop or target is not None and dyadic(x[0], exponents[0]) > target):
        return Chain(exponents, pieces)
    while True:
        ctx.prec = FINE
        x0 = [dyadic(v, e) for v, e in zip(x, exponents)]
        value = np.array([float(v) for v in x0])
        length = int(min(h, longest) * 2**TICK)
        if stop is not None and now + length >= stop:
            length, final = stop - now, True
        width, t = dyadic(length, TICK), float(Fraction(now, 2**TICK))
        if float(width) < 1e-18:
            raise Rejected(f"{done}: the step became too short at t = {t:.3e}; last cause: {cause}")
        points = guess(t + float(width) * rule.nodes).T
        unit = np.maximum(np.maximum(np.abs(value), np.abs(points[-1])), floor)
        try:
            rise, p0 = collocate(rule, exact, floats, x0, width, points, unit, tolerance / 100)
            if slope is None:
                slope = [middle_of(v) for v in exact(x0)]
            pairs = [(p0, slope)]
            for values, slopes in rule.between:
                pairs.append(((slopes * rise * (1 / width)).entries(), exact([v + a for v, a in zip((values * rise).entries(), x0)])))
            terms = [float(middle_of(abs(a - b))) * float(width) / u for p, f in pairs for a, b, u in zip(p, f, unit)]
            if not np.isfinite(terms).all():  # max and the comparison with the tolerance may miss it
                raise Failed("the estimate of the defect is not finite")
        except Failed as failure:
            h, shrink, final, cause = float(width) / 2, shrink + 1, False, f"step {float(width):.1e} s from t = {t:.3e}, {failure}"
            continue
        error = max(terms)
        better = float(width) * min(4.0, (0.3 * tolerance / max(error, 1e-300)) ** (1 / (degree + 1)))
        if error > tolerance:
            h, final = min(better, 0.9 * float(width)), False
            cause = f"step {float(width):.1e} s from t = {t:.3e}, relative defect {error:.1e} above {tolerance:.1e}"
            continue
        rows = rule.powers * rise
        ctx.prec = LINEAR
        numbers = [[x[i], *(nearest(rows[k, i] * arb((1, exponents[i]))) for k in range(degree))] for i in range(len(x))]
        ctx.prec = FINE
        if target is not None and not final and dyadic(sum(numbers[0]), exponents[0]) > target:
            last = Chain(exponents, [dict(length=length, p=numbers)])
            inside = float(last.delay(target)) / float(width)
            if inside < 0.999:  # end just behind the target
                h, final = float(width) * inside * 1.001, True
                continue
            final = True
        piece = dict(length=length, p=numbers, error=error)
        pieces.append(piece)
        keep(piece)
        now, x = now + length, [sum(row) for row in numbers]
        if final and (target is None or dyadic(x[0], exponents[0]) > target):
            return Chain(exponents, pieces)
        slope, h, final = [middle_of(v) for v in exact([dyadic(v, e) for v, e in zip(x, exponents)])], better, False


def pieces_step(pieces, first):
    return float(Fraction(pieces[-1]["length"], 2**TICK)) if pieces else first


class Setting:
    """What the solver needs for a case of scaling.py."""

    def __init__(self, case):
        self.case, self.reactor = case, case_reactor(case)
        self.model, self.floats = Model(self.reactor), self.reactor.at(float)
        self.rough = trajectory(self.reactor, 1e-9, 1e-14)
        _, values = equal_steps(self.rough, 600)
        self.size = np.maximum(np.abs(values).max(1), 1e-25)
        self.size[0] = 400
        self.reference = START.get(case) or equal_steps(self.rough, 600)[0][1]
        self.floor = np.maximum(np.abs(self.rough.sol(self.reference)), 1e-12 * self.size)
        self.floor[0] = 400
        self.target = ball(self.reactor.t0 + 400)

    def guess(self, times):
        """The float trajectory; behind its end, the tangent."""
        end = self.rough.t[-1]
        last = self.rough.sol(end)
        slope = np.array(self.floats.f(list(last)))
        return self.rough.sol(np.minimum(times, end)) + slope[:, None] * np.maximum(times - end, 0)

    def path(self, degree, tolerance, log=print):
        """The path, from out/ as far as it is there."""
        code = [Batch, batch, radau, Rule, middle_of, collocate, Chain.delay, solve, pieces_step, Setting.__init__, Setting.guess, trajectory]
        here = Path(__file__).parent
        text = "".join(map(inspect.getsource, code)).encode() + b"".join(
            p.read_bytes() for p in (here / "reactor.py", here / "scaling.py", *CASES[self.case][0])) + repr(
            (BITS, LINEAR, FINE, CASES[self.case][2])).encode()
        file = OUT / f"path-{self.case}-{degree}-{tolerance:g}-{hashlib.sha256(text).hexdigest()[:12]}.jsonl"
        OUT.mkdir(exist_ok=True)
        stored = [json.loads(line) for line in file.read_text().splitlines()] if file.exists() else []
        begin, count = time.process_time(), len(stored)

        def keep(piece):
            nonlocal count
            count += 1
            piece["cpu"] = time.process_time() - begin
            with open(file, "a") as out:
                out.write(json.dumps(piece) + "\n")
            if count % 20 == 0:
                log(f"  piece {count}, length {piece['length'] / 2**TICK:.2e} s, {time.process_time() - begin:.0f} CPU s", flush=True)
        return solve(self.model.at.f, lambda y: batch(self.floats.f, y), self.model.start, self.guess, self.size, self.floor,
                     self.case, degree, tolerance, target=self.target, stored=stored, keep=keep)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--degree", type=int, default=16)
    parser.add_argument("--tolerance", type=float, default=1e-22)
    args = parser.parse_args()

    def run():
        begin = time.process_time()
        setting = Setting(args.case)
        print(f"{args.case}: rough trajectory {time.process_time() - begin:.0f} CPU s, floor at {setting.reference:.2e} s", flush=True)
        begin = time.process_time()
        path = setting.path(args.degree, args.tolerance)
        lengths = np.diff(path.times())
        ctx.prec = FINE
        print(f"degree {args.degree}, tolerance {args.tolerance:g}: {len(path)} pieces, {lengths.min():.1e} to {lengths.max():.1e} s, "
              f"{time.process_time() - begin:.0f} CPU s; largest jump {max(path.jumps(), default=0)}")
        print(f"delay (not proven) {path.delay(setting.target).mid().str(30, radius=False)} s")
    return verdict(run)


if __name__ == "__main__":
    sys.exit(main())
