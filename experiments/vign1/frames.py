"""What bound c) of scaling.py costs a proof: moving coordinates that pay inside each step and at each joint. Floats only,
proves nothing.

    uv run python experiments/vign1/frames.py {h2,gri30-c2,gri30,gri30-10atm} [--steps 360 1260 5040]

An error is written e = S Q z, S a diagonal scaling and Q a frame, and z >= |its coordinates| is what a proof would carry.

  fixed   Q constant on a subinterval. Inside, z grows by exp(h M), M the comparison matrix of (S Q)^-1 J (S Q); at a joint
          by |(S_new Q_new)^-1 (S_old Q_old)|.
  follow  Q' = Q K, K skew such that B = Q^T J~ Q - K is upper triangular, J~ = S^-1 J S - S^-1 S'. z grows by exp(h M), M the
          comparison matrix of B. Nothing is lost at the joints.
  eigen   fixed, but with the eigenvectors of J in the middle of the subinterval (real and imaginary part of a complex pair) in
          place of S Q. The scaling cancels.
  whole   |R| from Q_new R = exp(J~ h) Q_old: what scaling.py calls c), no loss inside a step. Not a bound that a proof gets.

S is the largest value on the trajectory ("fixed S") or the present value ("moving S"; for the fixed frame it is constant on a
subinterval and jumps, or it glides, log-linear, with its own term in J~ as for the frame that follows).

J is taken in the middle of a subinterval, or, ("box") the largest entries of M at 9 points of it are used, as in
a proof. Then the following frame is the polynomial P of degree 2 or 4 through Q at 3 or 5 points, not orthogonal, and M comes
from P^-1 (J~ P - P'), which is not triangular: this is the frame a certificate can hold.

Rule for the subintervals: equal steps of t / end + (T - T0) / 400. The rows "halved" start from 360 of these and divide every
subinterval on which the largest rate of M times the length is above a limit, until there is none: Q turns quickly near t = 0 and
where two fast rates cross, and only there does the polynomial need short steps. J is linear between the nodes of the grid, and Q
is computed again. "r" adds r |P^-1| |J~| |P| to M, for a J that is only known to a relative width r.

All numbers come from one trajectory, J and Q at the nodes of one grid of 10080 equal steps, kept in out/. Growth is measured as
in scaling.py: each component against its own value at that time (1 K for T), from the reference time on (before it, the values at
that time are used)."""
import argparse
import hashlib
import inspect
import multiprocessing
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from scipy.linalg import expm  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from growth import comparison, triangular_generator  # noqa: E402
from scaling import CASES, case_reactor, equal_steps, trajectory  # noqa: E402

GRID = 10080
OUT = Path(__file__).resolve().parents[2] / "out"
JOBS = int(os.environ.get("VIGN1_JOBS", 2))  # worker processes in closing.py and enclose.py
START = {"h2": 1e-8}  # s, as in growth.py; otherwise the end of the first of 600 steps, as in the table of the note


def metzler_expm(m):
    """exp(m) / 10**log and log, for m with nonnegative entries off the diagonal. No cancellation: small entries are right too."""
    squarings = max(0, int(np.ceil(np.log2(max(np.abs(m).sum(1).max(), 1e-300)))) + 1)
    m = m / 2.0**squarings
    shift = min(np.diag(m).min(), 0)
    m = m - shift * np.eye(len(m))
    term = total = np.eye(len(m))
    for k in range(1, 20):
        term = term @ m / k
        total = total + term
    total, log = total * np.exp(shift), 0.0
    for _ in range(squarings):
        total = total @ total
        size = total.max()
        total, log = total / size, 2 * log + np.log10(size)
    return total, log


class Growth:
    """Product of nonnegative matrices, with its size kept apart so that nothing overflows."""

    def __init__(self, start):
        self.z, self.log = np.abs(start), 0.0

    def times(self, m, log=0.0):
        self.z = m @ self.z
        size = self.z.max()
        self.z, self.log = self.z / size, self.log + np.log10(size) + log

    def value(self, back):
        """log10 of the growth, back = the matrix from z to the error in its final scaling."""
        return self.log + np.log10((np.abs(back) @ self.z).sum(1).max())


def orthogonal(m):
    q, r = np.linalg.qr(m)
    return q * np.where(np.diag(r) < 0, -1.0, 1.0)


def moving_frame(times, js, logs):
    """Q at the nodes. js: J at the nodes, logs: log of S at the nodes. J~ is linear between nodes. The steps of an exponential
    are so short that it keeps the fast directions, and shrink towards each node to 0.2 / |J~|: the fast directions of Q lag
    behind those of J~ by 1 / |rate|, and an error of that size would be multiplied by the rate in Q^T J~ Q."""
    slopes = np.gradient(logs, times, axis=0)
    out = np.empty_like(js)
    q, before = None, None
    for k, t in enumerate(times):
        s = np.exp(logs[k])
        a = js[k] / s[:, None] * s - np.diag(slopes[k])
        if k:
            h = left = t - times[k - 1]
            size = max(np.abs(m).sum(1).max() for m in (a, before))
            while left > 0:
                step = left / 2 if left * size > 0.2 else left
                part = 1 - (left - step / 2) / h
                parts = int(np.ceil(size * step / 15)) or 1
                m = expm((before + (a - before) * part) * step / parts)
                for _ in range(parts):
                    q = orthogonal(m @ q)
                left -= step
        else:  # the variables, T first, with the fast directions already turned: the turn is paid for at time 0
            h = times[1] - t
            parts = int(np.ceil(np.abs(a).sum(1).max() * h / 15)) or 1
            m, q = expm(a * h / parts), np.eye(len(a))
            for _ in range(parts):
                q = orthogonal(m @ q)
        out[k], before = q, a
    return out


def lagrange(nodes, at):
    """Matrices of values and derivatives at the points `at` of the Lagrange polynomials of `nodes`."""
    v = np.linalg.inv(np.vander(nodes, increasing=True))
    powers = np.vander(at, len(nodes), increasing=True)
    slopes = np.hstack([np.zeros((len(at), 1)), powers[:, :-1] * np.arange(1, len(nodes))])
    return powers @ v, slopes @ v


def nine(a, b):
    """Nodes of a subinterval where M is evaluated for a box."""
    return np.round(np.linspace(a, b, 9)).astype(int)


def largest(ms):
    return np.max([comparison(m) for m in ms], axis=0)


class Data:
    """times (nodes), js (J at the nodes), logs[s], frames[s] for s = "fixed", "moving"; first, last: the scaling of the result."""

    def __init__(self, times, js, logs, frames, first, last):
        self.times, self.js, self.logs, self.frames, self.first, self.last = times, js, logs, frames, first, last
        self.slopes = {s: np.gradient(v, times, axis=0) for s, v in logs.items()}

    def scaled(self, k, s, slope=0.0):
        return self.js[k] / s[:, None] * s - np.diag(np.broadcast_to(slope, s.shape))

    def pieces(self, steps):
        stride = (len(self.times) - 1) // steps
        assert stride * steps == len(self.times) - 1 and stride % 2 == 0
        return [(k, k + stride // 2, k + stride) for k in range(0, len(self.times) - 1, stride)]

    def true_and_b(self, steps):
        s = np.exp(self.logs["fixed"][0])
        true, bound = np.diag(self.first / s), Growth(np.diag(self.first / s))
        for a, m, b in self.pieces(steps):
            j, h = self.scaled(m, s), self.times[b] - self.times[a]
            true = expm(j * h) @ true
            bound.times(*metzler_expm(comparison(j) * h))
        back = np.diag(s / self.last)
        return np.log10(np.abs(back @ true).sum(1).max()), bound.value(back)

    def whole(self, steps, scale):
        logs, q = self.logs[scale], np.eye(len(self.first))
        z = Growth(np.diag(self.first / np.exp(logs[0])))
        for a, m, b in self.pieces(steps):
            h = self.times[b] - self.times[a]
            j = self.scaled(m, np.exp((logs[a] + logs[b]) / 2), (logs[b] - logs[a]) / h)
            q, r = np.linalg.qr(expm(j * h) @ q)
            z.times(np.abs(r))
        return z.value(np.exp(logs[-1])[:, None] / self.last[:, None] * q)

    def fixed(self, steps, scale, glide=False, box=False, joints=True):
        """joints=False leaves out the loss at the joints: no bound, it shows where the loss is."""
        logs, q = self.logs[scale], self.frames[scale]
        z = before = None
        for a, m, b in self.pieces(steps):
            h, centre = self.times[b] - self.times[a], (self.times[a] + self.times[b]) / 2
            slope = (logs[b] - logs[a]) / h if glide else 0.0
            middle = (logs[a] + logs[b]) / 2
            start, stop = (logs[a], logs[b]) if glide else (middle, middle)
            if z is None:
                z = Growth(q[m].T / np.exp(start) * self.first)
            elif joints:
                z.times(np.abs(q[m].T @ (np.exp(before[1] - start)[:, None] * before[0])))
            points = nine(a, b) if box else [m]
            z.times(*metzler_expm(h * largest([
                q[m].T @ self.scaled(k, np.exp(middle + slope * (self.times[k] - centre)), slope) @ q[m] for k in points])))
            before = q[m], stop
        return z.value(np.exp(before[1])[:, None] / self.last[:, None] * before[0])

    def inside(self, a, b, scale, degree, width=0.0):
        """Largest entries of M at 9 points of the subinterval, for the polynomial frame."""
        logs, q, h = self.logs[scale], self.frames[scale], self.times[b] - self.times[a]
        points, nodes = nine(a, b), np.arange(a, b + 1, (b - a) // degree)
        values, slopes = lagrange((self.times[nodes] - self.times[a]) / h, (self.times[points] - self.times[a]) / h)
        found = []
        for k, v, w in zip(points, values, slopes / h):
            p, dp = np.tensordot(v, q[nodes], 1), np.tensordot(w, q[nodes], 1)
            j = self.scaled(k, np.exp(v @ logs[nodes]), w @ logs[nodes])
            found.append(comparison(np.linalg.solve(p, j @ p - dp)) + width * np.abs(np.linalg.inv(p)) @ np.abs(j) @ np.abs(p))
        return np.max(found, axis=0)

    def follow(self, steps, scale, degree=None, width=0.0):
        """degree None: the exact frame, J in the middle. 2 or 4: polynomial frame, largest entries at 9 points."""
        logs, q = self.logs[scale], self.frames[scale]
        z = Growth(q[0].T / np.exp(logs[0]) * self.first)
        for a, m, b in self.pieces(steps):
            h = self.times[b] - self.times[a]
            if degree is None:
                j = q[m].T @ self.scaled(m, np.exp(logs[m]), self.slopes[scale][m]) @ q[m]
                z.times(*metzler_expm(h * comparison(np.triu(j - triangular_generator(j)))))
                continue
            z.times(*metzler_expm(h * self.inside(a, b, scale, degree, width)))
        return z.value(np.exp(logs[-1])[:, None] / self.last[:, None] * q[-1])

    def eigen(self, steps, box=False):
        s = np.exp(self.logs["fixed"][0])
        z = before = None
        for a, m, b in self.pieces(steps):
            values, v = np.linalg.eig(self.scaled(m, s))
            v = np.where(values.imag < 0, v.imag, v.real)
            v = v / np.linalg.norm(v, axis=0)
            if z is None:
                z = Growth(np.linalg.solve(v, np.diag(self.first / s)))
            else:
                z.times(np.abs(np.linalg.solve(v, before)))
            points = nine(a, b) if box else [m]
            h = self.times[b] - self.times[a]
            z.times(*metzler_expm(h * largest([np.linalg.solve(v, self.scaled(k, s) @ v) for k in points])))
            before = v
        return z.value(s[:, None] / self.last[:, None] * before)


def halved(data, start, limit, degree=4):
    """Times (8 steps in each subinterval) and Q for the subintervals of the rule "halved", with fixed S."""
    edges = data.times[:: (len(data.times) - 1) // start]
    while True:
        times = np.append((edges[:-1, None] + np.diff(edges)[:, None] * np.arange(8) / 8).ravel(), edges[-1])
        fine = between(data, times)
        fine.frames["fixed"] = moving_frame(times, fine.js, fine.logs["fixed"])
        rates = [np.linalg.eigvals(fine.inside(a, b, "fixed", degree)).real.max() for a, _, b in fine.pieces(len(edges) - 1)]
        excess = np.array(rates) * np.diff(edges) / limit
        if excess.max() <= 1:
            return dict(times=times, q=fine.frames["fixed"])
        parts = np.where(excess > 4, 4, np.where(excess > 1, 2, 1))
        edges = np.append(np.concatenate([a + (b - a) * np.arange(n) / n for a, b, n in zip(edges, edges[1:], parts)]), edges[-1])


def between(data, times):
    """The data at other times, J linear between the nodes, S fixed, no frames yet."""
    k = np.clip(np.searchsorted(data.times, times, side="right") - 1, 0, len(data.times) - 2)
    x = ((times - data.times[k]) / (data.times[k + 1] - data.times[k]))[:, None, None]
    logs = {"fixed": np.tile(data.logs["fixed"][0], (len(times), 1))}
    return Data(times, (1 - x) * data.js[k] + x * data.js[k + 1], logs, {}, data.first, data.last)


def _jacobian(x):
    return np.array(WORK.f(x, True)[1])


def _frame(job):
    return moving_frame(*job)


def kept(name, sources, make):
    """The arrays of make(), from out/ if `sources` (functions, files, values) are the same as when they were stored."""
    text = b"".join(s.read_bytes() if isinstance(s, Path) else inspect.getsource(s).encode() if callable(s) else repr(s).encode()
                    for s in sources)
    file = OUT / f"frames-{name}-{hashlib.sha256(text).hexdigest()[:12]}.npz"
    if not file.exists():
        begin = time.perf_counter()
        arrays = make()
        OUT.mkdir(exist_ok=True)
        np.savez(file, **arrays)
        print(f"{name}: prepared in {time.perf_counter() - begin:.0f} s", flush=True)
    return dict(np.load(file))


def along(case):
    """Times, J and the two scalings at the nodes of the grid."""
    global WORK
    reactor = case_reactor(case)
    WORK = reactor.at(float)
    path = trajectory(reactor, 1e-9, 1e-14)
    times, values = equal_steps(path, GRID)
    size = np.maximum(np.abs(values).max(1), 1e-25)
    size[0] = 400
    reference = START.get(case) or equal_steps(path, 600)[0][1]
    now = np.maximum(np.abs(path.sol(np.maximum(times, reference))), 1e-12 * size[:, None])
    now[0] = 1
    with multiprocessing.get_context("fork").Pool(2) as pool:
        js = np.array(pool.map(_jacobian, path.sol(times).T, chunksize=50))
    return dict(times=times, js=js, fixed=np.tile(np.log(size), (len(times), 1)), moving=np.log(now.T), reference=reference)


def prepare(case):
    here, scales = Path(__file__).parent, ("fixed", "moving")
    sources = [along, GRID, START, here / "scaling.py", here / "reactor.py", *CASES[case][0], CASES[case][2]]  # [2]: the pressure
    a = kept(case, sources, lambda: along(case))
    times, js, logs = a["times"], a["js"], {s: a[s] for s in scales}

    def frames():
        with multiprocessing.get_context("fork").Pool(2) as pool:
            return dict(zip(scales, pool.map(_frame, [(times, js, logs[s]) for s in scales], chunksize=1)))
    q = kept(case + "-q", [*sources, moving_frame, orthogonal], frames)
    data = Data(times, js, logs, q, np.exp(logs["moving"][0]), np.exp(logs["moving"][-1]))
    print(f"{case}: T0 + 400 K at {times[-1]:.6e} s, growth from {a['reference']:.2e} s on")
    return data, [*sources, moving_frame, orthogonal]


LIMITS = [0.4, 0.2, 0.1]
WIDTHS = [0, 1e-8, 1e-7, 1e-6, 1e-5]
ROWS = {  # name: function of the data and the number of subintervals; "box" needs 9 nodes in each subinterval
    "true": lambda d, n: d.true_and_b(n)[0],
    "b)": lambda d, n: d.true_and_b(n)[1],
    "whole steps, fixed S": lambda d, n: d.whole(n, "fixed"),
    "whole steps, moving S": lambda d, n: d.whole(n, "moving"),
    "fixed frame, fixed S": lambda d, n: d.fixed(n, "fixed"),
    "fixed frame, S jumps": lambda d, n: d.fixed(n, "moving"),
    "fixed frame, S glides": lambda d, n: d.fixed(n, "moving", glide=True),
    "following frame, fixed S": lambda d, n: d.follow(n, "fixed"),
    "following frame, moving S": lambda d, n: d.follow(n, "moving"),
    "eigenvectors": lambda d, n: d.eigen(n),
    "no joints: fixed frame, fixed S": lambda d, n: d.fixed(n, "fixed", joints=False),
    "box: fixed frame, fixed S": lambda d, n: d.fixed(n, "fixed", box=True),
    "box: fixed frame, S glides": lambda d, n: d.fixed(n, "moving", glide=True, box=True),
    "box: following, degree 2, fixed S": lambda d, n: d.follow(n, "fixed", 2),
    "box: following, degree 4, fixed S": lambda d, n: d.follow(n, "fixed", 4),
    "box: following, degree 2, moving S": lambda d, n: d.follow(n, "moving", 2),
    "box: following, degree 4, moving S": lambda d, n: d.follow(n, "moving", 4),
    "box: eigenvectors": lambda d, n: d.eigen(n, box=True),
}


def _row(job):
    name, steps = job
    return ROWS[name](DATA, steps)


def subdivided(case, data, sources, limit, start=360, degree=4):
    """The data on the subintervals of the rule "halved", with Q for fixed S; data and sources from `prepare`."""
    sources = [*sources, halved, between, Data.pieces, Data.inside, Data.scaled, lagrange, nine, comparison, limit]
    if (start, degree) != (360, 4):
        sources += [start, degree]
    a = kept(f"{case}-halved-{limit}", sources, lambda: halved(data, start, limit, degree))
    fine = between(data, a["times"])
    fine.frames["fixed"] = a["q"]
    return fine


def _halved(limit):
    fine = subdivided(CASE, DATA, SOURCES, limit)
    steps = (len(fine.times) - 1) // 8
    return [steps, fine.follow(steps, "fixed"), *(fine.follow(steps, "fixed", 4, r) for r in WIDTHS)]


def main():
    global DATA, CASE, SOURCES
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--steps", type=int, nargs="*", default=[360, 1260, 5040],
                        help=f"even divisors of {GRID}; none: only the rows \"halved\"")
    args = parser.parse_args()
    CASE = args.case
    DATA, SOURCES = prepare(CASE)
    jobs = [(name, n) for name in ROWS for n in args.steps if not name.startswith("box") or GRID // n >= 8]
    print(f"{args.case}: log10 of the growth\n{'subintervals':>36} " + " ".join(f"{n:>8}" for n in args.steps))
    with multiprocessing.get_context("fork").Pool(2) as pool:
        halves = pool.map_async(_halved, LIMITS, chunksize=1)
        found = dict(zip(jobs, pool.imap(_row, jobs)))
        halves = halves.get()
    for name in ROWS:
        print(f"{name:>36} " + " ".join(f"{found[name, n]:8.2f}" if (name, n) in found else f"{'-':>8}" for n in args.steps))
    print(f"box: following, degree 4, fixed S, halved\n{'limit':>8} {'subintervals':>12} {'exact Q':>8} "
          + " ".join(f"{f'r={r:g}':>8}" for r in WIDTHS))
    for limit, (steps, *values) in zip(LIMITS, halves):
        print(f"{limit:8} {steps:12} " + " ".join(f"{v:8.2f}" for v in values))


if __name__ == "__main__":
    main()
