"""Would the bound of enclose.py close on the path of collocation.py? A computation in floats around enclosed parts: no checker, no proof.

    uv run python experiments/vign1/closing.py {h2,gri30-c2,gri30,gri30-10atm} [--degree 20] [--tolerance 1e-26]
        [--limit 0.1] [--nodes 32]

The error of x(t) is e = S P(t) z, and |z| stays below the solution of z' = M z + g. Here
  - x(t) is the path of collocation.py. Each subinterval of the frame is a dyadic part of one piece, and x on it is the restriction of
    that piece, rounded to floats;
  - P follows J of x(t), with the rule and the functions of enclose.py (`Followed`);
  - M is enclosed for a tube of relative width r, by `measured` of enclose.py;
  - g = max |P^-1| S^-1 d, with d the bound of |x' - f(x)| over the whole subinterval from `Model.defect` of check.py, on 1, 2, 4, ...
    parts of it until d is near the level the solver aimed at;
  - at each joint z is multiplied by |P_new^-1 P_old|. x does not jump there; at t = 0 there is the rounding of x(0).

Rigorous: M for the rounded x, and d for the exact one. In floats: the maxima of |P| and |P^-1| (at 9 points), the solution of
z' = M z + g (the exponential of a matrix without cancellation) and its maximum over the subinterval (at 16 equal steps and at
2^-k of the length), and |x| for the tube. The bound of |x_i - x_i(t)| is then compared with the tube r max(|x_i|, floor_i) for which M
holds: the argument closes if it is smaller, for each i on each subinterval."""
import argparse
import hashlib
import json
import multiprocessing
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from flint import ctx  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import enclose  # noqa: E402
import frames  # noqa: E402
from check import FINE, Model, ball  # noqa: E402
from collocation import BITS, Chain, Setting, batch  # noqa: E402
from enclose import WIDTHS, frame_polynomial, measured, rate, shares  # noqa: E402
from search import TICK  # noqa: E402

START = 360  # steps of t / end + (T - T0) / 400 for the first grid, as in frames.py
ENOUGH = 10  # a defect bound is split until it is below this many times the tolerance


class OnPath(enclose.Problem):
    """The frame on the path. where[k] = (piece, j, parts): subinterval k is part j of `parts` of that piece."""

    def __init__(self, setting, path, limit, nodes, degree=4):
        self.reactor, self.path, self.setting, self.degree, self.limit = setting.reactor, path, setting, degree, limit
        self.size = setting.size
        self.floor = np.where(np.arange(len(self.size)) == 0, 0.0, setting.floor)  # as in enclose.py
        self.exact, self.floats = self.reactor.at(ball), self.reactor.at(float)
        self.first = np.where(np.arange(len(self.size)) == 0, 1.0, setting.floor)
        end = np.abs(path.part(len(path) - 1, 0, 1).sum(1))
        self.last = np.where(np.arange(len(self.size)) == 0, 1.0, end)
        text = json.dumps([path.e, [[p["length"], p["p"]] for p in path.pieces]]).encode()
        here = Path(__file__).parent
        self.sources = [hashlib.sha256(text).hexdigest(), here / "reactor.py", limit, nodes, degree, START, self.size, self.floor,
                        frames.CASES[setting.case][2], frames.moving_frame, frames.orthogonal, frames.Data, OnPath, Chain, batch, rate]
        found = frames.kept(f"{setting.case}-onpath-{limit}-{nodes}", self.sources, lambda: self.make(nodes))
        self.where = [tuple(int(v) for v in row) for row in found["where"]]
        self.data = self.known(found["times"], found["js"], found["q"])
        self.edges = self.data.times[::8]
        self.x = np.array([path.part(*w) for w in self.where])
        self.above = found["above"]

    def known(self, times, js, q):
        logs = {"fixed": np.tile(np.log(self.size), (len(times), 1))}
        return frames.Data(times, js, logs, {"fixed": q}, self.first, self.last)

    def time(self, piece, j, parts):
        return float(Fraction(self.path.starts[piece] * parts + self.path.pieces[piece]["length"] * j, parts * 2**TICK))

    def follow(self, base, nodes):
        """Data on `nodes` steps in each part of the base, J of x(t) there, Q following it."""
        times, js = [], []
        for w in base:
            a, b, s = self.time(*w), self.time(w[0], w[1] + 1, w[2]), np.arange(nodes + 1) / nodes
            values = self.path.part(*w) @ np.vander(2 * s - 1, len(self.path.pieces[0]["p"][0]), increasing=True).T
            last = nodes + (w == base[-1])
            times.extend((a + (b - a) * s)[:last])
            js.append(batch(self.floats.f, values.T)[1][:last])
        times, js = np.array(times), np.concatenate(js)
        logs = np.tile(np.log(self.size), (len(times), 1))
        return self.known(times, js, frames.moving_frame(times, js, logs))

    def make(self, nodes):
        end, base = self.time(len(self.path) - 1, 1, 1), []
        for k in range(len(self.path)):
            row = self.path.part(k, 0, 1)[0]
            rise = abs(row.sum() - (row * (-1.0) ** np.arange(len(row))).sum())
            length = (self.time(k, 1, 1) - self.time(k, 0, 1)) / end + rise / 400
            parts = 2 ** max(0, int(np.ceil(np.log2(length * START / 2))))
            base += [(k, j, parts) for j in range(parts)]

        def gain(data, i, j):
            return rate(data.inside(i, j, "fixed", self.degree)) * (data.times[j] - data.times[i])
        coarse, refined = self.follow(base, 8), []
        for i, (k, j, parts) in enumerate(base):  # a first look, so that the 32 nodes are where they are needed
            more = int(np.clip(2 ** np.ceil(np.log2(max(gain(coarse, 8 * i, 8 * i + 8), 1e-9) / self.limit)), 1, 8))
            refined += [(k, j * more + u, parts * more) for u in range(more)]
        print(f"first grid {len(base)} subintervals, then {len(refined)}", flush=True)
        fine, kept, where, above = self.follow(refined, nodes), [], [], []

        def halve(i, j, piece, part, parts):
            now = gain(fine, i, j)
            if now > self.limit and j - i > 8:
                halve(i, (i + j) // 2, piece, 2 * part, 2 * parts)
                halve((i + j) // 2, j, piece, 2 * part + 1, 2 * parts)
                return
            if now > self.limit:
                above.append((fine.times[i], now))
            kept.extend(range(i, j, (j - i) // 8))
            where.append((piece, part, parts))
        for i, w in enumerate(refined):
            halve(nodes * i, nodes * i + nodes, *w)
        kept.append(len(fine.times) - 1)
        return dict(times=fine.times[kept], js=fine.js[kept], q=fine.frames["fixed"][kept], where=np.array(where),
                    above=np.array(above).reshape(-1, 2))

    def length(self, k):
        piece, _, parts = self.where[k]
        return float(Fraction(self.path.pieces[piece]["length"], parts * 2**TICK))

    def arguments(self, k):
        nodes = 8 * k + np.arange(0, 9, 8 // self.degree)
        return self.x[k], frame_polynomial(self.data.frames["fixed"][nodes]), self.length(k) / 2

    def defect(self, k, order, tolerance):
        """Bounds of |x_i' - f_i(x)| on subinterval k, the number of parts used, CPU seconds."""
        begin, (piece, j, parts) = time.process_time(), self.where[k]
        model, width = self.setting.model, float(self.path.width(piece))

        def bound(j, parts, depth):
            d = self.path.defect(model, piece, j, parts, order)
            unit = np.maximum(np.abs(self.path.part(piece, j, parts)[:, 0]), self.setting.floor)
            if not (d * width / unit).max() <= ENOUGH * tolerance and depth:  # also if it is NaN
                (a, m), (b, n) = bound(2 * j, 2 * parts, depth - 1), bound(2 * j + 1, 2 * parts, depth - 1)
                return np.maximum(a, b), m + n
            return d, 1
        d, used = bound(j, parts, 4)
        return dict(defect=d, used=used, seconds=time.process_time() - begin)


def _defect(job):
    return PROBLEM.defect(*job)


def defects(problem, order, tolerance):
    def run():
        with multiprocessing.get_context("fork").Pool(frames.JOBS) as pool:
            rows = pool.map(_defect, [(k, order, tolerance) for k in range(len(problem))], chunksize=4)
        return {key: np.array([row[key] for row in rows]) for key in rows[0]}
    sources = [*problem.sources, Path(__file__).parent / "check.py", order, tolerance, ENOUGH]
    return frames.kept(f"{problem.setting.case}-defects", sources, run)


def enclosed(problem, most, excess):
    """M for each subinterval and each of WIDTHS on up to `most` parts, and CPU seconds with the tries and without."""
    jobs = list(range(len(problem)))
    rows, redo, parts, total, last = {}, jobs, 1, 0.0, {}
    while redo and parts <= most:
        found = measured(problem, f"{problem.setting.case}-onpath-{problem.limit}", redo, parts)
        rows.update({k: dict(row, parts=parts) for k, row in found.items()})
        last.update({k: row["seconds"] for k, row in found.items()})
        total += sum(row["seconds"] for row in found.values())
        share = shares(problem, [rows[k]["near"] for k in jobs], [rows[k]["found"][0] for k in jobs])
        over = {k: max((rate(row["found"][0]) - rate(row["near"])) * problem.length(k), np.nan_to_num(share[k], nan=np.inf))
                if np.isfinite(row["found"]).all() else np.inf for k, row in rows.items()}
        print(f"up to {parts} part(s): {len(redo)} enclosed, {total:.0f} CPU s so far, excess {sum(over.values()):.3f}, "
              f"{sum(np.isinf(v) for v in over.values())} refused", flush=True)
        redo, parts = [k for k in redo if over[k] > excess], 2 * parts
    return rows, total, sum(last.values())


def along(m, g, h, z):
    """z at the end of z' = m z + g, |g| constant, and its largest values at 16 equal steps and at 2^-k h. No cancellation."""
    n, scale = len(z), max(g.max(), z.max(), 1e-300)
    whole = np.zeros((n + 1, n + 1))
    whole[:n, :n], whole[:n, n] = h * m, h * g / scale
    start, top = np.append(z / scale, 1.0), z / scale

    def step(fraction):
        e, log = frames.metzler_expm(whole * fraction)
        return e * 10.0**log
    fraction = 2.0**-60
    top = np.maximum(top, (step(1 / 16) @ start)[:n])
    size = np.abs(np.diag(m)).max() * h
    while fraction < 1 / 16:
        if fraction * size > 1e-3:
            top = np.maximum(top, (step(fraction) @ start)[:n])
        fraction *= 2
    e, now = step(1 / 16), start
    for _ in range(16):
        now = e @ now
        top = np.maximum(top, now[:n])
    return now[:n] * scale, top * scale


class Frames:
    """Largest |P| and |P^-1| at the 9 nodes of each subinterval, and |P_new^-1 P_old| at the joints."""

    def __init__(self, problem):
        s, self.p, self.v, self.joints, before = np.linspace(-1, 1, 9), [], [], [], None
        for k in range(len(problem)):
            p = np.tensordot(np.vander(s, problem.degree + 1, increasing=True), problem.arguments(k)[1], 1)
            v = np.linalg.inv(p)
            self.p.append(np.abs(p).max(0))
            self.v.append(np.abs(v).max(0))
            if before is not None:  # the difference from I is rounding; 1e-15 for the products here
                self.joints.append(np.eye(p.shape[1]) + np.abs(v[0] @ (before - p[0])) + 1e-15 * np.abs(v[0]) @ np.abs(p[0]))
            before = p[-1]


def recursion(problem, shapes, ms, defect, joints=True, start=True):
    """Bounds of |e_i| on each subinterval, and at the end."""
    size = problem.size
    rounding = 2.0 ** -np.array(problem.path.e, dtype=float)
    z = shapes.v[0] @ (rounding / size) * start
    out = []
    for k, m in enumerate(ms):
        if k and joints:
            z = shapes.joints[k - 1] @ z
        z, top = along(m, shapes.v[k] @ (defect[k] / size), problem.length(k), z)
        out.append(size * (shapes.p[k] @ top))
    return np.array(out), size * (shapes.p[-1] @ z)


def tubes(problem, parts):
    """max(|x_i|, floor_i) on each subinterval; with parts, the smallest over them. |x_i| at points, so not too large."""
    out = []
    for k, m in enumerate(parts):
        s = np.linspace(-1, 1, 8 * m + 1)
        x = np.abs(problem.x[k] @ np.vander(s, problem.x[k].shape[1], increasing=True).T)
        out.append(np.min([np.maximum(x[:, 8 * i:8 * i + 9].max(1), problem.floor) for i in range(m)], 0))
    return np.array(out)


def main():
    global PROBLEM
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=frames.CASES)
    parser.add_argument("--degree", type=int, default=20)
    parser.add_argument("--tolerance", type=float, default=1e-26)
    parser.add_argument("--limit", type=float, default=0.1, help="of the rule \"halved\" in frames.py")
    parser.add_argument("--nodes", type=int, default=32)
    parser.add_argument("--parts", type=int, default=8)
    parser.add_argument("--excess", type=float, default=0.005)
    parser.add_argument("--order", type=int, default=20, help="of the Taylor expansion of the defect")
    args = parser.parse_args()
    setting = Setting(args.case)
    path = setting.path(args.degree, args.tolerance)
    names = ["T", *setting.reactor.free]
    begin = time.process_time()
    PROBLEM = enclose.PROBLEM = problem = OnPath(setting, path, args.limit, args.nodes)
    print(f"{args.case}: {len(path)} pieces, {len(problem)} subintervals, frame {time.process_time() - begin:.0f} CPU s; above the limit: "
          + (", ".join(f"{g:.3f} at {t:.3e} s" for t, g in problem.above) or "none"), flush=True)
    found = defects(problem, args.order, args.tolerance)
    d = found["defect"]
    scale = tubes(problem, np.ones(len(problem), int))
    scale[:, 0] = 400
    relative = d * np.array([float(path.width(w[0])) for w in problem.where])[:, None] / scale
    k, i = np.unravel_index(relative.argmax(), relative.shape)
    print(f"defect: {found['used'].sum()} parts, {found['seconds'].sum():.0f} CPU s; largest |defect| times the length of the piece over "
          f"max(|x_i|, floor_i) (400 K for T): {relative.max():.1e}, {names[i]} at {problem.edges[k]:.3e} s (median {np.median(relative.max(1)):.1e})")
    k = d[:, 0].argmax()
    print(f"largest defect of T: {d[k, 0]:.1e} K/s at {problem.edges[k]:.3e} s", flush=True)
    rows, total, last = enclosed(problem, args.parts, args.excess)
    print(f"CPU for the enclosures: {total:.0f} s with the tries, {last:.0f} s when the parts are known", flush=True)
    parts = [rows[k]["parts"] for k in range(len(problem))]
    shapes, tube = Frames(problem), tubes(problem, parts)
    print(f"joints: |P_new^-1 P_old| - I at most {max((j - np.eye(len(j))).max() for j in shapes.joints):.1e}")
    for n, r in enumerate(WIDTHS):
        ms = [rows[k]["found"][n] for k in range(len(problem))]
        if not np.isfinite(ms).all():
            print(f"r = {r:g}: M refused on {sum(not np.isfinite(m).all() for m in ms)} subintervals")
            continue
        bound, end = recursion(problem, shapes, ms, d)
        grown = enclose.growth(problem, ms)
        slope = float(setting.floats.f(list(problem.x[-1].sum(1)))[0])
        print(f"r = {r:g}: growth {10**grown:.3g}; at the end |T error| <= {end[0]:.1e} K, {end[0] / slope:.1e} s in the delay")
        ratio = bound / tube / (r or 1)
        k, i = np.unravel_index(ratio.argmax(), ratio.shape)
        print(f"  bound over tube{'' if r else ' / r'}: largest {ratio.max():.2e}, {names[i]} at {problem.edges[k]:.3e} s; by time: "
              + ", ".join(f"{problem.edges[a]:.1e} s {ratio[a:b].max():.1e}" for a, b in zip(*(lambda c: (c[:-1], c[1:]))(
                  np.linspace(0, len(problem), 9).astype(int)))))
        worst = np.argsort(-ratio.max(0))[:5]
        print("  worst species: " + ", ".join(f"{names[i]} {ratio[:, i].max():.1e}" for i in worst))
        for title, options in (("without the joints", dict(joints=False)), ("without the rounding at t = 0", dict(start=False))):
            print(f"  {title}: largest {(recursion(problem, shapes, ms, d, **options)[0] / tube / (r or 1)).max():.2e}")
        none = recursion(problem, shapes, ms, np.zeros_like(d))[0] / tube / (r or 1)
        print(f"  without the defect: largest {none.max():.2e}", flush=True)


if __name__ == "__main__":
    main()
