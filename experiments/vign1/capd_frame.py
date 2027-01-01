"""Floating-point model of how CAPD's doubleton set wraps: which units of the species keep the frame narrow? Not a proof of anything.

    uv run python experiments/vign1/capd_frame.py gri30-c2 --start 0.75 --finer 0 5 10 [--h 0.005] [--order 8]

A step multiplies the frame B by P = Taylor polynomial of exp(h J), takes the orthogonal factor of P B with the columns sorted by length times
width as CAPD's policy does, and carries the widths by |Q^T P B| r. The set in use is the intersection with |P| w, w the widths before, as
in CAPD. The error of a step is --rounding times |P| |x|, x the state. It leaves out the width of J and the reorganization. T is in K, a species in its largest amount over 2^finer. The step grows shorter with the
largest eigenvalue: h is its length at the start.
"""

import argparse
import math

import numpy as np

from capd_export import TIME_UNIT, sizes_of
from scaling import case_reactor, trajectory


def polynomial(a, order):
    p = np.eye(len(a))
    for k in range(order, 0, -1):
        p = np.eye(len(a)) + a @ p / k
    return p


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=("gri30-c2", "gri30"))
    parser.add_argument("--start", type=float, default=0.75, help="share of the clock of capd_compare.py, half time and half temperature")
    parser.add_argument("--finer", type=int, nargs="+", default=[0, 5, 10])
    parser.add_argument("--h", type=float, default=0.005)
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--points", type=int, default=100, help="where J is computed")
    parser.add_argument("--lines", type=int, default=10)
    parser.add_argument("--rounding", type=float, default=1e-15, help="error of one step, relative")
    parser.add_argument("--without-frame", action="store_true", help="carry the widths by |P| w alone, as if the frame never helped")
    args = parser.parse_args()
    reactor = case_reactor(args.case)
    path, at, unit = trajectory(reactor), reactor.at(float), float(TIME_UNIT)
    dense = np.linspace(0, path.t[-1], 20000)
    warm = path.sol(dense)[0]
    clock = (dense / dense[-1] + (warm - warm[0]) / 400) / 2
    times = np.interp(np.linspace(args.start, 1, args.points + 1), clock, dense)
    middles = (times[1:] + times[:-1]) / 2
    jacobians = [np.array(at.f(path.sol(t), True)[1]) * unit for t in middles]
    states = [np.array([path.sol(t)[0] - warm[0], *path.sol(t)[1:]]) for t in middles]
    fastest = [abs(np.linalg.eigvals(j)).max() for j in jacobians]
    for finer in args.finer:
        table = sizes_of(args.case, finer)
        s = np.array([1.0, *(table[n] for n in reactor.free)])
        n = len(s)
        b, r, steps, true = np.eye(n), np.zeros(n), 0, np.zeros((n, n))
        widths = np.zeros(n)
        print(f"finer {finer}")
        for k, (j, length) in enumerate(zip(jacobians, np.diff(times) / unit)):
            count = math.ceil(length / (args.h * fastest[0] / fastest[k]))
            p = polynomial(j * s / s[:, None] * length / count, args.order)
            error = args.rounding * (abs(p) @ abs(states[k] / s))
            for _ in range(count):
                if args.without_frame:
                    widths = abs(p) @ widths + error
                    continue
                pb = p @ b
                columns = np.argsort(-np.linalg.norm(pb, axis=0) * (r + 1e-300), kind="stable")
                q = np.linalg.qr(pb[:, columns])[0]
                r = abs(q.T @ pb) @ r + abs(q.T) @ error
                b = q
                widths = np.minimum(abs(p) @ widths + error, abs(b) @ r)
                true = p @ true @ p.T + np.diag(error**2)
            steps += count
            if (k + 1) % (args.points // args.lines) == 0:
                share = widths[1:] / abs(states[k][1:] / s[1:])
                if args.without_frame:
                    print(f"  t {(times[k + 1] - times[0]) / unit:8.2f} steps {steps:7d}  width of T {widths[0]:.2e} (no frame)", flush=True)
                    continue
                print(f"  t {(times[k + 1] - times[0]) / unit:8.2f} steps {steps:7d}  width of T {widths[0]:.2e} (frame alone {abs(b[0]) @ r:.2e}),"
                      f" {reactor.free[widths[1:].argmax()]} {widths[1:].max():.2e}, relative {reactor.free[share.argmax()]} {share.max():.1e};"
                      f"  random errors: T {math.sqrt(true[0, 0]):.1e}", flush=True)


if __name__ == "__main__":
    main()
