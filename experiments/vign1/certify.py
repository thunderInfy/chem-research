"""Writes the certificate that check_frame.py reads, from the parts of closing.py. A search: nothing here is trusted.

    uv run python experiments/vign1/certify.py {h2,gri30-c2,gri30,gri30-10atm} OUT.json [--bits 36]

The settings are the defaults of closing.py. The interval is the delay of the path minus and plus 10 times the bound that closing.py
gives for its error at r = 1e-10, rounded outward to the tick, 2^-100 s."""
import argparse
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import closing  # noqa: E402
import enclose  # noqa: E402
from check_frame import DEGREE, pack  # noqa: E402
from collocation import Setting  # noqa: E402
from chemcert.check import Rejected  # noqa: E402
from chemcert.source import Source  # noqa: E402
from scaling import CASES, LEAVE_OUT  # noqa: E402
from search import TICK, nearest, problem_of, verdict  # noqa: E402

WIDTH = 1  # the tube: enclose.WIDTHS[1] = 1e-10


def cuts(where, pieces):
    """[depth, parts] of each subinterval, by piece. where: (piece, j, number of equal parts of the piece), parts."""
    out = [[] for _ in range(pieces)]
    for (piece, _, count), parts in where:
        out[piece].append([count.bit_length() - 1, int(parts)])
    return out


def certificate(problem, parts, interval, bits, tolerance, order=20):
    """problem: OnPath. parts: of each subinterval. interval: a, b in ticks. bits of P after the binary point."""
    setting, path = problem.setting, problem.path
    files, t0, pressure, moles, base = CASES[setting.case]
    keep = np.append((8 * np.arange(len(problem))[:, None] + np.arange(0, 8, 8 // DEGREE)).ravel(), 8 * len(problem))
    pieces = [dict(length=piece["length"], p=piece["p"], cuts=cut)
              for piece, cut in zip(path.pieces, cuts(zip(problem.where, parts), len(path)))]
    nodes = np.rint(problem.data.frames["fixed"][keep] * 2.0**bits).astype(np.int64)
    stated = problem_of([Source.read(file) for file in files], t0, pressure, moles, base, leave_out=LEAVE_OUT.get(setting.case))
    return dict(problem=stated, tick=TICK, order=order, a=interval[0], b=interval[1], e=path.e,
                size=[float(v) for v in problem.size], floor=[float(v) for v in problem.floor], tube=enclose.WIDTHS[WIDTH],
                aim=closing.ENOUGH * tolerance, pieces=pieces, frames=dict(bits=bits, data=pack(nodes)))


def prepare(case, degree=20, tolerance=1e-26, limit=0.1, nodes=32, most=8, excess=0.005, order=20):
    """OnPath, the parts, the interval in ticks, and the bound on the error of the delay in seconds."""
    setting = Setting(case)
    problem = closing.OnPath(setting, setting.path(degree, tolerance), limit, nodes)
    closing.PROBLEM = enclose.PROBLEM = problem
    defect = closing.defects(problem, order, tolerance)["defect"]
    rows, *_ = closing.enclosed(problem, most, excess)
    ms = [rows[k]["found"][WIDTH] for k in range(len(problem))]
    _, end = closing.recursion(problem, closing.Frames(problem), ms, defect)
    slope = float(setting.floats.f(list(problem.x[-1].sum(1)))[0])
    if not (slope > 0 and np.isfinite(end[0])):
        raise Rejected(f"no bound on the error of the delay: at the end, |T error| <= {end[0]:.1e} K and the slope of T in floats is {slope:.1e} K/s")
    error = end[0] / slope
    middle, reach = nearest(problem.path.delay(setting.target) * 2**TICK), math.ceil(Fraction(10 * error) * 2**TICK) + 1
    return problem, [rows[k]["parts"] for k in range(len(problem))], (middle - reach, middle + reach), error


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("out")
    parser.add_argument("--bits", type=int, default=36)
    args = parser.parse_args()

    def run():
        problem, parts, interval, error = prepare(args.case)
        text = json.dumps(certificate(problem, parts, interval, args.bits, 1e-26), separators=(",", ":"), allow_nan=False)
        Path(args.out).write_text(text + "\n")
        print(f"{args.out}: {len(text) / 1e6:.2f} MB, {sum(parts)} parts, bound on the error of the delay {error:.1e} s")
    return verdict(run)


if __name__ == "__main__":
    sys.exit(main())
