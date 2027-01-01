"""CPU time of a run of energy.py from one slice of each kind, without running it. It proves nothing.

    uv run python experiments/diamond_energy/timing.py TRIAL.xz --nu 2.1175 [--degree 8] [--reach 36]

The inner products are computed in full, as in a run; then one slice of the Chebyshev grid of M and one slice of Gauss points on the first wedge. The
slices of one kind have the same number of points and the same work, so a run costs about the inner products + the number of slices times these.
Not in the estimate: the bound of M between the points, the density at the end and the gap half.
"""
import argparse
import resource
import sys
import time
from fractions import Fraction as Fr

import columns
import core
import energy
from flint import arb, ctx

engine = energy.engine


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trial")
    p.add_argument("--nu", type=Fr, required=True)
    p.add_argument("--degree", type=int, default=8)
    p.add_argument("--reach", type=int, default=36)
    a = p.parse_args()
    ctx.prec = energy.PREC
    start = time.process_time()

    def lap(name):
        nonlocal start
        now = time.process_time()
        used, start = now - start, now
        print(f"{name}: {used:.1f} s CPU", flush=True)
        return used
    trial = energy.read(energy.helium.load(a.trial)[0])
    pot = energy.potential(trial.density)
    tab = columns.table(energy.CR, a.degree, a.reach)
    energy.symmetry(pot, tab)
    total = lap("potential, projectors, symmetry")
    overlaps = columns.overlaps(energy.CR, pot, trial.g, trial.n, trial.u, tab)
    total += lap("inner products with the projectors")
    grams = core.grams(energy.CR, pot, trial.g, trial.n, trial.u, False)
    total += lap("inner products of the columns")
    op = engine.Operator(energy.SYSTEM, grams, overlaps, energy.ball(a.nu), a.degree)
    shape, wedge, frame = trial.frames[0].shape[:3], energy.CR.wedges[0], core.Frame(trial.frames[0])

    class Enough(Exception):
        pass

    class One(engine.Store):
        """Ends after the first part."""
        def get(self, name, make, x_digest=None):
            super().get(name, make, x_digest)
            raise Enough
    sizes = [engine.degrees(m - 1, a.degree)["M"] + 1 for m in shape]
    orders = engine.gauss_orders(energy.CR, shape, a.degree)
    pairs = [(i, j) for i in range(energy.BANDS) for j in range(i, energy.BANDS)]
    x = pairs, sizes, {q: [arb(0)] * (sizes[0] * sizes[1] * sizes[2]) for q in pairs}            # its values do not change the work
    for name, points, call in (
            ("Chebyshev grid", sizes, lambda store: engine.frame_bounds(op, wedge, frame, store, "wedge0", 4)),
            ("Gauss points", orders, lambda store: engine.integrals(op, wedge, frame, x, store, "wedge0"))):
        start = time.process_time()
        try:
            call(One(None, ""))
        except Enough:
            pass
        used = lap(f"{name}, one slice of {points[1] * points[2]} points")
        total += 3 * points[0] * used
        print(f"  {points} points on each of 3 wedges: {3 * points[0] * used / 3600:.2f} CPU h")
    print(f"energy half about {total / 3600:.2f} CPU h; peak so far {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20:.2f} GiB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
