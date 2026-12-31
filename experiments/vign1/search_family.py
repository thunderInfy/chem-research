"""Makes a certificate for check_family.py: hydrogen at 1100 K, 1 atm. Untrusted, like search.py, whose parts it uses.

    uv run python experiments/vign1/search_family.py out/h2-family.json --delta 1e-10
    uv run python experiments/vign1/search_family.py --scan 0 1e-10 1e-9 1e-8     # certificates in memory, only their widths

search.py encloses J over a box of one relative size, the same for the whole run and with 1 K for T. The bounds of a family are much
wider and grow by orders of magnitude on the way, so here the box follows them: on every subinterval it is made MARGIN times the
bounds that came out of the last try, until the bounds stay inside. There the proof fails if delta is too large: a wider box gives
wider bounds, and the tries do not end. The steps are much shorter than in search.py, since what a step loses multiplies the width.

The polynomials go on for `beyond` K after T0 + rise: with a wide family b lies well after the delay of the printed mechanism."""
import argparse
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import search  # noqa: E402  (before numpy: it limits the threads)
import numpy as np  # noqa: E402
from flint import arb, arb_poly  # noqa: E402

from chemcert.check import Rejected, require  # noqa: E402
from chemcert.source import Source  # noqa: E402
from check import GUARD, ball, dyadic, reactor_of, shifted, subinterval  # noqa: E402
from check_frame import euler  # noqa: E402
from check_family import FamilyModel, size_of_family  # noqa: E402

SETTINGS = dict(tolerance=1e-12, degree=16, bits=70, order=8, growth_step=0.025, kelvin_step=2.0, beyond=30.0)
MARGIN, TRIES = 1.05, 25


class Search:
    """The pieces and their defects do not depend on delta: one object serves many delta."""

    def __init__(self, problem, files, chain=None, **settings):
        self.problem, self.settings = problem, {**SETTINGS, **settings}
        self.model = FamilyModel(reactor_of(problem, *files))
        self.target = ball(Fraction(problem["t0"]) + Fraction(problem["rise"]))
        end = self.target + arb(self.settings["beyond"])
        self.chain = chain or search.solution(self.model, end, *(self.settings[k] for k in ("tolerance", "degree", "bits")))
        self.parts = list(self._parts())

    def _parts(self):
        """For every piece: h, the unit of w, the jump at its start, the sizes, and for every part the values and the defect."""
        model, last = self.model, self.model.start
        for piece in self.chain:
            width = dyadic(piece["length"], search.TICK)
            polynomials = [arb_poly([dyadic(c, e) for c in row]) for row, e in zip(piece["p"], piece["e"])]
            begin, end = [p(arb(0)) for p in polynomials], [p(arb(1)) for p in polynomials]
            jump = np.array([float(abs(p - x).upper()) for p, x in zip(begin, last)])
            size = np.array([1.0, *(max(abs(float(p)), abs(float(v))) for p, v in zip(begin[1:], end[1:]))])
            jacobian = np.array([[float(v) for v in row] for row in model.at.f([v.mid() for v in end], True)[1]])
            rate = np.linalg.eigvals(jacobian * size[None, :] / size[:, None]).real.max()
            count = max(1, float(width) * rate / self.settings["growth_step"], abs(float(end[0] - last[0])) / self.settings["kelvin_step"])
            count = 2**math.ceil(math.log2(count))
            rows = []
            for j in range(count):
                middle, half = subinterval(j, count)
                local = shifted(polynomials, middle)
                defect = model.defect(polynomials, local, middle, half, width, self.settings["order"])
                rows.append((model.values(local, half), np.array([float(v) for v in defect])))
            yield float(width), np.array([2.0**-(e + GUARD) for e in piece["e"]]), jump, size, rows
            last = end

    def certificate(self, delta):
        """The certificate, and the largest bound of a concentration relative to it on the way. delta: a decimal string."""
        number = float(size_of_family(dict(delta=delta)))
        w, worst, pieces = np.zeros(len(self.model.start)), 0.0, []
        now, low = 0, None
        for piece, (h, unit, jump, size, rows) in zip(self.chain, self.parts):
            w, out = w + jump, []
            for values, defect in rows:
                box = 1.2 * w + 1e-12 * size
                for _ in range(TRIES):
                    radii = [arb(r) for r in box]
                    a = np.array([[float(v) for v in row] for row in self.model.growth(values, radii)])
                    g = np.array([float(v) for v in self.model.gross(values, radii)]) if number else 0.0
                    # The checker encloses J on the final bounds, inside this box. Its result may still be larger by some 1e-8.
                    a = (a + 1e-7 * abs(a)) * size[None, :] / size[:, None]
                    left, right = euler(a, (defect + number * g) / size * (1 + 1e-6) + 1e-60, w / size * (1 + 1e-12), h / len(rows))
                    found = np.maximum(left, right) * size
                    where = f"at T = {float(values[0].mid()):.2f}, relative bound {(found / size)[1:].max():.2e}, {found[0]:.2e} K"
                    require(np.isfinite(found).all() and (np.minimum(left, right) >= 0).all(), f"the bounds are not finite {where}")
                    if (found * 1.001 + 2 * unit <= box).all():
                        break
                    box = np.maximum(box, MARGIN * found + 4 * unit)
                else:
                    raise Rejected(f"the bounds leave every box {where}")
                worst = max(worst, (found / size)[1:].max())
                out.append([[math.ceil(v) + 1 for v in side * size / unit] for side in (left, right)])
                w = np.array(out[-1][1], dtype=float) * unit
            pieces.append({**piece, "w": out})
            low, high = self._ends(piece, out, now, low)
            now += piece["length"]
            if high is not None:
                break
        require(high is not None, "the polynomials end before b: more kelvin beyond are needed")
        return dict(problem=self.problem, tick=search.TICK, order=self.settings["order"], delta=delta, a=low, b=high, pieces=pieces), worst

    def _ends(self, piece, bounds, now, a):
        """a, if it is known by now, and b, if this piece reaches it: where the checker can tell that T + w is still below the target,
        and that T - w is above it."""
        p, length = arb_poly([dyadic(c, piece["e"][0]) for c in piece["p"][0]]), piece["length"]
        for j, pair in enumerate(bounds):
            w = dyadic(max(pair[0][0], pair[1][0]), piece["e"][0] + GUARD) * (1 + arb(1e-9))
            begin, end = j * length // len(bounds), (j + 1) * length // len(bounds)
            if a is None and not at(p, end, length) + w < self.target:
                a = now + first(lambda t: not at(p, t, length) + w < self.target, begin, end) - 1
            if at(p, end, length) - w > self.target:
                return a, now + first(lambda t: bool(at(p, t, length) - w > self.target), begin, end)
        return a, None


def at(p, tick, length):
    return p(ball(Fraction(tick, length)))


def first(holds, low, high):
    """The smallest integer above low where it holds, if it holds from some point on and at high."""
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (low, middle) if holds(middle) else (middle, high)
    return high


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("out", nargs="?")
    parser.add_argument("--delta", default="1e-10")
    parser.add_argument("--scan", nargs="+", metavar="DELTA")
    parser.add_argument("--chain", help="a certificate whose polynomials are used again")
    for name, value in SETTINGS.items():
        parser.add_argument("--" + name.replace("_", "-"), type=type(value), default=value)
    args = parser.parse_args()
    if bool(args.out) == bool(args.scan):
        parser.error("name a file for the certificate, or values for --scan")

    def run():
        begin = time.perf_counter()
        files = [Source.read(path) for path in search.H2_FILES]
        family = Search(search.hydrogen(files), files, args.chain and json.loads(Path(args.chain).read_text())["pieces"],
                        **{name: getattr(args, name) for name in SETTINGS})
        print(f"{len(family.chain)} pieces, {sum(len(p[-1]) for p in family.parts)} subintervals, {time.perf_counter() - begin:.0f} s", flush=True)
        for delta in args.scan or [args.delta]:
            begin = time.perf_counter()
            try:
                certificate, worst = family.certificate(delta)
            except (Rejected, ArithmeticError) as error:  # also a box so wide that a sum of concentrations may be 0
                if not args.scan:
                    raise
                print(f"delta {delta}: {error} ({time.perf_counter() - begin:.0f} s)", flush=True)
                continue
            a, b = certificate["a"], certificate["b"]
            print(f"delta {delta}: relative width {(b - a) / b:.3e}, largest relative bound of a concentration {worst:.2e} "
                  f"({time.perf_counter() - begin:.0f} s)", flush=True)
        if args.out:
            text = json.dumps(certificate, allow_nan=False)  # before the file is touched
            Path(args.out).parent.mkdir(exist_ok=True)
            Path(args.out).write_text(text)
    return search.verdict(run)


if __name__ == "__main__":
    sys.exit(main())
