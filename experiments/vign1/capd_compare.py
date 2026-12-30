"""CAPD's values of the exported vector field against reactor.py, at 12 states on the way to the target and 8 off it. Untrusted.

    uv run python experiments/vign1/capd_compare.py states STATES [--scaled]           writes the states, as doubles
    uv run python experiments/vign1/capd_compare.py values STATES OUTPUT [--scaled]    compares the output of `capd_run eval`

The states on the way are the ends of pieces of our own Taylor solution, rounded to doubles. Exit code 1 if an interval of CAPD does
not overlap the ball of reactor.py."""
import argparse
import sys

from flint import arb, ctx

from capd_export import SIZES, TIME_UNIT
from check import Model, Source, ball, dyadic, reactor_of
from search import H2_FILES, hydrogen, solution

OFF = [[1000.5, 0, 0, 0, 0, 0], [1100, 1e-7, 1e-7, 1e-7, 1e-9, 1e-9], [1234, 1e-9, 3e-8, 2e-7, 5e-10, 1e-10],
       [1300, 5e-7, 1e-10, 1e-10, 1e-12, 1e-8], [1400, -1e-9, 1e-9, -2e-9, 1e-10, -1e-11], [1500, 0, 0, 0, 0, 1e-7],
       [1650, 1e-6, 2e-7, 3e-7, 1e-9, 1e-10], [1700, 4e-7, 1e-7, 1e-7, 1e-8, 1e-9]]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["states", "values"])
    parser.add_argument("states")
    parser.add_argument("output", nargs="?")
    parser.add_argument("--scaled", action="store_true")
    args = parser.parse_args()
    files = [Source.read(path) for path in H2_FILES]
    reactor = reactor_of(hydrogen(files), *files)
    sizes = [1.0, *(SIZES[n] if args.scaled else 1.0 for n in reactor.free)]
    if args.mode == "states":
        chain = solution(Model(reactor), arb(1500), 1e-8, 10, 70)
        path = [[float(dyadic(row[0], e)) for row, e in zip(p["p"], p["e"])] for p in chain]
        chosen = [path[round(k * (len(path) - 1) / 11)] for k in range(12)]
        with open(args.states, "w") as file:
            for state in chosen + OFF:
                file.write(" ".join(float(v / s).hex() for v, s in zip(state, sizes)) + "\n")
        return
    ctx.prec = 300
    field, bad, widest = reactor.at(ball), 0, 0.0
    with open(args.states) as states, open(args.output) as output:
        for number, (state, line) in enumerate(zip(states, output, strict=True)):
            x = [arb(float.fromhex(w)) * s for w, s in zip(state.split(), sizes)]
            ends = line.replace("[", " ").replace("]", " ").replace(",", " ").split()
            for name, ours, low, high, size in zip(["T", *reactor.free], field.f(x), ends[::2], ends[1::2], sizes, strict=True):
                ours = ours * ball(TIME_UNIT) / size
                low, high = arb(low), arb(high)
                slack = (abs(low) + abs(high)) * arb(2) ** (-140 if len(ends[0]) > 30 else -52)  # the decimals are rounded
                if not (low - slack <= ours and ours <= high + slack):
                    bad += 1
                    print(f"state {number}, {name}: CAPD [{low}, {high}], reactor.py {ours}")
                if ours != 0 and not ours.contains(0):
                    widest = max(widest, float((high - low) / abs(ours)))
        print(f"{number + 1} states, {bad} components of CAPD without the value of reactor.py; largest relative width {widest:.2g}")
    sys.exit(bad > 0)


if __name__ == "__main__":
    main()
