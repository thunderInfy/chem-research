"""CAPD's values of the exported vector field against reactor.py, on the way to the target and off it, and what a log says. Untrusted.

    uv run python experiments/vign1/capd_compare.py states STATES [--case C] [--scaled]          writes 20 to 24 states, as doubles
    uv run python experiments/vign1/capd_compare.py values STATES OUTPUT [--case C] [--scaled]   compares the output of `capd_run eval`
    uv run python experiments/vign1/capd_compare.py starts PREFIX [--case C] [--scaled]          PREFIX-05 ... : starts for the pilot
    uv run python experiments/vign1/capd_compare.py log LOG [--case C] [--scaled] [--all]        a log of `capd_run cross`

The states on the way: ends of pieces of our own Taylor solution for hydrogen, a float solution for methane. The number in the name of
a start is its place in percent on the clock t/2t* + (T - T0)/800 K. Exit code 1 if an interval of CAPD does not overlap the ball of
reactor.py. --all prints the width of every variable. --finer N and --from-start: as given to capd_export.py for the model in use."""
import argparse
import random
import sys

import numpy as np
from flint import arb, ctx

from capd_export import TIME_UNIT, sizes_of
from check import Model, Source, ball, dyadic, reactor_of
from scaling import case_reactor, equal_steps, trajectory
from search import H2_FILES, hydrogen, solution

OFF = [[1000.5, 0, 0, 0, 0, 0], [1100, 1e-7, 1e-7, 1e-7, 1e-9, 1e-9], [1234, 1e-9, 3e-8, 2e-7, 5e-10, 1e-10],
       [1300, 5e-7, 1e-10, 1e-10, 1e-12, 1e-8], [1400, -1e-9, 1e-9, -2e-9, 1e-10, -1e-11], [1500, 0, 0, 0, 0, 1e-7],
       [1650, 1e-6, 2e-7, 3e-7, 1e-9, 1e-10], [1700, 4e-7, 1e-7, 1e-7, 1e-8, 1e-9]]
STARTS = (5, 25, 45, 60, 75, 90)
UNIT = float(TIME_UNIT) * 1e6  # us


def write(path, states, sizes, origin):
    with open(path, "w") as file:
        for state in states:
            state = [state[0] - origin, *state[1:]]
            file.write(" ".join(float(v / s).hex() for v, s in zip(state, sizes, strict=True)) + "\n")


def states_of(case, reactor):
    if case == "h2":
        chain = solution(Model(reactor), arb(1500), 1e-8, 10, 70)
        path = [[float(dyadic(row[0], e)) for row, e in zip(p["p"], p["e"])] for p in chain]
        return [path[round(k * (len(path) - 1) / 11)] for k in range(12)] + OFF
    path, chance = trajectory(reactor), random.Random(1)
    on = [list(map(float, path.y[:, round(k * (path.y.shape[1] - 1) / 11)])) for k in range(12)]
    return on + [[chance.uniform(1480, 2900), *(v * chance.choice([-1, 1, 1, 1]) * 10 ** chance.uniform(-1, 1) for v in state[1:])]
                 for state in on[2:]]  # as in the test: more of these can make a sum of colliders negative


def summary(path, names, sizes, everything):
    ctx.prec = 300
    steps, widths = [], []
    with open(path) as file:
        for line in file:
            words = line.split()
            if line.startswith("step "):
                steps.append(dict(n=int(words[1]), t=float(words[3]), h=float(words[5]), cpu=float(words[7]), T=float(words[9]),
                                  width=float(words[11]), relative=float(words[13]), which=words[14]))
            elif line.startswith("widths"):
                widths.append([steps[-1], [float(w) * s for w, s in zip(words[1:], sizes, strict=True)]])
            elif line.startswith("state"):
                widths[-1].append([float(w) * s for w, s in zip(words[1:], sizes, strict=True)])
            elif line.startswith("CROSSING"):
                low, high = (arb(w.strip("[],")) * arb(TIME_UNIT.numerator) / TIME_UNIT.denominator for w in words[3:5])
                print(f"crossing in [{low.str(30, radius=False)}, {high.str(30, radius=False)}] s, width {float(high - low):.2g} s")
            elif not line.startswith(("PASSED", "BEFORE")) and line.strip():
                print(line.strip()[:400])
    if not steps:
        return
    last = steps[-1]
    print(f"{last['n']} steps in {last['cpu']:.4g} CPU s, {last['cpu'] / max(last['n'], 1):.3g} per step; reached {last['t'] * UNIT:.8g} us, "
          f"T {last['T']:.6g} K")
    rows = [min(steps, key=lambda s: abs(s["n"] - last["n"] * k / 12)) for k in range(1, 13)]
    print("  step      t (us)     h (ns)       T (K)   width of T   largest relative width")
    for s in rows:
        print(f"{s['n']:6d} {s['t'] * UNIT:11.5g} {s['h'] * UNIT * 1000:10.4g} {s['T']:11.6g} {s['width']:12.3g}   {s['relative']:.3g} {s['which']}")
    if everything and widths:
        chosen = [widths[round(k * (len(widths) - 1) / 5)] for k in range(6)] if len(widths) > 6 else widths
        print("width of each variable (K, mol/kg), and last its middle\n" + " " * 10 + " ".join(f"{s['t'] * UNIT:9.4g}us" for s, *_ in chosen))
        for i, name in enumerate(names):
            print(f"{name:10s}" + " ".join(f"{w[i]:11.2g}" for _, w, _ in chosen) + f" {chosen[-1][2][i]:11.3g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["states", "values", "starts", "log"])
    parser.add_argument("states")
    parser.add_argument("output", nargs="?")
    parser.add_argument("--case", choices=["h2", "gri30-c2", "gri30"], default="h2")
    parser.add_argument("--scaled", action="store_true")
    parser.add_argument("--finer", type=int, default=0, help="as for capd_export.py")
    parser.add_argument("--from-start", action="store_true", help="as for capd_export.py")
    parser.add_argument("--all", action="store_true")
    args = parser.parse_args()
    if args.case == "h2":
        files = [Source.read(path) for path in H2_FILES]
        reactor = reactor_of(hydrogen(files), *files)
    else:
        reactor = case_reactor(args.case)
    table = sizes_of(args.case, args.finer) if args.scaled else dict.fromkeys(reactor.free, 1.0)
    sizes = [1.0, *(table[n] for n in reactor.free)]
    origin = (1100.0 if args.case == "h2" else 1500.0) if args.from_start else 0.0
    if args.mode == "log":
        return summary(args.states, ["T", *reactor.free], sizes, args.all)
    if args.mode == "states":
        return write(args.states, states_of(args.case, reactor), sizes, origin)
    if args.mode == "starts":
        path = trajectory(reactor, 1e-11, 1e-12)
        times, _ = equal_steps(path, 100)
        for k in STARTS:
            print(f"{k} percent: {times[k] / float(TIME_UNIT):.6g} units, T {path.sol(times[k])[0]:.2f} K")
            write(f"{args.states}-{k:02d}", [np.array(path.sol(times[k]))], sizes, origin)
        return print(f"target at {path.t[-1] / float(TIME_UNIT):.8g} units")
    ctx.prec = 300
    field, bad, widest = reactor.at(ball), 0, 0.0
    with open(args.states) as states, open(args.output) as output:
        for number, (state, line) in enumerate(zip(states, output, strict=True)):
            x = [arb(float.fromhex(w)) * s for w, s in zip(state.split(), sizes)]
            x[0] += arb(origin)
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
