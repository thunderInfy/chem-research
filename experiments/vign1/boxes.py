"""The second-order part: how much faster the bounds grow when J is enclosed over a wider box around the same solution.

    uv run python experiments/vign1/boxes.py

With G(r) the largest relative bound for the relative box half width r, the proof closes when G(r) <= r. ln(G(r) / G(0)) / r is
the size of f'' along the trajectory in e-folds per unit of relative error; times the bound itself it is the number that has to
stay below 1. Hydrogen, 1100 K, 1 atm, a chain of moderate accuracy. No proof."""
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import search  # noqa: E402
from chemcert.source import Source  # noqa: E402
from check import Model, ball, reactor_of  # noqa: E402
from chemcert.check import Rejected  # noqa: E402


def main():
    files = [Source.read(path) for path in search.H2_FILES]
    problem = search.hydrogen(files)
    model = Model(reactor_of(problem, *files))
    chain = search.solution(model, ball(Fraction(problem["t0"]) + 400), 1e-14, 24, 80)
    base = None
    for box in (1e-6, 1e-4, 1e-3, 3e-3, 1e-2):
        try:
            worst = search.bounds(model, chain, 16, 0.2, 2.0, box)
        except Rejected as error:
            print(f"box {box:.0e}: {error}", flush=True)
            continue
        base = base or worst
        print(f"box {box:.0e}: largest relative w {worst:.3e}, {math.log(worst / base) / box:.0f} e-folds per unit", flush=True)


if __name__ == "__main__":
    main()
