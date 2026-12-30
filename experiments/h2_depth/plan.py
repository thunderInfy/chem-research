"""Which distances are needed for a proven upper bound of the well depth of H2? From scan.txt, ion.txt (floats) and ion_large.txt.

For every number n of computed distances: the list whose smallest chord minimum (chords.py) is largest. The float bounds are first
lowered by MARGIN. The last column says by how much this one bound could be lower still, the others unchanged, before the
width is missed (in mHa, cut at 99): the accuracy needed there. The ends of the list cost nothing: on the left E0(R) >= -2.903759580 + 1/R (P3), on the right P7.

    uv run python experiments/h2_depth/plan.py > experiments/h2_depth/plan.txt
"""
from fractions import Fraction
from pathlib import Path

from chords import lowest, minimum

HERE = Path(__file__).resolve().parent
UPPER = Fraction("-1.174473699")                  # proven: E0(7/5) <= UPPER, notes/h2-exact.md
MARGIN = Fraction("0.0001")                       # for sampling errors and rounding
WIDTHS = Fraction("0.0016"), Fraction("0.0005")


def candidates():
    """[(R, L, where L comes from)], sorted by R."""
    best = {}
    for line in (HERE / "scan.txt").read_text().splitlines():
        words = line.split()
        if len(words) == 15 and words[0] != "R":                  # not the rows with E_s >= rho
            R, s, bound = Fraction(words[0]), words[3], Fraction(words[13]) - MARGIN
            if R not in best or bound > best[R][0]:
                best[R] = bound, f"P5, s = {float(s):g}, {words[2]} functions"
    for line in (HERE / "ion.txt").read_text().splitlines()[1:]:
        R, _, _, b, _, width = line.split()
        R, bound = Fraction(R), Fraction(b) - MARGIN
        if R > 6 and float(width) < 1e-6 and (R not in best or bound > best[R][0]):
            best[R] = bound, "P6, only H2+"
    R = None
    for line in (HERE / "ion_large.txt").read_text().splitlines():
        if line.startswith("R = "):
            R = Fraction(line[4:])
        elif "e0 = " in line and R not in best:
            best[R] = Fraction(line.split("e0 = ")[1].split(",")[0]) - MARGIN, "P6, only H2+"
    left = [(Fraction(k, 100), Fraction("-2.903759580") + Fraction(100, k), "P3, free") for k in range(20, 58)]
    left.append((Fraction("0.578"), Fraction("-2.903759580") + 1 / Fraction("0.578"), "P3, free"))
    right = [(Fraction(R), -1 - Fraction(5, R) - 9 * Fraction("9.8697") / (4 * R * R), "P7, free") for R in (33, 40, 50, 60, 80, 100, 130)]
    return left, sorted((R, *rest) for R, rest in best.items()), right


def exact_runs():
    """{R: lower bound} from cost.txt."""
    out = {}
    for line in (HERE / "cost.txt").read_text().splitlines():
        if line.startswith("R = "):
            R = Fraction(line[4:].split(",")[0])
        elif "lower bound " in line:
            out[R] = Fraction(line.split("lower bound ")[1])
    return out


def plans(left, middle, right):
    """{n: (smallest chord minimum, list)} for n computed distances."""
    def join(state, p):
        return min(state[0], minimum(state[1][-1][:2], p[:2])), state[1] + [p]

    states = {i: max((join((Fraction(0), [q]), p) for q in left), key=lambda x: x[0]) for i, p in enumerate(middle)}
    out = {}
    for n in range(1, len(middle) + 1):
        out[n] = max((join(state, p) for state in states.values() for p in right if p[0] > state[1][-1][0]), key=lambda x: x[0])
        new = {}
        for i, p in enumerate(middle):
            before = [join(states[k], p) for k in range(i) if k in states]
            if before:
                new[i] = max(before, key=lambda x: x[0])
        states = new
        if not states:
            break
    return out


def slack(points, i, goal):
    """How far L_i alone (all of them for i = None) can go down with every chord minimum >= goal, in mHa; bisection up to 99."""
    low, high = 0, 99000
    while low < high:
        d = (low + high + 1) // 2
        moved = [(p[0], p[1] - (Fraction(d, 10**6) if i in (j, None) else 0)) for j, p in enumerate(points)]
        if lowest(moved)[0] >= goal:
            low = d
        else:
            high = d - 1
    return low / 1000


def main():
    found = plans(*candidates())
    print("distances  bound on inf E0   width of D_e in mHa")
    for n, (bound, _) in found.items():
        if n > 1 and bound <= found[n - 1][0]:
            print("more distances from this grid do not help")
            break
        print(f"{n:9d}  {float(bound):.6f}        {1000 * float(UPPER - bound):.3f}")
    for width in WIDTHS:
        n = min((n for n, (bound, _) in found.items() if UPPER - bound <= width), default=None)
        print(f"\nWidth at most {1000 * float(width)} mHa: " + (f"{n} distances" if n else "not reached with these points"))
        if n:
            points = found[n][1]
            print("     R   bound used   chord minimum to the next   may be lower by   from")
            for i, (p, q) in enumerate(zip(points, points[1:] + [None])):
                chord = f"{float(minimum(p[:2], q[:2])):.6f}" if q else " " * 9
                print(f"{float(p[0]):6.3f}   {float(p[1]):.6f}   {chord}              {slack(points, i, UPPER - width):10.2f}          {p[2]}")
            print(f"All of them together may be lower by {slack(points, None, UPPER - width):.2f}")
            if width == WIDTHS[0]:
                exact = exact_runs()
                points = [(p[0], exact.get(p[0], p[1])) for p in points]
                print(f"With the {len(exact)} exact runs of cost.txt instead of P5 in floats: {float(lowest(points)[0]):.6f}, "
                      f"width {1000 * float(UPPER - lowest(points)[0]):.3f}")


if __name__ == "__main__":
    main()
