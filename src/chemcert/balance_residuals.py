"""python -m chemcert.balance_residuals REACTIONS THERMO --temperatures T ... [reading options]

The signed residuals ln(kf/kr) - ln Kc of a mechanism with explicit reverse rates against its own thermo file, and what
the large ones have in common. Floats, informational: nothing here is certified, and a pattern is not a cause."""
import argparse
import sys
from bisect import bisect
from collections import Counter
from fractions import Fraction
from math import exp, log
from statistics import median

from chemcert import balance_check
from chemcert.balance import print_input, reading, reading_arguments, table
from chemcert.balance_check import PRINTED
from chemcert.source import Source

FACTORS = (1.1, 2, 10, 1000)
EDGES = [-log(10**12), -log(1000), -log(10), -log(2), -log(1.1), log(1.1), log(2), log(10), log(1000), log(10**12)]
LABELS = ["kf/kr low by > 1e12", "1e3 to 1e12", "10 to 1e3", "2 to 10", "1.1 to 2", "within 1.1", "high by 1.1 to 2",
          "2 to 10", "10 to 1e3", "1e3 to 1e12", "> 1e12"]


def residuals(problem, t):
    """[ln(kf/kr) - ln Kc of each entry], as printed; None where a sum of rate constants is not positive."""
    values = [forms[0].at(t) for forms in problem.ends[PRINTED]]
    return [None if value is None else float(value - problem.own_ln_kc(entry, t))
            for entry, value in zip(problem.entries, values)]


def within(values, factor):
    return sum(abs(x) <= log(factor) for x in values)


def histogram(values):
    counts = Counter(bisect(EDGES, x) for x in values)
    return [counts[k] for k in range(len(LABELS))]


def is_round(rate):
    """n = 0, and A has at most two significant digits."""
    a = rate.a.value
    if rate.n.value or not a:
        return False
    return len(f"{abs(float(a)):.10e}".split("e")[0].replace(".", "").rstrip("0")) <= 2


def moles(side):
    return sum(v for name, v in side.items() if name != "M")


def traits(problem):
    """{trait: {entry index}}. Sums of several lines are only counted as such."""
    lines = {str(r.line): r for r in problem.mechanism.reactions}
    single = {i: lines[e.name.split(":")[0]] for i, e in enumerate(problem.entries) if e.members == 1}
    printed = {i: (r.reverse.a.value, r.reverse.n.value, r.reverse.e.value) for i, r in single.items()}
    repeats = Counter(printed.values())
    return {
        "three or more molecules on one side": {i for i, r in single.items() if max(moles(r.left), moles(r.right)) >= 3},
        "REV has n = 0 and A of 1 or 2 digits": {i for i, r in single.items() if is_round(r.reverse)},
        "the same REV on 5 or more lines": {i for i, rate in printed.items() if repeats[rate] >= 5},
        "the same REV on 10 or more lines": {i for i, rate in printed.items() if repeats[rate] >= 10},
        "none of these": {i for i, r in single.items() if max(moles(r.left), moles(r.right)) < 3
                          and not is_round(r.reverse) and repeats[printed[i]] < 5},
        "a sum of several lines": set(range(len(problem.entries))) - set(single)}


def print_spread(found, count):
    print("\nEntries by signed residual ln(kf/kr) - ln Kc, in factors of kf/kr:\n")
    print_columns(found, [(label, [histogram(values)[k] for values in found.values()])
                          for k, label in enumerate(LABELS)])
    print(f"\nEntries whose kf/kr lies within a factor of the own thermo, of {count}:\n")
    print_columns(found, [(f"within {f:g}", [within(values, f) for values in found.values()]) for f in FACTORS]
                  + [("median residual", [f"{median(values):.3f}" for values in found.values()])])


def print_columns(found, rows):
    table([("", *(f"{float(t):g} K" for t in found))] + [(label, *map(str, values)) for label, values in rows])


def share(indices, large):
    return f"{len(indices & large)} of {len(indices)}" + (f" ({len(indices & large) / len(indices):.0%})" if indices
                                                         else "")


def print_patterns(problem, values, t, factor, top):
    everything = {i for i, x in enumerate(values) if x is not None}
    large = {i for i in everything if abs(values[i]) > log(factor)}
    print(f"\nWhat the entries off by more than {factor:g} at {float(t):g} K have in common. All entries: "
          f"{share(everything, large)}\n")
    table([("off by more", "trait")] + [(share(indices & everything, large), name)
                                        for name, indices in traits(problem).items()])

    by_species = {}
    for i in everything:
        for name in problem.entries[i].nu:
            by_species.setdefault(name, set()).add(i)
    print("\nSpecies with the highest share, among those in 5 or more entries:\n")
    ranked = sorted((item for item in by_species.items() if len(item[1]) >= 5),
                    key=lambda item: (-len(item[1] & large) / len(item[1]), -len(item[1]), item[0]))
    table([("off by more", "median residual", "species")]
          + [(share(indices, large), f"{median(values[i] for i in indices):.2f}", name)
             for name, indices in ranked[:top]])

    blocks = {}
    for i in everything:
        blocks.setdefault(int(problem.entries[i].name.split(":")[0].split("+")[0]) // 500, set()).add(i)
    print("\nBy place in the file:\n")
    table([("off by more", "median residual", "lines")]
          + [(share(blocks[k], large), f"{median(values[i] for i in blocks[k]):.2f}", f"{500 * k} to {500 * k + 499}")
             for k in sorted(blocks)])


def print_window(problem, factor):
    """Is the residual small at some T and large elsewhere, as after a fit over a narrow range?"""
    low, high = problem.temperature_range()
    nodes = [t for t in map(Fraction, (300, 400, 500, 600, 700, 850, 1000, 1250, 1500, 2000, 2500, 3000))
             if low <= t <= high]
    rows = [row for row in zip(*(residuals(problem, t) for t in nodes)) if None not in row]
    limit = log(factor)
    best = Counter(min(range(len(nodes)), key=lambda k: abs(row[k])) for row in rows)
    always = sum(all(abs(x) <= limit for x in row) for row in rows)
    never = sum(all(abs(x) > limit for x in row) for row in rows)
    print(f"\nOver {float(nodes[0]):g} to {float(nodes[-1]):g} K ({len(nodes)} temperatures), {len(rows)} entries: "
          f"{always} within a factor {factor:g} at all of them, {never} at none, {len(rows) - always - never} at some.\n"
          "Where |residual| is smallest, and entries within the factor there and at each T:\n")
    table([("T/K", "smallest here", "within")]
          + [(f"{float(t):g}", str(best[k]), str(within([row[k] for row in rows], factor)))
             for k, t in enumerate(nodes)])


def main():
    parser = argparse.ArgumentParser(prog="chemcert.balance_residuals", description=__doc__.split("\n\n")[1])
    parser.add_argument("reactions", type=Source.read, help="CHEMKIN reaction file")
    parser.add_argument("thermo", type=Source.read, help="CHEMKIN thermo file")
    parser.add_argument("--temperatures", nargs="+", type=Fraction, required=True, metavar="T", help="in K")
    parser.add_argument("--large", type=float, default=10, metavar="F",
                        help="look for patterns among entries off by more than this factor (default 10)")
    parser.add_argument("--top", type=int, default=15, help="species to list")
    reading_arguments(parser)
    args = parser.parse_args()
    problem = balance_check.load(args.reactions, args.thermo, **reading(args))
    print_input(problem)
    if not problem.entries:
        print("\nThere is no reaction to test.")
        return 1
    found = {t: residuals(problem, t) for t in args.temperatures}
    print_spread({t: [x for x in values if x is not None] for t, values in found.items()}, len(problem.entries))
    for t, values in found.items():
        print_patterns(problem, values, t, args.large, args.top)
    print_window(problem, args.large)
    return 0


if __name__ == "__main__":
    sys.exit(main())
