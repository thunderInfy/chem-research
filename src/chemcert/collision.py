"""python -m chemcert collision REACTIONS THERMO TRANSPORT --range LOW HIGH --factor F [F ...] [--total] [--out FILE]

Which two-molecule rate constants exceed F times the Lennard-Jones collision rate somewhere in a temperature range.
Prints a report and writes a certificate for chemcert.collision_check.

With --total, all reactions of the same two reactants count together, whatever the products, and the certificate is for
chemcert.collision_total_check."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from chemcert import collision_total, collision_total_check
from chemcert.balance_check import log_ball
from chemcert.check import Rejected
from chemcert.collision_check import (BATH, CLASSES, DEFINITION, HOTTEST, OMEGA, PLOG, PRESSURES, REVERSE, SIZES, Ratio, columns,
                                      count_lines, hashes, input_lines, load, one_sided_lines, plain, sized,
                                      witness_lines)
from chemcert.collision_search import certificate
from chemcert.outward import above, below
from chemcert.source import Source, run, say


def missed(items, problem, temperatures, directions=None):
    """{F: names of the REFUTED directions for which k > F k_lim is not certain at any of these temperatures}. A
    temperature equal to Tmid is taken with the data below it. PLOG lines are tested at all their printed pressures.
    directions: by name, if not those of the problem."""
    found = {}
    for item in items:
        refuted = [f for f, v in item["verdicts"].items() if v == "REFUTED"]
        if not refuted:
            continue
        name = "+".join(item["channels"])
        ratios = [Ratio(d, problem) for d, exact in (directions or problem.directions)[name].slices().values() if exact]
        values = [value for ratio in ratios for value in map(ratio.at, temperatures) if value is not None]
        for f in refuted:
            if not any(value > log_ball(Fraction(f)) for value in values):
                found.setdefault(f, []).append(name)
    return found


def print_missed(items, problem, sums=None):
    first, last = problem.first, problem.last
    grid = [Fraction(t) for t in range(300, int(last) + 1, 300) if t >= first]
    for label, temperatures in (("the two ends of the range", [first, last]),
                                (f"{', '.join(map(str, grid))} K", grid)):
        found = missed(items, problem, temperatures, sums)
        say("", f"REFUTED {'sums' if sums else 'directions'} that a test at {label} would miss:")
        for f in items[0]["verdicts"]:
            names = found.get(f, [])
            say(f"  F = {f}: {len(names)}" + (f"  ({', '.join(names[:12])}{', ...' if len(names) > 12 else ''})"
                                                 if names else ""))


def print_report(items, problem, top):
    equations = {r.line: r.equation for r in problem.mechanism.reactions}
    say("", *count_lines(items))
    unknown = [(item, f) for item in items for f, v in item["verdicts"].items() if v == "UNKNOWN"]
    for item, f in unknown:
        if item["high"] is None:
            say(f"UNKNOWN at F = {f}: {'+'.join(item['channels'])}: not every printed rate is shown to be positive, so "
                  "k is not bounded between the printed pressures")
            continue
        say(f"UNKNOWN at F = {f}: {'+'.join(item['channels'])}: the largest ratio lies between {item['low']} and "
              f"{item['high']}, on both sides of F, and no sharper bound was found")
    for item in items:
        for entry, t in item.get("not_positive", {}).items():
            say(f"PLOG {entry} atm: the sum of the printed rates is <= 0 at T = {plain(t)} K, so ln k is "
                  "undefined there")
    outside = problem.outside_fit()
    say(f"{len(outside)} directions reach a T/eps outside 0.3 to 100, where the authors fitted Omega; there the "
          "printed formula is still our definition.")
    print_missed(items, problem)
    for title, kinds in (("one rate at every pressure", CLASSES[:-2]), ("PLOG, at any pressure", [PLOG]),
                         (f"printed high-pressure rate constants kinf(T) of falloff lines, {REVERSE}", CLASSES[-1:])):
        found = sorted((item for item in items if item["class"] in kinds), key=lambda item: -Fraction(item["low"]))
        say("", f"Largest k/k_lim, {title} ({min(top, len(found))} of {len(found)}):")
        rows = [("at least", "at most", "T/K", "P/atm", "within digits", "class", "lines", "direction")]
        for item in found[:top]:
            digits = item["within_digits"]
            rows.append((below(item["low"], ".5g"), above(item["high"], ".5g") if item["high"] else "-",
                         plain(item["T"]), item.get("P", "-"), below(digits["low"], ".5g") if digits else "-", item["class"],
                         "+".join(item["channels"]), item["direction"]))
        say(*("  " + line for line in columns(rows)))
        for item in found[:top]:
            for channel in item["channels"]:
                line = int(channel[:-1])
                if len(item["channels"]) > 1:
                    say(f"    {channel}: {equations[line]}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="chemcert collision", description=__doc__.split("\n\n")[1])
    parser.add_argument("reactions", type=Source.read, help="CHEMKIN reaction file")
    parser.add_argument("thermo", type=Source.read, help="CHEMKIN thermo file")
    parser.add_argument("transport", type=Source.read, help="CHEMKIN transport file")
    parser.add_argument("--range", nargs=2, type=Fraction, required=True, metavar=("LOW", "HIGH"), help="in K")
    parser.add_argument("--factor", nargs="+", type=Fraction, required=True, help="F, one or several")
    parser.add_argument("--total", action="store_true",
                        help="test the sum over all reactions of the same two reactants")
    parser.add_argument("--duplicates", choices=("first", "last"),
                        help="which entry counts for a species with several in the thermo file (default: an error)")
    parser.add_argument("--repair-columns", action="store_true",
                        help="accept thermo cards with a missing or shifted card number or phase, and list them")
    parser.add_argument("--skip-unreadable", action="store_true",
                        help="leave out thermo entries that cannot be read, and list them")
    parser.add_argument("--integral", choices=tuple(OMEGA), default=DEFINITION["integral"], help="which Omega to use")
    parser.add_argument("--no-half", action="store_true", help="no factor 1/2 for two identical reactants")
    parser.add_argument("--bath", default=BATH, metavar="SPECIES",
                        help="the pure gas in which falloff lines are tested at a pressure (default: %(default)s)")
    parser.add_argument("--pressures", nargs="+", default=PRESSURES, metavar="P",
                        help="the pressures for that, in atm (default: 1 100)")
    parser.add_argument("--top", type=int, default=10, help="how many of the largest ratios to list")
    parser.add_argument("--out", type=Path, help="write the certificate here as JSON")
    args = parser.parse_args(argv)
    if not 1 <= args.range[0] < args.range[1] or min(args.factor) <= 0:
        parser.error("needs 1 <= LOW < HIGH and F > 0")
    if args.range[1] > HOTTEST or not all(SIZES[0] <= f <= SIZES[1] for f in args.factor):
        parser.error(f"needs HIGH <= {HOTTEST} and 1e-100 <= F <= 1e100")
    try:
        for p in args.pressures:
            sized(p, "a pressure")
    except Rejected:
        parser.error("--pressures needs positive numbers, in atm, from 1e-100 to 1e100")
    try:
        for x in (*args.range, *args.factor):
            str(x)
    except ValueError:
        parser.error("a number of --range or --factor has too many digits")
    if args.bath.split() != [args.bath]:
        parser.error("--bath needs the name of one species")
    paths = args.reactions, args.thermo, args.transport
    reading = {"duplicates": args.duplicates, "repair_columns": args.repair_columns,
               "skip_unreadable": args.skip_unreadable}
    problem = load(*paths, *args.range, {"integral": args.integral, "half_for_identical": not args.no_half}, **reading)
    totals = collision_total_check.Totals(problem) if args.total else None
    say(*(collision_total_check.input_lines(totals) if totals else input_lines(problem)))
    if not (totals.sums if totals else problem.directions or problem.one_sided):
        say("", "UNKNOWN: there is no direction to test.")
        return 1
    factors = sorted(set(args.factor))
    if totals:
        result = collision_total.certificate(totals, factors)
        collision_total.print_report(result["items"], result["bounded"], totals, factors, args.top, print_missed)
    else:
        result = certificate(problem, factors, args.bath, args.pressures)
        if result["items"]:
            print_report(result["items"], problem, args.top)
        say("", *one_sided_lines(result["one_sided"], problem))
        say("", *witness_lines(result["witnesses"], args.bath, args.pressures, problem.only_colliders()))
    print("\nREFUTED says that k exceeds F times the Lennard-Jones collision rate. It does not say that the mechanism is "
          "wrong: k_lim is\na model, and a large reverse rate from kf/Kc can come from kf or from the thermo data. For a "
          "falloff line both verdicts are\nabout its printed high-pressure rate constant kinf(T), "
          f"{REVERSE}, not\nabout the rate that the mechanism uses at any pressure, unless a pressure is given with it or the claim names every "
          "pressure."
          "\n\nAssumptions:")
    for text in result["assumptions"]:
        say(f"  - {text}")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps({**result, **hashes(*paths), "reading": reading}, separators=(",", ":")) + "\n",
                            encoding="utf-8")
        count = sum(len(result.get(name, ())) for name in ("items", "bounded", "one_sided"))
        say("", f"Certificate for {count} {'sums' if totals else 'directions'} written to {args.out}")
    return 0


if __name__ == "__main__":
    run(main)
