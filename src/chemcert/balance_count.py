"""python -m chemcert.balance_count REACTIONS THERMO --temperatures T ... --factors F ... [--out FILE]

How many tested entries have to be left out before some thermodynamic data bring the kf/kr of all others within a
factor F at T: bounds from both sides, with certificates for chemcert.balance_count_check."""
import argparse
import sys
from fractions import Fraction
from pathlib import Path

from chemcert import balance_check
from chemcert.balance import print_input, reading, reading_arguments, table, write
from chemcert.balance_count_check import COUNT_CLAIMS, FEWEST
from chemcert.balance_count_search import certify_counts
from chemcert.source import Source


def print_counts(problem, certificates):
    print(f"\nN(T, F): {FEWEST}.\nCertified bounds [lower, upper] on N; {len(problem.entries)} entries tested.\n")
    modes = list(COUNT_CLAIMS.values())
    found = {}
    for c in certificates:
        found.setdefault((c["T"], c["factor"]), {})[COUNT_CLAIMS[c["claim"]]] = c
    rows = [("T/K", "F", *modes)]
    for (t, factor), pair in found.items():
        rows.append((f"{float(Fraction(t)):g}", f"{float(Fraction(factor)):g}",
                     *(f"[{pair[mode]['lower']}, {pair[mode]['upper']}]" for mode in modes)))
    table(rows)
    print("\nWhatever the thermo data, at least the lower number of entries are off by more than F at that T. This also "
          "holds for\nthe whole file, since leaving reactions untested can only lose cycles. The upper number holds for "
          "the tested entries only.\nThe set may differ from one T to the next, so counts at different T must not be "
          "combined. The list in a certificate is\none set that is sufficient; it does not say which reactions are "
          "wrong.")


def print_list(problem, certificate):
    names = certificate["witness"]["left_out"]
    print(f"\nOne sufficient set at {float(Fraction(certificate['T'])):g} K, F = "
          f"{float(Fraction(certificate['factor'])):g}, {COUNT_CLAIMS[certificate['claim']]} ({len(names)} entries):")
    for name in names:
        print(f"  {name}")


def main():
    parser = argparse.ArgumentParser(prog="chemcert.balance_count", description=__doc__.split("\n\n")[1])
    parser.add_argument("reactions", type=Source.read, help="CHEMKIN reaction file")
    parser.add_argument("thermo", type=Source.read, help="CHEMKIN thermo file")
    parser.add_argument("--temperatures", nargs="+", type=Fraction, required=True, metavar="T", help="in K")
    parser.add_argument("--factors", nargs="+", type=Fraction, required=True, metavar="F")
    reading_arguments(parser)
    parser.add_argument("--rounds", type=int, default=4,
                        help="how often to look for longer cycles, about 10 s each for 2000 entries (default 4)")
    parser.add_argument("--list", action="store_true", help="print the sufficient sets")
    parser.add_argument("--out", type=Path, help="write the certificates here as JSON")
    args = parser.parse_args()
    if min(args.factors) < 1 or min(args.temperatures) < 1 or args.rounds < 0:
        parser.error("needs factors >= 1, temperatures >= 1 K and --rounds >= 0")
    options = reading(args)
    problem = balance_check.load(args.reactions, args.thermo, **options)
    print_input(problem)
    if not problem.entries:
        print("\nThere is no reaction to test.")
        return 1

    def progress(c):
        print(f"  done: T = {c['T']} K, F = {c['factor']}, {COUNT_CLAIMS[c['claim']]}: {c['lower']} to {c['upper']}",
              file=sys.stderr, flush=True)

    certificates = certify_counts(problem, sorted(set(args.temperatures)), sorted(set(args.factors)), args.rounds,
                                  progress)
    print_counts(problem, certificates)
    if args.list:
        for certificate in certificates:
            print_list(problem, certificate)
    if args.out:
        write(certificates, args, options)
    return 0


if __name__ == "__main__":
    sys.exit(main())
