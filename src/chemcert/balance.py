"""python -m chemcert.balance REACTIONS THERMO --range LOW HIGH --factor F [--out FILE]

How far the kf/kr of a mechanism with explicit reverse rates are from any thermodynamically consistent set, and from
the mechanism's own thermo file. Prints a report and writes certificates for chemcert.balance_check."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from math import log
from pathlib import Path

from chemcert import balance_check as check
from chemcert.balance_check import AT, CLAIMS, COMPATIBLE, EVERY, OWN, PRINTED, SOME
from chemcert.balance_search import NAMES, certify
from chemcert.mechanism import undeclared
from chemcert.outward import above, below, exp
from chemcert.source import Source, run


def number(text):
    return float(Fraction(text))


def bracket(certificate):
    """'[lower, upper]' in ln units, and as factors, rounded outward."""
    lower, upper = certificate["lower"], certificate["upper"]
    if upper is None:
        return f"at least {below(lower, '.6g')} (factor {below(exp(lower), '.6g')}), no upper bound"
    if Fraction(upper) == 0:
        return "0"
    return (f"between {below(lower, '.6g')} and {above(upper, '.6g')} (factor {below(exp(lower), '.6g')} to "
            f"{above(exp(upper), '.6g')})")


def table(rows):
    widths = [max(map(len, column)) for column in zip(*rows)]
    for row in rows:
        print("  " + "  ".join(text.rjust(width) for text, width in zip(row, widths)))


def print_input(problem):
    mechanism, entries, excluded = problem.mechanism, problem.entries, problem.excluded
    for remark in mechanism.remarks + problem.thermo.remarks:
        print(f"Reader: {remark}")
    repeated = {name: differs for name, differs in problem.thermo.repeated.items() if name in mechanism.species}
    if repeated:
        different = [name for name, differs in repeated.items() if differs]
        print(f"{len(repeated)} of the {len(mechanism.species)} species of the mechanism have several thermo entries; "
              f"they differ for {len(different)}: {', '.join(different) or '-'}")
    lines = len(mechanism.reactions)
    print(f"{lines} reaction lines: {lines - len(excluded)} tested, as {len(entries)} entries; "
          f"{len(excluded)} excluded:")
    for reason, count in Counter(reason for _, _, reason in excluded).most_common():
        print(f"  {count:5d}  {reason}")
        if reason == check.LEFT_OUT:
            for line, equation, why in excluded:
                if why == reason:
                    print(f"           {line}: {equation}")
    combined = [e for e in entries if e.members > 1]
    print(f"{len(combined)} entries combine several lines with the same rate law; only their sums are tested.")
    for name in undeclared(mechanism, entries):
        print(f"  not all marked DUPLICATE: {name}")
    fractional = [e.name for e in entries if e.fractional]
    print(f"{len(fractional)} tested entries have non-integer coefficients (lumped or global steps), tested as formal mass action"
          + "".join(f"\n  {name}" for name in fractional))
    print("Other lumped steps cannot be recognised from the file; for them the test may not apply.")
    print(f"Energies are in {mechanism.energy_unit}; R = {float(check.GAS_CONSTANT)} J/(mol K), 1 cal = 4.184 J.")


def print_cycle(problem, certificate, mode):
    cycle = certificate["witness"].get("cycle")
    if not cycle:
        return
    t = Fraction(certificate["witness"]["T"])
    lumped = {e.name for e in problem.entries if e.fractional}
    digits = "; ln(kf/kr) to 6 digits" if mode == PRINTED else ""
    print(f"  Cycle that proves the lower bound, at {float(t):g} K (line: reaction, taken c times{digits}):")
    for name, c in cycle.items():
        ends = [form.at(t) for form in problem.ends[mode][problem.index[name]]]
        value = f"{float(ends[0]):.6g}" if mode == PRINTED else f"{below(ends[0], '.6g')} to {above(ends[1], '.6g')}"
        mark = "   (non-integer coefficients)" if name in lumped else ""
        print(f"    {c:>5} x  {name}   ln(kf/kr) = {value}{mark}")
    print("  Its net reaction is empty, so the ln Kc of any thermo data add up to 0 around it.")


def print_report(problem, certificates, factor, top):
    found = {}
    for c in certificates:
        found.setdefault(CLAIMS[c["claim"]], []).append(c)
    print("\nsize(T): the smallest value, over all possible thermo data, of max |ln(kf/kr) - ln Kc|. Certified at each T "
          "listed.\nown: the same maximum with the file's thermo. least squares: Euclidean distance of the ln(kf/kr) to "
          "the consistent set,\nas printed, in floats (informational).\nresolution: how much of the size as printed rounding "
          "of the rate parameters can explain along the worst cycle found, as\nprinted (informational). An as-printed size "
          "below it can be explained by rounding along that cycle, and the check could\nnot have seen a smaller "
          "inconsistency there. It belongs to that cycle; it is not a bound over all cycles.\n")
    own = {(mode, c["T"]): c for mode in (PRINTED, COMPATIBLE) for c in found.get((OWN, mode), [])}
    rows = [("T/K", "size as printed", "gap", "resolution", "own as printed", "size within digits", "own within digits",
             "least squares")]
    for a, b in zip(found[AT, PRINTED], found[AT, COMPATIBLE]):
        def shown(c):
            return "-" if c is None or c["lower"] is None else below(c["lower"], ".6f")
        gap = "-" if a["upper"] is None else above(Fraction(a["upper"]) - Fraction(a["lower"]), ".0e")
        resolution = a["informational"]["resolution"]
        rows.append((f"{number(a['T']):g}", shown(a), gap, "-" if resolution is None else f"{resolution:.6f}",
                     shown(own.get((PRINTED, a["T"]))),
                     shown(b), shown(own.get((COMPATIBLE, a["T"]))), f"{a['informational']['least_squares_distance']:.6f}"))
    table(rows)
    print(f"least squares over {found[AT, PRINTED][0]['informational']['reactions']} entries.")

    low, high = map(number, certificates[0]["range"])
    print(f"\nWhole range {low:g} to {high:g} K, F = {float(factor):g} (ln F = {log(factor):.6g})")
    for mode in (PRINTED, COMPATIBLE):
        (every,), (some,) = found[EVERY, mode], found[SOME, mode]
        print(f"\n{every['verdict']}: {every['claim']}\n  max of size(T) over the range: {bracket(every)}")
        if every["upper"] is not None and Fraction(every["upper"]) == 0:
            print("  Zero is allowed by the printed digits at every T.")
        print_cycle(problem, every, mode)
        print(f"{some['verdict']}: {some['claim']}\n  min of size(T) over the range: {bracket(some)}")
        if some["verdict"] == "REFUTED":
            print("  So no thermodynamic data can reproduce these kf/kr within F at any T in the range.")
        elif every["verdict"] == "REFUTED":
            print("  So no thermodynamic data can reproduce these kf/kr within F over the whole range.")

    print("\nAt the T listed (verdicts per T):")
    for kind in (AT, OWN):
        for mode in (PRINTED, COMPATIBLE):
            verdicts = Counter(c["verdict"] for c in found.get((kind, mode), []))
            print("  " + "  ".join(f"{v} {verdicts[v]}" for v in ("VERIFIED", "REFUTED", "UNKNOWN"))
                  + f"  {NAMES[kind, mode]}")

    largest, within, undefined = {}, {}, set()
    for mode, best in ((PRINTED, largest), (COMPATIBLE, within)):
        for c in found[OWN, mode]:
            for name, ends in c["witness"]["ln(kf/kr) - ln Kc"].items():
                if ends is None:
                    undefined.add(name)
                    continue
                low, high = map(Fraction, ends)
                value = max(low, 0) or min(high, 0)  # the end nearer to 0
                if mode == COMPATIBLE:
                    value = abs(value)
                if name not in best or abs(value) > abs(best[name][0]):
                    best[name] = value, c["T"]
    for name in sorted(undefined):
        print(f"UNKNOWN at some T: {name}: a sum of its rate constants may not be positive.")
    print(f"\nLargest |ln(kf/kr) - ln Kc| with the file's own thermo, over the T listed (sampled, not a bound between "
          f"them);\n{min(top, len(largest))} of {len(largest)} entries. within digits: the largest distance left after "
          f"rounding of the rate parameters, and its T.\n")
    rows = [("as printed", "T/K", "within digits", "T/K", "reaction")]
    for name, (value, t) in sorted(largest.items(), key=lambda item: -abs(item[1][0]))[:top]:
        left, at = within.get(name, (None, None))
        toward_zero = above if value < 0 else below
        rows.append((toward_zero(value, ".6f"), f"{number(t):g}", *(("-", "-") if at is None else
                     (below(left, ".6f"), f"{number(at):g}" if left else "all")), name))
    table(rows)
    if any(value for value, _ in within.values()):
        name, (value, t) = max(within.items(), key=lambda item: item[1][0])
        print(f"Largest within digits: {below(value, '.6f')} at {number(t):g} K, {name}")
    print("\nA refuted claim says that no thermodynamic data can reproduce these kf/kr. It does not say that the "
          "mechanism is wrong:\nsome authors choose measured rates for both directions on purpose.\n\nAssumptions, by "
          "claim:")
    lists = {c["claim"]: c["assumptions"] for c in certificates}
    shared = [item for item in next(iter(lists.values())) if all(item in items for items in lists.values())]
    for claim, items in {"every claim": shared, **lists}.items():
        print(f"  {claim}:" if claim == "every claim" else f"  {claim}, also:")
        for item in items:
            if claim == "every claim" or item not in shared:
                print(f"    - {item}")


def reading_arguments(parser):
    parser.add_argument("--duplicates", choices=("first", "last"),
                        help="which entry counts for a species with several in the thermo file (default: an error)")
    parser.add_argument("--repair-columns", action="store_true",
                        help="accept thermo cards with a missing or shifted card number or phase, and list them")
    parser.add_argument("--leave-out", nargs="+", type=int, default=[], metavar="LINE",
                        help="reactions not to test, by line number in the reaction file")
    parser.add_argument("--leave-out-placeholders", action="store_true",
                        help="also leave out every reaction with n = 0, E = 0 and A = 1, 0.1, 0.01, ... in one direction")


def is_placeholder(rate):
    """n = 0, E = 0 and A an exact power of ten with 0 < A <= 1: a rule on how a rate is written, not on its size."""
    a = rate.a.value
    return (rate.n.value == rate.e.value == 0 and 0 < a <= 1 and a.numerator == 1
            and str(a.denominator).strip("0") == "1")


def reading(args):
    """How to read the files, as recorded in the certificates: --leave-out-placeholders is recorded as its lines."""
    options = {"duplicates": args.duplicates, "repair_columns": args.repair_columns, "leave_out": set(args.leave_out)}
    if args.leave_out_placeholders:
        problem = check.load(args.reactions, args.thermo, args.duplicates, args.repair_columns)
        tested = {int(line) for entry in problem.entries for line in entry.name.split(":")[0].split("+")}
        found = [r.line for r in problem.mechanism.reactions
                 if r.line in tested and (is_placeholder(r.forward) or is_placeholder(r.reverse))]
        print(f"Placeholder rule: {len(found)} lines left out: {', '.join(map(str, found)) or '-'}")
        options["leave_out"].update(found)
    return {**options, "leave_out": sorted(options["leave_out"])}


def write(certificates, args, options):
    """To args.out, with the hashes of the two input files."""
    hashes = {"reactions_sha256": args.reactions.sha256, "input_sha256": args.thermo.sha256, "reading": options}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps([{**c, **hashes} for c in certificates], indent=1) + "\n", encoding="utf-8")
    print(f"\n{len(certificates)} certificates written to {args.out}")


def main():
    parser = argparse.ArgumentParser(prog="chemcert.balance", description=__doc__.split("\n\n")[1])
    parser.add_argument("reactions", type=Source.read, help="CHEMKIN reaction file")
    parser.add_argument("thermo", type=Source.read, help="CHEMKIN thermo file")
    parser.add_argument("--range", nargs=2, type=Fraction, required=True, metavar=("LOW", "HIGH"), help="in K")
    parser.add_argument("--factor", type=Fraction, required=True, help="the error in kf/kr that matters to you, e.g. 2")
    reading_arguments(parser)
    parser.add_argument("--nodes", type=int, default=24, help="number of temperatures to list (default 24)")
    parser.add_argument("--top", type=int, default=20, help="entries to list for the own-thermo comparison")
    parser.add_argument("--out", type=Path, help="write the certificates here as JSON")
    args = parser.parse_args()
    if args.factor < 1 or args.nodes < 2 or not 1 <= args.range[0] < args.range[1]:
        parser.error("needs --factor >= 1, --nodes >= 2 and 1 <= LOW < HIGH")
    options = reading(args)
    problem = check.load(args.reactions, args.thermo, **options)
    print_input(problem)
    if not problem.entries:
        print("\nUNKNOWN: there is no reaction to test.")
        return 1
    low, high = problem.temperature_range()
    if not low <= args.range[0] < args.range[1] <= high:
        parser.error(f"the thermo data of the tested species cover {float(low):g} to {float(high):g} K")
    certificates = certify(problem, *args.range, args.factor, args.nodes)
    print_report(problem, certificates, args.factor, args.top)
    if args.out:
        write(certificates, args, options)
    return 0


if __name__ == "__main__":
    run(main)
