"""python -m chemcert THERMO [--reactions FILE] [--out FILE]: print the table and write certificates.
python -m chemcert collision ...: rate constants against the collision limit, see chemcert.collision."""
import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

from chemcert import check, search
from chemcert.mechanism import mechanism_of
from chemcert.outward import below
from chemcert.reader import reactions_of, thermo_of
from chemcert.source import Source, run


def middle(entry):
    return float(sum(map(Fraction, entry["enclosure"])) / 2)


def cell(certificate):
    """Verdict of a cp claim, with the depth below the bound if refuted. At equality there is no depth."""
    if certificate is None:
        return "-"
    if certificate["verdict"] != "REFUTED":
        return certificate["verdict"]
    witness = certificate["witness"]
    flips = certificate.get("wide_zeros", {}).get("verdict") == "NOT REFUTED"
    if witness.get("equal_to_bound"):
        depth = ", cp/R is 0" if certificate["claim"] == check.CP_POSITIVE else ", 5/2 is not attained"
    else:
        depth = f" by {below(witness['below_bound_by'], '.2e')}"
    return (f"REFUTED{depth} at {float(Fraction(witness['T'])):.6g} K"
            + (" (flips with wide zeros)" if flips else ""))


def print_report(thermo, reactions, certificates, threshold):
    table = {(c["species"], c["claim"]): c for c in certificates}
    print("compatible with ...: VERIFIED = some coefficients that round to the printed digits have the property; "
          "REFUTED = none do.")
    print("box: how many times wider the rounding intervals must be to allow continuity (informational).")
    print("jump: g/RT just above Tmid minus just below, with the printed coefficients (middle of the proven interval).\n")
    rows = [("species", "Tmid", check.CONTINUITY, "box", "jump g/RT", check.CP_POSITIVE, check.CP_PRINTED,
             check.CP_COMPATIBLE)]
    for name, species in thermo.species.items():
        joint = table[name, check.CONTINUITY]
        growth = joint["informational"]["box_growth_needed"]
        flips = joint.get("wide_zeros", {}).get("verdict") == "NOT REFUTED"
        rows.append((name, f"{float(species.tmid.value):g}",
                     joint["verdict"] + (" (flips with wide zeros)" if flips else ""),
                     "inf" if growth is None else f"{growth:.3g}",
                     f"{middle(table[name, check.G_JUMP]['witness']):.2e}", cell(table[name, check.CP_POSITIVE]),
                     cell(table.get((name, check.CP_PRINTED))), cell(table.get((name, check.CP_COMPATIBLE)))))
    widths = [max(map(len, column)) for column in zip(*rows)]
    for row in rows:
        print("  ".join(text.ljust(width) for text, width in zip(row, widths)).rstrip())
    print("\nflips with wide zeros: the search found no refutation when zeros printed with an exponent are treated as "
          "rounded.\nThe checker does not verify that none exists.\n")
    for claim in dict.fromkeys(c["claim"] for c in certificates):
        verdicts = [c["verdict"] for c in certificates if c["claim"] == claim]
        print(f"{claim:<28}" + "  ".join(f"{v} {verdicts.count(v)}" for v in ("VERIFIED", "REFUTED", "UNKNOWN")))
    for c in certificates:
        if c["verdict"] == "UNKNOWN":
            print(f"UNKNOWN {c['species']}, {c['claim']}: {c['reason']}")

    print(check.gas_line(thermo))
    sized = [(c["species"], c["witness"]) for c in certificates if c["claim"] == check.G_JUMP]
    if reactions is not None:
        used = sum(r.reversible and not r.explicit_reverse for r in reactions)
        jumps = table[None, check.LN_KC]["witness"]["jumps"]
        print()
        for line in check.ln_kc_scope(reactions, thermo).lines():
            print(line)
        print(f"ln Kc: {used} of {len(reactions)} reactions are reversible without REV; {len(jumps)} jumps. "
              "Largest (middle of the interval):")
        for entry in sorted(jumps, key=lambda e: -abs(middle(e)))[:10]:
            print(f"  {middle(entry):>10.2e} at {float(Fraction(entry['Tmid'])):.6g} K  line {entry['line']}: "
                  f"{entry['equation']}")
        sized += [(f"{e['equation']} (line {e['line']}, {e['Tmid']} K)", e) for e in jumps]
    if threshold is not None:
        large = [f"{label} {middle(e):.2e}" for label, e in sized if e["exceeds_threshold"] != "NO"]
        print(f"\nLarger than your threshold {float(threshold):g}, or undecided (middle of the interval): "
              f"{len(large)} of {len(sized)}")
        for item in large:
            print("  " + item)
    print("\nAssumptions, by claim:")
    for claim in dict.fromkeys(c["claim"] for c in certificates):
        print(f"  {claim}:")
        for item in next(c for c in certificates if c["claim"] == claim)["assumptions"]:
            print(f"    - {item}")


def main():
    if sys.argv[1:2] == ["collision"]:
        from chemcert import collision
        return collision.main(sys.argv[2:])
    parser = argparse.ArgumentParser(prog="chemcert", description="Certify NASA-7 thermo data.")
    parser.add_argument("thermo", type=Source.read, help="CHEMKIN thermo file, or Cantera .yaml (precision unreliable)")
    parser.add_argument("--reactions", type=Source.read, help="CHEMKIN reaction file, to report jumps in ln Kc")
    parser.add_argument("--out", type=Path, help="write the certificates here as JSON")
    parser.add_argument("--rounding", choices=("nearest", "truncate"), default="nearest")
    parser.add_argument("--threshold", type=Fraction, help="size of jump in g/RT and ln Kc that matters to you")
    args = parser.parse_args()
    if args.threshold is not None and args.threshold < 0:
        parser.error("--threshold must not be negative")
    thermo = thermo_of(args.thermo)
    reactions = reactions_of(mechanism_of(args.reactions)) if args.reactions else None
    with (args.reactions or args.thermo).named():  # a reaction may use a species without thermo data
        certificates = search.certify(thermo, reactions, args.rounding, args.threshold)
    for certificate in certificates:
        certificate["input_sha256"] = args.thermo.sha256
        if certificate["claim"] == check.LN_KC:
            certificate["reactions_sha256"] = args.reactions.sha256
    print_report(thermo, reactions, certificates, args.threshold)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(certificates, indent=1) + "\n", encoding="utf-8")
        print(f"\n{len(certificates)} certificates written to {args.out}")


if __name__ == "__main__":
    run(main)
