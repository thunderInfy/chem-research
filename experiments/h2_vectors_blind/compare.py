"""The blind values for four H2 vectors against the enclosures of our checkers, for the same certificates.

    uv run python experiments/h2_vectors_blind/compare.py            # rerun/report against ours.json
    uv run python experiments/h2_vectors_blind/compare.py --ours     # first run our checkers and write ours.json
    uv run python experiments/h2_vectors_blind/compare.py --ours FILE     # another output of report.py

Exit code 1 if something does not fit, with one line for each mismatch. All comparisons are exact, in fractions."""
import hashlib
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
CERTIFICATES = HERE.parents[1] / "src/chemcert/twoel/certificates"
DISTANCES = "1.375", "1.4", "1.425", "1.5"
NAMES = {"N": "<u,u>", "E": "E", "tau": "tau", "g": "even", "o": "odd"}    # in report.py: in ours.json


def our_values(R):
    """What our checkers print for this certificate, rounded outwards: 20 digits for H2, 18 for H2+, 9 for the bound."""
    from chemcert.twoel import h2_check, h2plus_check as ion
    data = (CERTIFICATES / f"h2-depth-R{R}.json").read_bytes()
    certificate, lines = h2_check.read(data), []
    lower, _ = h2_check.interval(certificate, lines)
    row = {"sha256": hashlib.sha256(data).hexdigest(), "L": ion.down(lower, 9)}
    for line in lines[1:]:
        low, name, high = line.strip().split(" <= ")
        row[name] = [low, high]
    for name, (low, high) in zip(("even", "odd"), ion.intervals(certificate[3])):
        row[name] = [ion.down(low, 18), ion.up(high, 18)]
    return row


def blind_values(text):
    """{R: {name: (lower, upper)}} from the lines `R name [middle +/- radius]` of report.py."""
    found = {R: {} for R in DISTANCES}
    for R, name, middle, radius in re.findall(r"^(\S+) (\w+) \[(\S+) \+/- (\S+)\]$", text, re.M):
        found[R][name] = F(middle) - F(radius), F(middle) + F(radius)
    return found


def table_values(text):
    """The first table of its text: {R: {name: number as printed}}."""
    rows = re.findall(r"^\| (1\.\d+) \| (\S+) \| (\S+) \| (\S+) \| (\S+) \| (\S+) \| (\S+) \| ≥18", text, re.M)
    return {R: dict(zip(("N", "E", "tau", "g", "o", "L"), numbers)) for R, *numbers in rows}


def mismatches(blind, ours, table):
    """One line of text for each thing that does not fit."""
    bad = []
    for R in DISTANCES:
        for name, own in NAMES.items():
            (low, high), (below, above) = blind[R][name], map(F, ours[R][own])
            if not below <= low <= high <= above:
                bad.append(f"R = {R}: {name} is not inside our enclosure of {own}")
        # Its g is sharper than our lower bound. Here rho = g - 1/2 + 1/R, and E - L = tau/((v - alpha)/v + tau/alpha) with
        # v = -g - 1/2, v - alpha = rho - E, alpha = E - 2g - 1/R falls when g grows. So its L may not be below ours.
        # Ours is rounded down to 9 decimals; the two fit if its L gives the same 9 decimals.
        low, high = blind[R]["L"]
        if not F(ours[R]["L"]) <= low <= high < F(ours[R]["L"]) + F(1, 10**9):
            bad.append(f"R = {R}: L does not give our bound {ours[R]['L']}")
        for name, number in table[R].items():    # its text says what its program prints
            half = F(1, 2 * 10**len(number.split(".")[1]))
            low, high = blind[R][name]
            if not F(number) - half <= low <= high <= F(number) + half:
                bad.append(f"R = {R}: {name} in the table of reading.md is not the rounded value")
    return bad


def main(arguments):
    if "--ours" in arguments:
        with ProcessPoolExecutor(2) as pool:
            rows = dict(zip(DISTANCES, pool.map(our_values, DISTANCES)))
        (HERE / "ours.json").write_text(json.dumps(rows, indent=1) + "\n")
    files = [a for a in arguments if a != "--ours"] or [HERE / "rerun/report"]
    ours = json.loads((HERE / "ours.json").read_text())
    for R in DISTANCES:
        if hashlib.sha256((CERTIFICATES / f"h2-depth-R{R}.json").read_bytes()).hexdigest() != ours[R]["sha256"]:
            print(f"ours.json was made from another certificate at R = {R}: run with --ours")
            return 1
    blind = blind_values(Path(files[0]).read_text())
    bad = mismatches(blind, ours, table_values((HERE / "reading.md").read_text()))
    for R in DISTANCES:
        widths = [f"{name} {float(F(ours[R][own][1]) - F(ours[R][own][0])):.0e}" for name, own in NAMES.items()]
        print(f"R = {R}: width of our enclosures", *widths, f"| its L - ours {float(blind[R]['L'][0] - F(ours[R]['L'])):.1e}")
    print("\n".join(bad) or "all 20 values lie inside our enclosures, and the four L give our bounds")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
