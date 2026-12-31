"""The relative change of the ignition delay when reactions are left out, d = (tau_reduced - tau_full) / tau_full, from two certified
delays, and the verdict for |d| <= 1e-3. See notes/reduction-error.md.

    uv run python experiments/vign1/reduction_error.py REDUCED.txt FULL.txt

Each file is what check_frame.py printed for one certificate. This program does not check a certificate: it believes the two texts.
It only makes sure that they say VERIFIED, that both state mixture, T0, pressure and rise in the same words and name the same input
files, and that reactions are left out in the first and not in the second. All arithmetic is with Fractions, and decimals are rounded
outward.

The rule for what is left out, T0, pressure, mixture and rise are printed, but not compared with the cases of the note. The reader has
to compare them. A text with a character outside ASCII is refused, also if it is only in a file name: in two outputs with different
encodings, two different names of species could look the same.

Exit codes: 0 VERIFIED or REFUTED, 1 UNKNOWN, 2 wrong usage, or the texts do not fit together, cannot be read or give a number that is
too small to print, 3 internal error, also if the answer cannot be written."""
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

from chemcert.source import imports, one_line, run

with imports(__name__):
    from chemcert.outward import above, below

THRESHOLD = Fraction(1, 1000)


class Delay(NamedTuple):
    low: Fraction
    high: Fraction
    problem: str  # T0, pressure, moles and rise, as printed
    files: tuple  # SHA-256 of mechanism and thermo
    certificate: str  # SHA-256
    left_out: str  # the line about the reactions that are left out, or ""


def read(text):
    """The Delay that the output of check_frame.py states, or None if it does not start with VERIFIED. ValueError if it is something else."""
    if not text.isascii():
        raise ValueError("a text has a character outside ASCII")
    if text.startswith("UNKNOWN"):
        return None
    head = re.match(r"VERIFIED: from (.+), T first reaches T0 \+ (\S+) K in\n +\[(\S+), (\S+)\] s", text)
    if not head:
        raise ValueError("this is not an output of check_frame.py")
    files = [re.findall(rf"^ +{name} .*SHA-256 ([0-9a-f]{{64}})$", text, re.M) for name in ("Mechanism", "Thermo", "Certificate")]
    if any(len(found) != 1 for found in files):
        raise ValueError("not exactly one SHA-256 for each of the three files")
    low, high = Fraction(head[3]), Fraction(head[4])
    if not 0 < low <= high:
        raise ValueError("the interval is not positive")
    rules = re.findall(r"^ +NOT THE WHOLE MECHANISM: (.+)$", text, re.M)
    return Delay(low, high, f"{head[1]}, rise {head[2]} K", (files[0][0], files[1][0]), files[2][0], " ".join(rules))


def change(reduced, full):
    """The interval of tau_reduced / tau_full - 1."""
    if reduced.problem != full.problem:
        raise ValueError(f"the two outputs state the problem differently: {reduced.problem} and {full.problem}")
    if reduced.files != full.files:
        raise ValueError("the two delays belong to different mechanism or thermo files")
    if full.left_out or not reduced.left_out:
        raise ValueError("the first delay has to be the one with reactions left out, the second the one of the whole mechanism")
    return reduced.low / full.high - 1, reduced.high / full.low - 1


def size(low, high):
    """The interval of |d| for d in [low, high]."""
    return max(low, -high, Fraction(0)), max(-low, high)


def verdict(low, high, threshold=THRESHOLD):
    smallest, largest = size(low, high)
    return "VERIFIED" if largest <= threshold else "REFUTED" if smallest > threshold else "UNKNOWN"


def report(reduced, full):
    """The verdict and the text to print. reduced, full: a Delay, or None where the check did not say VERIFIED."""
    if reduced is None or full is None:
        return "UNKNOWN", f"UNKNOWN: no certified delay of the {'reduced' if reduced is None else 'full'} mechanism"
    low, high = change(reduced, full)
    smallest, largest = size(low, high)
    result = verdict(low, high)
    margin = {"VERIFIED": THRESHOLD - largest, "REFUTED": smallest - THRESHOLD}.get(result)
    return result, "\n".join(map(one_line, [  # no text from the two files can add a line
        f"{result}: |d| <= {float(THRESHOLD):g} for d = (tau_reduced - tau_full) / tau_full",
        f"  Problem: {full.problem}",
        *(f"  tau_{name} in [{below(x.low, '.14e')}, {above(x.high, '.14e')}] s, certificate {x.certificate}"
          for name, x in (("reduced", reduced), ("full", full))),
        f"  d in [{below(low, '.12e')}, {above(high, '.12e')}], width of the exact interval, before its ends are rounded, at most {above(high - low, '.1e')}",
        f"  |d| in [{below(smallest, '.12e')}, {above(largest, '.12e')}]",
        *([f"  Distance of |d| from the threshold: at least {below(margin, '.3e')}"] if margin is not None else []),
        f"  Reduced mechanism: {reduced.left_out}",
        f"  Mechanism {full.files[0]}",
        f"  Thermo {full.files[1]}",
        "  Assumed: the two texts are what check_frame.py printed for these certificates; its model (adiabatic, constant volume, ideal gas,",
        "  mass action, one NASA range per species) and constants; the files as printed, all rate constants exact and the same in both",
        "  models. The statement compares two models. It says nothing about real methane."]))


def main(names):
    if len(names) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    try:
        result, text = report(*(read(Path(name).read_text(encoding="utf-8")) for name in names))
    except (ValueError, ZeroDivisionError, OSError) as error:
        print(one_line(f"ERROR: {error}"), file=sys.stderr)
        return 2
    print(text)
    return 1 if result == "UNKNOWN" else 0


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
