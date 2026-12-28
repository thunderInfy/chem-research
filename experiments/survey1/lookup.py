"""python experiments/survey1/lookup.py KEY [N] [RANGE]    the N largest findings of results/KEY.json, with the lines of the file
python experiments/survey1/lookup.py --species NAME...  the thermo cards of these names in every mechanism

For a finding: what the reaction file prints, and, where thermo data give the reverse, dH of the reaction at the listed
temperature from the thermo cards, next to the printed activation energy (floating point; an aid to reading, not a
result). A forward activation energy well below dH gives a reverse rate that grows when the temperature falls."""
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import MECHANISMS, options, paths  # noqa: E402
from survey import RESULTS, read  # noqa: E402

from chemcert.reader import read_thermo  # noqa: E402

R = 8.31446261815324e-3  # kJ/(mol K)


def state(species, t):
    """H in kJ/mol and S in J/(mol K) of the card at t; the branch below Tmid at Tmid."""
    a = [float(n.value) for n in (species.low if t <= species.tmid.value else species.high)]
    h = sum(a[i] * t ** (i + 1) / (i + 1) for i in range(5)) + a[5]
    s = a[0] * math.log(t) + sum(a[i] * t**i / i for i in range(1, 5)) + a[6]
    return h * R, s * R * 1000


def findings(key, number, name):
    mechanism, thermo, _ = read(key)
    lines = paths(key)[0].read_text(encoding="latin-1").split("\n")
    by_line = {r.line: r for r in mechanism.reactions}
    rows = json.loads((RESULTS / f"{key}.json").read_text(encoding="utf-8"))["collision"][name]["exceeding"]
    print(f"{key}: energies in {mechanism.energy_unit}; {len(rows)} directions with at least one factor not VERIFIED")
    for item in rows[:number]:
        t = float(Fraction(item["T"]))
        print(f"{item['direction']}  {'+'.join(item['channels'])}  {item['class']}: {float(Fraction(item['low'])):.4g}"
              f" times k_lim at {t:.5g} K; refuted for F = {[f for f, v in item['verdicts'].items() if v == 'REFUTED']}")
        for channel in item["channels"]:
            at = int(re.match(r"\d+", channel).group())
            reaction = by_line[at]
            print(f"    {at}: {lines[at - 1].strip()[:110]}")
            for text in lines[at:at + 6]:
                if not re.match(r"\s*(LOW|REV|TROE|PLOG|DUP)", text, re.I):
                    break
                print(f"        {text.strip()[:90]}")
            if all(s in thermo.species for s in reaction.nu):
                states = [(int(n) if n == int(n) else float(n), state(thermo.species[s], t)) for s, n in reaction.nu.items()]
                print(f"        dH({t:.0f} K) of the line as written, from the cards: "
                      f"{sum(n * h for n, (h, _) in states):.1f} kJ/mol = {sum(n * h for n, (h, _) in states) / 4.184:.1f} "
                      f"kcal/mol; dS {sum(n * s for n, (_, s) in states):.0f} J/(mol K)")


def cards(names):
    for key in MECHANISMS:
        thermo = read_thermo(paths(key)[1], **options(key))
        folded = {n.upper(): s for n, s in thermo.species.items()}
        for name in names:
            if (s := folded.get(name.upper())) is None:
                continue
            h, entropy = state(s, 298.15)
            print(f"{name:10} {key:11} line {s.line:6}  dHf(298 K) {h:8.1f} kJ/mol  S {entropy:6.1f} J/(mol K)  "
                  f"{ {e: int(n) for e, n in s.composition.items() if n} }  {s.tlow.text}-{s.thigh.text} K")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    if sys.argv[1] == "--species":
        cards(sys.argv[2:])
    else:
        findings(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 5, sys.argv[3] if len(sys.argv) > 3 else "500-2000")
