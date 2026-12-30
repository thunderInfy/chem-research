"""Writes the certificate for h2_check.py from a trial vector of h2_vectors.py and an H2+ certificate. Not trusted, computes nothing.

    uv run python experiments/twoel/h2_find.py experiments/twoel/vectors/h2-omega5.json \\
        src/chemcert/twoel/certificates/h2plus-R1.4.json src/chemcert/twoel/certificates/h2-R1.4.json
"""
import json
import sys
from decimal import Decimal

DENOMINATOR = 10**12                          # h2_vectors.py rounds to 12 decimals


def write(vector, ion, out):
    with open(vector) as file:
        vector = json.load(file)
    with open(ion) as file:
        ion = json.load(file)
    lines = []
    for powers, c in zip(vector["terms"], vector["coefficients"], strict=True):
        c = Decimal(c) * DENOMINATOR
        if c != int(c):
            raise ValueError("a coefficient has more than 12 decimals")
        lines.append("  " + json.dumps([*powers, int(c)]))
    with open(out, "w") as file:
        file.write(f'{{"format": "h2-1",\n "R": {json.dumps(ion["R"])},\n "exponent": {json.dumps(vector["a"])},\n'
                   f' "denominator": {DENOMINATOR},\n "terms": [\n' + ",\n".join(lines) + f'\n ],\n "h2plus": {json.dumps(ion)}\n}}\n')


if __name__ == "__main__":
    write(*sys.argv[1:])
