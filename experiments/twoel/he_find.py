"""Searches the two trial vectors of a certificate for he_check.py. Not trusted: floats, no error control.

    uv run python experiments/twoel/he_find.py 2 7 src/chemcert/twoel/certificates/he-2.json

The arguments are Z, the largest total power (7 gives 70 functions) and the file to write. The matrices come from he.py.
The vector "upper" has the lowest energy. The vector "temple" has the best Temple bound, which is the Lehmann-Maehly bound
of the space. Each has its own exponent, found by golden section.
"""
from functools import partial
import json
import sys

import he
from flint import arb, ctx

ctx.prec = 400
DECIMALS = 24                     # of the coefficients, before they are scaled to integers


def shifts(z):
    """Rough ground state energy, for the inverse iteration, and rho."""
    return arb(-z * z) + arb(5 * z) / 8 - arb("0.16"), arb(-5 * z * z) / 8


def lowest(m, a, z):
    S, H, _ = m.at(a)
    return he.nearest(H, S, shifts(z)[0], 30)


def best_temple(m, a, z):
    """Minus the Temple bound, and the vector: |(H-rho)x|^2 = kappa <x|(H-rho)x> with the negative kappa."""
    S, H, HH = m.at(a)
    guess, rho = shifts(z)
    kappa, x = he.nearest(HH - 2 * rho * H + rho ** 2 * S, H - rho * S, guess - rho, 30)
    return -(rho + kappa), x


def golden(value, lo, hi, steps=16):
    g = 0.6180339887498949
    for _ in range(steps):
        x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if value(x1) < value(x2):
            hi = x2
        else:
            lo = x1
    return round((lo + hi) / 2, 3)


def trial(m, a, x):
    """he.py uses normalised functions of a*r; back to plain powers of s, t, u."""
    terms = []
    for (i, j, k), c in zip(m.basis, x.entries()):
        norm = he.pair({(i, j, k): 1}, he.times_volume({(i, j, k): 1}), False).sqrt()
        n = (c / norm * arb(a) ** (i + j + k) * arb(10) ** DECIMALS).mid()
        terms.append([i, j, k, str((n + arb("0.5")).floor().unique_fmpz())])
    return {"exponent": f"{round(a * 1000)}/1000", "terms": terms}


def find(z, omega):
    he.potential = partial(he.potential, z=z)
    m = he.Matrices(omega)
    out = {"format": "two-electron-atom-1", "Z": z}
    for name, search in (("upper", lowest), ("temple", best_temple)):
        a = golden(lambda x: search(m, x, z)[0], 0.7 * z, 1.5 * z)
        value, x = search(m, a, z)
        print(f"{name}: exponent {a}, float value {float(value if name == 'upper' else -value):.9f}")
        out[name] = trial(m, a, x)
    return out


def write(certificate, path):
    def lines(part):
        rows = ",\n    ".join(json.dumps(term) for term in part["terms"])
        return f'{{"exponent": "{part["exponent"]}", "terms": [\n    {rows}]}}'
    with open(path, "w") as file:
        file.write(f'{{"format": "{certificate["format"]}", "Z": {certificate["Z"]},\n"upper": {lines(certificate["upper"])},\n'
                   f'"temple": {lines(certificate["temple"])}}}\n')


if __name__ == "__main__":
    write(find(int(sys.argv[1]), int(sys.argv[2])), sys.argv[3])
