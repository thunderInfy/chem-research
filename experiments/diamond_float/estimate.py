"""CPU time, memory and width of a diamond check by the gap route: an estimate from timing.json and the R of results.json. Nothing is proved.

    uv run python experiments/diamond_float/estimate.py

The rule is that of ../argon_float/estimate.py with two projector columns for five. Timed: the work per Gauss point and per Chebyshev point
and the exact inner products of 1000 vectors on 8192 waves. Scaled from the helium record by ../gaproute_general/costs.py: the products with
v, the inner products of the columns and the gap. Counted: the points and the vectors. The same rule is applied to the two argon runs that
were made, and its error there is printed next to the diamond rows. Left out: Lemma 7 with verified arithmetic; mesh.py times it in floats.
"""
import json
import sys
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARGON = HERE.parent / "argon_float"
sys.path.insert(0, str(HERE.parent / "gaproute_general"))
import costs  # noqa: E402
from diamond import copies, crystal, scf  # noqa: E402

RUN, Q, WEDGES, BANDS, REACH = "c-24-24-g5", 24, 3, 4, 28
MBAR = 1.67                        # nu just above the top, less the lowest level 0.4552: the smallest value possible
# 4 n e in Ry by Taylor degree, projectors cut at |G| <= 28: from the separate work on the projectors of diamond.
FOUR_N_E = {8: 2.9e-8, 9: 1.5e-9, 10: 7.1e-11, 11: 3.4e-12}
MEASURED = {"coarse, d = 9": 0.74, "fine, d = 9": 1.78}                      # CPU h of the argon runs of ../gaproute_bands
SHAPES = {"coarse, d = 9": (19, 80, (8, 6, 4)), "fine, d = 9": (21, 130, (12, 8, 6))}
CASES = {"about 1 uRy": (23, 110, (12, 8, 6), 8, "K = 23, steps 4, r = 110, 12-8-6, 10 points", 0.5),
         "about 0.1 uRy": (24, 140, (16, 10, 8), 9, "K = 24, steps 4, r = 140, 16-10-8, 10 points", 0.5)}
# name: (K, r, degrees, d, key of R, share of the gap in delta)


def read(path):
    return json.loads(path.read_text())


def per_point(r, d, timing):
    """Least times in ms of the longest measurement at r and d."""
    rows = [x for x in timing.values() if x.get("r") == r and x.get("d") == d and "frame" in x["ms per point, each repeat"]]
    return {k: x[0] for k, x in max(rows, key=lambda x: x["points"])["ms per point, each repeat"].items()}


def hours(small, big, reach, r, degrees, d, columns, timing):
    ms, gauss = per_point(r, d, timing), costs.points(degrees, WEDGES, d)
    chebyshev = WEDGES * prod(2 * m + 2 * d + 1 for m in degrees)
    vectors = 6 * r + columns * comb(d + 3, 3)                               # six families of r (u, H_0 u, G_a u, one spare) and the columns of P
    scaled, memory = costs.cost(small, big, r, BANDS, WEDGES, degrees, d)
    parts = {"Gauss points": gauss * sum(ms[k] for k in ("frame", "forms", "density", "projectors")) / 1000,
             "Chebyshev points": chebyshev * (ms["small forms"] + ms["projectors in M"]) / 1000,
             "products with projectors": WEDGES * reach / 8192 * timing["gram of 1000 vectors"]["CPU s for 8192 waves"] * (vectors / 1000)**2,
             "columns, gram, gap": scaled["columns"] + scaled["gram"] + scaled["gap"]}
    return {"waves": small, "Gauss points": gauss, "Chebyshev points": chebyshev, "CPU s": {k: round(x) for k, x in parts.items()},
            "CPU h": sum(parts.values()) / 3600, "CPU h, costs.py": sum(scaled.values()) / 3600, "GB, arrays": memory}


def counts(c, K, cut):
    return [len(c.ball(x * x)[0]) for x in (K, K + cut, REACH)]


def argon():
    """The rule on the argon runs, next to what they took."""
    timing, old, out = read(ARGON / "timing.json"), read(ARGON / "results.json")["estimate"], {}
    c = copies("scf")[0].crystal("ar", 21)
    for name, (K, r, degrees) in SHAPES.items():
        row = hours(*counts(c, K, 21), r, degrees, 9, 5, timing)
        out[name] = row | {"CPU h in ../argon_float": old[name]["CPU h"], "CPU h measured": MEASURED[name],
                           "rule / measured": row["CPU h"] / MEASURED[name]}
    return out


def diamond(results, timing):
    gap, c, out = results["edges"][RUN]["indirect gap"], crystal("c", Q), {}
    for name, (K, r, degrees, d, key, share) in CASES.items():
        R, q = (results["R"][f"{RUN}, {key}"][x] for x in ("R", "q"))
        parts = {"2 R / delta": 2 * R / (share * gap), "4 mbar q": 4 * MBAR * q, "4 n e": FOUR_N_E[d]}
        out[name] = {"K": K, "r": r, "degrees": degrees, "d": d, "share": share, "R": R, "q": q,
                     "width, uRy per cell": sum(parts.values()) * 1e6, "parts of the width, uRy": {k: x * 1e6 for k, x in parts.items()},
                     "width with delta = 0.7 gap": (sum(parts.values()) + 2 * R / gap * (1 / 0.7 - 1 / share)) * 1e6}
        out[name] |= hours(*counts(c, K, Q), r, degrees, d, 2, timing)
    return out


def main():
    results = read(HERE / "results.json")
    out = {"argon": argon(), "diamond": diamond(results, read(HERE / "timing.json"))}
    print(json.dumps(out, indent=1))
    for name, row in out.items():
        scf.save("estimate", name, row)


if __name__ == "__main__":
    main()
