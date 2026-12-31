"""CPU time, memory and width of the argon check, from the times of timing.py and the R of results.json: an estimate, nothing is proved.

    uv run python experiments/argon_float/estimate.py

Measured: the time per Gauss point (frame, forms, density, projectors), per Chebyshev point (small forms, projectors in M), and the exact
inner products of 1000 vectors on 8192 waves. Scaled from the helium record by ../gaproute_general/costs.py: the products with v ("columns"),
the inner products of the columns ("gram") and the gap. Counted, not timed: the numbers of points and of vectors. Left out: the Taylor
coefficients of the projectors, the bound of the 4 x 4 matrices between the Chebyshev points, and Lemma 7 with verified arithmetic.
"""
import json
import sys
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gaproute_general"))
import costs  # noqa: E402
import scf  # noqa: E402

RUN, Q, REACH, MBAR, WEDGES, BANDS = "ar-21-21-8", 21, 28, 1.3, 3, 4                                          # mbar from the note
# Taylor degree of the projectors and their error e. d = 8: a sampled value of the general note, no bound. d = 9: the proved
# 4 n e <= 3.8e-10 Ry of notes/gap-route-projectors.md (waves |G| <= 28), which the checker will use.
TAYLOR = {"": (8, 2.1e-10), ", d = 9": (9, 3.8e-10 / (4 * BANDS))}
CASES = {"fine": (21, "K = 21, steps 4, r = 130, 12-8-6, 10 points"), "coarse": (19, "K = 19, steps 4, r = 80, 8-6-4, 10 points")}


def per_point(r, timing):
    rows = [x for x in timing.values() if x.get("r") == r and "frame" in x["ms per point, each repeat"]]
    return {k: x[0] for k, x in max(rows, key=lambda x: x["points"])["ms per point, each repeat"].items()}


def estimate(row, small, big, reach, timing, gap, D, E):
    r, degrees = row["r"], row["degrees"]
    ms = per_point(r, timing)
    gauss = costs.points(degrees, WEDGES, D)
    chebyshev = WEDGES * prod(2 * m + 2 * D + 1 for m in degrees)
    vectors = 6 * r + 5 * comb(D + 3, 3)                                       # six families of r (u, H_0 u, G_a u, one spare) and 5 columns of P
    scaled, memory = costs.cost(small, big, r, BANDS, WEDGES, degrees, D)
    parts = {"Gauss points": gauss * sum(ms[k] for k in ("frame", "forms", "density", "projectors")) / 1000,
             "Chebyshev points": chebyshev * (ms["small forms"] + ms["projectors in M"]) / 1000,
             "products with projectors": WEDGES * reach / 8192 * timing["gram of 1000 vectors"]["CPU s for 8192 waves"] * (vectors / 1000)**2,
             "columns, gram, gap": scaled["columns"] + scaled["gram"] + scaled["gap"]}
    return {"waves": small, "Gauss points": gauss, "Chebyshev points": chebyshev, "CPU s": {k: round(x) for k, x in parts.items()},
            "CPU h": round(sum(parts.values()) / 3600, 2), "CPU h, costs.py": round(sum(scaled.values()) / 3600, 2), "GB": round(memory, 2),
            "R": row["R"], "q": row["q"], "width, uRy": costs.width(row["R"], gap, BANDS, row["q"], MBAR, E) * 1e6}


def main():
    results, timing = (json.loads((HERE / f"{x}.json").read_text()) for x in ("results", "timing"))
    gap = results["scf"][RUN]["indirect gap"]
    c = scf.crystal("ar", Q)
    waves = lambda reach: len(c.ball(reach**2)[0])  # noqa: E731
    out = {name + more: estimate(results["R"][f"{RUN}, {key}"], waves(K), waves(K + Q), waves(REACH), timing, gap, d, e)
           for more, (d, e) in TAYLOR.items() for name, (K, key) in CASES.items()}
    print(json.dumps(out, indent=1))
    results["estimate"] = out
    (HERE / "results.json").write_text(json.dumps(results, indent=1) + "\n")


if __name__ == "__main__":
    main()
