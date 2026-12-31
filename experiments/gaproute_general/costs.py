"""CPU time, memory and width of a gap-route check, scaled from the helium records: an estimate, nothing more.

    uv run python experiments/gaproute_general/costs.py

The check of the fcc certificate was run once more on a busy machine (2026-12-31) and its wall time split by stage; these shares, rounded, are
applied to the 286 CPU s it took then. hcp is predicted from fcc as a test of the scaling; it took 593 s and 2.56 GB. Both checks were run
again since, with small repairs: ../gaproute/results/ now has 295 s and 604 s. The estimates are not rescaled for this 3 %.
costs.json holds the other rows: waves, columns r, degrees and R from `cut` and `frame` of floats.py, e from `projector`.
"""
import json
from math import prod
from pathlib import Path

CPU = dict(gap=8, columns=64, gram=13, wedges=130, density=71)                   # s, fcc helium; together 286
FCC = dict(small=86547, big=781095, r=46, n=1, wedges=3, degrees=(10, 8, 6))     # K 37, Q 40
HCP = dict(small=159571, big=1501900, r=92, n=2, wedges=1, degrees=(8, 6, 5))    # K 36, Q 40; big from the volume of the ball
NONLOCAL = 2.5       # per quadrature point, for P~* U and P~* P~ on top of the r x r forms: an operation count for 1 to 5 projectors


def points(degrees, wedges, d=0):
    """Gauss points: 3m + 4 per axis, or m + 2d + 2 where the Taylor degree d of the projectors asks for more."""
    return wedges * prod(max(3 * m + 4, m + 2 * d + 2) for m in degrees)


def cost(small, big, r, n, wedges, degrees, d=0):
    """CPU s by stage, and GB for the array of v * column on |G| <= K + Q, three times (that is 0.86 GB for fcc)."""
    a, b = r / FCC["r"], big / FCC["big"]
    scale = dict(gap=1, columns=a * b, gram=a * a * small / FCC["small"], density=a * b,
                 wedges=a * a * n * points(degrees, wedges, d) / points(FCC["degrees"], 3) * (NONLOCAL if d else 1))
    return {k: CPU[k] * x for k, x in scale.items()}, 3 * 8 * r * big / 1e9


def width(R, gap, n, q, mbar, e=0.0):
    """2 R / delta with delta = gap / 2, then 2 mbar q (Theorems A and B) and 2 n e (Proposition 3), each once for each end."""
    return 4 * R / gap + 4 * mbar * q + 4 * n * e


def main():
    rows = {"he-fcc": FCC, "he-hcp": HCP, **json.loads(Path(__file__).with_name("costs.json").read_text())}
    for name, row in rows.items():
        s, memory = cost(**{k: row[k] for k in FCC}, d=row.get("d", 0))
        total = sum(s.values())
        out = f"{name:22s} {total:7.0f} s = {total / 3600:5.2f} CPU h, {memory:4.2f} GB; " + ", ".join(f"{k} {v:.0f}" for k, v in s.items())
        if "R" in row:
            out += f"; width {width(*(row[k] for k in ("R", "gap", "n", "q", "mbar")), row.get("e", 0)) * 1e6 / row['atoms']:.2g} uRy per atom"
        print(out)


if __name__ == "__main__":
    main()
