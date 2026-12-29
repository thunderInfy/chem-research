"""Writes a certificate for check.py. Nothing here is trusted: check.py tests every field.

    uv run python experiments/rhfnband/make.py OUT.json                       # hcp helium, 21 x 21 x 13, the values of rhfstrip/results-reduced.toml
"""
import argparse
import json
import types
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import numpy as np


def loader():
    path = Path(__file__).resolve().with_name("load.py")
    module = types.ModuleType("load")
    module.__file__ = str(path)
    exec(compile(path.read_bytes(), str(path), "exec"), module.__dict__)
    return module.Loader()


# --- directions ---------------------------------------------------------------------------------------------------------------------------

HCP_V8 = [(6, 0, 5), (0, 6, 5), (-6, -6, 5), (-10, 0, 1), (0, -10, 1), (10, 10, 1)]         # (Z16): 8 v_1 ... 8 v_6, then their negatives
HCP_TEN = [(1, 2, 3), (1, 6, 2), (1, 3, 5), (2, 4, 3), (1, 5, -4), (1, -4, 6), (2, -5, 4), (2, 6, -5), (3, 4, -6), (3, -6, 5)]


def twenty():
    """The 12 vertices and 20 triples of (Z16), for hcp."""
    at = [tuple(Fr(s * x, 8) for x in v) for s in (1, -1) for v in HCP_V8]
    place = lambda i: i - 1 if i > 0 else 5 - i
    return at, [tuple(map(place, t)) for a in HCP_TEN for t in (a, (-a[0], -a[2], -a[1]))]


def eight():
    """An octahedron: a start for any lattice."""
    at = [tuple(Fr(s * (i == k)) for k in range(3)) for i in range(3) for s in (1, -1)]
    return at, [(a, b, c) if sa * sb * sc > 0 else (a, c, b) for sa, sb, sc in product((1, -1), repeat=3)
                for a, b, c in [(int(sa < 0), 2 + int(sb < 0), 4 + int(sc < 0))]]


def finer(at, triples, inverse, length, den):
    """Every triangle cut into four; the vertices pushed to one length and rounded to multiples of 1/den."""
    metric = np.array([[float(x) for x in row] for row in inverse])
    unit = lambda v: v / np.sqrt(v @ metric @ v)
    at, middle, out = [unit(np.array(v, float)) for v in at], {}, []

    def half(a, b):
        if (min(a, b), max(a, b)) not in middle:
            middle[min(a, b), max(a, b)] = len(at)
            at.append(unit(at[a] + at[b]))
        return middle[min(a, b), max(a, b)]

    for a, b, c in triples:
        x, y, z = half(a, b), half(b, c), half(c, a)
        out += [(a, x, z), (b, y, x), (c, z, y), (x, y, z)]
    return [tuple(Fr(round(length * x * den), den) for x in v) for v in at], out


def directions(crystal, times):
    """hcp, two refinements: the 162 directions of the estimate. Else an octahedron refined, long enough to contain the ball."""
    start = twenty() if crystal.name == "hcp" else eight()
    if crystal.name == "hcp" and times == 2:
        return finer(*finer(*start, crystal.inverse, 1, 10**6), crystal.inverse, 1.024, 48)
    for _ in range(times):
        start = finer(*start, crystal.inverse, 1, 10**6)
    at, triples = start
    A, worst = np.array([[float(x) for x in row] for row in crystal.A]), 1.0
    for q in triples:
        a, b, c = (np.array([float(x) for x in at[i]]) for i in q)
        n = (np.cross(b, c) + np.cross(c, a) + np.cross(a, b)) / (a @ np.cross(b, c))
        worst = max(worst, np.sqrt(n @ A @ n))
    return [tuple(Fr(round(float(x) * worst * 1.002 * 10**4), 10**4) for x in v) for v in at], triples


# --- the certificate -------------------------------------------------------------------------------------------------------------------------

def certificate(name, N, grid, polytope, **p):
    """p: the other fields, scaled, as numbers or strings. The orbits are found here."""
    text = lambda x: str(Fr(x)) if not isinstance(x, float) else str(Fr(round(x * 10**9), 10**9))
    vertices, triples = polytope
    return {"model": name, "N": N, "grid": {"m": list(grid.m), "d": [str(x) for x in grid.d]}, "orbits": [[list(n), w] for n, w in grid.find()],
            "mu": text(p["mu"]), "U": text(p["U"]), "nu": text(p["nu"]),
            "pairs": {x: {"a": text(a), "b": text(b), "proof": proof} for x, (a, b, proof) in p["pairs"].items()},
            "energy": {"eta": text(p["energy"][0]), "box": p["energy"][1]},
            "density": {"eta": text(p["density"][0]), "rel": text(p["density"][1]), "t": text(p["density"][2]), "box": p["density"][3]},
            "trial": {"t": text(p["trial"][0]), "pair": p["trial"][1]},
            "c_w": [[text(t), text(c)] for t, c in p["c_w"].items()],
            "vertices": [[str(x) for x in v] for v in vertices], "triples": [list(x) for x in triples],
            "cuts": {**{x: text(p["cuts"][x]) for x in ("rho", "g0", "waves", "R_energy", "R_density")}, "trial": p["cuts"]["trial"], "count": p["cuts"]["count"]}}


def write(path, data):
    Path(path).write_text(json.dumps(data, separators=(",", ":")) + "\n")


def hcp(load, m=(21, 21, 13), c_w=None):
    """Starting values of [one_mu-162] in experiments/rhfstrip/results-reduced.toml (float estimate, central case), in Ry."""
    zone, crystal, kp = load.get("zone"), load.get("crystal").hcp(), load.get("rhfhcp/kpoint.py")
    u = float(4 * np.pi**2 / float(kp.A2))
    grid = zone.Grid(crystal, m)
    up = lambda x: Fr(int(np.ceil(x / u * 10**9)) + 1, 10**9)                 # b: rounded up; so are nu and, away from 0, -U
    t = Fr(round(10**4 / u), 10**4)                                           # 1 Ry
    if c_w is None:                                                           # the largest c_k at some orbits, and 1 % more
        orbits, kappa = grid.find(), Fr(float((8 * np.pi / (np.sqrt(0.5) * float(kp.A2)**1.5)) / u))
        c_w = 0.0
        for n, _ in orbits[::len(orbits) // 12]:
            c_w = max(c_w, float(zone.weight(grid, n, [t], Fr(4), Fr(400), kappa)[t]))
        c_w = round(1.01 * c_w, 5)
    kinetic = {x: {"by": "blocks", "E": y["E"], "F": y["F"], "floor": y["floor"], "c": y["c"], "s": y["s"], "part": y["part"]} for x, y in kp.KINETIC.items()}
    return certificate("hcp-helium", 2, grid, directions(crystal, 2), mu=0.14415158 / u, U=-up(0.083), nu=up(0.625),
                       pairs={"low": (Fr("0.3"), up(1.17), kinetic["0.3"]), "high": (Fr("0.7"), up(5.77), kinetic["0.7"])},
                       energy=(0.1231842 / u**0.5, "high"), density=(0.115 / u**0.5, 0.0036151825, t, "high"), trial=(t, "high"), c_w={t: c_w},
                       cuts={"rho": 711, "g0": 4, "waves": 400, "R_energy": 20000, "R_density": 20000, "trial": kp.TRIAL,
                             "count": {x: kp.DEFAULT[x] for x in ("c", "E", "F")}})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out")
    write(parser.parse_args().out, hcp(loader()))
