"""The local condition for larger periods: condition (D) of weights.py between every two k-points. Floats, no proof.

    uv run experiments/lda_weighted/pairs.py NAME ECUT M [ROUNDS]

In a supercell an electron may go from k to any k', so (a) of weights.py is needed as Q_k'(H_k' - eps_ik - U_ik)Q_k' >= 0 for all k'.
Here U_ik(x) = s_ik g(x) with one function g that has the symmetry of the crystal, so k' may run over the irreducible points only.
For a given g the numbers s_ik are the largest possible ones. g starts from r^(1/3) and is raised where f is large. Every round gives a
valid upper bound of F; there is no lower bound here, so F > 1 would only mean that nothing was found. Energies in Ry.
"""
import importlib.util
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("lda_weights", HERE / "weights.py")
w = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = w
spec.loader.exec_module(w)

import numpy as np


def scales(s, g):
    """Largest s_ik with H_k' - eps_ik - s_ik g >= 0 on the empty states of every k'."""
    empty = [(p["D"] + p["e"], s.sandwich(p, g)) for p in s.pairs if p["i"] == 0]
    out = []
    for p in s.pairs:
        worst = 0.0
        for levels, G in empty:
            d = (levels - p["e"]) ** -0.5
            worst = max(worst, np.linalg.eigvalsh(d[:, None] * G * d)[-1])
        out.append(1 / worst)
    return np.array(out)


def ratio(s, g, scale):
    """f = (16/9) c r^(-2/3) mean sum |u_i|^2 / U_ik, which has to stay below 1."""
    return s.sym(sum(p["w"] * s.C * p["u2"] / x for p, x in zip(s.pairs, scale))) / g


def main(name, ecut, m, rounds=40):
    s = w.Problem(w.crystal(name, ecut, m))
    g, best, first = s.rho ** (1 / 3), (np.inf,), None
    for _ in range(rounds):
        scale = scales(s, g)
        f = ratio(s, g, scale)
        first = f.max() if first is None else first
        if f.max() < best[0]:
            best = float(f.max()), g.copy(), scale
        g = g * (f / f.max()) ** 0.5
    F, g, scale = best
    low = min(np.linalg.eigvalsh(np.diag(p["D"] + p["e"] - q["e"]) - s.sandwich(p, F * x * g))[0]
              for q, x in zip(s.pairs, scale) for p in s.pairs if p["i"] == 0) if F <= 1 else None
    return {"indirect gap on the grid": s.next - s.top, "F upper, g = r^(1/3)": float(first), "F upper": F,
            "margin, every pair of k-points": None if low is None else float(low), "rounds": rounds}


if __name__ == "__main__":
    os.nice(10)
    name, ecut, m = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    result = main(name, ecut, m, *map(int, sys.argv[4:]))
    path = HERE / "results.json"
    table = json.loads(path.read_text()) if path.exists() else {}
    table[f"pairs {name} {ecut:g} {m}"] = result
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps(result, indent=1))
