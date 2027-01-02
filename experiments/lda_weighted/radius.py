"""How many excited pairs Theorem 5 of notes/lda-lower-bound.md allows, from the floats of an earlier weights.py run. Hartree units.

    uv run experiments/lda_weighted/radius.py NAME ECUT M

n_0 is the largest n for which c L n^(1/3) <= 1 - mu F_0 and the bracket of the theorem is positive up to n, over the place of nu.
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

C_X = w.CX / 2                                                                 # c in Hartree


def largest(F0, gap, top, floor, M, R, S, omega):
    """(n_0, g_Q, L); `floor` is a lower bound of H - T."""
    n, best = np.geomspace(1e-9, 1, 4000), (0.0, 0.0, 0.0)
    abar = np.minimum(M * n, 0.999)
    mu = (1 + abar**0.5) / (1 - abar)
    for part in np.linspace(0.05, 1, 20):
        gQ = part * gap
        beta = max(top + gap - gQ - floor, 0)                                  # nu = next - g_Q
        L = 2 ** (2 / 3) * (S / omega) ** (1 / 3) * (2 * gQ) ** (-1 / 3) * (2 + (1 + 2 * beta) / gQ) ** (2 / 3)
        left = 1 - mu * F0 - C_X * L * n ** (1 / 3)
        good = (left >= 0) & (left * gQ + (1 - mu * F0) * (gap - gQ) > 8 / 9 * C_X * R * (abar + abar**0.5))
        if good[0]:
            end = len(n) if good.all() else np.argmin(good)
            best = max(best, (float(n[end - 1]), float(gQ), float(L)))
    return best


def main(name, ecut, m):
    F0 = json.loads((HERE / "results.json").read_text())[f"weights {name} {ecut:g} {m}"]["F upper"]
    c = w.crystal(name, ecut, m)
    s = w.Problem(c)
    M = max(float((2 * sum(p["u2"] for p in s.pairs[j:j + c.N]) / c.omega / s.rho).max()) for j in range(0, len(s.pairs), c.N))
    nonlocal_part = 0.0
    if c.channels:
        for k in c.ks:
            n, _ = c.ball(c.ecut, k)
            beta, D = c.beta(n, k)
            nonlocal_part = min(nonlocal_part, np.linalg.eigvalsh(beta @ D @ beta.T)[0])
    floor = float(c.real_space(c.W).real.min() + nonlocal_part) / 2
    S = float(((1 + c.G2) ** -2.0).sum()) + 4 * np.pi * c.omega / (2 * np.pi) ** 3 / np.sqrt(c.G2.max())      # the tail as an integral
    n0, gQ, L = largest(F0, (s.next - s.top) / 2, s.top / 2, floor, M, s.rho.max() ** (1 / 3), S, c.omega)
    return {"n_0": n0, "g_Q": gQ, "L": L, "M (float)": M, "F_0": F0, "floor of H - T": floor}


if __name__ == "__main__":
    os.nice(10)
    name, ecut, m = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    result = main(name, ecut, m)
    path = HERE / "results.json"
    table = json.loads(path.read_text())
    table[f"radius {name} {ecut:g} {m}"] = result
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps(result, indent=1))
