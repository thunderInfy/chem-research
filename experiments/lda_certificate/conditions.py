"""The conditions of Theorems 1 to 3 of notes/lda-certificate.md, evaluated with the float constants of results.json. No proof.

    nice -n 19 uv run experiments/lda_certificate/conditions.py

For each crystal: the largest omega^2 for which (a) the ball is a trap, (b) the minimiser also has a gap, (c) it is also unique; and, for some
values of omega^2, the radius n1, the width of the energy interval and the gap. Hartree inside, Ry and Ry^2 in the output.
Two inputs are guesses: sup_k |R_k| = 10 omega and j = sup |P J P| = 1 Ha. J >= T - beta uses the same beta as residual.py.
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from residual import C_X, HERE, study

C = C_X
ALPHAS = np.array([1, 1.5, 2, 3, 4, 5])


def crystal(name, key):
    """Constants of one run: cell, lattice sums, and the numbers of residual.py (in Hartree)."""
    A, _, N = study.fl.nl.CRYSTALS[name][0]() if name in study.fl.nl.CRYSTALS else study.fl.base.CRYSTALS[name]()
    A = np.array(A, float)
    omega, B = abs(np.linalg.det(A)), 2 * np.pi * np.linalg.inv(A).T
    i = np.arange(-25, 26)
    n = np.stack(np.meshgrid(i, i, i, indexing="ij"), -1).reshape(-1, 3)
    G2 = ((n @ B) ** 2).sum(1)
    top = 20.0
    G2 = G2[G2 <= top**2]
    lattice = lambda a: ((a * a + G2) ** -2.0).sum() / omega + 1 / (2 * np.pi**2 * top)              # S_alpha / Omega with its tail
    run = json.loads((HERE / "results.json").read_text())[key]
    h = run["hartree"]
    return {"N": N, "omega": omega, "g": np.sqrt(np.sort(G2)[1]), "S": {a: lattice(a) for a in ALPHAS}, "M": run["M"], "rho0": run["rho min"],
            "R": run["rho max"] ** (1 / 3), "gap": run["margin Ry"] / 2, "beta+kappa": h["beta"] + h["kappa"]}


def theorem(c, om, n0, kappa_p, unique=True, j=1.0, sup=10.0):
    """b0, n1, the gap and the last bracket of Theorem 3; None where a condition fails."""
    N, M, R, S1 = c["N"], c["M"], c["R"], c["S"][1]
    kappa = c["gap"] - kappa_p
    beta = c["beta+kappa"] - kappa
    L = lambda k, b, f=1.0: 2 ** (2 / 3) * S1 ** (1 / 3) * (2 * k) ** (-1 / 3) * (f * (2 + (1 + 2 * b) / k)) ** (2 / 3)
    eta = np.sqrt(M * n0)
    l0 = C * L(kappa, beta) * n0 ** (1 / 3)
    b0 = kappa * (1 - l0) + min(0, kappa_p - 8 / 9 * C * R * (2 * eta + eta**2))
    if l0 > 1 or b0 <= 0 or 2 * om >= np.sqrt(n0) * b0:
        return None
    n1 = 4 * om**2 / b0**2
    out = {"b0": b0, "n1": n1, "width": 2 * om**2 / b0, "gap": None, "unique": None}
    a1 = M * n1
    hartree = np.sqrt(4 * np.pi * n1 * b0) / c["g"]                            # |V_H[delta]|_2
    f = c["rho0"] ** (-1 / 6) * np.sqrt(2 * n1) + a1 * c["omega"] ** (1 / 6) * (2 * N) ** (1 / 3)      # |rho*^{1/3} - rho^{1/3}|_2
    wP = M / 2 * (R**1.5 * np.sqrt(2 * N) * hartree + 4 / 3 * C * R * (2 * np.sqrt(N * n1) + 2 * N * a1))
    for a in ALPHAS:
        w = np.sqrt(c["S"][a]) * (hartree + 4 / 3 * C * f)
        if w >= 0.5:
            continue
        gap = (1 - 2 * w) * kappa - w * (a * a + 2 * beta) + kappa_p - wP
        if gap <= 0:
            continue
        out["gap"] = max(out["gap"] or 0, gap)
        W_on_P = np.sqrt(M / 2) * (R**1.5 * hartree + 4 / 3 * C * R * (np.sqrt(2 * n1) + a1 * np.sqrt(2 * N)))
        t1 = (sup * om + W_on_P) / gap
        t = 2 * t1
        wU = np.sqrt(c["S"][a]) * (hartree + 3 * C * f)
        if t > 0.25 or wU >= 0.5:
            continue
        y, e = wU * (a * a + 2 * beta), 8 / 9 * C * R
        k2 = (1 - 2 * wU) * (kappa * (1 - t1**2) - 2 * t1 * (sup * om + e) - t1**2 * j) - y - e * t
        kp2 = kappa_p - wP - e * (t + t * t) - (y + 2 * wU * wP) / (1 - 2 * wU)
        if k2 <= 0:
            continue
        l2 = C * L(k2, beta + y + e * t, 1 / (1 - 2 * wU)) * (4 * n1) ** (1 / 3)
        if l2 <= 1 and k2 * (1 - l2) + kp2 > 0:
            out["unique"] = max(out["unique"] or 0, k2 * (1 - l2) + kp2)
    return out


def scan(c, om):
    """All (n0, kappa_P): the results in which the trap closes."""
    got = [theorem(c, om, n0, s * c["gap"]) for n0 in np.geomspace(1e-8, 1e-2, 80) for s in np.linspace(0, 0.9, 19)]
    return [g for g in got if g]


if __name__ == "__main__":
    os.nice(max(0, 19 - os.nice(0)))
    for name, key in (("he-fcc", "he-fcc m=2 80 of 250 Ry"), ("ar", "ar m=2 60 of 120 Ry")):
        c = crystal(name, key)
        limits = {}
        for om2 in 10.0 ** np.arange(-12, -4, 0.1):                            # Ry^2
            for g in [scan(c, np.sqrt(om2) / 2)]:
                for what, ok in (("trap", g), ("gap", [x for x in g if x["gap"]]), ("unique", [x for x in g if x["unique"]])):
                    if ok:
                        limits[what] = om2
        print(name, "largest omega^2, Ry^2:", {k: f"{v:.1e}" for k, v in limits.items()})
        for om2 in (limits["trap"] / 2, limits["gap"] / 4, 1e-7, 1e-8, 1e-9, limits["unique"]):
            g = scan(c, np.sqrt(om2) / 2)
            if g:
                best = min(g, key=lambda x: x["width"])
                gaps = [x["gap"] for x in g if x["gap"]]
                print(f"  {om2:.1e}: n1 {best['n1']:.1e}, width {2 * best['width']:.1e} Ry, gap {2 * max(gaps, default=0):.3f} Ry,",
                      "unique" if any(x["unique"] for x in g) else "not shown unique")
