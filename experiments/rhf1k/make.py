# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5"]
# ///
"""Search for certificates. Nothing here is trusted: check.py decides.

    uv run experiments/rhf1k/make.py            # all certificates
    uv run experiments/rhf1k/make.py NAME ...   # some of them
    uv run experiments/rhf1k/make.py --table    # width against the number of k-points, nothing written

Double precision is enough for the density and the orbitals, because their errors enter the energy squared. Only the
lower bounds on the levels need more digits: Rayleigh quotients in Arb of double-precision eigenvectors, minus a margin
that is raised until the inertia count of the checker passes.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, getcontext
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402

OUT = Path(__file__).parent / "certificates"
getcontext().prec = 120
BITS = 256

# name: V, kappa, pairs, Ecut, n, SCF damping, description. The first two potentials are those of ../rhf1.
CASES = {
    "insulator-8": ({1: "-1", 2: "1/5"}, "1/4", 1, 100, 8, 0.5, "The model insulator of rhf1, 8 k-points"),
    "insulator-24": ({1: "-1", 2: "1/5"}, "1/4", 1, 100, 24, 0.5, "The model insulator of rhf1, 24 k-points"),
    "insulator-64": ({1: "-1", 2: "1/5"}, "1/4", 1, 100, 64, 0.5, "The model insulator of rhf1, 64 k-points"),
    "strong-32": ({1: "-10", 2: "1/5"}, "10", 1, 196, 32, 0.1, "The model strong of rhf1, 32 k-points"),
    "strong-64": ({1: "-10", 2: "1/5"}, "10", 1, 196, 64, 0.1, "The model strong of rhf1, 64 k-points"),
    "two-pairs-32": ({1: "-1/2", 2: "-1"}, "1/2", 2, 144, 32, 0.5, "Two pairs per cell, 32 k-points"),
    "two-pairs-64": ({1: "-1/2", 2: "-1"}, "1/2", 2, 144, 64, 0.5, "Two pairs per cell, 64 k-points"),
}


def decimals(x, digits, rounding=None):
    """Fraction to a decimal string with this many decimals."""
    d = (Decimal(x.numerator) / x.denominator).quantize(Decimal(1).scaleb(-digits), rounding)
    return f"{d:f}" if d else "0"


def middle(x):
    """The midpoint of a ball as a Fraction."""
    m, e = x.mid().man_exp()
    return Fr(int(m)) * Fr(2) ** int(e)


def waves(k, ecut):
    r = int(ecut ** 0.5) + 2
    return np.array([G for G in range(-r, r + 1) if (k + G) ** 2 <= ecut])


def levels(V, k, ecut):
    """Double precision eigenvalues and eigenvectors; V[d] = V_d for d = 0, 1, ..."""
    G = waves(k, ecut)
    d = np.abs(G[:, None] - G[None, :])
    e, U = np.linalg.eigh(np.where(d < len(V), V[np.minimum(d, len(V) - 1)], 0) + np.diag((k + G) ** 2.0))
    return G, e, U


def scf(case, n):
    """Density coefficients rho[G], G = 0 ... M, for the n-point grid (rho[0] is not used)."""
    V, kappa, pairs, ecut, _, damping, _ = case
    M = 2 * int(ecut ** 0.5)
    G2 = np.maximum(np.arange(M + 1), 1) ** 2.0
    ext, rho = np.zeros(M + 1), np.zeros(M + 1)
    for G, x in V.items():
        ext[G] = float(Fr(x))
    for _ in range(3000):
        new = np.zeros(M + 1)
        for i in range(n // 2 + 1):
            G, _, U = levels(ext + float(Fr(kappa)) * rho / G2, i / n, ecut)
            w = 2 * (1 if 2 * i in (0, n) else 2) / n
            for u in U.T[:pairs]:
                new[:len(G)] += w * np.correlate(u, u, "full")[len(G) - 1:]
        new[0] = 0
        change = np.abs(new - rho).max()
        rho = rho + damping * (new - rho)
        if change < 3e-15:
            break
    return rho


def low_level(linear, k, ecut, j, start):
    """A proven lower bound on level j (1, 2, ...), close to the fixed point mu = lambda_j(S(mu))."""
    mu = Fr(start)
    for _ in range(5):
        A = check.band1.matrix(linear, (k,), ecut, mu, True)
        u = np.linalg.eigh(np.array([[float(x.mid()) for x in row] for row in A]))[1][:, j - 1]
        u = [arb(float(x)) for x in u]
        square = sum(x * x for x in u)
        mu += middle(sum(x * a * y for x, row in zip(u, A) for a, y in zip(row, u)) / square)
    for power in range(26, 0, -1):
        text = decimals(mu - Fr(1, 10**power), 30, ROUND_FLOOR)
        try:
            if check.negatives(linear, k, ecut, Fr(text), True) <= j - 1:
                return text
        except check.Undecided:
            pass
    raise RuntimeError(f"no lower bound for level {j} at k={k}")


def strip(n, g, top):
    """The best (eta, r) for the energy (r = 0) and for the density, rounded down."""
    def eta(r):
        size = (2 * g + top - r) ** 0.5 - (g + top) ** 0.5
        return 0.999999 * max(size ** 2 - 0.25 / n ** 2, 0) ** 0.5

    def gain(r):
        return np.log(np.expm1(2 * np.pi * n * eta(r)) * r) if eta(r) > 0 else -np.inf
    r = max((g * x for x in np.geomspace(1e-4, 0.9, 400)), key=gain)
    r = Fr(f"{r:.6f}")
    return tuple(Fr(int(x * 10**8), 10**8) for x in (eta(0), eta(float(r)))) + (r,)


def proof(case, n, rho=None):
    """The `proof` part of a certificate."""
    ctx.prec = BITS
    V, kappa, pairs, ecut, *_ = case
    rho = scf(case, n) if rho is None else rho
    rho = {str(G): decimals(Fr(float(x)), 20) for G, x in enumerate(rho) if G and abs(x) > 1e-20}
    model = check.Model(model_of(case))
    linear = check.rhf1.Linear(model, check.rhf1.coefficients(rho))
    W = np.zeros(max(G for (G,) in linear.V) + 1)
    for (G,), x in linear.V.items():
        W[abs(G)] = float(x)

    points, below, above = [], -np.inf, np.inf
    for i in range(n // 2 + 1):
        G, e, U = levels(W, i / n, ecut)
        below, above = max(below, e[pairs - 1]), min(above, e[pairs])
        points.append({"levels": [low_level(linear, Fr(i, n), ecut, j, float(e[j - 1])) for j in range(1, pairs + 1)],
                       "first_G": int(G[0]), "C": [[decimals(Fr(float(x)), 20) for x in row[:pairs]] for row in U]})
    mu, g = Fr(f"{(below + above) / 2:.6f}"), Fr(f"{(above - below) / 2 - 1e-5:.6f}")
    if g <= 0:
        raise ValueError("no gap on the grid")
    eta, eta2, r = strip(n, float(g), float(mu) + 2 * np.abs(W).sum())
    if min(eta, eta2) <= 0:
        raise ValueError("no strip: the grid is too coarse for this gap")
    return {"n": n, "ecut": str(ecut), "rho": rho, "gap": {"mu": decimals(mu, 6), "g": decimals(g, 6)},
            "eta": decimals(eta, 8), "density_strip": {"eta": decimals(eta2, 8), "r": decimals(r, 6)}, "points": points}


def model_of(case):
    V, kappa, pairs, *_ = case
    return {**check.rhf1.FIXED, "k": "full zone", "pairs_per_cell": pairs, "V": {str(G): x for G, x in V.items()},
            "kappa": kappa}


def make(name):
    start, case = time.time(), CASES[name]
    model, data = model_of(case), proof(case, case[4])
    low, up, _ = check.bounds(check.Model(model), data)
    digits = min(28, max(4, 3 - Decimal(str(float(up - low))).adjusted()))          # three digits of the width
    cert = {"format": "rhf1k/1", "description": case[6], "model": model, "precision_bits": BITS,
            "E_low": decimals(middle(low) - Fr(1, 10**40), digits, ROUND_FLOOR),
            "E_high": decimals(middle(up) + Fr(1, 10**40), digits, ROUND_CEILING), "proof": data}
    OUT.mkdir(exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps(cert, indent=1) + "\n")
    return f"wrote {name}.json: [{cert['E_low']}, {cert['E_high']}], {time.time() - start:.0f}s"


def row(job):
    name, n = job
    try:
        low, up, parts = check.bounds(check.Model(model_of(CASES[name])), proof(CASES[name], n))
        split = " ".join(f"{float(x):8.1e}" for x in parts.values())
        return f"{name[:-3]:10} n={n:2} width {float(up - low):8.1e} = {split}  low {low.str(22, radius=False)}"
    except (check.Undecided, ValueError) as e:
        return f"{name[:-3]:10} n={n:2} no proof: {e}"


def table():
    """Columns: width = k-grid + density + linear problem."""
    jobs = [(name, n) for name in ("insulator-64", "strong-64", "two-pairs-64") for n in (4, 6, 8, 12, 16, 24, 32, 48, 64)]
    with ProcessPoolExecutor(2) as pool:
        for line in pool.map(row, jobs):
            print(line, flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--table"]:
        table()
    else:
        with ProcessPoolExecutor(2) as pool:
            for line in pool.map(make, sys.argv[1:] or CASES):
                print(line, flush=True)
