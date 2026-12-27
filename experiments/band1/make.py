# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "mpmath==1.3.0"]
# ///
"""Search for certificates. Nothing here is trusted: check.py decides.

    uv run experiments/band1/make.py

Ordinary eigensolvers guess mu_high (just above the j-th eigenvalue of H_PP) and
mu_low (just below the fixed point mu = lambda_j(H_PP - V_PQ D(mu)^-1 V_QP)).
"""
import json
import time
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, getcontext
from fractions import Fraction
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np

OUT = Path(__file__).parent / "certificates"
getcontext().prec = 80
mp.mp.dps = 60


def outward(lo, hi, digits):
    step = Decimal(1).scaleb(-digits)
    down = (Decimal(lo) - step).quantize(step, ROUND_FLOOR)
    up = (Decimal(hi) + step).quantize(step, ROUND_CEILING)
    return f"{down:f}", f"{up:f}"


def fixed_point(level, start, tol):
    mu = start
    for _ in range(200):
        new = level(mu)
        if abs(new - mu) < tol:
            return new
        mu = new
    raise RuntimeError("no fixed point: Ecut too small")


# --- 1D, 60 digits ------------------------------------------------------------

def mathieu(q, k, ecut, jmax, digits=40):
    q, kk = mp.mpf(Fraction(q).numerator) / Fraction(q).denominator, Fraction(k)
    n = [i for i in range(-200, 201) if (kk + 2 * i) ** 2 <= ecut]
    T = lambda i: mp.mpf(((kk + 2 * i) ** 2).numerator) / ((kk + 2 * i) ** 2).denominator

    def levels(mu=None):
        A = mp.zeros(len(n))
        for a, i in enumerate(n):
            A[a, a] = T(i)
            if a:
                A[a, a - 1] = A[a - 1, a] = q
        if mu is not None:
            A[0, 0] -= q * q / (T(n[0] - 1) - 2 * abs(q) - mu)
            A[len(n) - 1, len(n) - 1] -= q * q / (T(n[-1] + 1) - 2 * abs(q) - mu)
        return sorted(mp.eigsy(A, eigvals_only=True))

    top = levels()
    claims = []
    for j in range(1, jmax + 1):
        low = fixed_point(lambda mu: levels(mu)[j - 1], top[j - 1], mp.mpf(10) ** -50)
        lo, hi = outward(mp.nstr(low, 55), mp.nstr(top[j - 1], 55), digits)
        claims.append(dict(k=[k], j=j, mu_low=lo, mu_high=hi, ecut=str(ecut)))
    return claims


# --- silicon, double precision ------------------------------------------------

SI = {"kind": "diamond-local-pseudopotential", "a_angstrom": "5.43",
      "bohr_angstrom": "0.529177210544",
      "form_factors_ry": {"0": "0", "3": "-0.21", "8": "0.04", "11": "0.08"}}


def silicon(k, ecut, jmax=8, digits=12):
    unit = (2 * np.pi * float(SI["bohr_angstrom"]) / float(SI["a_angstrom"])) ** 2
    f = {int(s): float(v) for s, v in SI["form_factors_ry"].items()}
    r = int(ecut ** 0.5) + 6
    G = np.array([g for g in product(range(-r, r + 1), repeat=3) if len({x % 2 for x in g}) == 1])
    t = ((G + np.array([float(x) for x in k])) ** 2).sum(1)
    P, Q = G[t <= ecut + 1e-9], G[t > ecut + 1e-9]

    def V(A, B):
        d = A[:, None, :] - B[None, :, :]
        s = (d ** 2).sum(-1)
        return sum(f[x] * (s == x) for x in f) * np.cos(np.pi * d.sum(-1) / 4)

    total = np.abs(V(G[np.abs(G).max(1) <= 3], np.zeros((1, 3), int))).sum()
    H = np.diag(unit * t[t <= ecut + 1e-9]) + V(P, P)
    W, tq = V(P, Q), unit * t[t > ecut + 1e-9]
    use = np.abs(W).max(0) > 0
    W, tq = W[:, use], tq[use]
    top = np.linalg.eigvalsh(H)[:jmax]
    if unit * ecut <= total + top[-1]:
        raise RuntimeError("Ecut too small")
    clusters = np.split(np.arange(jmax), np.nonzero(np.diff(top) > 1e-6)[0] + 1)
    claims = []
    for c in clusters:
        level = lambda mu: np.linalg.eigvalsh(H - (W / (tq - total - mu)) @ W.T)[c[0]]
        low = fixed_point(level, top[c[0]], 1e-12)
        lo, hi = outward(low, top[c[-1]], digits)
        claims += [dict(k=list(k), j=int(j) + 1, mu_low=lo, mu_high=hi, ecut=str(ecut)) for j in c]
    return claims, len(P)


def gap(claims):
    x = next(c for c in claims if c["k"] == ["0", "0", "1"] and c["j"] == 5)
    g = next(c for c in claims if c["k"] == ["0", "0", "0"] and c["j"] == 4)
    return dict(upper=dict(k=x["k"], j=5), lower=dict(k=g["k"], j=4),
                low=str(Decimal(x["mu_low"]) - Decimal(g["mu_high"])),
                high=str(Decimal(x["mu_high"]) - Decimal(g["mu_low"])))


def write(name, description, model, claims, prec, gaps=()):
    cert = {"format": "band1/1", "description": description, "model": model,
            "precision_bits": prec,
            "assumptions": ["model inputs are exact decimals", "bounds hold at the listed k only"],
            "claims": claims}
    if gaps:
        cert["gaps"] = list(gaps)
    (OUT / f"{name}.json").write_text(json.dumps(cert, indent=1) + "\n")
    print(f"wrote {name}.json: {len(claims)} claims", flush=True)


def main():
    OUT.mkdir(exist_ok=True)
    q1 = {"kind": "cosine-1d", "q": "1", "v0": "0"}
    write("mathieu-q1", "Mathieu operator, q = 1, k = 0, 1/2, 1", q1,
          [c for k in ("0", "1/2", "1") for c in mathieu("1", k, 400, 5)], 128)
    write("mathieu-q1-ecut", "Mathieu operator, q = 1, k = 0: width against Ecut", q1,
          [c for e in (4, 16, 36, 64, 100, 144, 196) for c in mathieu("1", "0", e, 1)], 128)
    write("mathieu-q100", "Mathieu operator, q = 100, k = 0", dict(q1, q="100"),
          mathieu("100", "0", 1600, 8), 128)
    ks = (["0", "0", "0"], ["0", "0", "1"])
    for name, ecut in (("si-ecut16", 16), ("si-ecut30", 30), ("si-ecut50", 50), ("si-ecut100", 100)):
        claims, t = [], time.time()
        for k in ks:
            new, size = silicon(k, ecut)
            claims += new
            print(f"  k={k} Ecut={ecut} plane waves={size}")
        write(name, "Silicon, Cohen and Bergstresser (1966) form factors, lowest 8 levels at Gamma and X, Ry",
              SI, claims, 128, [gap(claims)])
        print(f"  {time.time() - t:.1f}s")


if __name__ == "__main__":
    main()
