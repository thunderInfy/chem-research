# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "mpmath==1.3.0"]
# ///
"""Compare the enclosures with calculations that share no code with them.

    uv run experiments/band1/compare.py

Mathieu, integer order: scipy.special.mathieu_a / mathieu_b.
Mathieu, k = 1/2: the Hill discriminant from a Taylor-series ODE solution.
Silicon: a complex plane-wave matrix in eV with one atom at the origin (the
certificates use the bond centre and a real matrix) and a larger cutoff.
"""
import json
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import mathieu_a, mathieu_b

CERTS = Path(__file__).parent / "certificates"
bad = 0


def load(name):
    return json.loads((CERTS / f"{name}.json").read_text())["claims"]


def report(name, c, value, tol):
    global bad
    lo, hi = float(c["mu_low"]), float(c["mu_high"])
    ok = lo - tol <= value <= hi + tol
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name} k={','.join(c['k'])} j={c['j']} {value:.13f} "
          f"in [{Decimal(c['mu_low']).quantize(Decimal('1e-13'), ROUND_FLOOR)}, "
          f"{Decimal(c['mu_high']).quantize(Decimal('1e-13'), ROUND_CEILING)}] +- {tol:.0e}")


# Standard ordering for q > 0: a0 < b1 < a1 < b2 < a2 < ...
def order(k, j):
    if k == "0":
        return mathieu_a(j - 1, Q) if j % 2 else mathieu_b(j, Q)
    m = j if j % 2 else j - 1
    return mathieu_b(m, Q) if j % 2 else mathieu_a(m, Q)


for name, Q in (("mathieu-q1", 1.0), ("mathieu-q100", 100.0)):
    for c in load(name):
        if c["k"] != ["1/2"]:
            report(name, c, float(order(c["k"][0], c["j"])), 1e-10 if Q > 1 else 1e-12)


def discriminant(a, q=1, steps=40, terms=30):
    """y1(pi) + y2'(pi) for y'' = (2 q cos 2x - a) y."""
    h, out = mp.pi / steps, []
    for y, dy in ((mp.mpf(1), mp.mpf(0)), (mp.mpf(0), mp.mpf(1))):
        for s in range(steps):
            x = s * h
            p = [2 * q * mp.mpf(2) ** n * mp.cos(2 * x + n * mp.pi / 2) / mp.factorial(n)
                 for n in range(terms)]
            p[0] -= a
            t = [y, dy]
            for n in range(terms - 2):
                t.append(sum(p[i] * t[n - i] for i in range(n + 1)) / ((n + 1) * (n + 2)))
            y = mp.polyval(t[::-1], h)
            dy = mp.polyval([n * t[n] for n in range(len(t) - 1, 0, -1)], h)
        out.append((y, dy))
    return out[0][0] + out[1][1]


mp.mp.dps = 30
for c in load("mathieu-q1"):
    if c["k"] == ["1/2"]:      # 2 cos(pi/2) = 0
        guess = mp.mpf(c["mu_low"])
        root = mp.findroot(discriminant, (guess - mp.mpf("1e-3"), guess + mp.mpf("1e-3")), tol=1e-22)
        report("hill discriminant", c, float(root), 1e-13)


def silicon_ev(k, ecut):
    ry, a0, a = 13.605693122990, 0.529177210544, 5.43
    g = 2 * np.pi / a
    n = range(-14, 15)
    G = np.array([i * np.array([-1, 1, 1]) + j * np.array([1, -1, 1]) + l * np.array([1, 1, -1])
                  for i, j, l in product(n, n, n)])
    G = G[((G + k) ** 2).sum(1) < ecut]
    d = G[:, None] - G[None]
    s = (d ** 2).sum(-1)
    form = -0.21 * (s == 3) + 0.04 * (s == 8) + 0.08 * (s == 11)
    phase = (1 + np.exp(-2j * np.pi * d.sum(-1) / 4)) / 2
    H = ry * form * phase + np.diag(ry * a0 ** 2 * g ** 2 * ((G + k) ** 2).sum(1))
    return np.linalg.eigvalsh(H)[:8] / ry, len(G)


for k in ([0, 0, 0], [0, 0, 1]):
    levels, size = silicon_ev(np.array(k), 110)
    print(f"silicon floats: {size} plane waves")
    for name in ("si-ecut16", "si-ecut30", "si-ecut50", "si-ecut100"):
        for c in load(name):
            if c["k"] == [str(x) for x in k]:
                report(name, c, levels[c["j"] - 1], 0.0)

print("ALL INSIDE" if not bad else f"{bad} OUTSIDE")
sys.exit(bool(bad))
