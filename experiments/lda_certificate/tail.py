"""The truncation part of the residual at large cutoffs, matrix-free: ||(1 - P_K)HU||^2 for the lowest states U on |G| <= K. Floats, no proof.

    nice -n 19 uv run experiments/lda_certificate/tail.py NAME M ECUT K [K ...]

H = H[rho] with the converged density rho of residual.py at cutoff ECUT (Ry, M^3 mesh), kept fixed. So this is not r itself: it leaves out
the change of rho with K, which the trial density can follow at the cost of self-consistency only. One k-point, (1/4, 1/4, 1/4) units.
"""
import json
import os
import sys
import time

import residual as r
import numpy as np

name, m, ecut = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
Ks = [float(x) for x in sys.argv[4:]]
os.nice(max(0, 19 - os.nice(0)))
Q = 30.0                                                                       # waves of the potential kept, 1/bohr
small = r.study.crystal(name, ecut, m)

path = r.HERE / "results.json"
for K in Ks:
    began = time.time()
    reach = max((K + Q) ** 2, 4 * K * K) / 4 + 1                               # the grid holds 2 sqrt(reach)
    c = r.larger(small, name, reach)
    s = r.study.fl.Sphere(c, K, Q)
    k = np.array([0.25, 0.25, 0.25]) @ c.B
    e, V = s.solve(k, c.N, tol=1e-6)
    out = {"waves": len(s.n), "r2 outside Ry2": float(s.outside(k, V[:, : c.N])), "top Ry": float(e[c.N - 1]), "seconds": round(time.time() - began, 1)}
    print(K, out, flush=True)
    table = json.loads(path.read_text())
    table[f"tail {name} from {ecut:g} Ry, K={K:g}"] = out
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
