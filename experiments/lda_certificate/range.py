"""From level N+1 of J = H - (8/9) c rho^(1/3) to a bound on the range of Q (Lemma 1 of notes/lda-certificate.md): what does it cost? Floats, Ry.

    nice -n 19 uv run experiments/lda_certificate/range.py NAME M ECUT          (a density that residual.py has left in cache/)

Level N+1 is what the mesh check of the gap route bounds. The theorem needs the lowest level of QJQ on the range of Q.
"""
import sys

import numpy as np
import scipy.linalg as sl
from residual import columns, study

name, m, ecut = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
c = study.crystal(name, ecut, m)
W = c.W
local = c.coefficients(8 / 9 * study.CX * c.rho_real() ** (1 / 3))
rows = []
for k in c.ks:
    n, _, _, H = columns(c, k, ecut, W)
    e, U = sl.eigh(H, subset_by_index=[0, c.N])
    U = U[:, :-1]
    J = H - c.matrix(local, n)
    level = sl.eigvalsh(J, subset_by_index=[c.N, c.N])[0]
    JU = J @ U
    inner = U.T @ JU
    coupling = np.linalg.norm(JU - U @ inner, 2)
    F = J - U @ JU.T
    F -= (F @ U) @ U.T
    exact = sl.eigvalsh(F + 1e3 * U @ U.T, subset_by_index=[0, 0])[0]
    rows.append((e[c.N - 1], level, exact, level - coupling**2 / (level - np.linalg.eigvalsh(inner)[-1]), coupling))
top, level, exact, lemma, coupling = np.array(rows).T
print(name, "margin with level N+1:", round(level.min() - top.max(), 4), " with the range of Q:", round(exact.min() - top.max(), 4),
      " proved by Lemma 1:", round(lemma.min() - top.max(), 4), " largest |QJP|:", round(coupling.max(), 4))
