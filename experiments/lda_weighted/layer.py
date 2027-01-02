"""The layer bound of notes/lda-lower-bound.md on random finite-dimensional states (floats; a test, not the proof).

    uv run experiments/lda_weighted/layer.py [SAMPLES SEED]

For L_k >= 0 on Ran Q_k, 0 <= B_k <= Q_k, N(s,x) = 2 mean_k sum over eigenstates of L_k with level <= s of |phi(x)|^2:
    2 mean_k Tr L_k B_k >= sum_x Phi_x(rho_B(x)),     Phi_x(t) = int_0^oo (sqrt t - sqrt N(s,x))_+^2 ds.
"""
import os
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):                       # tiny matrices: threads only cost time
    os.environ.setdefault(name, "1")

import numpy as np


def phi(levels, steps, t):
    """Phi_x(t[x]) for all x; N(.,x) is a staircase, equal to steps[j, x] from the sorted levels[j] on."""
    N = np.vstack([np.zeros(len(t)), steps])[:-1]
    # beyond the last level N = 2 mean Q(x,x) >= rho_B(x), so nothing is left there (up to rounding)
    return np.diff(levels, prepend=0.0) @ np.maximum(np.sqrt(t) - np.sqrt(N), 0) ** 2


def sample(rng, kind):
    """(left side, right side, right side with N halved: too strong a claim, must fail sometimes)."""
    m, nk = int(rng.integers(2, 9)), int(rng.integers(1, 5))
    weight, rhoB, left = rng.dirichlet(np.ones(nk)), np.zeros(m), 0.0
    levels, rows = [], []
    for w in weight:
        q = int(rng.integers(1, m + 1))
        V = np.linalg.qr(rng.normal(size=(m, q)) + 1j * rng.normal(size=(m, q)))[0]
        l = np.sort(rng.exponential(size=q)) * 10 ** rng.uniform(-1, 1)
        if kind == "filled":                                                   # the lowest levels filled: near equality
            b = (np.arange(q) < rng.integers(0, q + 1)).astype(float)
            B = np.diag(b).astype(complex)
        else:
            U = np.linalg.qr(rng.normal(size=(q, q)) + 1j * rng.normal(size=(q, q)))[0]
            o = rng.uniform(size=q) ** rng.choice([0.2, 1, 5]) if kind == "mixed" else (rng.uniform(size=q) < 0.5).astype(float)
            B = (U * o) @ U.conj().T
        left += 2 * w * float((l * np.diag(B).real).sum())
        rhoB += 2 * w * np.einsum("xi,ij,xj->x", V, B, V.conj()).real
        levels += list(l)
        rows += [2 * w * abs(V[:, j]) ** 2 for j in range(q)]
    order = np.argsort(levels)
    levels, N = np.array(levels)[order], np.cumsum(np.array(rows)[order], 0)
    rhoB = rhoB.clip(0)
    return left, *(float(phi(levels, c * N, rhoB).sum()) for c in (1.0, 0.5))


def run(count, seed=1):
    """Largest violation of the bound, its largest ratio right/left, and the same ratio for the claim with N halved."""
    rng, worst, ratio, strong = np.random.default_rng(seed), -np.inf, 0.0, 0.0
    for i in range(count):
        left, right, half = sample(rng, ("mixed", "projector", "filled")[i % 3])
        if left > 1e-12:
            worst, ratio, strong = max(worst, right - left), max(ratio, right / left), max(strong, half / left)
    return worst, ratio, strong


if __name__ == "__main__":
    count, seed = [int(x) for x in sys.argv[1:3]] or (20000, 1)
    print("largest violation %.2e, largest right/left %.4f; with N halved (not claimed) right/left up to %.4f" % run(count, seed))
