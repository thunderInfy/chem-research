"""The scalar functions of notes/lda-lower-bound.md and random tests of its inequalities (floats; a test, not a proof).

    uv run experiments/lda_modified_gap/inequality.py [SAMPLES SEED]          the constants, then random states

Hartree units. s = sqrt(rho'/rho), a = rho_A/rho, b = rho_B/rho, t = sqrt(b).
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")

import math
import sys

import numpy as np

CX = 0.75 * (3 / math.pi) ** (1 / 3)                       # exchange energy -CX int rho^(4/3)
K_CL = 0.3 * (3 * math.pi**2) ** (2 / 3)                   # semiclassical kinetic constant, two spins
K_LT = K_CL * 1.456 ** (-2 / 3)                            # with the Lieb-Thirring constant of Frank et al. (2021)
K_WEAK = 3 / 7 * K_CL                                      # proved in section 3 of the note, by the method of Rumin (2011)


def h(s):
    """s^(8/3) - 1 - (4/3)(s^2 - 1): the exchange lost at density s^2 rho, in units of CX rho^(4/3)."""
    return s ** (8 / 3) - 4 / 3 * s**2 + 1 / 3


T_GRID = np.concatenate([np.geomspace(1e-3, 1, 1500), np.geomspace(1, 1e6, 3000)[1:]])
H_GRID = h(1 + T_GRID) / T_GRID**2


def w(sigma):
    """sup over t > 0 of h(1+t)/t^2 - sigma t^(4/3); never below 8/9, the limit t -> 0."""
    sigma = np.asarray(sigma, float)
    return np.array([max(8 / 9, (H_GRID - x * T_GRID ** (4 / 3)).max()) for x in sigma.ravel()]).reshape(sigma.shape)


SIGMA = np.geomspace(1e-6, 1e4, 1500)                      # below 1e-6, sigma w(sigma) is 1/4 to all digits needed here
SIGMA_W = SIGMA * w(SIGMA)


def potential(rho, share, K=K_LT):
    """U_s(x): the potential to subtract on the empty states when `share` of the kinetic energy is spent."""
    sigma = share * K * np.maximum(rho, 0) ** (1 / 3) / CX
    return CX**2 / (share * K) * np.interp(sigma, SIGMA, SIGMA_W)


def v(u, n=1500):
    """sup over a in (0,1], b >= 0 of (h(s) - u b)/a, s = |sqrt(1-a) - sqrt(b)| <= 1: the price on the occupied states."""
    a = np.concatenate([np.geomspace(1e-6, 0.01, n // 3), np.linspace(0.01, 1, n)])[:, None]
    t = np.concatenate([[0], np.geomspace(1e-5, 2, 2 * n)])[None]
    s = np.abs(np.sqrt(1 - a) - t)
    return np.where(s <= 1, (h(s) - u * t**2) / a, -np.inf).max()


def split_constant(theta=8 / 9):
    """Smallest C with h(1+t) <= theta t^2 + C t^(8/3)."""
    return ((H_GRID - theta) / T_GRID ** (2 / 3)).max()


# --- random states: some k with weights, a cell of m points, orbitals in C^m -------------------------------------------------------

KINDS = ("mixed", "pure", "near", "aligned", "empty", "full")


def unitary(rng, m):
    return np.linalg.qr(rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m)))[0]


def hermitian(rng, m):
    X = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
    return X + X.conj().T


def state(rng, P, kind):
    """One 0 <= gamma_k <= 1."""
    m = len(P)
    if kind == "mixed":
        U = unitary(rng, m)
        return (U * rng.uniform(size=m) ** rng.choice([0.2, 1, 5])) @ U.conj().T
    if kind == "pure":                                     # any rank, so far from P and with another trace
        U = unitary(rng, m)[:, : rng.integers(0, m + 1)]
        return U @ U.conj().T
    if kind == "near":                                     # P rotated by a small angle
        e, V = np.linalg.eigh(hermitian(rng, m))
        R = (V * np.exp(1j * 10 ** rng.uniform(-4, 0) * e)) @ V.conj().T
        return R @ P @ R.conj().T
    if kind == "aligned":                                  # an orbital of P turned towards one point: the range is nearly reached
        x = np.eye(m, dtype=complex)[rng.integers(m)]
        p, q = P @ x, x - P @ x
        if min(np.linalg.norm(p), np.linalg.norm(q)) < 1e-6:
            return P
        p, q, z = p / np.linalg.norm(p), q / np.linalg.norm(q), rng.uniform(-np.pi, np.pi)
        o = np.cos(z) * p + np.sin(z) * q
        return P - np.outer(p, p.conj()) + np.outer(o, o.conj())
    return np.zeros((m, m)) if kind == "empty" else np.eye(m)


def trial(rng, spins, u, price):
    """Violation (at most rounding, if the note is right) of every inequality for one sample. spins = 1: the closed-shell functional;
    spins = 2: two independent spin states and the exchange energy of each."""
    m, nk = int(rng.integers(2, 8)), int(rng.integers(1, 5))
    weight, one = rng.dirichlet(np.ones(nk)), np.eye(m)
    P = []
    for _ in range(nk):                                    # the rank may depend on k; sometimes very uneven densities
        scale = 10 ** rng.uniform(-3, 0, size=m) if rng.uniform() < 0.3 else np.ones(m)
        V = np.linalg.qr(scale[:, None] * unitary(rng, m)[:, : rng.integers(1, m + 1)])[0]
        P.append(V @ V.conj().T)
    same, mixed = rng.choice(KINDS), rng.uniform() < 0.3
    g = [[state(rng, p, rng.choice(KINDS) if mixed else same) for p in P] for _ in range(spins)]
    X = rng.normal(size=(m, m))
    D, H0, each, cx = X @ X.T, [hermitian(rng, m) for _ in P], 2 / spins, CX * spins ** (1 / 3)

    def dens(G):
        return each * sum(c * np.einsum("ii->i", x).real for c, x in zip(weight, G))

    def mean(O, G):
        return each * sum(c * np.trace(o @ x).real for c, o, x in zip(weight, O, G))

    def energy(states):
        r = [dens(G) for G in states]
        return sum(mean(H0, G) for G in states) + sum(r) @ D @ sum(r) / 2 - cx * sum((x.clip(0) ** (4 / 3)).sum() for x in r)

    rho = dens(P)                                          # of one channel
    H = [o + np.diag(D @ rho * spins - 4 / 3 * cx * rho ** (1 / 3)) for o in H0]
    nu, out = rng.normal(), {}
    linear = blocks = lost = change = excess = 0.0

    def note(key, value):
        out[key] = max(out.get(key, -np.inf), float(value))

    for G in g:
        A = [p - p @ x @ p for p, x in zip(P, G)]
        B = [(one - p) @ x @ (one - p) for p, x in zip(P, G)]
        r, ra, rb = dens(G), dens(A), dens(B).clip(0)
        root, t = np.sqrt((rho - ra).clip(0)), np.sqrt(rb / rho)
        note("range of the density", max((r - (root + np.sqrt(rb)) ** 2).max(), ((root - np.sqrt(rb)) ** 2 - r).max()))
        loss = cx * (r.clip(0) ** (4 / 3) - rho ** (4 / 3) - 4 / 3 * rho ** (1 / 3) * (r - rho))
        scale = cx * rho ** (1 / 3)
        note("loss of exchange", (loss - np.maximum(scale * rho * h(1 + t), scale * (u * rb + price * ra))).max())
        for p, x, a, b in zip(P, G, A, B):
            q = one - p
            note("A, B >= 0", -min(np.linalg.eigvalsh(a).min(), np.linalg.eigvalsh(b).min()))
            note("X*X <= A, XX* <= B", -min(np.linalg.eigvalsh(a - p @ x @ q @ x @ p).min(), np.linalg.eigvalsh(b - q @ x @ p @ x @ q).min()))
        linear += mean(H, [x - p for x, p in zip(G, P)])
        # H replaced by its diagonal blocks is the case of a spectral projector (step 2); the traces need not agree, hence nu * excess
        HD = [p @ o @ p + (one - p) @ o @ (one - p) for p, o in zip(P, H)]
        blocks += mean(HD, [x - p for x, p in zip(G, P)])
        blocks -= mean([o - nu * one for o in HD], B) + mean([nu * one - o for o in HD], A)
        excess += mean([one] * nk, [x - p for x, p in zip(G, P)])
        lost, change = lost + loss.sum(), change + r - rho
    size = 1 + abs(energy(g))
    note("step 1", abs(energy(g) - energy([P] * spins) - linear - change @ D @ change / 2 + lost) / size)
    note("step 2", abs(blocks - nu * excess) / size)
    return out


def run(count, seed=1, u=8 / 9):
    rng, worst, price = np.random.default_rng(seed), {}, v(u) + 1e-4     # v is a maximum over a grid: 1e-4 for the points between
    for i in range(count):
        for key, x in trial(rng, 1 + i % 2, u, price).items():
            worst[key] = max(worst.get(key, -np.inf), x)
    return worst


if __name__ == "__main__":
    os.nice(19)
    print("h(1+t) <= (8/9) t^2 + C t^(8/3): C =", split_constant())
    for u in (8 / 9, 0.9, 1.0, 1.2, 1.5):
        print(f"u = {u:.4f}: v = {v(u):.5f}")
    print("K_LT =", K_LT, "  CX^2/(4 K_LT) =", CX**2 / 4 / K_LT)
    print("w at sigma = 0.1, 1, 10:", w(np.array([0.1, 1.0, 10.0])), flush=True)
    count, seed = [int(x) for x in sys.argv[1:3]] or (4000, 1)
    for key, x in run(count, seed).items():
        print(f"{key:22s} largest violation {x:.2e}")
