"""Random test of inequality (3) and of the density bound |sqrt rho_gamma - sqrt rho| <= sqrt rho_B + Mn sqrt rho of notes/lda-certificate.md, in a small finite model. Floats.

    nice -n 19 uv run experiments/lda_certificate/trial.py [CASES] [SEED]

Cube of side 5 bohr, 57 plane waves, two k-points, N = 1 or 2. H_k = T_k + random bounded part, with a gap and a small coupling R between P and Q,
is chosen first; V_k is then what is left after the Hartree and exchange potentials of P, so P is an almost self-consistent state by
construction. States gamma: P turned by a random angle or along -K^{-1}R (the worst direction to first order), pure or mixed.
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.linalg as sl

C, SIDE, M = 0.75 * (3 / np.pi) ** (1 / 3), 5.0, 12
i = np.arange(-3, 4)
n = np.stack(np.meshgrid(i, i, i, indexing="ij"), -1).reshape(-1, 3)
n = n[(n**2).sum(1) <= 4.5]
G, x = 2 * np.pi / SIDE * n, np.stack(np.meshgrid(*[np.arange(M) * SIDE / M] * 3, indexing="ij"), -1).reshape(-1, 3)
wave, dx = np.exp(1j * x @ G.T) / SIDE**1.5, (SIDE / M) ** 3
K = 2 * np.pi / SIDE * np.array([[0.25, 0.25, 0.25], [0.25, -0.25, 0.25]])
f = np.fft.fftfreq(M, 1 / M) * 2 * np.pi / SIDE
Q2 = sum(a**2 for a in np.meshgrid(f, f, f, indexing="ij"))
COULOMB = np.divide(4 * np.pi, Q2, out=np.zeros_like(Q2), where=Q2 > 0)


def diagonal(g):
    return 2 * ((wave @ g) * wave.conj()).sum(1).real


def density(gs):
    return np.mean([diagonal(g) for g in gs], axis=0)


def hartree(rho):
    return np.fft.ifftn(COULOMB * np.fft.fftn(rho.reshape(M, M, M))).real.ravel()


def mean(a, b):
    return np.mean([np.trace(p @ q).real for p, q in zip(a, b)])


def case(rng):
    """Smallest (left - right) of (3) over the scale, and of the density bound, for one random crystal and one random state."""
    N, size = int(rng.integers(1, 3)), len(n)
    herm = lambda s: (lambda a: s * (a + a.conj().T) / 2)(rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size)))
    Ts = [np.diag(((G + k) ** 2).sum(1) / 2).astype(complex) for k in K]
    U = [sl.eigh(T + herm(0.05))[1] for T in Ts]
    P = [u[:, :N] @ u[:, :N].conj().T for u in U]
    one = np.eye(size)
    rho = density(P)
    vx = -4 / 3 * C * rho ** (1 / 3)
    op = lambda v: (wave.conj().T * (v * dx)) @ wave
    extra = op(8 / 9 * C * rho ** (1 / 3))
    kappa, kappa_p, size_r = rng.uniform(0.2, 1), rng.uniform(0, 0.3), 10 ** rng.uniform(-5, -2)
    H, Ks, R = [], [], []
    for T, p in zip(Ts, P):
        q = one - p
        low = q @ (T + herm(0.05)) @ q
        shift = kappa - sl.eigvalsh(low + 1e3 * p)[0]
        k_block = low + shift * q                                              # K = Q(H - nu - (8/9) c rho^(1/3))Q, lowest level kappa
        r = size_r * q @ herm(1) @ p
        inner = -kappa_p * p
        H.append(k_block + q @ extra @ q + inner + r + r.conj().T)
        Ks.append(k_block)
        R.append(r)
    V = [h - t - op(hartree(rho) + vx) for h, t in zip(H, Ts)]                 # nu = 0
    energy = lambda g, d: 2 * mean([t + v for t, v in zip(Ts, V)], g) + 0.5 * dx * d @ hartree(d) - C * dx * (d ** (4 / 3)).sum()
    beta = max(0.0, max(sl.eigvalsh(t - h + extra)[-1] for t, h in zip(Ts, H)))
    inverse = [np.linalg.pinv(k, rcond=1e-10, hermitian=True) for k in Ks]
    omega2 = kappa * np.mean([np.trace(r.conj().T @ a @ r).real for r, a in zip(R, inverse)])
    ratio = max((diagonal(p) / rho).max() for p in P)
    S = ((1 + (2 * np.pi / SIDE) ** 2 * (np.stack(np.meshgrid(*[np.arange(-20, 21)] * 3), -1) ** 2).sum(-1)) ** -2.0).sum()
    L = 2 ** (2 / 3) * (S / SIDE**3) ** (1 / 3) * (2 * kappa) ** (-1 / 3) * (2 + (1 + 2 * beta) / kappa) ** (2 / 3)
    along = rng.random() < 0.5
    Y = [-a @ r if along else q_ @ herm(1) @ p for a, r, p, q_ in zip(inverse, R, P, [one - p for p in P])]
    scale = 1 if along else 10 ** rng.uniform(-3, 0) * np.sqrt(omega2) / kappa / np.sqrt(mean([y.conj().T for y in Y], Y))
    worst, tight, rough = np.inf, 0.0, np.inf
    for t in (0.3, 1, 3, 10, 30):
        turn = [sl.expm(t * scale * (y - y.conj().T)) for y in Y]
        g = [a @ p @ a.conj().T for a, p in zip(turn, P)]
        if rng.random() < 0.3:
            g = [0.5 * (a + p) for a, p in zip(g, P)]
        A, B = [p - p @ a @ p for a, p in zip(g, P)], [(one - p) @ a @ (one - p) for a, p in zip(g, P)]
        holes, d = np.trace(sum(A)).real / 2, density(g).clip(0)
        eta = np.sqrt(ratio * holes)
        part = C * L * holes ** (1 / 3)
        b0 = kappa * (1 - part) + min(0, kappa_p - 8 / 9 * C * rho.max() ** (1 / 3) * (2 * eta + eta**2))
        rough = min(rough, (density(B).clip(0) ** 0.5 + ratio * holes * rho**0.5 - abs(d**0.5 - rho**0.5)).min())
        if part > 1 or b0 <= 0:
            continue
        z = np.sqrt(mean(Ks, B) / kappa)
        change = energy(g, d) - energy(P, rho)
        worst = min(worst, (change - (2 * b0 * z**2 - 4 * np.sqrt(omega2) * z)) / (omega2 / b0))
        tight = max(tight, -change / (2 * omega2 / b0))
    return worst, tight, rough


if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    results = np.array([case(rng) for _ in range(int(sys.argv[1]) if len(sys.argv) > 1 else 300)])
    print("states inside the range of (3) in", int(np.isfinite(results[:, 0]).sum()), "of", len(results), "cases")
    print("smallest (left - right) of (3), in units of omega^2/b0:", results[:, 0].min())
    print("largest share of the allowed drop 2 omega^2/b0 that was reached:", results[:, 1].max())
    print("smallest slack of the density bound:", results[:, 2].min())
