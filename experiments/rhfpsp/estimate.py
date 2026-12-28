# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float estimates for notes/rhf-local-psp.md: reduced Hartree-Fock with a published local pseudopotential.
NOTHING HERE IS A PROOF, and nothing here is a certificate.

    uv run experiments/rhfpsp/estimate.py potential        # V_G and its tail
    uv run experiments/rhfpsp/estimate.py energy 100 200   # self-consistent energy on the 2x2x2 grid at these Ecut
    uv run experiments/rhfpsp/estimate.py constants        # levels, c_w, k-grid part and density part against m
    uv run experiments/rhfpsp/estimate.py linear           # u - l against the cutoff of the trial vector
    uv run experiments/rhfpsp/estimate.py direct           # u - l against Ecut for the lower bound of rhf-3d.md
    uv run experiments/rhfpsp/estimate.py density          # how far the density still moves with the k-grid
    uv run experiments/rhfpsp/estimate.py mismatch         # density term when rho comes from a lower cutoff
    uv run experiments/rhfpsp/estimate.py lowest           # b(a) from one Schur complement in the full space
    uv run experiments/rhfpsp/estimate.py exact 1000 30    # exact residual of a rounded Cholesky factor: size, bits
    uv run experiments/rhfpsp/estimate.py kpoint 40 4      # rehearsal of a checker at 4 k-points of the 40^3 grid, timed

Equation numbers are those of the note; a prime marks those of notes/rhf-kgrid-3d.md.

Energies in Ry, lengths in bohr. Reciprocal vectors are integer triples, all even or all odd, in units of 2 pi/a (fcc).
"""
import importlib.util
import os
import sys
import time
from itertools import product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import warnings

import numpy as np
import scipy.fft as sf
import scipy.linalg as sl
from flint import fmpz_mat, fmpz_poly
from scipy.sparse.linalg import LinearOperator, lobpcg

warnings.filterwarnings("ignore", message="Exited", category=UserWarning)      # lobpcg stops one step late at loose tolerances

# Z, r_loc, C1, C2 in Hartree atomic units: Hartwigsen, Goedecker and Hutter (1998), table I, digits of the CP2K file
# GTH_POTENTIALS (entry He GTH-PADE-q2, no nonlocal projectors).
HELIUM = (2, 0.2, -9.11202340, 1.69836797)
A_HE = 7.4
R_CUT = 30.0        # 1/bohr: V and rho are cut off here
NU = 0.625          # Ry: lower bound asked for on the complement of the trial vector
# a and b of (3)', b rounded up from `lowest`
A_B = ((0.15, 0.61), (0.25, 0.95), (0.35, 1.48), (0.45, 2.24), (0.55, 3.35), (0.65, 5.0))


def v_loc(K, omega, psp):
    """Fourier coefficient in Ry (twice the Hartree value) at |K| > 0 in 1/bohr."""
    Z, r, c1, c2 = psp
    x2 = (K * r)**2
    return 2 / omega * np.exp(-x2 / 2) * (-4 * np.pi * Z / K**2 + (2 * np.pi)**1.5 * r**3 * (c1 + c2 * (3 - x2)))


def ball(radius2, k=(0, 0, 0)):
    """All triples G of the reciprocal lattice with |k+G|^2 <= radius2, sorted by |k+G|."""
    n = int(radius2**0.5 + max(map(abs, k))) + 1
    r = np.arange(-n, n + 1)
    out = []
    for parity in (0, 1):
        q = r[(r & 1) == parity]
        G = np.stack(np.meshgrid(q, q, q, indexing="ij"), -1).reshape(-1, 3)
        out.append(G[((G + np.array(k, float))**2).sum(1) <= radius2])
    G = np.concatenate(out)
    return G[np.argsort(((G + np.array(k, float))**2).sum(1), kind="stable")]


def grid(m):
    """One k per orbit of the m x m x m grid under the 48 cubic operations, shortest representatives, and orbit sizes."""
    B = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])
    near = ball(12.1)
    seen = {}
    for c in product(range(m), repeat=3):
        k = B @ np.array(c)                                                   # times 1/m
        images = np.sort(abs(k + m * near), axis=1)[:, ::-1]
        size = (images**2).sum(1)
        best = min(map(tuple, images[size == size.min()].tolist()))
        seen[best] = seen.get(best, 0) + 1
    ks = sorted(seen)
    return [tuple(x / m for x in k) for k in ks], np.array([seen[k] for k in ks])


class Crystal:
    """fcc, one atom per cell, N = 1. Ecut in Ry. rho is cut off at |G|^2 <= rho_cut (Ry), by default 4 Ecut."""

    def __init__(self, a=A_HE, psp=HELIUM, ecut=100, rho_cut=None):
        self.a, self.psp, self.ecut, self.N = a, psp, ecut, 1
        self.unit, self.kappa, self.omega = (2 * np.pi / a)**2, 8 / (np.pi * a), a**3 / 4
        self.rho_cut = rho_cut or 4 * ecut
        # Primitive FFT box. (H psi)_G is exact for |G| up to the cutoff, and the density is free of aliasing
        reach = max(2 * (ecut / self.unit)**0.5, (self.rho_cut / self.unit)**0.5)
        self.L = sf.next_fast_len(int(2 * reach / 2**0.5) + 5, real=True)
        n = np.fft.fftfreq(self.L, 1 / self.L).astype(int)
        n1, n2, n3 = np.meshgrid(n, n, n, indexing="ij")
        self.G2 = (-n1 + n2 + n3)**2 + (n1 - n2 + n3)**2 + (n1 + n2 - n3)**2
        # Only G in the ball that the box holds without wrap-around
        self.inside = self.G2 <= reach**2 + 1e-9
        safe = np.where(self.G2 == 0, 1, self.G2)
        self.V = np.where(self.inside & (self.G2 > 0), v_loc((self.unit * safe)**0.5, self.omega, psp), 0)
        self.inv = np.where(self.G2 > 0, 1 / safe, 0)
        self.rho = 2.0 * np.exp(-self.unit * self.G2 / 6)
        self.crop()

    def crop(self):
        self.rho = np.where(self.unit * self.G2 <= self.rho_cut + 1e-9, self.rho, 0)
        self.rho[0, 0, 0] = 2

    def index(self, G):
        """Position of triples in the flat box: n = (y+z, x+z, x+y)/2."""
        n = np.stack([G[:, 1] + G[:, 2], G[:, 0] + G[:, 2], G[:, 0] + G[:, 1]], 1) // 2 % self.L
        return (n[:, 0] * self.L + n[:, 1]) * self.L + n[:, 2]

    @property
    def W(self):
        return self.V + self.kappa * self.rho * self.inv

    def dual2(self, x):
        """D(x, x) for coefficients in the box."""
        return self.kappa * (x**2 * self.inv).sum()

    def real_space(self, F):
        return sf.fftn(F, workers=2).real

    def density(self, G, v):
        """Fourier coefficients of 2 |psi|^2 for the state with real coefficients v on the waves G, v of any length.
        For k != 0 psi(r) is complex, although v is real: |psi|^2, not psi^2. The coefficient at G = 0 is the number of electrons."""
        f = np.zeros(self.L**3)
        f[self.index(G)] = v / np.linalg.norm(v)
        out = 2 * sf.ifftn(abs(sf.fftn(f.reshape((self.L,) * 3), workers=2))**2, workers=2).real
        if not abs(out[0, 0, 0] - 2) < 1e-9:
            raise RuntimeError(f"the density of a state holds {out[0, 0, 0]:.6f} electrons per cell, not 2")
        return out

    def solve(self, k, W_r, count=1, start=None, tol=1e-8, kinetic=1.0):
        """Lowest levels of kinetic * D_k^2 + W in the plane waves up to ecut."""
        G = ball(self.ecut / self.unit, k)
        at, T = self.index(G), kinetic * self.unit * ((G + np.array(k))**2).sum(1)
        L = self.L

        def apply(X):
            X = X.reshape(len(G), -1)
            out = np.empty_like(X)
            for j in range(X.shape[1]):
                f = np.zeros(L**3)
                f[at] = X[:, j]
                out[:, j] = T * X[:, j] + sf.ifftn(sf.fftn(f.reshape(L, L, L), workers=2) * W_r, workers=2).real.ravel()[at]
            return out

        H = LinearOperator((len(G),) * 2, matvec=apply, matmat=apply, dtype=float)
        pre = LinearOperator((len(G),) * 2, matvec=lambda x: x / (T.reshape(-1, *[1] * (x.ndim - 1)) + 3),
                             matmat=lambda x: x / (T[:, None] + 3), dtype=float)
        block = count + 3
        if start is None or len(start) != len(G):
            start = np.random.default_rng(1).normal(size=(len(G), block)) / (1 + T[:, None])**2
            start[:block, :block] += np.eye(block)
            start[:, 0] = 1 / (1 + T)**2
        e, U = lobpcg(H, start, M=pre, tol=tol, maxiter=200, largest=False)
        order = np.argsort(e)
        return G, T, e[order], U[:, order]

    def scf(self, m=4, tol=1e-7, log=None):
        self.ks, self.sizes = grid(m)
        weight, U = self.sizes / self.sizes.sum(), [None] * len(self.ks)
        shells = np.unique(self.G2)
        for step in range(40):
            W_r = self.real_space(self.W)
            new, level = np.zeros_like(self.V), 0.0
            self.states = []
            for i, k in enumerate(self.ks):
                G, T, e, U[i] = self.solve(k, W_r, start=U[i], tol=max(1e-8, 10**(-3.0 - step)))
                new += weight[i] * self.density(G, U[i][:, 0])
                level += weight[i] * e[0]
                self.states.append((G, T, e, U[i]))
            new = self.symmetrise(new)
            diff = np.where(self.inside, new, 0) - self.rho
            miss = 0.5 * self.dual2(np.where(self.unit * self.G2 <= self.rho_cut, diff, 0))
            self.lower = 2 * level - 0.5 * self.dual2(self.rho)              # with exact levels of the cut-off matrix
            self.energy = self.lower + 0.5 * self.dual2(diff)
            if log:
                log(f"   step {step}: E {self.energy:.8f}, density term {miss:.1e}")
            if miss < tol:
                break
            self.rho = self.rho + 0.7 * diff
            self.crop()
        self.levels = np.array([s[2][:2] for s in self.states])
        return self

    def symmetrise(self, F):
        """Average over the 48 operations, by orbits of |n| sorted."""
        if not hasattr(self, "orbit"):
            n = np.fft.fftfreq(self.L, 1 / self.L).astype(int)
            n1, n2, n3 = np.meshgrid(n, n, n, indexing="ij")
            G = np.sort(abs(np.stack([-n1 + n2 + n3, n1 - n2 + n3, n1 + n2 - n3], -1).reshape(-1, 3)), axis=1)
            b = 4 * self.L
            _, self.orbit, self.orbit_size = np.unique((G[:, 0] * b + G[:, 1]) * b + G[:, 2], return_inverse=True, return_counts=True)
        return (np.bincount(self.orbit, F.ravel()) / self.orbit_size)[self.orbit].reshape(F.shape)


# --- the self-consistent potential in other boxes, and what the k-grid bounds ask for -------------------------------------

def moved(c, ecut):
    """The potential of c, cut off at R_CUT, in a box in which (W psi)_G is exact wherever it is not zero."""
    d = Crystal(c.a, c.psp, ecut, (ecut**0.5 + R_CUT)**2)
    n = np.argwhere(c.unit * c.G2 <= min(R_CUT**2, c.rho_cut))
    n = np.where(n > c.L // 2, n - c.L, n)
    d.rho = np.zeros_like(d.V)
    d.rho[tuple((n % d.L).T)] = c.rho[tuple((n % c.L).T)]
    d.V = np.where(d.unit * d.G2 <= R_CUT**2, d.V, 0)
    return d


class Problem:
    """The attributes used by the bounds in ../rhf1k/estimate3d.py."""
    N = 1

    def __init__(self, c, top):
        self.unit, self.kappa, self.ab = c.unit, c.kappa, A_B
        self.mu, self.g = (top + NU) / 2, (NU - top) / 2
        R = np.array([v for v in product(range(-9, 10), repeat=3) if sum(v) % 2 == 0 and any(v)])
        self.R = c.a / 2 * np.sqrt((R**2).sum(1))
        self.cs = [(t, self.c_w(t)) for t in (0.25, 0.5, 1, 2, 4, 8)]

    def cover(self, m):
        return 5**0.5 / 2 * self.unit**0.5 / m

    def lattice_sum(self, x):
        return np.exp(-x * self.R).sum()

    def c_w(self, t, r=30):
        """(13)' at k = 0, with the tail of the lattice sum as a plain integral."""
        K, best = ball(r * r), 0
        f = np.zeros((2 * r + 8,) * 3)
        f[tuple(K.T)] = 1 / (self.unit * (K**2).sum(1) + t)
        for G in ((0, 0, 0), (1, 1, 1), (2, 0, 0)):
            L = f[tuple(K.T)] @ f[tuple((K + np.array(G)).T)] + np.pi / r / self.unit**2
            best = max(best, self.kappa * L / (sum(x * x for x in G) or 8))
        return best**0.5


def bounds():
    path = Path(__file__).parents[1] / "rhf1k" / "estimate3d.py"
    spec = importlib.util.spec_from_file_location("estimate3d", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# --- pieces of a checker, in floats except where it says exact ------------------------------------------------------------

def weighted(r2, T, rho, nu, ab):
    """(6): the smallest sum |r_K|^2 / A_K over sigma and a, A = sigma (a T - b) + (1 - sigma) nu - rho."""
    best = np.inf
    for (a, b), sigma in product(ab, np.linspace(0.02, 1, 50)):
        A = sigma * (a * T - b) + (1 - sigma) * nu - rho
        if A.min() > 0:
            best = min(best, (r2 / A).sum())
    return best


def tail_bound(psp, a, R):
    """(2): bound on the sum of |V_G| over |G| > R (1/bohr), from an integral over the Voronoi cells."""
    Z, r, c1, c2 = psp
    c = 5**0.5 / 2 * 2 * np.pi / a                                            # covering radius of the reciprocal lattice
    s = np.linspace(R - 2 * c, R + 30 / r, 200001)                            # |y| - c
    x2 = (s * r)**2
    f = 2 * np.exp(-x2 / 2) * (4 * np.pi * Z / s**2 + (2 * np.pi)**1.5 * r**3 * (abs(c1 + 3 * c2) + abs(c2) * x2))
    return np.trapezoid(4 * np.pi * (s + c)**2 * f, s) / (2 * np.pi)**3


def exact_product(X):
    """X X^T for a matrix of Python integers or int64, exactly, as an object array."""
    n = len(X)
    M = fmpz_mat(*X.shape, X.ravel().tolist())
    return np.array([int(x) for x in (M * M.transpose()).entries()], object).reshape(n, n)


def factor_residual(A, bits):
    """Infinity norm of A - L L^T, L a float Cholesky factor rounded to multiples of 2^-bits, product in exact integers.
    A holds Python integers and stands for A 2^-(2 bits). Returns inf when the factorisation breaks down."""
    try:
        L = sl.cholesky(A.astype(float) / 4.0**bits, lower=True)
    except np.linalg.LinAlgError:
        return np.inf
    P = exact_product(np.rint(L * 2.0**bits).astype(np.int64))
    return float(max(abs(P - A).sum(1))) / 4.0**bits


def split_product(X, half=15):
    """X X^T as p 4^half + q 2^half + r from BLAS products of integers below 2^53. Exact if the BLAS only multiplies and adds
    doubles, in any order. X holds integers in doubles."""
    hi = np.rint(X / 2.0**half)
    lo = X - hi * 2.0**half
    if not X.shape[1] * float(max(abs(hi).max(), abs(lo).max()))**2 < 2**53:            # not an assert: python -O drops those
        raise ValueError("the sums of products are not below 2^53")
    q = hi @ lo.T
    return hi @ hi.T, q + q.T, lo @ lo.T


def split_residual(A, bits=30):
    """factor_residual with split_product, for a float matrix A of multiples of 2^-(2 bits) below 2^(52 - bits)."""
    p, q, r = (x.astype(np.int64) for x in split_product(np.rint(sl.cholesky(A, lower=True) * 2.0**bits), bits // 2))
    top = np.rint(A * 2.0**bits)
    low = ((A - top / 2.0**bits) * 4.0**bits).astype(np.int64)
    R = (p - top.astype(np.int64)) * 2**bits + q * 2**(bits // 2) + r - low
    return float(abs(R).sum(1).max()) / 4.0**bits


def triples(n):
    """Primitive coordinates to integer triples."""
    return np.stack([-n[:, 0] + n[:, 1] + n[:, 2], n[:, 0] - n[:, 1] + n[:, 2], n[:, 0] + n[:, 1] - n[:, 2]], 1)


def convolve(G1, x1, G2, x2):
    """Exact convolution of two integer functions on the reciprocal lattice: triples and Python integers, zeros left out."""
    n1, n2 = (np.stack([G[:, 1] + G[:, 2], G[:, 0] + G[:, 2], G[:, 0] + G[:, 1]], 1) // 2 for G in (G1, G2))
    h1, h2 = int(abs(n1).max()), int(abs(n2).max())
    N = 2 * (h1 + h2) + 1
    polys = []
    for n, h, x in ((n1, h1, x1), (n2, h2, x2)):
        dense = np.zeros((2 * h + 1) * N * N, np.int64)
        dense[((n[:, 0] + h) * N + n[:, 1] + h) * N + n[:, 2] + h] = x
        polys.append(fmpz_poly(dense.tolist()))
    out = np.array((polys[0] * polys[1]).coeffs(), object)
    at = np.flatnonzero(out != 0)
    return triples(np.stack([at // N // N, at // N % N, at % N], 1) - (h1 + h2)), out[at]


def block(d, P, Q):
    """The matrix W_{K - K'} between two lists of plane waves."""
    F, out = d.W.ravel(), np.empty((len(P), len(Q)))
    for i, K in enumerate(P):
        out[i] = F[d.index(K - Q)]
    return out


def complement_count(d, k, G, v, nu, ab=A_B, ecut=30, far=300, c=2.0):
    """(7), (8): a lower bound on the lowest level of H_k + c v v^T - nu, from the Schur complement on the plane waves up to
    ecut (Ry), exact products and an exact Cholesky residual. The plane waves above `far` enter through a Frobenius norm."""
    bits, wbits = 28, 16
    waves = ball(far / d.unit, k)
    T = d.unit * ((waves + np.array(k))**2).sum(1)
    n = int((T <= ecut).sum())
    dense = np.zeros(d.L**3)
    dense[d.index(G)] = v
    x = dense[d.index(waves)]
    W = block(d, waves[:n], waves)
    B = np.rint((W + c * np.outer(x[:n], x)) * 2.0**bits)
    a, b = max((a, b) for a, b in ab if a * ecut - b - nu > 0)
    D = a * T[n:] - b - nu
    w = np.ceil(2.0**wbits / np.sqrt(D))                                      # rounded up, so the coupling is not too small
    S = B[:, :n].astype(np.int64).astype(object) * 2**(bits + 2 * wbits) - exact_product((B[:, n:] * w).astype(np.int64))
    for i in range(n):
        S[i, i] += int((T[i] - nu) * 2.0**40) * 2**(2 * bits + 2 * wbits - 40)
    S = S // 2**(2 * bits + 2 * wbits - 60)                                   # multiples of 2^-60
    missing = max(0, n * (d.W**2).sum() - (W**2).sum())**0.5 + c * np.sqrt(max(0, 1 - x @ x))
    loss = missing**2 / (a * far - b - nu) + 2.0**-(bits + 1) * len(waves)
    s = sl.eigvalsh(S.astype(float) / 2.0**60, subset_by_index=[0, 0])[0] - 1e-4
    for i in range(n):
        S[i, i] -= int(s * 2.0**60)
    return s - factor_residual(S, 30) - loss, loss, n, len(w)


# --- tables ---------------------------------------------------------------------------------------------------------------

def potential():
    c = Crystal(ecut=50)
    print(f"unit {c.unit:.6f} Ry, kappa {c.kappa:.6f}, cell volume {c.omega:.4f} bohr^3")
    for G2 in (3, 4, 8, 11, 100, 400, 800, 1200):
        K = (c.unit * G2)**0.5
        print(f"|G|^2 {G2:5}  |G| {K:6.2f} 1/bohr  V_G {v_loc(K, c.omega, c.psp):+.3e} Ry")
    Z, r, c1, c2 = c.psp
    drop = 2 * 2 / c.omega * (2 * np.pi * Z * r**2 + (2 * np.pi)**1.5 * r**3 * (c1 + 3 * c2))
    print(f"dropped at G = 0: {drop:+.6f} Ry per cell")
    G = ball(46**2 / c.unit)[1:]
    K = (c.unit * (G**2).sum(1))**0.5
    V = abs(v_loc(K, c.omega, c.psp))
    L0 = (1 / (c.unit * (ball(2500)**2).sum(1) + 1)**2).sum() + np.pi / 50 / c.unit**2
    print("R (1/bohr), sum_{|G|>R} |V_G|, its bound (2), relative form with t = 1")
    for R in (15, 20, 24, 26, 28, 30, 32, 34):
        print(f"{R:5} {V[K > R].sum():11.2e} {tail_bound(c.psp, c.a, R):11.2e} {(L0 * (V[K > R]**2).sum())**0.5:11.2e}")


def energy():
    for ecut in map(int, sys.argv[2:]):
        t = time.time()
        c = Crystal(ecut=ecut).scf(2)
        print(f"{ecut} Ry, {len(c.states[0][0])} waves, box {c.L}: E {c.energy:.7f}, levels {c.levels[:, 0].min():.5f} to "
              f"{c.levels[:, 0].max():.5f}, next {c.levels[:, 1].min():.5f}, sum|W| {abs(c.W).sum():.2f} ({time.time() - t:.0f}s)",
              flush=True)


def constants():
    c = Crystal(ecut=200).scf(4, tol=1e-6)
    low, top, up = c.levels[:, 0].min(), c.levels[:, 0].max(), c.levels[:, 1].min()
    print(f"4x4x4 grid, 200 Ry: E {c.energy:.6f}, occupied {low:.4f} to {top:.4f}, next {up:.4f}, gap {up - top:.4f}")
    e3, p = bounds(), Problem(c, top)
    print(f"mu {p.mu:.4f}, g {p.g:.4f} (the second level is only asked to be >= {NU})")
    print("a, b, largest |zeta|: " + "; ".join(f"{a} {b} {e3.reach(p, a, b):.4f}" for a, b in p.ab))
    print("t, c_w: " + "; ".join(f"{t} {x:.3f}" for t, x in p.cs))
    print(f"alpha^2/2 over u - l from (9)': {e3.alpha(p, 1e-6)**2 / 2e-6:.0f}")
    losses = (4e-6, 2e-6, 1e-6, 5e-7)
    print("m, orbits, 4A, 2B^2, whole width (11)' for <u-l> = " + ", ".join(map(str, losses)))
    for m in (28, 32, 34, 36, 37, 38, 39, 40, 41, 42, 44, 48):
        A, B = e3.energy_part(p, m)[0], e3.density_part(p, m)
        print(f"{m} {e3.orbits(m, True)} {4 * A:.1e} {2 * B * B:.1e}  "
              + " ".join(f"{4 * A + (e3.alpha(p, e) + 2 * B)**2 / 2 + 2 * e:.1e}" for e in losses), flush=True)


def linear():
    c = Crystal(ecut=200).scf(4, tol=1e-6)
    print("cutoff of the trial vector, waves, <u>, <u-l> from (6), from Temple's inequality")
    for ecut in (200, 300, 400, 500, 600):
        d, total = moved(c, ecut), 0
        W_r = d.real_space(d.W)
        for k, w in zip(*grid(2)):
            G, T, e, U = d.solve(k, W_r, tol=1e-6)
            f = np.zeros(d.L**3)
            f[d.index(G)] = U[:, 0] / np.linalg.norm(U[:, 0])
            far = ball((ecut**0.5 + R_CUT)**2 / d.unit * 0.99, k)
            at, T = d.index(far), d.unit * ((far + np.array(k))**2).sum(1)
            r = sf.ifftn(sf.fftn(f.reshape(d.V.shape), workers=2) * W_r, workers=2).real.ravel()[at] + T * f[at]
            u = r @ f[at]
            r -= u * f[at]
            total += np.array([u, weighted(r * r, T, u, NU, A_B), r @ r / (NU - u)]) * w / 8
        print(f"{ecut} {len(G)} {total[0]:.8f} {total[1]:.1e} {total[2]:.1e}", flush=True)


def direct():
    """S of rhf-3d.md evaluated on the part of one long vector below Ecut. That is a Rayleigh quotient of S, so the true loss
    of that lower bound is at least this large."""
    d, losses = moved(Crystal(ecut=200).scf(4, tol=1e-6), 550), {}
    s, W_r = abs(d.W).sum(), d.real_space(d.W)
    for k, w in zip(*grid(2)):
        G, T, e, U = d.solve(k, W_r, tol=1e-6)
        v, at = U[:, 0] / np.linalg.norm(U[:, 0]), d.index(G)
        for ecut in (60, 100, 150, 200, 250, 300, 400):
            P = T <= ecut
            f = np.zeros(d.L**3)
            f[at[P]] = v[P]
            x = sf.ifftn(sf.fftn(f.reshape(d.V.shape), workers=2) * W_r, workers=2).real.ravel()[at][~P]
            Ds = [T[~P] - s - e[0]] + [a * T[~P] - b - e[0] for a, b in A_B]
            pay = [((x * x / D).sum() + x @ v[~P]) / (v[P] @ v[P]) if D.min() > 0 else np.inf for D in Ds]
            losses[ecut] = losses.get(ecut, 0) + np.array([pay[0], min(pay[1:])]) * w / 8
    print("Ecut, waves, <lambda_1 - l> with sum|W| on Q, with (3)' on Q")
    for ecut, x in losses.items():
        print(f"{ecut} {len(ball(ecut / d.unit))} {x[0]:.1e} {x[1]:.1e}", flush=True)


def density():
    """Half the squared dual distance between the self-consistent densities of two grids, at 80 Ry."""
    old = None
    for m in (2, 4, 6, 8):
        c = Crystal(ecut=80).scf(m, tol=1e-9)
        change = "" if old is None else f", density term against the grid before {0.5 * c.dual2(c.rho - old):.1e}"
        print(f"m {m}, {len(c.ks)} orbits: E {c.energy:.7f}{change}", flush=True)
        old = c.rho


def mismatch():
    """The density term when rho was iterated at a lower cutoff than the trial vectors, on the same 4x4x4 grid."""
    for ecut in (120, 200, 300):
        c = Crystal(ecut=ecut).scf(4, tol=1e-9)
        d = moved(c, 600)
        W_r, new = d.real_space(d.W), np.zeros_like(d.V)
        for k, w in zip(c.ks, c.sizes / c.sizes.sum()):
            G, T, e, U = d.solve(k, W_r, tol=1e-5)
            new += w * d.density(G, U[:, 0])
        diff = np.where(d.inside, d.symmetrise(new) - d.rho, 0)
        print(f"rho from {ecut} Ry: density term {0.5 * d.dual2(diff):.1e}", flush=True)


def lowest():
    d = moved(Crystal(ecut=120).scf(4, tol=1e-6), 300)
    s, W_r, waves = abs(d.W).sum(), d.real_space(d.W), ball(450 / d.unit)
    T = d.unit * (waves**2).sum(1)
    for ecut in (90, 120):
        n = int((T <= ecut).sum())
        B = block(d, waves[:n], waves)
        for a, _ in A_B:
            if (1 - a) * ecut <= s:
                continue
            true = b = -d.solve((0, 0, 0), W_r, tol=1e-4, kinetic=1 - a)[2][0]
            for _ in range(3):                                                # b = -(lowest level of S(b))
                S = B[:, :n] + np.diag((1 - a) * T[:n]) - (B[:, n:] / ((1 - a) * T[n:] - s + b)) @ B[:, n:].T
                b = -sl.eigvalsh(S, subset_by_index=[0, 0])[0]
            print(f"Ecut {ecut}, {n} waves, a {a}: b {true:.4f} at 300 Ry, {b:.4f} from S", flush=True)


def exact():
    n, bits = map(int, sys.argv[2:4])
    c = Crystal(ecut=60)
    G = ball(1e3)[:n]
    K2 = c.unit * ((G[:, None] - G[None])**2).sum(-1)
    A = np.where(K2 > 0, v_loc(np.maximum(K2, 1e-9)**0.5, c.omega, c.psp), 0) + np.diag(c.unit * (G**2).sum(1))
    A -= (sl.eigvalsh(A, subset_by_index=[0, 0])[0] - 0.05) * np.eye(n)
    A = np.rint(A * 2.0**40) / 2.0**40
    if bits == 30:
        t = time.process_time()
        x = split_residual(A)
        print(f"n {n}, 30 bits, BLAS on split integers: |R| {x:.1e}, {time.process_time() - t:.1f} CPU s", flush=True)
    integers = (A * 2.0**40).astype(np.int64).astype(object) * 2**(2 * bits - 40)
    t = time.process_time()
    x = factor_residual(integers, bits)
    print(f"n {n}, {bits} bits, fmpz_mat: |R| {x:.1e}, {time.process_time() - t:.1f} CPU s with conversions")


def kpoint(trial=600):
    m, count = map(int, sys.argv[2:4])
    d = moved(Crystal(ecut=120).scf(4, tol=1e-6), trial)
    W_r, near = d.real_space(d.W), ball(R_CUT**2 / d.unit)
    W_int = np.rint(d.W.ravel()[d.index(near)] * 2.0**40).astype(np.int64)
    ks, _ = grid(m)
    print(f"{len(ks)} orbits")
    some = [ks[i] for i in np.random.default_rng(3).choice(len(ks), count - 1, replace=False)]
    for k in [(0.5, 0.5, 0.5)] + some:                                        # L, where the second level is lowest (m even)
        clock = [time.process_time()]
        G, T, e, U = d.solve(k, W_r, tol=1e-5, count=0)
        v = np.rint(U[:, 0] * 2.0**32).astype(np.int64)
        norm = float(sum(int(x)**2 for x in v))**0.5
        clock.append(time.process_time())
        far, x = convolve(G, v, near, W_int)
        T = d.unit * ((far + np.array(k))**2).sum(1)
        f = np.zeros(d.L**3)
        f[d.index(G)] = v / norm
        f = f[d.index(far)]
        r = x.astype(float) / 2.0**40 / norm + T * f
        u = r @ f
        loss = weighted((r - u * f)**2, T, u, NU, A_B)
        clock.append(time.process_time())
        convolve(G, v, -G, v)                                                 # the density
        clock.append(time.process_time())
        s, tail, n, q = complement_count(d, k, G, v / norm, NU)
        clock.append(time.process_time())
        print(f"k {np.round(k, 3)}: u {u:.6f}, u-l {loss:.1e}; count {n} waves, {q} coupled, margin {s:.4f} after {tail:.1e} "
              "for the tail; CPU s: solve {:.1f}, residual {:.1f}, density {:.1f}, count {:.1f}, all {:.1f}".format(
                  *np.diff(clock), clock[-1] - clock[0]), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
