# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float estimates for notes/crystal-screening.md: what a certificate would cost for crystals with more than one band.
NOTHING HERE IS A PROOF, and nothing here is a certificate. PLAN.md says what is computed and why.

    uv run experiments/rhfscreen/estimate.py fcc              # test: fcc helium must come back; run it first
    uv run experiments/rhfscreen/estimate.py lih              # test: LiH must come back (two atoms, two bands)
    uv run experiments/rhfscreen/estimate.py table he-hcp     # stage 1 for one crystal of CRYSTALS
    uv run experiments/rhfscreen/estimate.py converge he-hcp  # the gap at other grids and cutoffs
    uv run experiments/rhfscreen/estimate.py constants he-hcp # stage 2: gap, b(a), c_w; then, with cutoffs in Ry:
    ... loss he-hcp 400 600;  size he-hcp;  rehearse he-hcp 20 600 0.5;  verdict he-hcp;  gaps he-hcp
Each writes its section of results.toml. A prime marks equations of notes/rhf-kgrid-3d.md; (6N) and (8N) are the forms of
notes/rhf-block-kpoint.md. Energies in Ry, lengths in bohr, K in 1/bohr. k and G are in units of the reciprocal basis B.
"""
import importlib.util
import math
import os
import sys
import time
import tomllib
from itertools import product
from pathlib import Path


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


HERE = Path(__file__).parent
lih = load("rhflih_estimate", HERE.parent / "rhflih" / "estimate.py")
block = load("rhfblock_kpoint", HERE.parent / "rhfblock" / "kpoint.py")
import numpy as np
import scipy.fft as sf
import scipy.linalg as sl
from flint import fmpz_mat
from scipy.sparse.linalg import LinearOperator, lobpcg
from scipy.spatial import Voronoi

base, e3, q = lih.base, lih.e3, block.q
R_CUT = base.R_CUT
THREADS = int(os.environ["OPENBLAS_NUM_THREADS"])                             # set to 2 by ../rhfpsp if it is not set
HE = (2, 0.2, (-9.11202340, 1.69836797, 0.0, 0.0))                             # GTH-PADE-q2, as in ../rhfpsp
H = lih.H
BOND = 0.7414 / 0.529177210903                                                 # H2, r_e, NIST CCCBDB
AVOGADRO, BOHR_CM = 6.02214076e23, 0.529177210903e-8
V_H2 = 23.00 / AVOGADRO / BOHR_CM**3                                           # per molecule, Ishmaev et al. (1983), hcp para-H2
A_RANGE = np.array([0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8])
TS = (0.25, 0.5, 1, 2, 4, 8)
lih.OUT = OUT = HERE / "results.toml"                                          # `save` of ../rhflih writes here from now on


# --- structures: rows of A are the primitive vectors, atoms are (pseudopotential, fractional position) ------------------------

def fcc(a):
    return a / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)


def hcp(volume, molecule=False):
    """Ideal c/a. Sites at +-(1/3, 2/3, 1/4): the origin is the inversion centre midway between them, not an atom."""
    a = (volume / 2**0.5)**(1 / 3)                                             # V = sqrt(3)/2 a^2 c, c = sqrt(8/3) a
    c = (8 / 3)**0.5 * a
    A = np.array([[a, 0, 0], [-a / 2, 3**0.5 / 2 * a, 0], [0, 0, c]])
    sites = [s * np.array([1 / 3, 2 / 3, 1 / 4]) for s in (1, -1)]
    if not molecule:
        return A, [(HE, x) for x in sites], 2
    u = np.array([0, 0, BOND / 2 / c])
    return A, [(H, x + s * u) for x in sites for s in (1, -1)], 2


def pa3(volume):
    a = volume**(1 / 3)
    u = BOND / 2 / 3**0.5 / a
    sites = (((0, 0, 0), (1, 1, 1)), ((0, .5, .5), (1, 1, -1)), ((.5, 0, .5), (-1, 1, 1)), ((.5, .5, 0), (1, -1, 1)))
    return a * np.eye(3), [(H, np.array(x) + s * u * np.array(d)) for x, d in sites for s in (1, -1)], 4


CRYSTALS = {
    "he-fcc": lambda: (fcc(base.A_HE), [(HE, np.zeros(3))], 1),
    "lih": lambda: (fcc(lih.A_LIH), [(H, np.zeros(3)), (lih.LI, np.full(3, 0.5))], 2),
    "he-hcp": lambda: hcp(2 * base.A_HE**3 / 4),
    "h2-pa3": lambda: pa3(4 * V_H2),
    "h2-pa3-half": lambda: pa3(2 * V_H2),
    "h2-hcp": lambda: hcp(2 * V_H2, True),
    "h2-hcp-half": lambda: hcp(V_H2, True),
}


def operations(A, atoms):
    """All (R, t) with x -> x R + t (fractional rows) mapping the crystal to itself; R integer. The entries of R are searched in
    -1, 0, 1, enough for the reduced bases above; the number of operations found is checked by the caller."""
    metric, same = A @ A.T, lambda x, y: np.abs((x - y + 0.5) % 1 - 0.5).max() < 1e-7
    rows = [np.array(v) for v in product((-1, 0, 1), repeat=3)]
    rows = [[v for v in rows if abs(v @ metric @ v - metric[i, i]) < 1e-7] for i in range(3)]
    kinds, out = [atom[0] for atom in atoms], []
    for R in map(np.array, product(*rows)):
        if np.abs(R @ metric @ R.T - metric).max() > 1e-7:
            continue
        images = [x @ R for _, x in atoms]
        for psp, x in atoms:
            t = x - images[0]
            if psp == kinds[0] and all(any(k == p and same(y + t, z) for p, z in atoms) for k, y in zip(kinds, images)):
                out.append((R, (t + 1e-9) % 1 - 1e-9))
                break
    if not any((R == -np.eye(3)).all() and np.abs(t).max() < 1e-7 for R, t in out):
        raise ValueError("the origin is not an inversion centre: the coefficients would not be real")
    return out


def images(ops, shape):
    """For every operation the flat indices of the images of the grid points c/shape."""
    c, m = np.indices(shape).reshape(3, -1), np.array(shape)
    for R, _ in ops:
        step = R * m[:, None] / m[None]
        if np.abs(step - np.rint(step)).max() > 1e-9:
            raise ValueError("the grid does not have the symmetry of the crystal")
        n = np.rint(step).astype(int) @ c % m[:, None]
        yield (n[0] * m[1] + n[1]) * m[2] + n[2]


def grid(ops, shape):
    """One k per orbit of the grid (fractional, each coordinate in (-1/2, 1/2]) and the orbit sizes."""
    least = np.arange(math.prod(shape))
    for image in images(ops, shape):
        least = np.minimum(least, image)
    first, sizes = np.unique(least, return_counts=True)
    k = np.stack(np.unravel_index(first, shape), 1) / np.array(shape)
    return [tuple(float(x) for x in y) for y in np.where(k > 0.5, k - 1, k)], sizes


def orbits(ops, shape):
    """Burnside's lemma: the mean number of fixed points."""
    n = math.prod(shape)
    total = sum(int((image == np.arange(n)).sum()) for image in images(ops, shape))
    if total % len(ops):
        raise ValueError("the operations do not form a group")
    return total // len(ops)


# --- plane waves ------------------------------------------------------------------------------------------------------------

class Crystal:
    """`Crystal` and `LiH` of ../rhfpsp and ../rhflih for any lattice and any atoms with an inversion centre at the origin."""

    def __init__(self, A, atoms, N, ecut, rho_cut=None):
        self.A, self.atoms, self.N, self.ecut = A, atoms, N, ecut
        self.B, self.omega = 2 * np.pi * np.linalg.inv(A).T, abs(np.linalg.det(A))
        self.kappa, self.rho_cut, self.ops = 8 * np.pi / self.omega, rho_cut or 4 * ecut, operations(A, atoms)
        reach = max(2 * ecut**0.5, self.rho_cut**0.5)
        self.shape = tuple(sf.next_fast_len(int(2 * reach * x) + 5, real=True) for x in np.linalg.norm(A, axis=1) / (2 * np.pi))
        n = np.stack(np.meshgrid(*(np.fft.fftfreq(L, 1 / L) for L in self.shape), indexing="ij"), -1)
        self.G2 = ((n @ self.B)**2).sum(-1)
        self.inside = self.G2 <= reach**2 * (1 + 1e-12)
        safe = np.where(self.G2 == 0, 1, self.G2)
        self.inv = np.where(self.G2 > 0, 1 / safe, 0)
        self.V, self.rho = np.zeros(self.shape), np.zeros(self.shape)
        for psp in dict.fromkeys(a[0] for a in atoms):
            S = sum(np.exp(-2j * np.pi * (n @ x)) for p, x in atoms if p == psp)
            if np.abs(S.imag[self.inside]).max() > 1e-10:
                raise ValueError("structure factor not real: wrong origin")
            self.V += lih.v_loc(safe**0.5, self.omega, psp) * S.real
            self.rho += psp[0] * S.real * np.exp(-self.G2 / 6)
        self.V = np.where(self.inside & (self.G2 > 0), self.V, 0)
        self.crop()

    def crop(self):
        self.rho = np.where(self.G2 <= self.rho_cut * (1 + 1e-12), self.rho, 0)
        self.rho[0, 0, 0] = 2 * self.N

    def index(self, n):
        n = np.asarray(n) % np.array(self.shape)
        return (n[:, 0] * self.shape[1] + n[:, 1]) * self.shape[2] + n[:, 2]

    def ball(self, energy, k=(0, 0, 0)):
        """All G with |k+G|^2 <= energy, sorted, and these squares."""
        top = (energy**0.5 * np.linalg.norm(self.A, axis=1) / (2 * np.pi) + np.abs(k)).astype(int) + 1
        n = np.stack(np.meshgrid(*(np.arange(-t, t + 1) for t in top), indexing="ij"), -1).reshape(-1, 3)
        T = (((n + np.array(k)) @ self.B)**2).sum(1)
        n, T = n[T <= energy], T[T <= energy]
        order = np.argsort(T, kind="stable")
        return n[order], T[order]

    @property
    def W(self):
        return self.V + self.kappa * self.rho * self.inv

    def dual2(self, x):
        return self.kappa * (x**2 * self.inv).sum()

    def real_space(self, F):
        return sf.fftn(F, workers=THREADS).real

    def times(self, W_r, at, x):
        """W x at the places `at`, x given in the flat box."""
        return sf.ifftn(sf.fftn(x.reshape(self.shape), workers=THREADS) * W_r, workers=THREADS).real.ravel()[at]

    def density(self, G, v):
        f = np.zeros(self.G2.size)
        f[self.index(G)] = v / np.linalg.norm(v)
        return 2 * sf.ifftn(abs(sf.fftn(f.reshape(self.shape), workers=THREADS))**2, workers=THREADS).real

    def symmetrise(self, F):
        """rho_G = mean over (R, t) of rho_{RG} e^{-2 pi i G t}; the phases must be +-1 wherever they count."""
        n = self.ball(self.rho_cut)[0]
        F, total = F.ravel(), np.zeros(len(n))
        for R, t in self.ops:
            total += F[self.index(n @ R.T)] * np.cos(2 * np.pi * (n @ t))
        out = np.zeros(F.size)
        out[self.index(n)] = total / len(self.ops)
        return out.reshape(self.shape)

    def solve(self, k, W_r, count=1, start=None, tol=1e-8, kinetic=1.0):
        """`solve` of ../rhfpsp: the lowest count + 3 levels of kinetic D_k^2 + W (the last ones less exact) and their vectors."""
        G, T = self.ball(self.ecut, k)
        at, T, size = self.index(G), kinetic * T, count + 3

        def apply(X):
            X = X.reshape(len(G), -1)
            out = np.empty_like(X)
            for j in range(X.shape[1]):
                f = np.zeros(self.G2.size)
                f[at] = X[:, j]
                out[:, j] = T * X[:, j] + self.times(W_r, at, f)
            return out

        op = LinearOperator((len(G),) * 2, matvec=apply, matmat=apply, dtype=float)
        pre = LinearOperator((len(G),) * 2, matvec=lambda x: x / (T.reshape(-1, *[1] * (x.ndim - 1)) + 3),
                             matmat=lambda x: x / (T[:, None] + 3), dtype=float)
        if start is None or start.shape != (len(G), size):
            start = np.random.default_rng(1).normal(size=(len(G), size)) / (1 + T[:, None])**2
            start[:size, :size] += np.eye(size)
        e, U = lobpcg(op, start, M=pre, tol=tol, maxiter=200, largest=False)
        order = np.argsort(e)
        return G, T, e[order], U[:, order]

    def scf(self, shape, tol=1e-9, log=print):
        self.ks, self.sizes = grid(self.ops, shape)
        weight, U = self.sizes / self.sizes.sum(), [None] * len(self.ks)
        for step in range(60):
            W_r, new, level, self.levels = self.real_space(self.W), np.zeros(self.shape), 0.0, []
            for i, k in enumerate(self.ks):
                G, _, e, U[i] = self.solve(k, W_r, self.N, U[i], max(1e-8, 10**(-3.0 - step)))
                new += weight[i] * sum(self.density(G, U[i][:, j]) for j in range(self.N))
                level += weight[i] * e[:self.N].sum()
                self.levels.append(e[:self.N + 1])
            diff = np.where(self.G2 <= self.rho_cut, self.symmetrise(new) - self.rho, 0)
            miss = 0.5 * self.dual2(diff)
            self.energy = 2 * level - 0.5 * self.dual2(self.rho) + miss
            log(f"   step {step}: E {self.energy:.8f}, density term {miss:.1e}", flush=True)
            if miss < tol:
                break
            self.rho = self.rho + 0.7 * diff
            self.crop()
        else:
            raise RuntimeError("the density did not converge")
        self.levels = np.array(self.levels)
        return self


def mesh(A, m, m3=None):
    """The k-grid m x m x m3: its shape."""
    return m, m, m3 or m


def third(A, m, ratio=None):
    """m3 for m: in proportion to the lengths of the reciprocal vectors, times `ratio`; m itself for equal lengths."""
    B = np.linalg.norm(np.linalg.inv(A), axis=0)
    return m if abs(B[2] / B[0] - 1) < 1e-9 else math.ceil((ratio or B[2] / B[0]) * m - 1e-9)


def ground(name, ecut, m):
    """The self-consistent crystal, its density kept in cache/."""
    path = HERE.parents[1] / "cache" / f"rhfscreen-{name}-{ecut}-{m}.npz"
    A, atoms, N = CRYSTALS[name]()
    c = Crystal(A, atoms, N, ecut)
    shape = mesh(A, m, third(A, m))
    if path.exists():
        z = np.load(path)
        c.rho, c.levels, c.energy = z["rho"], z["levels"], float(z["energy"])
        c.ks, c.sizes = grid(c.ops, shape)
    else:
        c.scf(shape)
        path.parent.mkdir(exist_ok=True)
        np.savez(path, rho=c.rho, levels=c.levels, energy=c.energy)
    return c


def moved(c, ecut):
    """V and rho cut at R_CUT, in a box in which (W psi)_G is exact wherever it is not zero."""
    d = Crystal(c.A, c.atoms, c.N, ecut, (ecut**0.5 + R_CUT)**2)
    n = c.ball(min(R_CUT**2, c.rho_cut))[0]
    d.rho = np.zeros(d.shape)
    d.rho.ravel()[d.index(n)] = c.rho.ravel()[c.index(n)]
    d.V = np.where(d.G2 <= R_CUT**2, d.V, 0)
    return d


def b_table(d, a_values):
    """b(a) of (3)' for each a: minus the lowest level of (1-a) D^2 + W at k = 0."""
    W_r, out, U = d.real_space(d.W), [], None
    for a in a_values:
        _, _, e, U = d.solve((0, 0, 0), W_r, 1, U, 1e-5, 1 - a)
        out.append(-e[0])
    return np.array(out)


# --- the k-grid bounds for any lattice ----------------------------------------------------------------------------------------

def covering_radius(B):
    """Largest distance from a point of space to the lattice of the rows of B: the farthest vertex of the Voronoi cell of 0."""
    n = np.array(list(product(range(-2, 3), repeat=3)))
    v = Voronoi(n @ B)
    cell = v.regions[v.point_region[len(n) // 2]]
    return np.linalg.norm(v.vertices[cell], axis=1).max()


def c_w(c, t, ks, r=16.0, count=59):
    """(13)': sup over G of sqrt(kappa L_k(G))/|G|, L_k(G) = sum over K = k + G' of 1/((K^2 + t)((K+G)^2 + t)), the largest over ks.
    Sum up to |K| = r with an integral for the rest; all G after the first `count` by L_k(G) <= L_k(0)."""
    shells, size = c.ball((3.01 * np.linalg.norm(c.B, axis=1).max())**2)
    near, size = shells[1:count + 1], size[1:count + 1]
    rest, best = c.ball(4 * size[-1])[1], 0.0
    rest = rest[len(near) + 1]
    for k in ks:
        n, T = c.ball(r * r, k)
        top = np.abs(n).max(0) + np.abs(near).max(0)
        f = np.zeros(2 * top + 1)
        f[tuple((n + top).T)] = 1 / (T + t)
        x, tail = f[tuple((n + top).T)], c.omega / (2 * np.pi**2 * r)
        best = max(best, (x @ x + tail) / rest)
        for G, g2 in zip(near, size):
            best = max(best, (x @ f[tuple((n + G + top).T)] + tail) / g2)
    return (c.kappa * best)**0.5


class Problem:
    """What the bounds of ../rhf1k/estimate3d.py ask for, in units of 1/bohr. After `on(shape)` it stands for that one k-grid, and the
    bounds are called with m = 1: cover(1) is the covering radius, lattice_sum(x) runs over the aliasing lattice m_i a_i."""
    unit = 1.0

    def __init__(self, A, N, top, nu, ab, cs):
        self.A, self.N, self.ab, self.cs = A, N, ab, cs
        self.kappa = 8 * np.pi / abs(np.linalg.det(A))
        self.mu, self.g = (top + nu) / 2, (nu - top) / 2

    def on(self, shape):
        m = np.array(shape)[:, None]
        self.h = covering_radius(2 * np.pi * np.linalg.inv(self.A).T / m)
        n = np.array([v for v in product(range(-9, 10), repeat=3) if any(v)])
        self.R = np.linalg.norm(n @ (self.A * m), axis=1)
        return self

    def cover(self, m):
        return self.h / m

    def lattice_sum(self, x):
        return np.exp(-x * self.R).sum()

    def strip(self):
        return max(e3.reach(self, a, b) for a, b in self.ab)


def width(p, shape, e):
    return lih.width(p.on(shape), 1, e)


def smallest_m(p, e, ratio=None, target=lih.TARGET):
    """As in ../rhflih, for grids m x m x third(m)."""
    if p.strip() <= 0 or (e3.alpha(p, e)**2 / 2 + 2 * e if e > 0 else 0) >= target:
        return None
    ok = lambda m: width(p, mesh(p.A, m, third(p.A, m, ratio)), e)[2] <= target
    hi = 8
    while not ok(hi):
        hi *= 2
        if hi > 20000:
            return None
    lo = hi // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi


def cheapest(p, ops, e, seconds):
    """The k-grid with the fewest orbits among a few ratios m3/m: [m, m3, orbits, CPU h, width], or None."""
    best = None
    natural = third(p.A, 1000) / 1000
    for ratio in (None,) if natural == 1 else (0.9 * natural, natural, 1.1 * natural, 1.2 * natural):
        m = smallest_m(p, e, ratio)
        if m:
            shape = mesh(p.A, m, third(p.A, m, ratio))
            n = orbits(ops, shape) if math.prod(shape) < 2e7 else math.ceil(math.prod(shape) / len(ops))
            if best is None or n < best[2]:
                best = [m, shape[2], n, n * seconds / 3600, width(p, shape, e)[2]]
    return best


# --- the work at one k-point ----------------------------------------------------------------------------------------------------

def residuals(d, k, W_r, X, G, nu, ab):
    """(6N) in floats: the largest Ritz value and the loss of the block, X orthonormal on the waves G."""
    far, T = d.ball((d.ecut**0.5 + R_CUT)**2 * 0.999, k)
    at, x = d.index(far), np.zeros((d.G2.size, X.shape[1]))
    x[d.index(G)] = X
    Y = x[at]
    HY = np.stack([d.times(W_r, at, x[:, j]) for j in range(X.shape[1])], 1) + T[:, None] * Y
    M = Y.T @ HY
    R = HY - Y @ M
    s = np.linalg.eigvalsh((M + M.T) / 2)[-1]
    return s, lih.weighted((R**2).sum(1), T, s, nu, ab)


def count_parts(d, k, G, X, ecut, far, c):
    """T of all waves up to far, n, a function giving columns of W and of W + c X X^T, and w_2 plus the part of X outside."""
    waves, T = d.ball(far, k)
    n, near = int((T <= ecut).sum()), d.ball(R_CUT**2)[0]
    x = np.zeros((d.G2.size, X.shape[1]))
    x[d.index(G)] = X
    x = x[d.index(waves)]
    top = 2 * np.abs(waves).max(0) + 1
    table = np.zeros(2 * top + 1)
    keep = (np.abs(near) <= top).all(1)
    table[tuple((near[keep] + top).T)] = d.W.ravel()[d.index(near[keep])]

    def columns(part):
        W = table[tuple(np.moveaxis(waves[:n, None] - waves[None, part] + top, -1, 0))]
        return W, W + c * x[:n] @ x[part].T

    outside = c * np.linalg.norm(x[:n], 2) * max(0.0, X.shape[1] - (x**2).sum())**0.5
    return T, n, columns, (d.W**2).sum(), outside


def count_float(d, k, G, X, nu, ab, cuts, far=300.0, c=2, chunk=2000):
    """(8N) in floats, for several cutoffs E: {E: (margin above nu, a, n)}. Memory: n x chunk numbers at a time."""
    out = {}
    for E in cuts:
        T, n, columns, square, outside = count_parts(d, k, G, X, E, far, c)
        P = columns(slice(0, n))
        pairs = [(a, b) for a, b in ab if a * E - b - nu > 0.05]
        S, seen = {p: P[1] + np.diag(T[:n] - nu) for p in pairs}, (P[0]**2).sum()
        for i in range(n, len(T), chunk):
            W, B = columns(slice(i, i + chunk))
            seen += (W**2).sum()
            for a, b in pairs:
                S[a, b] -= (B / (a * T[i:i + chunk] - b - nu)) @ B.T
        best = (-99.0, 0.0, n)
        for a, b in pairs:
            lam = (max(0.0, n * square - seen)**0.5 + outside)**2 / (a * far - b - nu)
            best = max(best, (sl.eigvalsh(S[a, b], subset_by_index=[0, 0])[0] - lam, a, n))
        out[E] = best
    return out


def count_exact(d, k, G, X, nu, a, b, ecut, far=300.0, c=2):
    """The arithmetic of `positive` in ../rhfblock/kpoint.py on rounded floats: integers, products in pieces of CHUNK columns, exact residual
    of the Cholesky factor. For the time only, without the enclosures."""
    BB, DB = block.BBITS, block.DBITS
    T, n, columns, square, outside = count_parts(d, k, G, X, ecut, far, c)
    total, seen = fmpz_mat(n, n), 0.0
    w = np.ceil(2.0**DB / np.sqrt(a * T - b - nu, where=T > ecut, out=np.ones(len(T))))
    W, B = columns(slice(0, n))
    seen += (W**2).sum()
    S = np.rint(B * 2.0**BB).astype(np.int64).astype(object) * 2**(BB + 2 * DB)
    for i in range(n, len(T), block.CHUNK):
        W, B = columns(slice(i, i + block.CHUNK))
        seen += (W**2).sum()
        B = (np.rint(B * 2.0**BB) * w[i:i + block.CHUNK]).astype(np.int64)
        B = fmpz_mat(*B.shape, B.ravel().tolist())
        total += B * B.transpose()
    bits = 2 * BB + 2 * DB
    lam = (max(0.0, n * square - seen)**0.5 + outside)**2 / (a * far - b - nu)
    S = S - np.array([int(y) for y in total.entries()], object).reshape(n, n)
    for i in range(n):
        S[i, i] += int((T[i] - nu - lam) * 2.0**40) * 2**(bits - 40)
    return float(q.cholesky_margin(S, bits)[0]), n


def kpoint_time(d, k, W_r, nu, ab, pair, ecut):
    """CPU seconds at one k: trial vectors, exact products and (6N), densities, count, all."""
    clock, scale = [time.process_time()], 2.0**block.VBITS
    G, _, e, U = d.solve(k, W_r, d.N, None, 1e-5)
    X = np.linalg.qr(U[:, :d.N])[0]
    V = np.rint(X * scale).astype(np.int64)
    clock.append(time.process_time())
    near = d.ball(R_CUT**2)[0]
    W_int = np.rint(d.W.ravel()[d.index(near)] * 2.0**block.WBITS).astype(np.int64)
    for v in V.T:
        block.convolve(block.SC, G[v != 0], v[v != 0], near, W_int)
    s, loss = residuals(d, k, W_r, X, G, nu, ab)
    clock.append(time.process_time())
    for v in V.T:
        block.convolve(block.SC, G[v != 0], v[v != 0], -G[v != 0], v[v != 0])
    clock.append(time.process_time())
    margin, n = count_exact(d, k, G, X, nu, *pair, ecut)
    clock.append(time.process_time())
    parts = [*np.diff(clock), clock[-1] - clock[0]]
    print(f"k {np.round(k, 3)}: levels {np.round(e[:d.N + 1], 5)}, loss {loss:.1e}, count {n}, margin {margin:.4f}; CPU s {np.round(parts, 1)}", flush=True)
    return parts, loss, margin, n


# --- commands -------------------------------------------------------------------------------------------------------------------

def fcc_test():
    z = tomllib.loads((HERE.parent / "rhflih" / "results.toml").read_text())["helium"]
    c = ground("he-fcc", 200, 4)
    top, d = c.levels[:, 0].max(), moved(c, 300)
    b = b_table(d, [a for a, _ in base.A_B])
    at0, grid2 = ([c_w(c, t, ks) for t in TS] for ks in ([(0, 0, 0)], grid(c.ops, (2,) * 3)[0]))
    same = [c_w(c, t, [(0, 0, 0)], count=14) for t in TS]                      # the shells of ../rhfpsp: 8 + 6 vectors, the rest by L(0)/8
    p = Problem(c.A, 1, top, base.NU, base.A_B, list(zip(TS, at0)))
    r = Problem(c.A, 1, top, base.NU, base.A_B, list(zip(TS, grid2)))
    m, w40, n = smallest_m(p, 5e-7), width(p, (40,) * 3, 5e-7), orbits(c.ops, (40,) * 3)
    close = lambda x, y, tol: bool(np.abs(np.array(x) / np.array(y) - 1).max() <= tol)
    lih.save("test-fcc", {"energy": c.energy, "top": top, "b": b, "c_w_at_0": at0, "c_w_two_shells": same, "c_w_largest": grid2, "strip": p.strip(), "smallest_m": m,
                          "width_at_40": w40, "orbits_at_40": n, "smallest_m_largest_c_w": smallest_m(r, 5e-7),
                          "width_at_40_largest_c_w": width(r, (40,) * 3, 5e-7), "operations": len(c.ops),
                          "passed": close(p.strip(), 0.0711, 0.01) and close(same, z["c_w"], 0.005) and close(b, z["b_ours"], 0.005)
                          and n == 1661 and 36 <= m <= 42 and 3.5e-4 <= w40[2] <= 6e-4 and len(c.ops) == 48})


def lih_test():
    z = tomllib.loads((HERE.parent / "rhflih" / "results.toml").read_text())["ground"]
    c = ground("lih", 200, 4)
    W_r, worst = c.real_space(c.W), 0.0
    for name, k in lih.POINTS.items():
        k = c.A @ np.array(k) / lih.A_LIH                                     # Cartesian in 2 pi/a -> fractional: k_i = K . a_i/(2 pi)
        e = c.solve(k, W_r, 3)[2][:3]
        worst = max(worst, np.abs(e - np.array(z[f"levels_{name}"])[:3]).max())
    lih.save("test-lih", {"energy": c.energy, "energy_difference": c.energy - z["energy"], "largest_level_difference": worst,
                          "passed": abs(c.energy - z["energy"]) <= 1e-6 and worst <= 1e-5})


def bands(c, shape):
    """Levels 1..N+1 on a grid at the density of c, and what the gap is."""
    W_r, N = c.real_space(c.W), c.N
    ks = grid(c.ops, shape)[0]
    e = np.array([c.solve(k, W_r, N, None, 1e-6)[2][:N + 1] for k in ks])
    i, j, l = e[:, N - 1].argmax(), e[:, N].argmin(), (e[:, N] - e[:, N - 1]).argmin()
    return {"grid": shape, "bottom": e[:, 0].min(), "top": e[i, N - 1], "k_top": ks[i], "next": e[j, N], "k_next": ks[j],
            "gap": e[j, N] - e[i, N - 1], "direct": e[l, N] - e[l, N - 1], "k_direct": ks[l]}


def rough_seconds(c, ecut=20.0, far=300.0):
    """Stage 1: from the times of notes/rhf-block-kpoint.md. Count 60 CPU s at n = 1150 and 34,400 far waves, as n^2 times far; the rest 40
    CPU s at N V = 4 x 405."""
    n, rest = len(c.ball(ecut)[0]), len(c.ball(far)[0]) - len(c.ball(ecut)[0])
    return n, rest, 60 * (n / 1150)**2 * rest / 34400, 40 * c.N * c.omega / (4 * 405)


def estimate(c, z, b, cs, seconds, e):
    """Low, central and high as in PLAN.md."""
    out = {}
    for name, drop, raise_b, s, loss in (("low", 0.0, 1.0, 0.5, 0.0), ("central", 0.01, 1.01, 1.0, e), ("high", 0.02, 1.05, 2.0, e)):
        p = Problem(c.A, c.N, z["top"], z["next"] - drop, [(a, x * raise_b) for a, x in b], cs)
        out[name + "_strip"] = p.strip()
        out[name] = cheapest(p, c.ops, loss, s * seconds) or ["none"]
        print("  ", name, out[name], flush=True)
    return out


def table():
    name, start = sys.argv[2], time.process_time()
    c = ground(name, 100, 2)
    z = bands(c, mesh(c.A, 4, third(c.A, 4)))
    b = b_table(moved(c, 200), A_RANGE)
    cs = [(t, c_w(c, t, grid(c.ops, (2,) * 3)[0])) for t in TS]
    n, rest, count, other = rough_seconds(c)
    lih.save(f"table-{name}", {"volume": c.omega, "operations": len(c.ops), "energy": c.energy, **z, "a": A_RANGE, "b": b, "t": TS,
                               "c_w": [x for _, x in cs], "c_w_at_0": [c_w(c, t, [(0, 0, 0)]) for t in TS], "count_waves": n, "far_waves": rest,
                               "count_s": count, "rest_s": other, **estimate(c, z, list(zip(A_RANGE, b)), cs, count + other, 0.0),
                               "cpu_s_of_this": time.process_time() - start})


def converge():
    name, out = sys.argv[2], {}
    for ecut, m, fine in ((100, 2, 4), (100, 4, 4), (100, 4, 6), (200, 4, 4)):
        c = ground(name, ecut, m)
        z = bands(c, mesh(c.A, fine, third(c.A, fine)))
        out[f"E{ecut}_scf{m}_bands{fine}"] = [c.energy, z["bottom"], z["top"], z["next"], z["gap"]]
        print(out, flush=True)
    lih.save(f"converge-{name}", out)


def gaps():
    """Stage 2: the gap with a finer grid for the density, with a higher cutoff, and on a finer grid for the bands."""
    name, out = sys.argv[2], {}
    for ecut, m, fine in ((100, 4, 4), (100, 6, 4), (300, 4, 4), (200, 4, 12)):
        c = ground(name, ecut, m)
        z = bands(c, mesh(c.A, fine, third(c.A, fine)))
        out[f"E{ecut}_scf{m}_bands{fine}"] = [c.energy, z["bottom"], z["top"], z["next"], z["gap"], z["direct"]]
        out[f"E{ecut}_scf{m}_bands{fine}_at"] = [z["k_top"], z["k_next"], z["k_direct"]]
        print(out, flush=True)
    lih.save(f"gaps-{name}", out)


def constants():
    """Stage 2: gap on the 8-grid at 200 Ry, b(a) at two cutoffs, c_w on two grids of k, sum |W_G| (what a proof of (3)' starts from)."""
    name = sys.argv[2]
    c = ground(name, 200, 4)
    z = bands(c, mesh(c.A, 8, third(c.A, 8)))
    d = moved(c, 400)
    low, high = b_table(moved(c, 200), A_RANGE), b_table(d, A_RANGE)
    two, four = ([c_w(c, t, grid(c.ops, mesh(c.A, m, third(c.A, m)))[0]) for t in TS] for m in (2, 4))
    lih.save(f"constants-{name}", {"energy": c.energy, **z, "a": A_RANGE, "b_200Ry": low, "b_400Ry": high, "t": TS,
                                   "c_w": np.maximum(two, four), "c_w_2": two, "volume": c.omega, "sum_abs_W": np.abs(d.W).sum()})


def inputs(name):
    """Crystal, stored constants, nu and the pairs (a, b) of the central estimate."""
    z = lih.stored()[f"constants-{name}"]
    return ground(name, 200, 4), z, z["next"] - 0.01, [(a, 1.01 * b) for a, b in zip(z["a"], z["b_400Ry"])]


def sample(c, z, m=40, number=2):
    """The k where level N + 1 is lowest and some points of a fine grid."""
    ks = grid(c.ops, mesh(c.A, m, third(c.A, m)))[0]
    return [tuple(z["k_next"])] + [ks[i] for i in np.random.default_rng(3).choice(len(ks), number, replace=False)]


def loss():
    """Stage 2: <u - l> by (6N) against the cutoff of the trial vectors, on the 2-grid."""
    name = sys.argv[2]
    c, _, nu, ab = inputs(name)
    ks, sizes = grid(c.ops, mesh(c.A, 2, third(c.A, 2)))
    out = {"cutoff": [], "waves": [], "u_minus_l": []}
    for E in map(int, sys.argv[3:]):
        d, total = moved(c, E), 0.0
        W_r = d.real_space(d.W)
        for k, w in zip(ks, sizes / sizes.sum()):
            G, _, _, U = d.solve(k, W_r, c.N, None, 1e-6)
            total += w * residuals(d, k, W_r, np.linalg.qr(U[:, :c.N])[0], G, nu, ab)[1]
        for key, x in zip(out, (E, len(G), total)):
            out[key].append(x)
        print(E, len(G), total, flush=True)
    lih.save(f"loss-{name}", out)


def size():
    """Stage 2: smallest margin of the count (8N) over the sample, against its cutoff."""
    name, cuts = sys.argv[2], [15, 20, 25, 30, 40]
    c, z, nu, ab = inputs(name)
    d, worst = moved(c, 300), {}
    W_r = d.real_space(d.W)
    for k in sample(c, z):
        G, _, _, U = d.solve(k, W_r, c.N, None, 1e-6)
        out = count_float(d, k, G, np.linalg.qr(U[:, :c.N])[0], nu, ab, cuts)
        worst = {E: min(x, worst.get(E, x)) for E, x in out.items()}
        print(np.round(k, 3), out, flush=True)
    margin, a, n = zip(*(worst[E] for E in cuts))
    lih.save(f"size-{name}", {"cutoff": cuts, "margin": margin, "a": a, "waves": n})


def rehearse():
    """Stage 2: CPU time at the k of the sample. Arguments: name, cutoff of the count, cutoff of the trial vectors, a."""
    name, ecut, trial, a = sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    c, z, nu, ab = inputs(name)
    d = moved(c, trial)
    W_r = d.real_space(d.W)
    parts, losses, margins, n = zip(*(kpoint_time(d, k, W_r, nu, ab, (a, dict(ab)[a]), ecut) for k in sample(c, z)))
    lih.save(f"time-{name}", {"count_cutoff": ecut, "trial_cutoff": trial, "a": a, "parts": ["solve", "(6N)", "densities", "count", "all"],
                              "cpu_s": np.array(parts), "mean_all": np.mean(parts, axis=0)[-1], "loss": losses, "margin": margins, "waves": n})


def verdict():
    """Stage 2: k-grid, width and CPU hours from what the other commands stored."""
    name = sys.argv[2]
    c, z, nu, ab = inputs(name)
    t, l = lih.stored()[f"time-{name}"], lih.stored()[f"loss-{name}"]
    e, cs = l["u_minus_l"][l["cutoff"].index(t["trial_cutoff"])], list(zip(z["t"], z["c_w"]))
    out = estimate(c, z, list(zip(z["a"], z["b_400Ry"])), cs, t["mean_all"], e)
    p = Problem(c.A, c.N, z["top"], nu, ab, cs)
    if out["central"][0] != "none":
        m, m3 = out["central"][:2]
        out["parts"] = width(p, (m, m, m3), e)
        out["a_of_4A"] = e3.energy_part(p, 1)[2]
    out["a_of_strip"] = max((e3.reach(p, a, b), a) for a, b in p.ab)[1]
    out["b_1percent_more"] = cheapest(Problem(c.A, c.N, z["top"], nu, [(a, 1.01 * b) for a, b in ab], cs), c.ops, e, t["mean_all"]) or ["none"]
    out["no_loss"] = cheapest(p, c.ops, 0.0, t["mean_all"]) or ["none"]
    lih.save(f"verdict-{name}", {**out, "loss": e, "cpu_s": t["mean_all"]})


if __name__ == "__main__":
    globals()[{"fcc": "fcc_test", "lih": "lih_test"}.get(sys.argv[1], sys.argv[1])]()
