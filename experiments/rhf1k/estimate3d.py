# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float tests and estimates for notes/rhf-kgrid-3d.md. NOTHING HERE IS A PROOF, and nothing here is a certificate.

    uv run experiments/rhf1k/estimate3d.py lemmas     # the lemmas on random draws, 1D and 3D
    uv run experiments/rhf1k/estimate3d.py 1d         # what the new constants save for the three 1D models
    uv run experiments/rhf1k/estimate3d.py 3d         # strip, width against the grid, number of k-points
    uv run experiments/rhf1k/estimate3d.py cost       # whole width, time and size, from measurements with the checker of ../rhf3;
                                                         # `cost NAME ECUT ...` for one crystal

Equation numbers are those of the note. Energies in Ry, lengths in bohr (1D: the units of rhf-kgrid-1d.md).
"""
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction as Fr
from itertools import permutations, product
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
import scipy.linalg as sl
from flint import arb, arb_mat, ctx


def load(folder):
    """make.py of an experiment. Both import a module called `check`, so it is taken out of the way again."""
    path = Path(__file__).parents[1] / folder / "make.py"
    spec = importlib.util.spec_from_file_location(f"{folder}_make", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules.pop("check", None)
    spec.loader.exec_module(module)
    sys.modules.pop("check", None)
    sys.path.remove(str(path.parent))
    return module


rhf3, rhf1k = load("rhf3"), load("rhf1k")

# Name: V, pairs per cell. All fcc with a = 8 bohr. "wide" is the crystal of rhf-3d.md with V doubled. "ionic" has one
# attractive centre and one pair per cell and the full cubic symmetry (48 operations instead of 12).
CRYSTALS = {
    "rhf-3d": (rhf3.MODEL["V_ry"], 4),
    "wide": ({G: str(2 * Fr(x)) for G, x in rhf3.MODEL["V_ry"].items()}, 4),
    "ionic": ({"1 1 1": "-1/2", "1 1 -1": "-1/2", "2 0 0": "-3/10"}, 1),
}
A_RANGE = np.linspace(0.05, 0.95, 19)


class Problem:
    """Everything the bounds need: kinetic unit, kappa, W as a function of G, levels, lattice vectors."""

    def bands(self, k, ecut=None):
        P, D = self.waves(k, ecut or self.ecut)
        H = self.potential(P[:, None] - P[None]) + np.diag((D**2).sum(1))
        return P, D, H

    def gap(self, ks):
        e = [sl.eigh(self.bands(k)[2], eigvals_only=True, subset_by_index=[0, self.N]) for k in ks]
        lo, hi = max(x[self.N - 1] for x in e), min(x[self.N] for x in e)
        self.mu, self.g = (lo + hi) / 2, (hi - lo) / 2
        self.bottom = min(x[0] for x in e)

    def constants(self):
        """b(a) of (3), from k = 0, which is enough for every k. For a near 1 little kinetic energy is left, so this needs a
        higher cutoff than the levels: at Ecut 24 in 3D b would be 0.1 Ry too small for a = 0.95, at 70 about 0.004."""
        _, D, H = self.bands((0,) * self.dim, 70 if self.dim == 3 else 800)
        T = np.diag((D**2).sum(1))
        self.ab = [(a, -sl.eigh(H - a * T, eigvals_only=True, subset_by_index=[0, 0])[0]) for a in A_RANGE]

    def c_w(self, t, ks):
        """The constant of (4): sup over G and the given k. The lattice sum is cut off and its tail added as an integral."""
        worst = 0
        far = 15 if self.dim == 3 else 400
        for k in ks:
            P, D = self.waves(k, far**2)
            inverse = 1 / ((D**2).sum(1) + t)
            q = {tuple(p): x for p, x in zip(P.tolist(), inverse)}
            for G in self.small:
                L = sum(x * q.get(tuple(a + b for a, b in zip(p, G)), 0) for p, x in q.items())
                L += np.pi / (far * self.unit**2) if self.dim == 3 else 0
                worst = max(worst, self.kappa * L / sum(x * x for x in G))
        return worst**0.5

    def table_c(self, ks, ts=(0.25, 0.5, 1, 2, 4, 8)):
        self.cs = [(t, self.c_w(t, ks)) for t in ts]


class One(Problem):
    dim, unit, small = 1, 1.0, [(1,), (2,), (3,)]

    def __init__(self, name):
        case = rhf1k.CASES[name]
        self.N, self.kappa, self.ecut = case[2], float(Fr(case[1])), 100
        rho = rhf1k.scf(case, 32)
        self.W = self.kappa * rho / np.maximum(np.arange(len(rho)), 1) ** 2.0
        for G, x in case[0].items():
            self.W[G] += float(Fr(x))
        self.W[0] = 0
        self.v = 2 * abs(self.W).sum()

    def waves(self, k, ecut):
        P = rhf1k.waves(float(k[0]), float(ecut))
        return P[:, None], P[:, None] + float(k[0])

    def potential(self, d):
        d = abs(d[..., 0])
        return np.where(d < len(self.W), self.W[np.minimum(d, len(self.W) - 1)], 0)

    def cover(self, n):
        return 1 / (2 * n)

    def lattice_sum(self, x):
        return 2 / np.expm1(2 * np.pi * x)


class Three(Problem):
    dim, small = 3, [(1, 1, 1), (2, 0, 0), (2, 2, 0), (3, 1, 1)]

    def __init__(self, name, m=4, ecut=24):
        V, self.N = CRYSTALS[name]
        self.ecut = ecut
        self.model = {**rhf3.MODEL, "V_ry": V, "pairs_per_cell": self.N, "grid": m}
        self.ks, sizes = rhf3.grid(m)
        self.f = rhf3.Float(self.model, self.ks, sizes, 2 * int(ecut**0.5) + 1)
        self.f.scf(ecut, 1e-8)
        self.unit, self.kappa, self.a = self.f.unit, self.f.kappa, float(self.model["a_bohr"])
        self.F = self.f.V + self.f.Vh
        self.v = abs(self.F).sum()
        R = np.array([v for v in product(range(-9, 10), repeat=3) if sum(v) % 2 == 0 and any(v)])
        self.R = self.a / 2 * np.sqrt((R**2).sum(1))
        self.symmetries = 48 if name == "ionic" else 12

    def waves(self, k, ecut):
        P = np.array(rhf3.check.plane_waves(k, ecut))
        return P, self.unit**0.5 * (P + np.array(k, float))

    def potential(self, d):
        return self.f.look(self.F, d)

    def cover(self, m):
        """Covering radius of the bcc lattice of k-points: sqrt(5)/2 times 2 pi/a, over m."""
        return 5**0.5 / 2 * self.unit**0.5 / m

    def lattice_sum(self, x):
        return np.exp(-x * self.R).sum()


# --- the bounds of the note -----------------------------------------------------------------------------------------------

def phi(p, s, a, b, rel=0.0, t=0.0):
    """(5), with rel = r c_w."""
    Y = (p.g + p.mu + b) / a
    return p.g - s * s - 2 * s * Y**0.5 - rel * (Y + t)


def reach(p, a, b, rel=0.0, t=0.0):
    """The s with phi(s) = 0, or 0."""
    Y = (p.g + p.mu + b) / a
    return max(0.0, np.sqrt(max(0.0, Y + p.g - rel * (Y + t))) - Y**0.5)


def box(p, h, eta, a, b, rel=0.0, t=0.0):
    """Lemma 2: lowest real part, largest imaginary part, half-diagonal."""
    A, M = a - rel, p.mu + b
    low = -b - eta**2 - rel * t - h * h / A
    root = (h + np.sqrt(h * h + A * (M + eta**2 + rel * t))) / A
    im = 2 * eta * root + 2 * h * eta + rel * (root**2 + t)
    return low, im, np.hypot((p.mu - low) / 2, im)


def energy_part(p, m, h=None, ab=None, s=None):
    """(7): the smallest A over a, with eta as large as the strip allows. Returns A, eta, a. `s`: use this strip instead."""
    h, best = p.cover(m) if h is None else h, (np.inf, 0, 0)
    for a, b in ab or p.ab:
        size = s or reach(p, a, b)
        if size > h:
            eta = np.sqrt(size**2 - h * h)
            best = min(best, (p.N * box(p, h, eta, a, b)[2] * p.lattice_sum(eta * m), eta, a))
    return best


def density_part(p, m):
    """(8): the smallest B over a, t, r. B bounds the dual norm of the grid error of Tr(exp(-iGx) P)."""
    h, best = p.cover(m), np.inf
    for (a, b), (t, c) in product(p.ab, p.cs):
        for rel in p.g / ((p.g + p.mu + b) / a + t) * np.geomspace(1e-4, 0.9, 30):
            size = reach(p, a, b, rel, t)
            if size > h:
                eta = np.sqrt(size**2 - h * h)
                best = min(best, p.N * box(p, h, eta, a, b, rel, t)[2] * p.lattice_sum(eta * m) * c / rel)
    return best


def alpha(p, e):
    """(9): the part from the trial vectors, for an excess e = u - l at every k."""
    out = np.inf
    for (a, b), (t, c) in product(p.ab, p.cs):
        beta, tau = ((p.g + p.mu + b) / a + t) / p.g, (p.mu - p.g + b) / a + t
        out = min(out, 2 * c * (beta * e + 2 * np.sqrt(beta * tau * e)))
    return out


def response(p, grid, cut=20):
    """(10): beta times the largest eigenvalue of the form w -> <Tr(P w T^-1 w P)>, minimised over t and a, and the same
    with the true |H - mu|^-1 on the empty states in place of beta T^-1 (no proof can use that; it shows what is lost)."""
    ks, sizes = grid
    G = np.array([g for g in rhf3.check.plane_waves((0, 0, 0), cut) if any(g)])
    scale = np.sqrt(p.kappa) / np.sqrt((G**2).sum(1))
    ts = (0.5, 1, 2, 4)
    forms, true = [np.zeros((len(G),) * 2) for _ in ts], np.zeros((len(G),) * 2)
    for k, size in zip(ks, sizes):
        P, D, H = p.bands(k, 40)
        e, U = sl.eigh(H)
        index = {tuple(x): i for i, x in enumerate(P.tolist())}
        T, A = (D**2).sum(1), e[p.N:] - p.mu
        shift = np.array([[index.get(tuple(x), -1) for x in (P - g).tolist()] for g in G])         # K - G
        for u in U[:, :p.N].T:
            B = np.where(shift >= 0, u[shift], 0) * scale[:, None]                                  # (w u)(K), rows G
            for F, t in zip(forms, ts):
                F += size * (B / (T + t)) @ B.T
            C = B @ U[:, p.N:]
            true += size * (C / A) @ C.T
    # The k-points are one per orbit; the full average is the mean over the symmetry images
    index = {tuple(x): i for i, x in enumerate(G.tolist())}
    images = [[index[tuple(s * g[i] for i in q)] for g in G.tolist()] for q, s in rhf3.check.SYMMETRIES]
    top = lambda F: np.linalg.eigvalsh(sum(F[np.ix_(i, i)] for i in images) / len(images))[-1] / sum(sizes)
    bound = min(((p.g + p.mu + b) / a + t) / p.g * top(F) for F, t in zip(forms, ts) for a, b in p.ab)
    return bound, top(true)


# --- tests ----------------------------------------------------------------------------------------------------------------

def lemmas(draws=400):
    """Compressing every operator to finitely many plane waves keeps all the hypotheses, so the lemmas must hold exactly.
    Not so for "b from k = 0 is enough": the plane waves at two k span different spaces, so there b must be converged."""
    rng = np.random.default_rng(16)
    for name, p in [(n, One(n + "-64")) for n in ("insulator", "strong", "two-pairs")] + [(n, Three(n)) for n in CRYSTALS]:
        p.ecut = 14 if p.dim == 3 else 60
        m = 4 if p.dim == 3 else 8
        ks = p.ks if p.dim == 3 else [(Fr(i, m),) for i in range(m)]
        p.gap(ks)
        p.constants()
        p.table_c([(Fr(0),) * p.dim, ks[-1]] if p.dim == 3 else ks, ts=(0.5, 2, 8))
        worst = dict.fromkeys(("b", "c_w", "gap", "count", "box", "alpha", "response"), -np.inf)
        for _ in range(draws):
            (a, b), (t, c) = p.ab[rng.integers(len(p.ab))], p.cs[rng.integers(len(p.cs))]
            k = ks[rng.integers(len(ks))]
            P, D, H = p.bands(k)
            K = (D**2).sum(1)
            size, Y = len(P), (p.g + p.mu + b) / a
            # b from k = 0 at a random real k
            _, Dx, Hx = p.bands(tuple(rng.uniform(-0.5, 0.5, p.dim)), p.ecut)
            low = sl.eigh(Hx - a * np.diag((Dx**2).sum(1)), eigvals_only=True, subset_by_index=[0, 0])[0]
            worst["b"] = max(worst["b"], -low - b)
            # a random real or complex w of dual norm 1, long or short range
            G2 = ((P[:, None] - P[None])**2).sum(-1)
            decay = rng.choice([0, 1, 2, 4])
            coefficient = {}
            w = np.zeros((size, size), complex)
            total = 0.0
            for d, i, j in zip((P[:, None] - P[None]).reshape(-1, p.dim).tolist(), *np.indices((size, size)).reshape(2, -1)):
                if any(d):
                    if tuple(d) not in coefficient:
                        x = complex(*rng.normal(size=2)) / G2[i, j] ** ((1 + decay) / 2)
                        coefficient[tuple(d)] = x
                        total += G2[i, j] * abs(x)**2 / p.kappa
                    w[i, j] = coefficient[tuple(d)]
            w /= total**0.5
            T = K + t
            worst["c_w"] = max(worst["c_w"], np.linalg.norm(w / np.sqrt(T)[:, None] / np.sqrt(T), 2) / c)
            # Lemma 1 close to the boundary phi = 0
            rel = rng.choice([0, rng.uniform(0, 1)]) * p.g / (Y + t)
            s = reach(p, a, b, rel, t) * rng.uniform(0.8, 0.999)
            x, y = rng.normal(size=(2, p.dim)) * [[rng.choice([0, 1])], [1]]
            scale = s / np.sqrt((x**2).sum() + (y**2).sum())
            zeta = scale * (x + 1j * y)
            C = rel / c * np.exp(2j * np.pi * rng.uniform()) * w
            Hz = H + np.diag(2 * D @ zeta + zeta @ zeta) + C
            line = p.mu + 1j * rng.normal() * rng.choice([0, 1])
            smallest = np.linalg.svd(Hz - line * np.eye(size), compute_uv=False)[-1]
            worst["gap"] = max(worst["gap"], phi(p, s, a, b, rel, t) - smallest)
            e = np.linalg.eigvals(Hz)
            left = e[e.real < p.mu]
            worst["count"] = max(worst["count"], abs(len(left) - p.N))
            # Lemma 2
            low, im, _ = box(p, scale * np.linalg.norm(x), scale * np.linalg.norm(y), a, b, rel, t)
            worst["box"] = max(worst["box"], (low - left.real).max(), (abs(left.imag) - im).max())
            # alpha: a perturbed projector
            level, U = sl.eigh(H)
            Z = np.linalg.qr(U[:, :p.N] + 10 ** rng.uniform(-4, 0) * rng.normal(size=(size, p.N)) / (1 + K[:, None]))[0]
            excess = np.trace(Z.T @ H @ Z) - level[:p.N].sum()
            beta, tau = (Y + t) / p.g, (p.mu - p.g + b) / a + t
            got = abs(np.trace(w @ (Z @ Z.T - U[:, :p.N] @ U[:, :p.N].T)))
            worst["alpha"] = max(worst["alpha"], got / (c * (beta * excess + 2 * np.sqrt(beta * tau * excess))))
            # (10) before the maximum over w, at one k and for a self-adjoint w
            w = (w + w.conj().T) / 2
            form = (abs(w @ U[:, :p.N])**2 / T[:, None]).sum()
            got = abs(np.trace(w @ (Z @ Z.T - U[:, :p.N] @ U[:, :p.N].T)))
            worst["response"] = max(worst["response"], got / (c * beta * excess + 2 * np.sqrt(beta * excess * form)))
        ok = max(worst["b"], worst["gap"], worst["box"]) < 1e-9 and worst["count"] == 0 and max(worst["c_w"], worst["alpha"], worst["response"]) < 1
        print(f"{name:10} {draws} draws {'no violation' if ok else 'VIOLATED'}; largest: b(k) - b(0) {worst['b']:.1e}, |w|/c_w "
              f"{worst['c_w']:.2f}, phi - distance {worst['gap']:.1e}, count {worst['count']:.0f}, box {worst['box']:.1e}, "
              f"alpha ratio {worst['alpha']:.2f} for (9), {worst['response']:.2f} for (10)", flush=True)


# --- 1D -------------------------------------------------------------------------------------------------------------------

def old(p, n, r=None):
    """A(eta, 0), or B, of rhf-kgrid-1d.md."""
    T0, best = p.mu + p.v, np.inf
    for r in [0.0] if r is None else p.g * np.geomspace(1e-4, 0.9, 60):
        s = np.sqrt(max(0, 2 * p.g + T0 - r)) - np.sqrt(p.g + T0)
        if s > 1 / (2 * n):
            eta = np.sqrt(s * s - 0.25 / n**2)
            T = T0 + eta**2 + r
            A = 2 * p.N * np.hypot(T / 2, 2 * eta * T**0.5 + r) / np.expm1(2 * np.pi * eta * n)
            best = min(best, A / r if r else A)
    return best


def one_d():
    for name in ("insulator", "strong", "two-pairs"):
        p = One(name + "-64")
        ks = [(Fr(i, 32),) for i in range(17)]
        p.gap(ks)
        p.constants()
        p.table_c(ks[::4])
        s_old = np.sqrt(2 * p.g + p.mu + p.v) - np.sqrt(p.g + p.mu + p.v)
        s_new, a, b = max((reach(p, a, b), a, b) for a, b in p.ab)
        print(f"{name}: g {p.g:.4f} mu {p.mu:.4f} v {p.v:.3f}; largest |zeta| {s_old:.4f} -> {s_new:.4f} "
              f"(x{s_new / s_old:.2f}; a {a:.2f}, b {b:.3f})")
        root = np.sqrt(p.kappa * np.pi**2 / 3)
        widths = {}
        for n in range(3, 161):
            A0, B0, A1, B1 = old(p, n), old(p, n, 1), energy_part(p, n)[0], density_part(p, n)
            widths[n] = (4 * A0 + (2 * root * B0)**2 / 2, 4 * A1 + (2 * root * B0)**2 / 2, 4 * A1 + (2 * B1)**2 / 2)
        for target in (1e-3, 1e-6, 1e-9, 1e-12):
            need = [next((n for n in widths if widths[n][i] <= target), None) for i in range(3)]
            print(f"   k-grid + density <= {target:.0e}: n = {need[0]} (1D note), {need[1]} (idea 2, energy only), "
                  f"{need[2]} (idea 2 and dual density)")
        print("   n = 8, 16, 32: " + "; ".join(" ".join(f"{x:.1e}" for x in widths[n]) for n in (8, 16, 32)), flush=True)


# --- 3D -------------------------------------------------------------------------------------------------------------------

DIRECTIONS = [d for d in product((-1, 0, 1), repeat=3) if d > (0, 0, 0)]


def orbits(m, full):
    """Number of orbits of the m x m x m grid under permutations and inversion, or under all 48 cubic operations."""
    B = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])                    # k = B c / m
    inverse = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])                 # / 2
    c = np.indices((m,) * 3).reshape(3, -1)
    least = np.full(m**3, m**3)
    for perm in permutations(range(3)):
        for signs in product((1, -1), repeat=3) if full else ((1, 1, 1), (-1, -1, -1)):
            g = (np.eye(3, dtype=int) * signs)[list(perm)]
            image = (inverse @ g @ B // 2 @ c) % m
            least = np.minimum(least, (image[0] * m + image[1]) * m + image[2])
    return len(np.unique(least))


def sharp(p, ks):
    """The largest |y| for which Re S(H(k+iy) - mu) can be positive, over sampled k and directions: an upper limit for
    every proof that uses S = sgn(H - mu) with mu in the middle of the gap."""
    worst = np.inf
    for k in ks:
        _, D, H = p.bands(k)
        e, U = sl.eigh(H)
        up, down = e[p.N:] - p.mu, p.mu - e[:p.N]
        for d in DIRECTIONS:
            X = U[:, p.N:].T @ ((D @ np.array(d) / np.linalg.norm(d))[:, None] * U[:, :p.N])
            lo, hi = 0.0, np.sqrt(up[0])
            for _ in range(25):
                y = (lo + hi) / 2
                M = np.diag(down - y * y) - 4 * y * y * (X.T / np.maximum(up - y * y, 1e-12)) @ X
                lo, hi = (y, hi) if np.linalg.eigvalsh(M)[0] > 0 else (lo, y)
            worst = min(worst, lo)
    return worst


def first(p, target, start=3, stop=400, **kw):
    """The smallest m with 4A <= target."""
    return next((m for m in range(start, stop) if 4 * energy_part(p, m, **kw)[0] <= target), None)


def three_d():
    for name in CRYSTALS:
        t0 = time.time()
        p = Three(name)
        ks, sizes = rhf3.grid(6)
        p.gap(ks)
        p.constants()
        p.table_c([ks[0], ks[len(ks) // 2], ks[-1]])
        s_old = np.sqrt(2 * p.g + p.mu + p.v) - np.sqrt(p.g + p.mu + p.v)
        s_new, a, b = max((reach(p, a, b), a, b) for a, b in p.ab)
        limit = sharp(p, ks[::2])
        print(f"\n{name}: gap {2 * p.g:.3f}, occupied levels {p.bottom:.3f} to {p.mu - p.g:.3f}, v {p.v:.2f}, N {p.N}")
        print(f"   largest |zeta|: {s_old:.4f} (v), {s_new:.4f} (a = {a:.2f}, b = {b:.3f}), {limit:.4f} (limit of the method)")
        print(f"   c_w: " + ", ".join(f"{c:.3f} (t={t})" for t, c in p.cs))
        mean = {}
        for m in (2, 3, 4, 6):
            q, w = rhf3.grid(m)
            f = [sl.eigh(p.bands(k)[2], eigvals_only=True, subset_by_index=[0, p.N - 1]).sum() for k in q]
            mean[m] = 2 * np.dot(f, w) / m**3
        print("   true grid error of 2<f>, against m = 6: " + ", ".join(f"m={m}: {mean[m] - mean[6]:+.1e}" for m in (2, 3, 4)))
        v_ab = [(1.0, p.v)]
        print("   m for 4A <= 1e-3 / 1e-4 / 1e-6:")
        for label, kw in {"v, as in 1D": dict(ab=v_ab), "a, b": {}, "a, b, gap proven on an infinitely fine mesh": dict(h=1e-9),
                          "limit of the method, infinitely fine mesh": dict(h=1e-9, s=limit)}.items():
            need = [first(p, x, **kw) for x in (1e-3, 1e-4, 1e-6)]
            print(f"      {label:45} " + ", ".join(f"{m} ({orbits(m, p.symmetries == 48)} orbits)" for m in need))
        print(f"   alpha for u - l = 1e-3, 1e-4, 1e-5: " + ", ".join(f"{alpha(p, e):.3f}" for e in (1e-3, 1e-4, 1e-5)))
        c10, c_true = response(p, rhf3.grid(4))
        print(f"   alpha^2/2 over u - l: {alpha(p, 1e-6)**2 / 2e-6:.0f} from (9), {8 * c10:.1f} from (10), {8 * c_true:.1f} with the "
              "true response")
        print("   m   orbits  eta    k-grid   density(aliasing only)")
        for m in (8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 40, 48, 56, 64, 80):
            A, eta, _ = energy_part(p, m)
            if A < 10:
                print(f"   {m:3} {orbits(m, p.symmetries == 48):6}  {eta:.4f} {4 * A:8.1e} {(2 * density_part(p, m))**2 / 2:8.1e}")
            if A < 1e-8:
                break
        print(f"   ({time.time() - t0:.0f}s)", flush=True)


def cheapest(p, form, linear, mismatch, target=1e-3):
    """The smallest m for which the whole width is at most the target, and that width. `linear` is 2<u - l>, `mismatch` the
    density term between trial state and trial density, form the value of (10), or None to use (9)."""
    e = linear / 2
    a = alpha(p, e) if form is None else min(2 * c * ((p.g + p.mu + b) / a + t) / p.g * e for (a, b), (t, c) in product(p.ab, p.cs)) + 4 * np.sqrt(form * e)
    for m in range(4, 120):
        A = energy_part(p, m)[0]
        if 4 * A < target:
            width = 4 * A + (np.sqrt(2 * mismatch) + a + 2 * density_part(p, m))**2 / 2 + linear
            if width <= target:
                return m, width
    return None, linear + (np.sqrt(2 * mismatch) + a)**2 / 2


def cost():
    """Certificates of ../rhf3 on the 2 x 2 x 2 grid with few digits: their linear + density width carries over, their time
    and size per k-point too. The single inertia count is timed at a k-point without symmetry."""
    for name in sys.argv[2:3] or CRYSTALS:
        V, N = CRYSTALS[name]
        model = {**rhf3.MODEL, "V_ry": V, "pairs_per_cell": N, "grid": 2}
        p = Three(name)
        fine = rhf3.grid(6)[0]
        p.gap(fine)
        p.constants()
        p.table_c([fine[0], fine[len(fine) // 2], fine[-1]])
        form = response(p, rhf3.grid(4))[0]
        ks, sizes = rhf3.grid(2)
        for ecut in map(int, sys.argv[3:] or (26, 32, 40, 50)):
            state = rhf3.ground_state(model, ks, sizes, ecut + 10, 1e-9)
            try:
                cert, width, density = rhf3.certificate(model, ks, sizes, (*state, ecut + 10), ecut, ecut, digits=5, jobs=1)
            except (rhf3.check.band1.Undecided, ValueError) as e:
                print(f"{name} Ecut {ecut}: {e}")
                continue
            size = len(json.dumps(cert["upper"]["C"], separators=(",", ":"))) + len(json.dumps(cert["lower"]["levels"]))
            ctx.prec = 64
            exact = rhf3.check.Model(model)
            rho = rhf3.check.coefficients(cert["lower"]["rho"])
            F = {G: arb(exact.V.get(G, 0)) + exact.kappa * rho.get(G, 0) / sum(x * x for x in G) for G in set(exact.V) | set(rho)}
            k = (Fr(3, 14), Fr(1, 14), Fr(-5, 14))
            t0 = time.process_time()
            S = rhf3.check.reduced(exact, F, k, Fr(ecut), rhf3.check.q(Fr(cert["lower"]["level_max"])))
            t1 = time.process_time()
            n, x = S.nrows(), S.entries()
            A = [x[i * n:(i + 1) * n] for i in range(n)]
            level = arb(float(state[1][0][1][N - 1]) + 0.05)
            for i in range(n):
                A[i][i] -= level
            below = rhf3.check.band1.negatives(A, arb_mat)
            t2 = time.process_time()
            ctx.prec = 128
            rhf3.check.upper_bound(cert["upper"], exact, ks, sizes)
            t3 = time.process_time()
            upper = (t3 - t2) / len(ks)
            print(f"{name:7} Ecut {ecut}: {n} waves; width without k-grid {width:.1e} (density {density:.1e}); matrix {t1 - t0:.2f}s, "
                  f"count {t2 - t1:.2f}s ({below} below), upper bound {upper:.2f}s per k; one k-point with {N + 2} counts "
                  f"{(each := t1 - t0 + (N + 2) * (t2 - t1) + upper):.1f}s and {size / len(ks) / 1000:.1f} kB")
            for target, label in product((1e-3, 1e-5), ("(9) ", "(10)")):
                m, total = cheapest(p, form if label == "(10)" else None, width - density, density, target)
                if m is None:
                    print(f"        {target:.0e} with {label}: no grid; without the k-grid terms the width is {total:.1e}", flush=True)
                else:
                    count = orbits(m, p.symmetries == 48)
                    print(f"        {target:.0e} with {label}: width {total:.1e}, m = {m}, {count} orbits, {count * each / 3600:.2f} "
                          f"CPU-hours, {count * size / len(ks) / 1e6:.2f} MB", flush=True)


if __name__ == "__main__":
    {"lemmas": lemmas, "1d": one_d, "3d": three_d, "cost": cost}[sys.argv[1]]()
