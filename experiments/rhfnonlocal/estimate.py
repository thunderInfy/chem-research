# /// script
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""rHF bounds with separable nonlocal GTH projectors, in floats: ../rhfscreen/estimate.py with V_nl(k) = sum h_ij |beta_i(k)><beta_j(k)|.
Nothing here is a proof. PLAN.md says what is computed, ../../notes/nonlocal-scoping.md derives the bounds.

    uv run experiments/rhfnonlocal/estimate.py <command> [arguments]         results go to results.toml (Ry, bohr)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")                               # before numpy: times are CPU s of one thread
import importlib.util
import math
import sys
import time
import tomllib
from pathlib import Path

import numpy as np
import scipy.linalg as sl
from scipy.sparse.linalg import LinearOperator, eigsh, lobpcg

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("rhfscreen_estimate", HERE.parent / "rhfscreen" / "estimate.py")
base = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = base
spec.loader.exec_module(base)
lih, e3, R_CUT, A_RANGE, TS = base.lih, base.e3, base.R_CUT, base.A_RANGE, base.TS
TARGET = lih.TARGET

# --- crystals: local part (Z, r_loc, (C1..C4)) and channels (l, r_l, h) in Hartree, from the CP2K file and the HGH paper ----------

AR = (8, 0.4, (-7.1, 0.0, 0.0, 0.0))
AR_NL = ((0, 0.31738081, ((10.24948699, -2.16984522), (-2.16984522, 5.60251627))), (1, 0.35161921, ((4.97880101,),)))
A_AR = 10.04
CRYSTALS = {"ar": (lambda: (base.fcc(A_AR), [(AR, np.zeros(3))], 4), {AR: AR_NL}),
            "ar-local": (lambda: (base.fcc(A_AR), [(AR, np.zeros(3))], 4), {})}


def radial(l, i, r, q2):
    """p_i^l(q) / q^l times sqrt(omega), eqs. (7) to (11) of the HGH paper; q2 = q.q may be complex."""
    x = q2 * r * r
    poly = {(0, 0): 4 * (2 * r**3)**0.5, (0, 1): 8 * (2 * r**3 / 15)**0.5 * (3 - x),
            (1, 0): 8 * (r**5 / 3)**0.5, (1, 1): 16 * (r**5 / 105)**0.5 * (5 - x)}[l, i]
    return np.pi**1.25 * poly * np.exp(-x / 2)


def projectors(channels, q, omega):
    """The beta of one atom at the origin at the Cartesian vectors q (n x 3, real or complex; no conjugation anywhere, so entire in q), n x p,
    and the p x p matrix h in Ry. The factor (-i)^l is left out: it cancels in the product."""
    q2, columns, blocks = (q * q).sum(1), [], []
    for l, r, h in channels:
        for m in range(2 * l + 1):
            Y = (4 * np.pi)**-0.5 if l == 0 else (3 / (4 * np.pi))**0.5 * q[:, m]
            columns += [Y * radial(l, i, r, q2) for i in range(len(h))]
            blocks.append(2 * np.array(h))
    return np.stack(columns, 1) / omega**0.5, sl.block_diag(*blocks)


class Crystal(base.Crystal):
    """One atom at the origin (all we need here); `channels` empty means a local potential."""

    def __init__(self, A, atoms, N, ecut, rho_cut=None, table=None):
        super().__init__(A, atoms, N, ecut, rho_cut)
        self.table = table or {}
        self.channels = self.table.get(atoms[0][0], ())
        if self.channels and (len(atoms) > 1 or np.any(atoms[0][1])):
            raise ValueError("projectors are written for one atom at the origin")

    def beta(self, n, k, zeta=0.0):
        """beta at k + G + zeta for the integer G in n, k fractional, zeta Cartesian and possibly complex."""
        return projectors(self.channels, (n + np.array(k)) @ self.B + zeta, self.omega)

    def solve(self, k, W_r, count=1, start=None, tol=1e-8, kinetic=1.0, nonlocal_=1.0):
        if not self.channels:
            return super().solve(k, W_r, count, start, tol, kinetic)
        G, T = self.ball(self.ecut, k)
        at, T, size = self.index(G), kinetic * T, count + 3
        beta, h = self.beta(G, k)
        h = nonlocal_ * h

        def apply(X):
            X = X.reshape(len(G), -1)
            out = T[:, None] * X + beta @ (h @ (beta.T @ X))
            for j in range(X.shape[1]):
                f = np.zeros(self.G2.size)
                f[at] = X[:, j]
                out[:, j] += self.times(W_r, at, f)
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


def ground(name, ecut, m):
    """The self-consistent crystal, its density kept in cache/."""
    if name not in CRYSTALS:
        return base.ground(name, ecut, m)
    path = HERE.parents[1] / "cache" / f"rhfnonlocal-{name}-{ecut}-{m}.npz"
    (A, atoms, N), table = CRYSTALS[name][0](), CRYSTALS[name][1]
    c = Crystal(A, atoms, N, ecut, table=table)
    if path.exists():
        z = np.load(path)
        c.rho, c.levels, c.energy = z["rho"], z["levels"], float(z["energy"])
        c.ks, c.sizes = base.grid(c.ops, (m,) * 3)
    else:
        c.scf((m,) * 3)
        path.parent.mkdir(exist_ok=True)
        np.savez(path, rho=c.rho, levels=c.levels, energy=c.energy)
    return c


def moved(c, ecut):
    """`moved` of ../rhfscreen, projectors kept (whole: only V and rho are cut)."""
    d = Crystal(c.A, c.atoms, c.N, ecut, (ecut**0.5 + R_CUT)**2, c.table)
    n = c.ball(min(R_CUT**2, c.rho_cut))[0]
    d.rho = np.zeros(d.shape)
    d.rho.ravel()[d.index(n)] = c.rho.ravel()[c.index(n)]
    d.V = np.where(d.G2 <= R_CUT**2, d.V, 0)
    return d


# --- the new term: E(zeta) = V_nl(k + zeta) - V_nl(k) -------------------------------------------------------------------------------

def shift_norm(c, k, zeta, t, reach=22.0):
    """|| T^-1/2 E(zeta) T^-1/2 ||, T = D_k^2 + t, from the rank 2p factorisation; exact up to waves beyond `reach` (e^-24 for argon)."""
    n, T = c.ball(reach**2, k)
    (moved_, h), (still, _) = c.beta(n, k, zeta), c.beta(n, k)
    Q = np.concatenate([moved_, still], 1) / np.sqrt(T + t)[:, None]
    R = np.linalg.qr(Q, mode="r")
    return np.linalg.norm(R @ sl.block_diag(h, -h) @ R.T, 2)


def directions(number, seed=5):
    """Unit vectors xi + i eta of C^3: purely real, purely imaginary, both along the axes, and random mixtures."""
    out = []
    for v in ([1, 0, 0], [1, 1, 0], [1, 1, 1]):
        v = np.array(v) / np.linalg.norm(v)
        out += [v + 0j, 1j * v]
    rng = np.random.default_rng(seed)
    for _ in range(number):
        z = rng.normal(size=3) * rng.choice([0, 1, 1]) + 1j * rng.normal(size=3)
        out.append(z / np.linalg.norm(z))
    return out


def slopes(c, ts, s=0.05, ks=None, number=10):
    """max over k and directions of || T^-1/2 E(zeta) T^-1/2 || / |zeta| at |zeta| = s, for each t; the bounds use s times it for |zeta| <= s."""
    if not c.channels:
        return np.zeros(len(ts))
    ks = ks or base.grid(c.ops, (2,) * 3)[0] + [(0.11, 0.23, 0.37)]
    return np.array([max(shift_norm(c, k, s * z, t) for k in ks for z in directions(number)) / s for t in ts])


def joint_norm(c, k, zeta, t, reach=22.0, nonlocal_=1.0):
    """|| T^-1/2 (2 zeta.D + E(zeta)) T^-1/2 ||: kinetic and nonlocal parts together, so what cancels between them is kept."""
    n, T = c.ball(reach**2, k)
    (one, h), (two, _) = c.beta(n, k, zeta), c.beta(n, k)
    w = (T + t)**-0.5
    diag, one, two, h = 2 * ((n + np.array(k)) @ c.B @ zeta) * w * w, one * w[:, None], two * w[:, None], nonlocal_ * h

    def forward(x):
        return diag * x + one @ (h @ (one.T @ x)) - two @ (h @ (two.T @ x))

    def back(x):                                                              # the adjoint
        o = one.conj()
        return diag.conj() * x + o @ (h @ (o.T @ x)) - two @ (h @ (two.T @ x))

    op = LinearOperator((len(n),) * 2, matvec=lambda x: back(forward(x.ravel())), dtype=complex)
    return eigsh(op, 1, which="LA", tol=1e-3, v0=np.ones(len(n), complex), return_eigenvectors=False)[0]**0.5


class Problem(base.Problem):
    """Adds the slopes: `ds` = [(t, slope)], `ds` = [(1, 0)] for a local potential."""

    def __init__(self, A, N, top, nu, ab, cs, ds=((1.0, 0.0),)):
        super().__init__(A, N, top, nu, ab, cs)
        self.ds = ds

    def reach(self, a, b, d, u, rel=0.0, t=0.0):
        """Largest s with g - s^2 - 2 s sqrt(Y) - s d (Y + u) - rel (Y + t) >= 0, and with s d + rel < a."""
        Y = (self.g + self.mu + b) / a
        half, room = Y**0.5 + d * (Y + u) / 2, self.g - rel * (Y + t)
        if room <= 0 or rel >= a:
            return 0.0
        s = (half**2 + room)**0.5 - half
        return min(s, 0.999 * (a - rel) / d) if d else s

    def strip(self):
        return max(self.reach(a, b, d, u) for a, b in self.ab for u, d in self.ds)

    def box(self, h, s, a, b, d, u, rel=0.0, t=0.0):
        """Lemma 2 with E: half-diagonal of the box for |Re zeta| <= h, |Im zeta| = eta, h^2 + eta^2 = s^2."""
        eta, small = (s * s - h * h)**0.5, s * d
        A, M, extra = a - rel - small, self.mu + b, rel * t + small * u
        if A <= 0:
            return np.inf, eta
        low = -b - eta**2 - extra - h * h / A
        root = (h + (h * h + A * (M + eta**2 + extra))**0.5) / A
        im = 2 * eta * root + 2 * h * eta + rel * (root**2 + t) + small * (root**2 + u)
        return np.hypot((self.mu - low) / 2, im), eta

    def energy_part(self):
        best = np.inf
        for a, b in self.ab:
            for u, d in self.ds:
                s = self.reach(a, b, d, u)
                if s > self.h:
                    box, eta = self.box(self.h, s, a, b, d, u)
                    best = min(best, self.N * box * self.lattice_sum(eta))
        return best

    def density_part(self):
        best, tried = np.inf, sorted(((self.reach(a, b, d, u), a, b, u, d) for a, b in self.ab for u, d in self.ds), reverse=True)[:12]
        for _, a, b, u, d in tried:
            for t, c in self.cs:
                for rel in self.g / ((self.g + self.mu + b) / a + t) * np.geomspace(1e-4, 0.9, 25):
                    s = self.reach(a, b, d, u, rel, t)
                    if s > self.h:
                        box, eta = self.box(self.h, s, a, b, d, u, rel, t)
                        best = min(best, self.N * box * self.lattice_sum(eta) * c / rel)
        return best


class Joint(Problem):
    """The same with `ds` the slopes of kinetic and nonlocal part together: s d (Y + u) takes the place of 2 s sqrt(Y) + s d (Y + u)."""

    def reach(self, a, b, d, u, rel=0.0, t=0.0):
        Y = (self.g + self.mu + b) / a
        half, room = d * (Y + u) / 2, self.g - rel * (Y + t)
        if room <= 0 or rel >= a:
            return 0.0
        return min((half**2 + room)**0.5 - half, 0.999 * (a - rel) / d)

    def box(self, h, s, a, b, d, u, rel=0.0, t=0.0):
        eta, small = (s * s - h * h)**0.5, s * d
        A, extra = a - rel - small, rel * t + small * u
        if A <= 0:
            return np.inf, eta
        square = (self.mu + b + eta**2 + extra) / A
        return np.hypot((self.mu + b + eta**2 + extra) / 2, 2 * h * eta + rel * (square + t) + small * (square + u)), eta


def width(p, m, e):
    """(11)': [4A, 2B^2, width] on the m x m x m grid, e = <u - l>."""
    p.on((m,) * 3)
    A, B = p.energy_part(), p.density_part()
    alpha = e3.alpha(p, e) if e > 0 else 0.0
    return [4 * A, 2 * B * B, 4 * A + (alpha + 2 * B)**2 / 2 + 2 * e]


def smallest_m(p, e, target=TARGET):
    if p.strip() <= 0 or (e3.alpha(p, e)**2 / 2 + 2 * e if e > 0 else 0) >= target:
        return None
    hi = 8
    while width(p, hi, e)[2] > target:
        hi *= 2
        if hi > 20000:
            return None
    lo = hi // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if width(p, mid, e)[2] <= target else (mid, hi)
    return hi


def cost(p, e, seconds):
    """[m, orbits, CPU h, width] of the smallest fcc grid."""
    m = smallest_m(p, e)
    if not m:
        return ["none"]
    n = lih.orbits(m)
    return [m, n, n * seconds / 3600, width(p, m, e)[2]]


# --- one k-point: (6N), (8N) with the projectors, b, and the CPU time ------------------------------------------------------------------

base_residuals, base_parts = base.residuals, base.count_parts


def residuals(d, k, W_r, X, G, nu, ab):
    """(6N): as in ../rhfscreen, with V_nl X, which has entries on every wave (here up to the same far cutoff; a proof cuts the projectors)."""
    if not d.channels:
        return base_residuals(d, k, W_r, X, G, nu, ab)
    far, T = d.ball((d.ecut**0.5 + R_CUT)**2 * 0.999, k)
    at, x = d.index(far), np.zeros((d.G2.size, X.shape[1]))
    x[d.index(G)] = X
    Y, (beta, h) = x[at], d.beta(far, k)
    HY = np.stack([d.times(W_r, at, x[:, j]) for j in range(X.shape[1])], 1) + T[:, None] * Y + beta @ (h @ (beta.T @ Y))
    M = Y.T @ HY
    R = HY - Y @ M
    s = np.linalg.eigvalsh((M + M.T) / 2)[-1]
    return s, lih.weighted((R**2).sum(1), T, s, nu, ab)


def count_parts(d, k, G, X, ecut, far, c):
    """(8N): W stays alone where its row norm is used; V_nl joins the block B, and |P V_nl Q2| <= |h^1/2 beta_P^T| |h^1/2 beta_Q2^T| joins w_2."""
    T, n, columns, square, outside = base_parts(d, k, G, X, ecut, far, c)
    if not d.channels:
        return T, n, columns, square, outside
    root = lambda E: np.linalg.cholesky(d.beta([[0, 0, 0]], k)[1]).T @ d.beta(E, k)[0].T
    waves = d.ball(far, k)[0]
    F = root(waves)
    n2, T2 = d.ball(24.0**2, k)
    tail = np.linalg.norm(root(n2[T2 > far]), 2)

    def more(part):
        W, B = columns(part)
        return W, B + F[:, :n].T @ F[:, part]

    return T, n, more, square, outside + np.linalg.norm(F[:, :n], 2) * tail


base.residuals, base.count_parts = residuals, count_parts


def b_of(d, a_values, ks, nonlocal_=True):
    """b(a) = - min over ks of the lowest level of (1-a) D_k^2 + W (+ V_nl(k)), one column per k."""
    W_r, out = d.real_space(d.W), []
    e = d if nonlocal_ else Crystal(d.A, d.atoms, d.N, d.ecut, d.rho_cut)
    for k in ks:
        U, row = None, []
        for a in a_values:
            _, _, w, U = e.solve(k, W_r, 1, U, 1e-5, 1 - a)
            row.append(-w[0])
        out.append(row)
    return np.array(out).T


# --- storing ------------------------------------------------------------------------------------------------------------------------

def stored():
    path = HERE / "results.toml"
    return tomllib.loads(path.read_text()) if path.exists() else {}


def save(section, values):
    """Replace one section of results.toml."""
    def show(x):
        if isinstance(x, (bool, np.bool_)):
            return str(bool(x)).lower()
        if isinstance(x, str):
            return f'"{x}"'
        if isinstance(x, (list, tuple, np.ndarray)):
            return "[" + ", ".join(show(y) for y in x) + "]"
        return str(int(x)) if isinstance(x, (int, np.integer)) else repr(float(f"{x:.8g}"))
    data = {**stored(), section: values}
    text = "# Written by estimate.py. Floats, nothing here is a proof. Ry and bohr.\n"
    for name in sorted(data):
        text += f"\n[{name}]\n" + "".join(f"{key} = {show(x)}\n" for key, x in data[name].items())
    (HERE / "results.toml").write_text(text)
    print(section, {k: show(v) for k, v in values.items()}, flush=True)


# --- commands ---------------------------------------------------------------------------------------------------------------------

def helium():
    """fcc helium through this file: the strip, m for 1e-3 Ry and the CPU hours of notes/rhf-kgrid-3d.md and rhf-local-psp.md."""
    c = base.ground("he-fcc", 200, 4)
    cs = [(t, base.c_w(c, t, [(0, 0, 0)])) for t in TS]
    p = Problem(c.A, 1, c.levels[:, 0].max(), lih.base.NU, lih.base.A_B, cs)
    out, w = cost(p, 5e-7, 6.68), width(p, 40, 5e-7)
    save("helium", {"strip": p.strip(), "m_orbits_hours_width": out, "width_at_40": w, "passed": 36 <= out[0] <= 42 and abs(p.strip() / 0.0711 - 1) < 0.01})


def compare():
    """Our levels against DFTK's at Gamma, X, L and one general k. Arguments: cutoff, grid."""
    ecut, m = int(sys.argv[2]), int(sys.argv[3])
    z = tomllib.loads((HERE / "dftk.toml").read_text())[f"ar-{ecut}-{m}"]
    c = ground("ar", ecut, m)
    W_r, worst = c.real_space(c.W), {}
    for name, k in {"G": (0, 0, 0), "X": (.5, .5, 0), "L": (.5, 0, 0), "general": (.1, .23, .37)}.items():
        e = c.solve(k, W_r, 5)[2][:5]
        worst[name] = np.abs(e - np.array(z["levels"][name])[:5]).max()
    save(f"compare-{ecut}-{m}", {"energy": c.energy, "energy_difference": c.energy - z["energy"], **worst, "passed": max(worst.values()) < 1e-4})


def b_table():
    """(3)' for argon with and without V_nl, at Gamma, X, L and a general k. Argument: cutoff."""
    d = moved(ground("ar", 80, 4), int(sys.argv[2]))
    ks = [(0, 0, 0), (.5, .5, 0), (.5, 0, 0), (.1, .23, .37)]
    b = b_of(d, A_RANGE, ks)
    save(f"b-{sys.argv[2]}", {"a": A_RANGE, "with": b.max(1), "with_at_0": b[:, 0], "k_of_the_largest": b.argmax(1),
                              "without_at_0": b_of(d, A_RANGE, ks[:1], False)[:, 0]})


def slope_table():
    """The new term: slopes d(t) at several |zeta|, and c_w(t)."""
    c = ground("ar", 80, 4)
    ks = base.grid(c.ops, (2,) * 3)[0]
    save("slopes", {"t": TS, **{f"s_{round(100 * s):03d}": slopes(c, TS, s, number=6) for s in (0.01, 0.03, 0.1, 0.3)},
                    "kinetic_alone": [2 * max((T / (T + t)**2).max()**0.5 for k in ks for T in [c.ball(400, k)[1]]) for t in TS],
                    "c_w": [base.c_w(c, t, ks) for t in TS]})


def table_ab(raise_b=1.0, ecut=160):
    z = stored()[f"b-{ecut}"]
    return [(a, b * raise_b) for a, b in zip(z["a"], z["with"])]


def levels_ar(m=8):
    z = tomllib.loads((HERE / "dftk.toml").read_text())[f"ar-80-{m}"]
    return z["top"], z["next"]


def cut_table():
    """Which cutoff the count (8N) needs, in floats. Arguments: which k (0 Gamma, 1 general), cutoffs."""
    which, cuts = int(sys.argv[2]), [float(x) for x in sys.argv[3:]]
    k, (top, nxt) = [(0, 0, 0), (.1, .23, .37)][which], levels_ar()
    d = moved(ground("ar", 80, 4), 80)
    G, _, e, U = d.solve(k, d.real_space(d.W), 4, None, 1e-5)
    X = np.linalg.qr(U[:, :4])[0]
    t = time.process_time()
    out = base.count_float(d, k, G, X, nxt - 0.01, table_ab(), cuts)
    save(f"cuts-{which}", {"cut": cuts, "margin": [v[0] for v in out.values()], "a": [v[1] for v in out.values()], "n": [v[2] for v in out.values()],
                           "seconds": time.process_time() - t})


def k_time():
    """CPU s of one k-point and the (6N) loss. Arguments: which k, cutoff of the trial vectors, cutoff of the count, a of the count."""
    which, ecut, cut, a = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    k, (top, nxt), ab = [(0, 0, 0), (.1, .23, .37)][which], levels_ar(), table_ab()
    d = moved(ground("ar", 80, 4), ecut)
    parts, loss, margin, n = base.kpoint_time(d, k, d.real_space(d.W), nxt - 0.01, ab, min(ab, key=lambda x: abs(x[0] - a)), cut)
    save(f"time-{which}-{ecut}", {"solve_products_densities_count_all": parts, "loss": loss, "margin": margin, "n": n, "count_cut": cut})


def covering(m):
    return base.covering_radius(2 * np.pi * np.linalg.inv(base.fcc(A_AR)).T / m)


def grids():
    """Low, central, high, and one thing changed at a time. Seconds per k: the pieces timed at 280 Ry at the general k, times 38/24.
    `separate`: kinetic and nonlocal part of the step bounded one by one. The others: together, slope 1/sqrt(t) as for the kinetic part alone."""
    top, nxt = levels_ar()
    z, own = stored(), stored()["time-1-280"]["solve_products_densities_count_all"][-1]
    e, sec, he = z["time-1-280"]["loss"], own * 38 / 24, top + 0.707
    cs, ds, off = list(zip(TS, z["slopes"]["c_w"])), list(zip(TS, z["slopes"]["s_003"])), [(1.0, 0.0)]
    joint = [(t, t**-0.5) for t in np.geomspace(1, 40, 25)]
    ab, A = table_ab(1.01), base.fcc(A_AR)
    bare = [(a, 1.01 * b) for a, b in zip(z["b-160"]["a"], z["b-160"]["without_at_0"])]
    # (3)' proven on a 16^3 mesh and carried by q: |2 q.D + E| <= q (D^2 + 2)/sqrt(2), so a loses q (1 + a)/sqrt(2) and b twice that
    q = covering(16) / 2**0.5
    carried = [(a - q * (1 + a), b + 2 * q * (1 + a)) for a, b in ab if a > 0.12]
    cases = {"low": (Joint, nxt, table_ab(1.0), joint, 0.0, sec / 2), "central": (Joint, nxt - 0.01, ab, joint, e, sec),
             "high": (Joint, nxt - 0.02, table_ab(1.05), joint, e, 2 * sec), "separate_low": (Problem, nxt, table_ab(1.0), ds, 0.0, sec / 2),
             "separate": (Problem, nxt - 0.01, ab, ds, e, sec), "separate_high": (Problem, nxt - 0.02, table_ab(1.05), ds, e, 2 * sec),
             "no_new_term": (Problem, nxt - 0.01, ab, off, e, sec), "no_V_nl_in_b": (Joint, nxt - 0.01, bare, joint, e, sec),
             "no_V_nl_in_b_no_loss": (Joint, nxt - 0.01, bare, joint, 0.0, sec), "b_carried_from_16": (Joint, nxt - 0.01, carried, joint, e, sec),
             "gap_of_helium": (Joint, he, ab, joint, e, sec), "gap_of_helium_separate": (Problem, he, ab, ds, e, sec)}
    out = dict(seconds=sec, loss=e)
    for name, (kind, nu, table, slope, loss, seconds) in cases.items():
        p = kind(A, 4, top, nu, table, cs, slope)
        out[name], out[name + "_strip"] = cost(p, loss, seconds), p.strip()
    save("grids", out)


def limit():
    """How far the method (S H(k + iy) positive) and the levels themselves (no level on Re z = mu) let the strip go, in floats at 25 Ry."""
    top, nxt = levels_ar()
    d, mu, out = moved(ground("ar", 80, 4), 25), (top + nxt) / 2, {}
    for name, k in {"G": (0, 0, 0), "X": (.5, .5, 0), "L": (.5, 0, 0), "general": (.1, .23, .37)}.items():
        n = d.ball(25, k)[0]
        W = d.W.ravel()[d.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
        K = (n + np.array(k)) @ d.B

        def H(zeta, projectors_=True):
            q = K + zeta
            beta, h = d.beta(n, k, zeta if projectors_ else 0.0)
            return np.diag((q * q).sum(1)) + W + beta @ h @ beta.T

        w, U = np.linalg.eigh(H(0.0))
        S = (U * np.sign(w - mu)) @ U.T

        def positive(zeta, p):
            M = S @ (H(zeta, p) - mu * np.eye(len(n)))
            return sl.eigvalsh((M + M.conj().T) / 2, subset_by_index=[0, 0])[0] > 0

        def clear(zeta, p):
            return (np.linalg.eigvals(H(zeta, p)).real < mu).sum() == 4

        for label, ok, p, steps in (("method", positive, True, 8), ("method_kinetic_alone", positive, False, 8), ("levels", clear, True, 6)):
            best = 9.0
            for v in ([1, 0, 0], [1, 1, 0], [1, 1, 1]):
                v, lo, hi = np.array(v) / np.linalg.norm(v), 0.0, 0.6
                for _ in range(steps):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if ok(1j * mid * v, p) else (lo, mid)
                best = min(best, (lo + hi) / 2)
            out.setdefault(label, []).append(best)
    save("limit", {"k": ["Gamma", "X", "L", "general"], **out})


def local_only():
    """Argon with the projectors switched off, own density: levels at three points. The iteration does not converge (note)."""
    c = ground("ar-local", 80, 4)
    W_r = c.real_space(c.W)
    save("local-only", {"energy": c.energy, **{x: c.solve(k, W_r, 6)[2][:6] for x, k in {"G": (0, 0, 0), "X": (.5, .5, 0), "L": (.5, 0, 0)}.items()}})


T_JOINT = (2.0, 4.0, 6.0, 8.0, 12.0, 20.0)


def joint_table():
    """Slopes of 2 zeta.D + E together, and of 2 zeta.D alone (at most 1/sqrt(t)), at |zeta| = 0.03."""
    c, s = ground("ar", 80, 4), 0.03
    ks = base.grid(c.ops, (2,) * 3)[0] + [(0.11, 0.23, 0.37)]
    save("joint", {"t": T_JOINT, **{label: [max(joint_norm(c, k, s * z, t, nonlocal_=on) for k in ks for z in directions(4)) / s for t in T_JOINT]
                                    for label, on in (("together", 1.0), ("kinetic", 0.0))}})


def levels_off():
    """The levels of argon's own W with the projectors taken out."""
    c = ground("ar", 80, 4)
    W_r = c.real_space(c.W)
    save("levels-off", {x: c.solve(k, W_r, 6, nonlocal_=0.0)[2][:6] for x, k in {"G": (0, 0, 0), "X": (.5, .5, 0), "L": (.5, 0, 0)}.items()})


def price_per_k():
    """CPU s of the pieces at the general k with and without the projectors in the same W, a fixed number of operator calls and one count."""
    top, nxt = levels_ar()
    d = moved(ground("ar", 80, 4), 280)
    bare, k, out = Crystal(d.A, d.atoms, d.N, d.ecut, d.rho_cut), (.1, .23, .37), {}
    bare.V, bare.rho, W_r = d.V, d.rho, d.real_space(d.W)
    G, _, _, U = d.solve(k, W_r, 4, None, 1e-3)
    X, pair = np.linalg.qr(U[:, :4])[0], (0.65, 6.0)
    for name, c in (("with", d), ("without", bare), ("with_again", d), ("without_again", bare)):
        at, (beta, h), clock = c.index(G), d.beta(G, k), [time.process_time()]
        for _ in range(20):
            Y = beta @ (h @ (beta.T @ X)) if c is d else 0
            for j in range(4):
                f = np.zeros(c.G2.size)
                f[at] = X[:, j]
                Y = Y + c.times(W_r, at, f)[:, None]
        clock.append(time.process_time())
        base.residuals(c, k, W_r, X, G, nxt - 0.01, [pair])
        clock.append(time.process_time())
        base.count_exact(c, k, G, X, -30.0, *pair, 20)                               # nu far down: only the arithmetic is timed
        out[name] = np.diff([*clock, time.process_time()])
    save("price-per-k", dict(pieces="80 products with H, residual, count", mesh_16_orbits=lih.orbits(16), orbits_42=lih.orbits(42), **out))


def joint_attack():
    """Try to push || T^-1/2 (2 zeta.D + E) T^-1/2 || / |zeta| above the kinetic 1/sqrt(t): k such that one wave has |K| = r sqrt(t), where the
    kinetic norm is attained at r = 1, along 6 directions v, and zeta along v and at random. Values are the norm times sqrt(t)."""
    c, s, rng, ts, out = ground("ar", 80, 4), 0.03, np.random.default_rng(11), (1.0, 2.0, 4.0, 6.0, 8.0, 12.0), {}
    vs = [np.array(v, float) for v in ([1, 0, 0], [1, 1, 0], [1, 1, 1])] + list(rng.normal(size=(3, 3)))
    for t in ts:
        best = (0.0,)
        for v in vs:
            v = v / np.linalg.norm(v)
            for r in (0.9, 1.0, 1.1):
                k = tuple(c.A @ (r * t**0.5 * v) / (2 * np.pi))
                k = tuple(np.array(k) - np.round(k))
                z = rng.normal(size=3) + 1j * rng.normal(size=3)
                for name, x in (("real", v), ("imaginary", 1j * v), ("random", z / np.linalg.norm(z))):
                    best = max(best, (joint_norm(c, k, s * x, t, reach=20.0) / s * t**0.5, r, name))
        out[t] = best
    save("joint-attack", dict(t=ts, norm_times_root_t=[v[0] for v in out.values()], where=[v[2] for v in out.values()], r=[v[1] for v in out.values()]))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
