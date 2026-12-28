# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float estimates for notes/lih-scoping.md: what a certificate for rocksalt LiH, two occupied bands, would cost.
NOTHING HERE IS A PROOF, and nothing here is a certificate. PLAN.md says what is computed and why.

    uv run experiments/rhflih/estimate.py helium           # test of the estimator on helium; run it first
    uv run experiments/rhflih/estimate.py ground           # energy and levels on the 4x4x4 grid at 200 Ry, against DFTK
    uv run experiments/rhflih/estimate.py constants        # gap, b(a), c_w, strip
    uv run experiments/rhflih/estimate.py linear           # <u-l> against the cutoff of the trial vectors
    uv run experiments/rhflih/estimate.py size             # cutoff and size n of the count
    uv run experiments/rhflih/estimate.py rehearse         # CPU time per k-point
    uv run experiments/rhflih/estimate.py verdict          # m, CPU hours, width, what decides, gains
Each writes its section of results.toml. A prime marks equations of notes/rhf-kgrid-3d.md, plain numbers those of
notes/rhf-local-psp.md. Energies in Ry, lengths in bohr, k and G in units of 2 pi/a.
"""
import importlib.util
import math
import sys
import time
import tomllib
from itertools import combinations, permutations, product
from pathlib import Path

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("rhfpsp_estimate", HERE.parent / "rhfpsp" / "estimate.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
import numpy as np
import scipy.fft as sf
import scipy.linalg as sl

# Z, r_loc, C1..C4 in Hartree atomic units: CP2K file GTH_POTENTIALS, entries GTH-PADE-q1 and GTH-PADE-q3, no projectors
H = (1, 0.2, (-4.18023680, 0.72507482, 0.0, 0.0))
LI = (3, 0.4, (-14.03486849, 9.55347627, -1.76648817, 0.08436998))
A_LIH = 7.72
A_RANGE = np.linspace(0.05, 0.95, 19)
POINTS = {"Gamma": (0, 0, 0), "X": (1, 0, 0), "L": (0.5, 0.5, 0.5), "W": (1, 0.5, 0)}
TARGET, CPU_LIMIT = 1e-3, 20.0
OUT = HERE / "results.toml"


def v_loc(K, omega, atom):
    """Fourier coefficient in Ry at |K| > 0 in 1/bohr: formula (5) of Hartwigsen, Goedecker and Hutter (1998)."""
    Z, r, C = atom
    x = (K * r)**2
    poly = C[0] + C[1] * (3 - x) + C[2] * (15 - 10 * x + x**2) + C[3] * (105 - 105 * x + 21 * x**2 - x**3)
    return 2 / omega * np.exp(-x / 2) * (-4 * np.pi * Z / K**2 + (2 * np.pi)**1.5 * r**3 * poly)


def v_real(r, atom):
    """The same potential in real space, in Hartree."""
    Z, r0, C = atom
    y = (r / r0)**2
    return -Z / r * math.erf(r / (2**0.5 * r0)) + math.exp(-y / 2) * sum(c * y**i for i, c in enumerate(C))


class LiH(base.Crystal):
    """H at the origin, Li at (a/2)(1, 1, 1): the phase of Li is +1 for even triples and -1 for odd ones."""

    def __init__(self, ecut=100, rho_cut=None):
        super().__init__(A_LIH, base.HELIUM, ecut, rho_cut)
        n = np.fft.fftfreq(self.L, 1 / self.L).astype(int)                     # G = (-n1 + n2 + n3, ...), so n1 + n2 + n3 has its parity
        sign = 1 - 2 * ((n[:, None, None] + n[None, :, None] + n[None, None, :]) & 1)
        K = (self.unit * np.where(self.G2 == 0, 1, self.G2))**0.5
        V = v_loc(K, self.omega, H) + sign * v_loc(K, self.omega, LI)
        self.V = np.where(self.inside & (self.G2 > 0), V, 0)
        self.N = 2
        x = self.unit * self.G2
        self.rho = 2 * np.exp(-x / 3) + 2 * sign * np.exp(-x / 16)             # start: two electrons at each nucleus
        self.crop()

    def crop(self):
        self.rho = np.where(self.unit * self.G2 <= self.rho_cut + 1e-9, self.rho, 0)
        self.rho[0, 0, 0] = 2 * self.N

    def scf(self, m=4, tol=1e-9, log=print):
        self.ks, self.sizes = base.grid(m)
        weight, U = self.sizes / self.sizes.sum(), [None] * len(self.ks)
        for step in range(60):
            W_r, new, level, self.levels = self.real_space(self.W), np.zeros_like(self.V), 0.0, []
            for i, k in enumerate(self.ks):
                G, T, e, U[i] = self.solve(k, W_r, count=self.N, start=U[i], tol=max(1e-8, 10**(-3.0 - step)))
                for j in range(self.N):
                    new += weight[i] * self.density(G, U[i][:, j])
                level += weight[i] * e[:self.N].sum()
                self.levels.append(e[:self.N + 1])
            diff = np.where(self.unit * self.G2 <= self.rho_cut, self.symmetrise(new) - self.rho, 0)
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


def crystal(ecut=200, m=4):
    """The self-consistent crystal, its density kept in cache/."""
    path = HERE.parents[1] / "cache" / f"rhflih-{ecut}-{m}.npz"
    c = LiH(ecut)
    if path.exists():
        z = np.load(path)
        c.rho, c.levels, c.energy = z["rho"], z["levels"], float(z["energy"])
        c.ks, c.sizes = base.grid(m)
    else:
        c.scf(m)
        path.parent.mkdir(exist_ok=True)
        np.savez(path, rho=c.rho, levels=c.levels, energy=c.energy)
    return c


def moved(c, ecut):
    """`moved` of ../rhfpsp/estimate.py for this crystal: V and rho cut at R_CUT, box large enough for an exact W psi."""
    R2 = base.R_CUT**2
    d = LiH(ecut, (ecut**0.5 + base.R_CUT)**2)
    n = np.argwhere(c.unit * c.G2 <= min(R2, c.rho_cut))
    n = np.where(n > c.L // 2, n - c.L, n)
    d.rho = np.zeros_like(d.V)
    d.rho[tuple((n % d.L).T)] = c.rho[tuple((n % c.L).T)]
    d.V = np.where(d.unit * d.G2 <= R2, d.V, 0)
    return d


def lowest_b(d, a):
    """b(a) of (3)': minus the lowest level of (1-a) D^2 + W at k = 0."""
    W_r = d.real_space(d.W)
    return -d.solve((0, 0, 0), W_r, tol=1e-5, kinetic=1 - a)[2][0]


# --- the k-grid bounds ----------------------------------------------------------------------------------------------------

e3 = base.bounds()


class Problem(base.Problem):
    """What the bounds of ../rhf1k/estimate3d.py ask for, for N pairs per cell."""

    def __init__(self, a, N, top, nu, ab, cs=None):
        self.unit, self.kappa, self.N, self.ab = (2 * np.pi / a)**2, 8 / (np.pi * a), N, ab
        self.mu, self.g = (top + nu) / 2, (nu - top) / 2
        R = np.array([v for v in product(range(-9, 10), repeat=3) if sum(v) % 2 == 0 and any(v)])
        self.R = a / 2 * np.sqrt((R**2).sum(1))
        self.cs = cs or [(t, self.c_w(t)) for t in (0.25, 0.5, 1, 2, 4, 8)]


SNF = []
for _p in permutations(range(3)):
    for _s in product((1, -1), repeat=3):
        _g = (np.eye(3, dtype=int) * _s)[list(_p)]
        _M = (np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) @ _g @ np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])) // 2 - np.eye(3, dtype=int)
        _d1 = math.gcd(*map(int, _M.ravel()))
        _d2 = math.gcd(*(int(_M[r[0], c[0]] * _M[r[1], c[1]] - _M[r[0], c[1]] * _M[r[1], c[0]])
                         for r in combinations(range(3), 2) for c in combinations(range(3), 2)))
        _d3 = abs(round(np.linalg.det(_M)))
        SNF.append((_d1, _d2 // _d1 if _d1 else 0, _d3 // _d2 if _d2 else 0))


def orbits(m):
    """Orbits of the m x m x m grid under the 48 operations, exactly, by Burnside's lemma: g fixes prod gcd(d_i, m) points, d_i the
    elementary divisors of g - 1 on the reciprocal lattice."""
    return sum(math.prod(math.gcd(d, m) for d in s) for s in SNF) // 48


def density_part(p, m, h=None, factor=1.0):
    """(8)' with N, as in estimate3d.py, with two additions: h of the mesh of counts, and a strip `factor` times wider."""
    h, best = p.cover(m) if h is None else h, np.inf
    for (a, b), (t, c) in product(p.ab, p.cs):
        for rel in p.g / ((p.g + p.mu + b) / a + t) * np.geomspace(1e-4, 0.9, 30):
            size = factor * e3.reach(p, a, b, rel, t)
            if size > h:
                eta = np.sqrt(size**2 - h * h)
                best = min(best, p.N * e3.box(p, h, eta, a, b, rel, t)[2] * p.lattice_sum(eta * m) * c / rel)
    return best


def width(p, m, e, h=None, factor=1.0):
    """(11)': the parts 4A, 2B^2 and the whole width, for e = <u - l> summed over the bands."""
    strip = None if factor == 1 else factor * max(e3.reach(p, a, b) for a, b in p.ab)
    A, B = e3.energy_part(p, m, h=h, s=strip)[0], density_part(p, m, h, factor)
    alpha = e3.alpha(p, e) if e > 0 else 0.0
    return 4 * A, 2 * B * B, 4 * A + (alpha + 2 * B)**2 / 2 + 2 * e


def smallest_m(p, e, target=TARGET, **kw):
    """The smallest m with width <= target, by bisection (the width falls with m), or None if e alone is too large."""
    if (e3.alpha(p, e)**2 / 2 + 2 * e if e > 0 else 0) >= target:
        return None
    hi = 8
    while width(p, hi, e, **kw)[2] > target:
        hi *= 2
        if hi > 200000:
            return None
    lo = hi // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if width(p, mid, e, **kw)[2] <= target else (mid, hi)
    return hi


# --- the checker at one k-point -------------------------------------------------------------------------------------------

def count_matrix(d, k, G, X, u, nu, ecut, far=300.0):
    """The parts of (8) for H_k + sum_j c_j v_j v_j^T - nu, c_j = nu - u_j + 2: a rank-N lift, assumed."""
    waves = base.ball(far / d.unit, k)
    T = d.unit * ((waves + np.array(k))**2).sum(1)
    n = int((T <= ecut).sum())
    c = nu - u + 2.0
    dense = np.zeros((d.L**3, len(u)))
    dense[d.index(G)] = X
    x = dense[d.index(waves)]
    W = base.block(d, waves[:n], waves)
    missing = max(0, n * (d.W**2).sum() - (W**2).sum())**0.5 + sum(c[j] * np.sqrt(max(0, 1 - x[:, j] @ x[:, j])) for j in range(len(u)))
    return T, n, W + (x[:n] * c) @ x.T, missing


def count_float(d, k, G, X, u, nu, ab, ecut, far=300.0):
    """Lower bound of the count minus nu, in floats, over the pairs (a, b); positive means that the count succeeds."""
    T, n, B, missing = count_matrix(d, k, G, X, u, nu, ecut, far)
    best = (-np.inf, 0, 0)
    for a, b in ab:
        if a * ecut - b - nu > 0.05:
            S = B[:, :n] + np.diag(T[:n] - nu) - (B[:, n:] / (a * T[n:] - b - nu)) @ B[:, n:].T
            s = sl.eigvalsh(S, subset_by_index=[0, 0])[0] - missing**2 / (a * far - b - nu)
            best = max(best, (s, a, b))
    return *best, n


def count_exact(d, k, G, X, u, nu, a, b, ecut, far=300.0):
    """complement_count of ../rhfpsp/estimate.py with the rank-N lift: exact products, exact residual of the factor."""
    bits, wbits = 28, 16
    T, n, B, missing = count_matrix(d, k, G, X, u, nu, ecut, far)
    B = np.rint(B * 2.0**bits)
    w = np.ceil(2.0**wbits / np.sqrt(a * T[n:] - b - nu))
    S = B[:, :n].astype(np.int64).astype(object) * 2**(bits + 2 * wbits) - base.exact_product((B[:, n:] * w).astype(np.int64))
    for i in range(n):
        S[i, i] += int((T[i] - nu) * 2.0**40) * 2**(2 * bits + 2 * wbits - 40)
    S = S // 2**(2 * bits + 2 * wbits - 60)
    loss = missing**2 / (a * far - b - nu) + 2.0**-(bits + 1) * len(T)
    s = sl.eigvalsh(S.astype(float) / 2.0**60, subset_by_index=[0, 0])[0] - 1e-4
    for i in range(n):
        S[i, i] -= int(s * 2.0**60)
    return s - base.factor_residual(S, 30) - loss, n


def weighted(r2, T, rho, nu, ab):
    """`weighted` of ../rhfpsp/estimate.py with sigma down to 1e-4. Its smallest sigma, 0.02, leaves no positive denominator when rho is
    as close to nu as at X here (0.045 Ry)."""
    best = np.inf
    for (a, b), sigma in product(ab, np.geomspace(1e-4, 1, 60)):
        A = sigma * (a * T - b) + (1 - sigma) * nu - rho
        if A.min() > 0:
            best = min(best, (r2 / A).sum())
    return best


def residual_loss(T, HX, X, nu, ab):
    """(6) with one residual per band. Assumed: the losses add, with the larger u in every denominator. Returns u and the loss."""
    u = (X * HX).sum(0)
    R = HX - X @ (X.T @ HX)
    return u, sum(weighted(R[:, j]**2, T, u.max(), nu, ab) for j in range(X.shape[1]))


# --- results --------------------------------------------------------------------------------------------------------------

def stored():
    return tomllib.loads(OUT.read_text()) if OUT.exists() else {}


def save(section, values):
    data = stored()
    data[section] = values

    def show(x):
        if isinstance(x, (list, tuple, np.ndarray)):
            return "[" + ", ".join(map(show, x)) + "]"
        if isinstance(x, str):
            return f'"{x}"'
        if isinstance(x, (bool, np.bool_)):
            return str(bool(x)).lower()
        return str(int(x)) if isinstance(x, (int, np.integer)) else repr(float(f"{float(x):.8g}"))

    text = "# Float estimates written by estimate.py; Ry, bohr, CPU s. Nothing here is proven.\n"
    for name in sorted(data):
        text += f"\n[{name}]\n" + "".join(f"{key} = {show(x)}\n" for key, x in data[name].items())
    OUT.write_text(text)
    print(section, values, flush=True)


# --- commands -------------------------------------------------------------------------------------------------------------

def helium():
    """The estimator on helium, with the test of PLAN.md."""
    c = base.Crystal(ecut=200).scf(4, tol=1e-6)
    top = c.levels[:, 0].max()
    d = base.moved(c, 300)
    ours = [lowest_b(d, a) for a, _ in base.A_B]
    p = Problem(base.A_HE, 1, top, base.NU, base.A_B)
    m, w40 = smallest_m(p, 5e-7), width(p, 40, 5e-7)
    e = base.moved(c, 600)
    W_r, near = e.real_space(e.W), base.ball(base.R_CUT**2 / e.unit)
    W_int = np.rint(e.W.ravel()[e.index(near)] * 2.0**40).astype(np.int64)
    ks = base.grid(40)[0]
    times = [kpoint_time(e, ks[i], W_r, near, W_int, base.NU, base.A_B, 30.0, 1)[-1] for i in (len(ks) // 3, len(ks) // 2, 2 * len(ks) // 3)]
    cpu = orbits(40) * np.mean(times) / 3600
    save("helium", {"top": top, "b_table": [b for _, b in base.A_B], "b_ours": ours, "c_w": [x for _, x in p.cs],
                    "largest_strip": max(e3.reach(p, a, b) for a, b in p.ab), "smallest_m": m, "width_at_40": w40, "orbits_at_40": orbits(40),
                    "cpu_s_per_k": times, "cpu_h_at_40": cpu,
                    "passed": 36 <= m <= 42 and 3.5e-4 <= w40[2] <= 6e-4 and 2 <= cpu <= 4.5})


def ground():
    c = crystal()
    W_r, out = c.real_space(c.W), {}
    for name, k in POINTS.items():
        out[f"levels_{name}"] = c.solve(k, W_r, count=3)[2][:4]
    out = {"ecut": 200, "grid": 4, "energy": c.energy, **out}
    path = HERE / "dftk" / "results.toml"
    if path.exists() and "k4_E200" in (x := tomllib.loads(path.read_text())):
        x = x["k4_E200"]
        out["energy_minus_dftk"] = c.energy - x["energy"]
        worst = max(abs(np.array(out[f"levels_{q}"])[:3] - np.array(x[f"levels_{q}"])[:3]).max() for q in POINTS)
        out["largest_level_difference"] = worst
        out["agree"] = abs(out["energy_minus_dftk"]) <= 1e-4 and worst <= 5e-4
    save("ground", out)


def constants():
    c = crystal()
    W_r = c.real_space(c.W)
    ks = base.grid(8)[0]
    e = np.array([c.solve(k, W_r, count=2)[2][:3] for k in ks])
    i, j, l = e[:, 1].argmax(), e[:, 2].argmin(), (e[:, 2] - e[:, 1]).argmin()
    b = {}
    for ecut in (200, 400):
        d = moved(c, ecut)
        b[ecut] = np.array([lowest_b(d, a) for a in A_RANGE])
    top, third = e[i, 1], e[j, 2]
    p = Problem(A_LIH, 2, top, third - 0.01, list(zip(A_RANGE, 1.01 * b[400])))
    strips = [e3.reach(p, x, y) for x, y in p.ab]
    save("constants", {"band1": [e[:, 0].min(), e[:, 0].max()], "band2": [e[:, 1].min(), top], "band3_min": third,
                       "indirect_gap": third - top, "k_of_band2_max": ks[i], "k_of_band3_min": ks[j], "direct_gap": e[l, 2] - e[l, 1],
                       "k_of_direct_gap": ks[l], "a": A_RANGE, "b_200Ry": b[200], "b_400Ry": b[400], "t": [t for t, _ in p.cs],
                       "c_w": [x for _, x in p.cs], "mu": p.mu, "g": p.g, "strip": strips})


def linear():
    c, z = crystal(), stored()["constants"]
    nu, ab, out = z["band3_min"] - 0.01, list(zip(z["a"], 1.01 * np.array(z["b_400Ry"]))), {"cutoff": [], "waves": [], "u_minus_l": []}
    for ecut in (200, 300, 400, 500, 600, 700, 800):
        d, total = moved(c, ecut), 0.0
        W_r = d.real_space(d.W)
        for k, w in zip(*base.grid(2)):
            G, _, _, U = d.solve(k, W_r, count=1, tol=1e-6)
            X = np.linalg.qr(U[:, :2])[0]
            far = base.ball((ecut**0.5 + base.R_CUT)**2 / d.unit * 0.99, k)
            at, T = d.index(far), d.unit * ((far + np.array(k))**2).sum(1)
            Y, HY = np.zeros((len(far), 2)), np.zeros((len(far), 2))
            for j in range(2):
                f = np.zeros(d.L**3)
                f[d.index(G)] = X[:, j]
                Y[:, j] = f[at]
                HY[:, j] = sf.ifftn(sf.fftn(f.reshape(d.V.shape), workers=2) * W_r, workers=2).real.ravel()[at] + T * f[at]
            total += w / 8 * residual_loss(T, HY, Y, nu, ab)[1]
        out["cutoff"].append(ecut), out["waves"].append(len(G)), out["u_minus_l"].append(total)
        print(ecut, len(G), total, flush=True)
    save("linear", out)


def sample(d, m=40, count=3):
    """The k where band 3 is lowest, and `count` points of a fine grid."""
    ks = base.grid(m)[0]
    return [tuple(stored()["constants"]["k_of_band3_min"])] + [ks[i] for i in np.random.default_rng(3).choice(len(ks), count, replace=False)]


def size():
    z = stored()["constants"]
    nu, ab = z["band3_min"] - 0.01, list(zip(z["a"], 1.01 * np.array(z["b_400Ry"])))[4:15:2]    # a = 0.25, 0.35, ..., 0.75
    d = moved(crystal(), 300)
    W_r, cuts = d.real_space(d.W), (20, 25, 30, 35, 40, 50)
    margins, waves, best_a = [np.inf] * len(cuts), [0] * len(cuts), [0.0] * len(cuts)
    for k in sample(d):
        G, _, e, U = d.solve(k, W_r, count=1, tol=1e-6)
        X = np.linalg.qr(U[:, :2])[0]
        for i, E in enumerate(cuts):
            s, a, _, n = count_float(d, k, G, X, e[:2], nu, ab, E)
            waves[i] = max(waves[i], n)
            if s < margins[i]:
                margins[i], best_a[i] = s, a
        print(np.round(k, 3), np.round(margins, 4), flush=True)
    save("size", {"cutoff": cuts, "waves": waves, "worst_margin": [max(x, -99.0) for x in margins], "a": best_a})


def kpoint_time(d, k, W_r, near, W_int, nu, ab, ecut, N):
    """CPU seconds of the parts at one k-point: trial vectors, residuals, densities, count, all. Solving and arithmetic as in `kpoint`."""
    clock = [time.process_time()]
    G, _, e, U = d.solve(k, W_r, tol=1e-5, count=N - 1)
    X = np.linalg.qr(U[:, :N])[0]
    V = [np.rint(X[:, j] * 2.0**32).astype(np.int64) for j in range(N)]
    clock.append(time.process_time())
    products = [base.convolve(G, v, near, W_int) for v in V]
    index = np.unique(np.concatenate([d.index(far) for far, _ in products]), return_index=True)[1]
    far = np.concatenate([far for far, _ in products])[index]
    T, at = d.unit * ((far + np.array(k))**2).sum(1), d.index(far)
    Y, HY = np.zeros((len(far), N)), np.zeros((len(far), N))
    for j, (waves, x) in enumerate(products):
        f = np.zeros(d.L**3)
        f[d.index(G)] = V[j] / 2.0**32
        Y[:, j] = f[at]
        f[:] = 0
        f[d.index(waves)] = x.astype(float) / 2.0**72
        HY[:, j] = f[at] + T * Y[:, j]
    u, loss = residual_loss(T, HY, Y, nu, ab)
    clock.append(time.process_time())
    for v in V:
        base.convolve(G, v, -G, v)
    clock.append(time.process_time())
    _, a, b, _ = max((a * ecut - b, a, b, 0) for a, b in ab)                 # a pair that is allowed; the time does not depend on it
    margin, n = count_exact(d, k, G, X, u, nu, a, b, ecut)
    clock.append(time.process_time())
    parts = np.diff(clock)
    print(f"k {np.round(k, 3)}: u {np.round(u, 5)}, loss {loss:.1e}, count {n} waves, margin {margin:.4f}; CPU s {np.round(parts, 1)}", flush=True)
    return *parts, clock[-1] - clock[0]


def rehearse():
    z, s, l = (stored()[x] for x in ("constants", "size", "linear"))
    nu, ab = z["band3_min"] - 0.01, list(zip(z["a"], 1.01 * np.array(z["b_400Ry"])))
    ecut = next(E for E, x in zip(s["cutoff"], s["worst_margin"]) if x > 0)
    trial = int(sys.argv[2]) if len(sys.argv) > 2 else 800       # the loss at 600 Ry is too large: (9)' multiplies it by 3e4
    d = moved(crystal(), trial)
    W_r, near = d.real_space(d.W), base.ball(base.R_CUT**2 / d.unit)
    W_int = np.rint(d.W.ravel()[d.index(near)] * 2.0**40).astype(np.int64)
    times = [kpoint_time(d, k, W_r, near, W_int, nu, ab, float(ecut), 2) for k in sample(d)]
    save("rehearse", {"trial_cutoff": trial, "count_cutoff": ecut, "parts": ["solve", "residuals", "densities", "count", "all"],
                      "cpu_s": times, "mean_all": np.mean([t[-1] for t in times]),
                      "u_minus_l": l["u_minus_l"][l["cutoff"].index(trial)]})


class Dense(Problem):
    """`bands` for `sharp` of estimate3d.py, at a low cutoff."""
    def attach(self, d, ecut=60):
        self.d, self.ecut = d, ecut

    def bands(self, k, ecut=None):
        P = base.ball((ecut or self.ecut) / self.d.unit, k)
        D = self.d.unit**0.5 * (P + np.array(k, float))
        return P, D, base.block(self.d, P, P) + np.diag((D**2).sum(1))


def verdict():
    z, r = stored()["constants"], stored()["rehearse"]
    top, third, seconds, e = z["band2"][1], z["band3_min"], r["mean_all"], r["u_minus_l"]
    b = np.array(z["b_400Ry"])
    make = lambda nu, raise_b, t=top: Problem(A_LIH, 2, t, nu, list(zip(z["a"], b * raise_b)), list(zip(z["t"], z["c_w"])))
    hours = lambda m, s: orbits(m) * s / 3600
    out = {}
    for name, p, s, loss in (("low", make(third, 1.0), seconds / 2, 0.0), ("central", make(third - 0.01, 1.01), seconds, e),
                             ("high", make(third - 0.02, 1.05), 2 * seconds, e)):
        m = smallest_m(p, loss)
        out[name] = [m, orbits(m), hours(m, s), width(p, m, loss)[2]] if m else ["none"]
        out[f"{name}_strip"] = max(e3.reach(p, x, y) for x, y in p.ab)
        print(name, out[name], flush=True)
    p = make(third - 0.01, 1.01)
    out["alpha2_over_2_per_loss"] = e3.alpha(p, 1e-9)**2 / 2e-9
    ms = [round(out["central"][0] * f) for f in (0.7, 0.8, 0.9, 1.0, 1.1, 1.25)] if len(out["central"]) > 1 else []
    out["table"] = [[m, orbits(m), *width(p, m, e), hours(m, seconds)] for m in ms]
    out["m_at_20h"] = next(m for m in range(4, 5000) if hours(m + 1, seconds) > CPU_LIMIT)
    # What g, or what b, would be enough for 20 CPU h, the rest unchanged. Loss set to zero: it can be made small by the trial cutoff
    M = out["m_at_20h"]
    ok = lambda q: width(q, M, 0.0)[2] <= TARGET
    lo, hi = 0.0, 3.0                                                          # added to nu
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ok(make(third - 0.01 + mid, 1.01)) else (mid, hi)
    out["gap_needed"] = third - 0.01 + hi - top
    lo, hi = 0.0, 1.0                                                          # factor on b; -1 if even b = 0 is not enough
    if ok(make(third - 0.01, 0.0)):
        for _ in range(30):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if ok(make(third - 0.01, mid)) else (lo, mid)
    else:
        lo = -1.0
    out["b_factor_needed"] = lo
    # b(a) >= -(lowest level at k = 0) for every a, so no b is better than that one with a = 1
    ideal = Problem(A_LIH, 2, top, third - 0.01, [(1.0, -z["band1"][0])], p.cs)
    m = smallest_m(ideal, 0.0)
    out["ideal_b"] = [m, orbits(m), hours(m, seconds)] if m else ["none"]
    # The density above is that of the 4^3 grid. The gap (and its place) of the finest grid of DFTK, b unchanged:
    x = tomllib.loads((HERE / "dftk" / "results.toml").read_text())
    x = x[max((name for name in x if name.endswith("_E200")), key=lambda name: int(name[1:].split("_")[0]))]
    finest = make(x["band3_min"] - 0.01, 1.01, x["band2"][1])
    m = smallest_m(finest, 0.0)
    out["finest_grid"], out["finest_grid_gap"], out["finest_gap_result"] = x["k_grid"], x["indirect_gap"], [m, orbits(m), hours(m, seconds)]
    print("finest", out["finest_gap_result"], flush=True)
    # Gains
    q = Dense(A_LIH, 2, top, third, p.ab, p.cs)
    q.attach(moved(crystal(), 60))
    ks = base.grid(4)[0]
    levels = np.array([sl.eigvalsh(q.bands(k)[2], subset_by_index=[1, 2]) for k in ks])
    q.mu = (levels[:, 0].max() + levels[:, 1].min()) / 2
    limit = e3.sharp(q, ks)
    local = []
    for k, x in zip(ks, levels):
        q.mu = x.mean()
        local.append(e3.sharp(q, [k]))
    strip = out["central_strip"]
    direct = make(top + z["direct_gap"] - 0.01, 1.01)                          # same top; only the width of the gap matters
    out["limit_strip"], out["limit_strip_local_mu"], out["limit_strip_by_k"] = limit, min(local), local
    out["k_of_limit_strip"] = ks[int(np.argmin(local))]
    out["local_strip"] = max(e3.reach(direct, x, y) for x, y in direct.ab)
    fine = {"h": 1e-9}
    for name, problem, kw in (("gain_fine_mesh", p, fine), ("gain_largest_strip", p, {**fine, "factor": limit / strip}),
                              ("gain_local_gap", direct, {}), ("gain_local_gap_fine_mesh", direct, fine),
                              ("gain_largest_strip_local_mu", p, {**fine, "factor": min(local) / strip})):
        m = smallest_m(problem, 0.0, **kw)
        out[name] = [m, orbits(m), hours(m, seconds)] if m else ["none"]
        print(name, out[name], flush=True)
    save("verdict", out)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
