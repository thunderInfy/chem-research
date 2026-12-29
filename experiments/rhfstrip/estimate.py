# /// script
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""The strip bound with S = 1 - 2 X X*, in floats, and what it does to the k-grid. Nothing here is a proof.
PLAN.md says what is computed, ../../notes/direct-strip.md states and proves the bound.

    uv run experiments/rhfstrip/estimate.py <command>         results go to results.toml (Ry, bohr)
"""
import copy
import os
import pickle
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import importlib.util
import sys
import tomllib
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy.linalg as sl
from scipy.optimize import minimize
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("rhfnonlocal_estimate", HERE.parent / "rhfnonlocal" / "estimate.py")
nl = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = nl
spec.loader.exec_module(nl)
screen, lih, e3, TS = nl.base, nl.lih, nl.e3, nl.TS
US = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0)
TARGET = 1e-3


# --- the supremum over directions -----------------------------------------------------------------------------------------------

@lru_cache
def vertices(level):
    """Vertices, up to sign, of a polytope that contains the unit ball: a refined icosahedron, blown up by its inradius.
    A norm that is a convex even function of e is at most its largest value there, for every |e| <= 1."""
    f = (1 + 5**0.5) / 2
    v = np.array([(0, s, t * f) for s in (1, -1) for t in (1, -1)])
    v = np.concatenate([v, np.roll(v, 1, 1), np.roll(v, 2, 1)])
    v /= np.linalg.norm(v, axis=1)[:, None]
    for _ in range(level):
        tri = ConvexHull(v).simplices
        mid = np.concatenate([v[tri[:, i]] + v[tri[:, j]] for i, j in ((0, 1), (1, 2), (0, 2))])
        mid /= np.linalg.norm(mid, axis=1)[:, None]
        v = np.concatenate([v, np.unique(mid.round(12), axis=0)])
    inradius = -ConvexHull(v).equations[:, 3].max()
    v = v / inradius
    key = np.sign(v.round(9)) @ np.array([9, 3, 1])
    return v[key > 0]


def gram_sup(gram, W, level):
    """sup over real unit e of || B(e) W ||^2, B(e) = sum e_j B_j, from gram[i, p, j, q] = (B_i* B_j)_pq."""
    N = len(W)
    if N == 1:
        return np.linalg.eigvalsh(gram[:, 0, :, 0].real)[-1] * W[0, 0].real**2             # exact
    v = vertices(level)
    M = np.einsum("ei,ej,ipjq->epq", v, v, gram, optimize=True)
    return np.linalg.eigvalsh(W @ M @ W)[:, -1].max()


def linear_sup(M, W, level):
    """sup over real unit e of || W M(e) W ||, M_j Hermitian."""
    if len(W) == 1:
        return np.linalg.norm(M[:, 0, 0]) * W[0, 0].real**2
    return np.abs(np.linalg.eigvalsh(W @ np.einsum("ei,ipq->epq", vertices(level), M) @ W)).max()


# --- what the bound needs to know about one k0 --------------------------------------------------------------------------------

class Point:
    """L = X*HX, M_j = X*G_jX, tx = X*|k0+G|^2 X, and the Gram matrix of Q G_j X split into shells of |k0+G|^2, each shell taken at its lower edge.
    d1, r: tables over US of the slope of the first-order part of V_nl and of the constant of its remainder."""

    def __init__(self, T, X, HX, GX, d1=None, r=None, shells=60):
        self.T, self.L = T, X.conj().T @ HX
        self.L = (self.L + self.L.conj().T) / 2
        self.M = np.stack([X.conj().T @ g for g in GX])
        self.M = (self.M + self.M.conj().transpose(0, 2, 1)) / 2
        self.tx = X.conj().T @ (T[:, None] * X)
        QG = np.stack([g - X @ m for g, m in zip(GX, self.M)])                            # 3, n, N
        order = np.argsort(T)
        parts = [p for p in np.array_split(order, min(shells, len(T))) if len(p)]
        self.edge = np.array([T[p[0]] for p in parts])
        self.gram = np.stack([np.einsum("inp,jnq->ipjq", QG[:, p].conj(), QG[:, p]) for p in parts])
        self.top = np.linalg.eigvalsh(self.L)[-1]
        self.d1, self.r = d1, r


def table(values, u):
    """The entry at the largest tabulated u' <= u: d1 and r fall with u, so this is never below the true value, which an interpolation can be."""
    if values is None:
        return 0.0
    if u < US[0]:
        raise ValueError("u below the table")
    return float(values[np.searchsorted(US, u, side="right") - 1])


def margin(p, x, h, v, nu, ab, rel=0.0, t=1.0, level=2, parts=False, joint=False):
    """The condition of the lemma at eta^2 = v: positive means it holds. x = (mu, slope, a, u, u1, u2), where slope is alpha_1 >= 0; it fixes the weight
    sigma of (3)'. `ab`: arrays a, b with (3)'; between them b is taken on the chord, which is (3)' again."""
    mu, slope, a, u, u1, u2 = x
    b, one = np.interp(a, *ab), np.eye(len(p.L))
    d, d1, r = h * u**-0.5, h * table(p.d1, u1) * (not joint), (h * h + v) * table(p.r, u2)
    sigma = (slope + d + d1 + r + rel) / a
    flat = (1 - sigma) * nu - sigma * b - mu - v - d * u - d1 * u1 - r * u2 - rel * t
    P0 = (mu + v - h * h - r * u2 - rel * t) * one - p.L - (r + rel) * p.tx
    w, Y = np.linalg.eigh(P0)
    bad = min(w[0], flat, 1 - sigma)
    if w[0] <= 0 or flat <= 0 or sigma > 1 or slope < 0:
        return bad - 1.0
    W = (Y / w**0.5) @ Y.conj().T
    real = h * linear_sup(p.M, W, level) if h else 0.0
    gram = np.einsum("s,sipjq->ipjq", 1 / (flat + slope * p.edge), p.gram)
    imag = v * gram_sup(gram, W, level) if v else 0.0
    return (real, imag) if parts else 1 - real - imag


def eta_of(p, x, h, nu, ab, rel=0.0, t=1.0, level=2, joint=False, steps=16):
    """An eta, as large as bisection finds it, for which the condition holds at eta^2 and at 0; the lemma covers all smaller ones. (sigma of the larger
    eta serves at 0 too: alpha_0 and alpha_1 only grow.) A negative number if there is none."""
    zero = margin(p, x, h, 0.0, nu, ab, rel, t, level, joint=joint)
    if zero <= 0:
        return zero
    lo, hi = 0.0, 0.6
    for _ in range(steps):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if margin(p, x, h, mid * mid, nu, ab, rel, t, level, joint=joint) > 0 else (lo, mid)
    return lo


def cheapest_u(d, tau):
    """The tabulated u with the smallest loss d(u)(tau + u)."""
    return 1.0 if d is None else US[np.argmin(d * (np.array(US) + tau))]


def unpack(p, y, nu, ab):
    """Three parameters are searched: mu, alpha_1 and a kinetic energy tau. The rest follows. A slope s on Q costs s (nu + b)/a in height, so the best a
    minimises (nu + b)/a, and at that energy tau a loss d(u)(T + u) is smallest at the u that minimises d(u)(tau + u); for d = 1/sqrt(u), u = tau."""
    ratio = (nu + ab[1]) / ab[0]
    tau = ratio.min() * np.exp(np.clip(y[2], -4, 4))
    u1, u2 = cheapest_u(p.d1, tau), cheapest_u(p.r, tau)
    return p.top + (nu - p.top) / (1 + np.exp(-np.clip(y[0], -30, 30))), y[1]**2, ab[0][ratio.argmin()], tau, u1, u2


def best(p, h, nu, ab, rel=0.0, t=1.0, start=None, joint=False, evals=70):
    """(eta, x, y) with the parameters optimised; y is a start for a neighbouring problem, given up if it fails. eta is 0 if nothing was found."""
    f = lambda y: -eta_of(p, unpack(p, y, nu, ab), h, nu, ab, rel, t, 1, joint, 13)
    if start is None or f(start) >= 0:
        start = min((np.array([z, 0.03, 0.0]) for z in (-2.0, -1.2, -0.6, 0.0, 0.6, 1.2)), key=f)
    o = minimize(f, start, method="Nelder-Mead", options={"maxfev": evals, "initial_simplex": start + np.vstack([np.zeros(3), np.diag([0.3, 0.1, 0.3])]),
                                                          "xatol": 1e-3, "fatol": 1e-6})
    x = unpack(p, o.x, nu, ab)
    return max(eta_of(p, x, h, nu, ab, rel, t, 3, joint), 0.0), x, o.x


def mu_interval(p, h, nu, ab, rel=0.0, t=1.0, joint=False):
    """(lo, hi, x): the lemma holds at v = 0, that is for all real shifts |x| <= h, with every mu in (lo, hi) and the other parameters of x; lo >= hi if
    there is none. At v = 0 the slope only costs, so it is 0, and the upper end is a sum of losses, each smallest at its own u; the lower end is a bisection."""
    ratio = (nu + ab[1]) / ab[0]
    q, a, u1, out = ratio.min(), ab[0][ratio.argmin()], cheapest_u(p.d1, ratio.min()), []
    for u2 in US if p.r is not None else (1.0,):
        d1, r = h * table(p.d1, u1) * (not joint), h * h * table(p.r, u2)
        hi = nu - 2 * h * q**0.5 - d1 * (q + u1) - r * (q + u2) - rel * (q + t)
        holds = lambda mu: margin(p, (mu, 0.0, a, q, u1, u2), h, 0.0, nu, ab, rel, t, 3, joint=joint) > 0
        lo, good = p.top, hi - 1e-9
        if good <= lo or not holds(good):
            out.append((hi - max(hi, lo) - 1.0, max(hi, lo) + 1.0, hi, (a, q, u1, u2)))
            continue
        while good - lo > 1e-6:
            mid = (lo + good) / 2
            lo, good = (lo, mid) if holds(mid) else (mid, good)
        out.append((hi - good, good, hi, (a, q, u1, u2)))
    return max(out)[1:]


# --- a point of a crystal ---------------------------------------------------------------------------------------------------------

def nonlocal_parts(c, n, k, T, X, number=12, reals=(0.03, 0.1)):
    """V'_j X, and over US the slope sup_e ||T_u^-1/2 e.V' T_u^-1/2|| and sup ||T_u^-1/2 R(zeta) T_u^-1/2|| / |zeta|^2 (sampled in zeta). V' by a complex
    step, exact to 1e-12: beta is entire and real for real k."""
    beta, h = c.beta(n, k)
    slope = np.stack([c.beta(n, k, 1e-6j * e)[0].imag / 1e-6 for e in np.eye(3)])
    VX = np.stack([s @ (h @ (beta.T @ X)) + beta @ (h @ (s.T @ X)) for s in slope])
    d1, r, q = [], [], beta.shape[1]
    zs = [s * z for s in reals for z in nl.directions(number)]
    moved = [c.beta(n, k, z)[0] for z in zs]
    for u in US:
        w = (T + u)[:, None]**-0.5
        C = np.linalg.qr(np.concatenate([w * beta, *(w * s for s in slope)], 1), mode="r")
        B, D = C[:, :q], np.stack([C[:, q * (j + 1):q * (j + 2)] for j in range(3)])
        first = np.einsum("ei,iab->eab", vertices(2), D) @ h @ B.T
        d1.append(np.abs(np.linalg.eigvalsh(first + first.transpose(0, 2, 1))).max())
        worst = 0.0
        for z, m in zip(zs, moved):
            e = np.einsum("i,ina->na", z, slope)
            R = np.linalg.qr(np.concatenate([w * m, w * beta, w * e], 1), mode="r")
            zero = np.zeros((q, q))
            core = np.block([[h, zero, zero], [zero, -h, -h], [zero, -h, zero]])
            worst = max(worst, np.linalg.norm(R @ core @ R.T, 2) / np.linalg.norm(z)**2)
        r.append(worst)
    return VX, np.array(d1), np.array(r)


def point(c, k, W_r, reach=22.0, with_r=True):
    G, T, e, U = c.solve(k, W_r, c.N, None, 1e-7)
    X = np.linalg.qr(U[:, :c.N])[0]
    at, HX = c.index(G), np.empty_like(X)
    for j in range(c.N):
        f = np.zeros(c.G2.size)
        f[at] = X[:, j]
        HX[:, j] = T * X[:, j] + c.times(W_r, at, f)
    channels = getattr(c, "channels", ())
    if not channels:
        K = (G + np.array(k)) @ c.B
        return Point(T, X, HX, np.stack([2 * K[:, j:j + 1] * X for j in range(3)])), e
    beta, h = c.beta(G, k)
    HX += beta @ (h @ (beta.T @ X))
    n, T2 = c.ball(reach**2, k)                                                            # V' X does not end at the cutoff of X
    place = {tuple(g): i for i, g in enumerate(n)}
    row = np.array([place[tuple(g)] for g in G])
    big, bigH = np.zeros((len(n), c.N)), np.zeros((len(n), c.N))
    big[row], bigH[row] = X, HX
    K = (n + np.array(k)) @ c.B
    VX, d1, r = nonlocal_parts(c, n, k, T2, big)
    return Point(T2, big, bigH, np.stack([2 * K[:, j:j + 1] * big for j in range(3)]) + VX, d1, r), e


# --- the k-grid with the direct strip -----------------------------------------------------------------------------------------------

class Direct(nl.Problem):
    """nl.Problem with the strip and the box of the note at the k0 in `points`. The box takes the largest mu used and the largest d1 and r of all k0."""

    def __init__(self, A, N, top, nu, ab, cs, points, nus=None, joint=False, raise_r=1.0):
        super().__init__(A, N, top, nu, ab, cs)
        self.pairs, self.joint = tuple(np.array(x) for x in zip(*sorted(ab))), joint
        self.points = [copy.copy(p) for p in points]
        for p in self.points:
            p.r = None if p.r is None else p.r * raise_r
        self.nus, self.starts = nus or [nu] * len(points), {}
        self.worst_d1, self.worst_r = (np.zeros(len(US)) if getattr(points[0], x) is None else np.max([getattr(p, x) for p in self.points], 0) for x in ("d1", "r"))

    def etas(self, h, rel=0.0, t=1.0, which=None):
        out = []
        for i in which if which is not None else range(len(self.points)):
            eta, x, y = best(self.points[i], h, self.nus[i], self.pairs, rel, t, self.starts.get(i), self.joint)
            if eta > 0:
                self.starts[i] = y
            out.append((eta, x[0], i, x))
        return min(out)[0], max(o[1] for o in out), min(out)[2], out

    def strip(self):
        return self.etas(0.0)[0]

    def common_mu(self, h, rel=0.0, t=1.0):
        """(lo, hi): with any one mu between them the lemma holds at v = 0 at every k0 of `points`, so band N lies below mu and band N+1 above for all real k
        within h of them; none if lo >= hi. (2)' needs it at rel = 0."""
        rows = [mu_interval(p, h, nu, self.pairs, rel, t, self.joint) for p, nu in zip(self.points, self.nus)]
        return max(r[0] for r in rows), min(r[1] for r in rows)

    def around(self, eta, mu, rel=0.0, t=0.0):
        """Lemma 2: (half-diagonal, lowest real part, largest imaginary part) of the smallest box over the tabulated pairs (a, b), u1 and u2 with A_* > 0."""
        h, s2, u, out = self.h, self.h**2 + eta**2, np.array(US), (np.inf, -np.inf, np.inf)
        d1, r, u1, u2 = self.worst_d1[:, None], self.worst_r[None, :], u[:, None], u[None, :]
        for a, b in self.ab:
            A, B = a - h * d1 - s2 * r - rel, b + eta**2 + h * d1 * u1 + s2 * r * u2 + rel * t
            A = np.where(A > 0, A, np.nan)
            w = (h + np.sqrt(h * h + A * np.maximum(mu + B, 0))) / A
            im = 2 * eta * (w + h) + eta * d1 * (w**2 + u1) + s2 * r * (w**2 + u2) + rel * (w**2 + t)
            low = -B - h * h / A
            half = np.nan_to_num(np.hypot((mu - low) / 2, im), nan=np.inf)
            i = np.unravel_index(half.argmin(), half.shape)
            out = min(out, tuple(float(np.broadcast_to(z, half.shape)[i]) for z in (half, low, im)))
        return out

    def energy_part(self):
        """Infinite without one mu for all k0: (2)' is then not available, whatever the strip."""
        lo, hi = self.common_mu(self.h)
        self.eta, mu, self.worst, _ = self.etas(self.h) if lo < hi else (0.0, 0.0, 0, None)
        return self.N * self.around(self.eta, mu)[0] * self.lattice_sum(self.eta) if self.eta > 0 else np.inf

    def density_part(self):
        """Only at the k0 where the strip is smallest; `check` repeats the optimum at all."""
        if self.eta <= 0:
            return np.inf
        value, self.choice = np.inf, None
        for t, c in self.cs:
            for rel in self.g / ((self.g + self.mu + self.ab[len(self.ab) // 2][1]) / self.ab[len(self.ab) // 2][0] + t) * np.geomspace(0.01, 0.6, 7):
                eta, mu, _, _ = self.etas(self.h, rel, t, [self.worst])
                if eta > 0:
                    new = self.N * self.around(eta, mu, rel, t)[0] * self.lattice_sum(eta) * c / rel
                    if new < value:
                        value, self.choice = new, (rel, t, c, eta)
        return value

    def check(self):
        """B at the chosen (rel, t) with every k0."""
        rel, t, c, _ = self.choice
        eta, mu, _, _ = self.etas(self.h, rel, t)
        return self.N * self.around(eta, mu, rel, t)[0] * self.lattice_sum(eta) * c / rel if eta > 0 else np.inf


def width(p, shape, e, tau=0.0, mismatch=0.0, final=False):
    """(11)' with the tail tau of the operator and the mismatch of the density: [4A, 2B, width]."""
    p.on(shape)
    A, B = p.energy_part(), p.density_part()
    if final and isinstance(p, Direct):
        B = max(B, p.check())
    alpha = e3.alpha(p, e) if e > 0 else 0.0
    return [4 * A, 2 * B, 4 * A + (alpha + 2 * B + mismatch)**2 / 2 + 2 * e + 8 * tau]


def smallest(p, e, shape_of, tau=0.0, mismatch=0.0, lo=8, hi=200):
    """The smallest m with width <= TARGET, by bisection; None if hi is not enough."""
    ok = lambda m: width(p, shape_of(m), e, tau, mismatch)[2] <= TARGET
    if not ok(hi):
        return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi


def stored():
    path = HERE / "results.toml"
    return tomllib.loads(path.read_text()) if path.exists() else {}


def save(section, values):
    keep, nl.HERE = nl.HERE, HERE                                                         # nl.save writes next to its HERE
    try:
        nl.save(section, values)
    finally:
        nl.HERE = keep


def crystal(name, extra=()):
    """Points of the 4-grid and `extra`, at the cutoff of the stored ground states."""
    c = nl.ground(name, 80 if name == "ar" else 200, 4)
    W_r, ks = c.real_space(c.W), list(c.ks) + list(extra)
    path = HERE / "cache" / f"points-{name}.pickle"                                        # git-ignored; delete it after a change of `Point`
    out = pickle.loads(path.read_bytes()) if path.exists() else [point(c, k, W_r) for k in ks]
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(pickle.dumps(out))
    return c, ks, [p for p, _ in out], np.array([e[:c.N + 1] for _, e in out])


EXTRA = [(0.11, 0.23, 0.37), (0.125, 0.0, 0.0), (0.125, 0.125, 0.0), (0.0, 0.0, 0.125)]


def report(name, new, old, shape_of, e, seconds, orbits, tau=0.0, mismatch=0.0, fixed=0.0):
    """Old and new bound with everything else the same: [m, orbits, CPU h, width]."""
    out = {}
    for label, p in (("old", old), ("new", new)):
        if p is None:
            continue
        m = smallest(p, e, shape_of, tau, mismatch)
        if not m:
            out[f"{name}_{label}"] = ["none"]
            continue
        w = width(p, shape_of(m), e, tau, mismatch, True)
        while w[2] > TARGET:                                                               # another k0 was worse in B
            m += 1
            w = width(p, shape_of(m), e, tau, mismatch, True)
        n = orbits(shape_of(m))
        out[f"{name}_{label}"] = [m, n, n * seconds / 3600 + fixed, w[2]]
        if label == "new":
            out[f"{name}_eta_h_rel_t"] = [p.eta, p.h, p.choice[0], p.choice[1]]
            out[f"{name}_mu"], out[f"{name}_mu_rel"] = list(p.common_mu(p.h)), list(p.common_mu(p.h, *p.choice[:2]))
            print(name, "one mu", out[f"{name}_mu"], "with rel", out[f"{name}_mu_rel"], flush=True)
        print(name, label, out[f"{name}_{label}"], flush=True)
    out[f"{name}_strips"] = [x.strip() for x in (old, new) if x is not None]
    print(name, out[f"{name}_strips"], flush=True)
    return out


def helium():
    c, ks, points, levels = crystal("he-fcc", EXTRA)
    cs = [(t, screen.c_w(c, t, [(0, 0, 0)])) for t in TS]
    args = (c.A, 1, c.levels[:, 0].max(), lih.base.NU, lih.base.A_B, cs)
    save("he-fcc", report("central", Direct(*args, points), nl.Problem(*args), lambda m: (m,) * 3, 5e-7, 6.68, lambda s: lih.orbits(s[0])))


def hcp():
    z = tomllib.loads((HERE.parent / "rhfhcp" / "results.toml").read_text())
    k = tomllib.loads((HERE.parent / "rhfscreen" / "results.toml").read_text())["constants-he-hcp"]
    c, ks, points, levels = crystal("he-hcp", EXTRA)
    nu, top, pairs = 0.625, -0.083, [(0.3, 1.17), (0.7, 5.77)]                              # `DEFAULT` of ../rhfhcp/kpoint.py
    s, e, natural, out = z["seconds"], z["width_6N"], screen.third(c.A, 1000) / 1000, {}
    for name, sec, loss, f, d in (("low", min(s), min(e), 1.0, 1), ("central", sum(s) / 3, sum(e) / 3, 1.0, 1), ("high", 1.5 * max(s), max(e), 1.02, 10)):
        args = (c.A, 2, top, nu, pairs, [(t, x * f) for t, x in zip(k["t"], k["c_w"])])
        found = []
        for ratio in (0.9 * natural, natural, 1.1 * natural, 1.2 * natural):
            shape = lambda m: screen.mesh(c.A, m, screen.third(c.A, m, ratio))
            found.append(report(name, Direct(*args, points), nl.Problem(*args), shape, loss, sec, lambda s: screen.orbits(c.ops, s), z["tau"],
                                d * z["mismatch"], z["hours_3prime"]))
            for label in ("old", "new"):
                row = found[-1][f"{name}_{label}"]
                if row[0] != "none":
                    row.insert(1, shape(row[0])[2])
        for label in ("old", "new"):
            row = min((r for r in found if r[f"{name}_{label}"][0] != "none"), key=lambda r: r[f"{name}_{label}"][3])
            out[f"{name}_{label}"] = row[f"{name}_{label}"]
            if label == "new":
                out |= {f"{name}_{x}": row[f"{name}_{x}"] for x in ("eta_h_rel_t", "strips", "mu", "mu_rel")}
    save("he-hcp", out)


def argon():
    top, nxt = nl.levels_ar()
    z = nl.stored()
    e, sec = z["time-1-280"]["loss"], z["time-1-280"]["solve_products_densities_count_all"][-1] * 38 / 24
    c, ks, points, levels = crystal("ar", EXTRA)
    cs, joint = list(zip(TS, z["slopes"]["c_w"])), [(t, t**-0.5) for t in np.geomspace(1, 40, 25)]
    out = {"d1": np.max([p.d1 for p in points], 0), "r": np.max([p.r for p in points], 0)}
    cases = {"low": (nxt, 1.0, 0.0, sec / 2, 1.0), "central": (nxt - 0.01, 1.01, e, sec, 1.0), "high": (nxt - 0.02, 1.05, e, 2 * sec, 1.5)}
    fcc = (lambda m: (m,) * 3, lambda s: lih.orbits(s[0]))
    for name, (nu, f, loss, seconds, r) in cases.items():
        args = (c.A, 4, top, nu, nl.table_ab(f), cs)
        out |= report(name, Direct(*args, points, raise_r=r), nl.Joint(*args, joint), fcc[0], loss, seconds, fcc[1])
        if name == "central":
            out |= report("joint_slope", Direct(*args, points, joint=True), None, fcc[0], loss, seconds, fcc[1])
            nus = [max(nu, x - 0.01) for x in levels[:, 4]]
            out |= report("nu_per_k0", Direct(*args, points, nus), None, fcc[0], loss, seconds, fcc[1])
    save("ar", out)


def table_of_strips():
    """The strip at each k0 for the h of one grid, and what S = sgn(H - mu) allows is in ../rhfnonlocal/results.toml `limit`."""
    name, m = sys.argv[2], int(sys.argv[3])
    c, ks, points, levels = crystal(name, EXTRA)
    if name == "ar":
        nu, ab, top = nl.levels_ar()[1] - 0.01, nl.table_ab(1.01), nl.levels_ar()[0]
    else:
        nu, ab, top = 0.625, lih.base.A_B if name == "he-fcc" else [(0.3, 1.17), (0.7, 5.77)], None
    p = Direct(c.A, c.N, levels[:, c.N - 1].max(), nu, ab, [], points).on(screen.mesh(c.A, m, screen.third(c.A, m)))
    rows = p.etas(p.h)[3]
    zero = p.etas(0.0)[3]
    for k, row, z, l, q in zip(ks, rows, zero, levels, points):
        x, y = margin(q, row[3], p.h, row[0]**2, nu, p.pairs, level=3, parts=True) if row[0] > 0 else (np.nan, np.nan)
        print(k, "eta", round(row[0], 4), "h = 0:", round(z[0], 4), "mu", round(row[1], 3), "levels", l.round(4), "real, imaginary part", round(x, 3), round(y, 3))
    save(f"points-{name}-{m}", {"h": p.h, "k": [str(k) for k in ks], "eta": [r[0] for r in rows], "eta_h0": [r[0] for r in zero], "mu": [r[1] for r in rows]})


def more_points():
    """The strip and the common interval of mu at k-points outside the sample, for the grid the central case ends with: is the smallest one really in the sample?"""
    name, t = sys.argv[2], 1 / 3
    if name == "ar":
        ks, m, nu, ab = [(0.02, 0, 0), (0.02, 0.02, 0), (0.05, 0.02, 0), (0.25, 0.5, 0.75), (0.375, 0.375, 0.75)], 54, nl.levels_ar()[1] - 0.01, nl.table_ab(1.01)
    else:
        ks, m, nu, ab = [(t, t, 0), (t, 2 * t, 0), (0.3, 0.3, 0), (0.2, 0.2, 0), (0.4, 0.2, 0), (t, t, 0.5), (0, 0.5, 0.5)], 22, 0.625, [(0.3, 1.17), (0.7, 5.77)]
    c = nl.ground(name, 80 if name == "ar" else 200, 4)
    W_r = c.real_space(c.W)
    p = Direct(c.A, c.N, 0.0, nu, ab, [], [point(c, k, W_r)[0] for k in ks]).on(screen.mesh(c.A, m, screen.third(c.A, m)))
    save(f"more-{name}-{m}", {"h": p.h, "one_mu": list(p.common_mu(p.h)), "k": [str(k) for k in ks], "eta": [r[0] for r in p.etas(p.h)[3]], "eta_h0": [r[0] for r in p.etas(0.0)[3]]})


def whole_grid():
    """One mu for (2)' on the whole k-grid of an estimate, not only at the sample: every orbit, and the corners K and H of hcp. Stops and resumes."""
    name, m, m3 = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    c = nl.ground(name, 200, 4)
    W_r, (ks, _) = c.real_space(c.W), screen.grid(c.ops, (m, m, m3))
    corners = [(1 / 3, 1 / 3, 0), (1 / 3, 2 / 3, 0), (1 / 3, 1 / 3, 0.5)] if name == "he-hcp" else []
    ks, path = list(ks) + corners, HERE / "cache" / f"grid-{name}-{m}-{m3}.pickle"
    done = pickle.loads(path.read_bytes()) if path.exists() else []
    path.parent.mkdir(exist_ok=True)
    for i in range(len(done), len(ks)):
        p, e = point(c, ks[i], W_r)
        done.append((p, e[:c.N + 1]))
        if i % 20 == 19 or i == len(ks) - 1:
            path.write_bytes(pickle.dumps(done))
            print(i + 1, "of", len(ks), flush=True)
    nu, ab = (0.625, [(0.3, 1.17), (0.7, 5.77)]) if name == "he-hcp" else (lih.base.NU, lih.base.A_B)
    levels = np.array([e for _, e in done])
    p = Direct(c.A, c.N, levels[:, c.N - 1].max(), nu, ab, [], [q for q, _ in done]).on((m, m, m3))
    out = {"shape": [m, m, m3], "h": p.h, "points": len(ks), "nu": nu, "highest_occupied": levels[:, c.N - 1].max(), "lowest_empty": levels[:, c.N].min()}
    row = stored()[name]["central_eta_h_rel_t"]
    for label, extra in (("mu", ()), ("mu_rel", row[2:])):
        rows = [mu_interval(q, p.h, nu, p.pairs, *extra) for q in p.points]
        lo, hi = max(range(len(ks)), key=lambda i: rows[i][0]), min(range(len(ks)), key=lambda i: rows[i][1])
        out |= {label: [rows[lo][0], rows[hi][1]], f"{label}_k": [str(ks[lo]), str(ks[hi])], f"{label}_corners": [str(tuple(round(float(z), 6) for z in rows[i][:2])) for i in range(len(ks) - len(corners), len(ks))]}
    print(out)
    save(f"grid-{name}", out)


if __name__ == "__main__":
    {"helium": helium, "hcp": hcp, "argon": argon, "strips": table_of_strips, "more": more_points, "grid": whole_grid}[sys.argv[1]]()
