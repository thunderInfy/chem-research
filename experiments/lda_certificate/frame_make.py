"""A trial frame for fcc helium with LDA exchange, and float measurements of it. Everything here is floats: a hint, no proof.

    frame_make.py scf   RADIUS MESH                          self-consistent density on the waves |G| <= RADIUS/bohr (kept in cache/)
    frame_make.py scan  RADIUS MESH [OUT.json]               errors against radius, columns and degrees, each part apart
    frame_make.py make  RADIUS MESH COLUMNS D1 D2 D3 OUT.xz  the frame, in the format of ../gaproute/check.py
    frame_make.py measure FRAME.xz [RADIUS MESH]             eps, q, omega^2, r^2; with RADIUS MESH also against that density
    frame_make.py input FRAME.xz OUT.json                    cuberoot_input.py on this frame (about 3 min)

The crystal and the formats are those of ../gaproute. Energies in Ry unless a name ends in _Ha. The density is stored as Omega rho_G.
The coefficients of the orbital are real, so half of a real FFT of them is enough. H = |G+k|^2 + V + V_H[rho] - (4/3) CX p without its
coefficient at G = 0, which only shifts the levels (by the same number in every row); p is rho^(1/3) cut at |G| <= 30/bohr."""

import argparse
import json
import os
import sys
import time
from fractions import Fraction as Fr
from functools import cached_property
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import check  # noqa: E402
import core  # noqa: E402
import cuberoot  # noqa: E402
import make  # noqa: E402
import numpy as np  # noqa: E402
import scipy.fft as sf  # noqa: E402

CR = core.FCC
KAPPA, OMEGA = float(CR.kappa.mid()), float(CR.omega)
METRIC = CR.m.astype(float)
OPS = [np.array(t) for t in core.group(CR)]
C_X = 0.75 * (3 / np.pi) ** (1 / 3)                                          # Ha
CX = 2 * C_X                                                                 # Ry
CUT = 30.0                                                                   # of rho^(1/3), 1/bohr
MARGIN = 0.886                                                               # Ry: kappa + kappa_P, results.json, he-fcc 80 Ry (floats)
CACHE = HERE.parents[1] / "cache"
WEDGES = [np.array([[float(x) for x in p] for p in w]) for w in CR.wedges]
SHARES = [float(x) for x in core.shares(CR)]
SNAPSHOTS = (6, 5, 4)                                                        # Lobatto points of each wedge where vectors are solved
log = check.log


def square(x):
    """|x|^2 in 1/bohr^2 of reduced vectors."""
    return KAPPA * np.einsum("...i,ij,...j", x, METRIC, x)


def sphere(radius):
    return core.lattice(CR, int(radius**2 / KAPPA))[0]


def nearest(g):
    """A lower bound of |G+k|^2 over the zone: |G+k| >= |G| - max k.G/|G|, and the maximum is at a corner W."""
    corners = np.unique(np.round(np.array([WEDGES[0][3] @ t for t in OPS]), 12), axis=0)
    size = np.sqrt(square(g))
    support = KAPPA * (g @ METRIC @ corners.T).max(1) / np.maximum(size, 1e-300)
    return np.maximum(size - support, 0) ** 2


class Box:
    """Coefficients |G|^2 <= bound (1/bohr^2) in an FFT box of n^3, the stars of G and the fixed parts of H."""

    def __init__(self, bound, n):
        self.n, self.bound = n, bound
        self.g, self.N = core.lattice(CR, int(bound / KAPPA))
        assert 2 * np.abs(self.g).max() < n, "the box is too small"
        self.G2 = KAPPA * self.N
        self.at = self.index(self.g)
        place = np.zeros(n**3, dtype=np.int64)
        place[self.at] = np.arange(len(self.g))
        self.first = np.min([place[self.index(self.g @ t)] for t in OPS], axis=0)
        _, self.star, self.count = np.unique(self.first, return_inverse=True, return_counts=True)
        sizes, back = np.unique(self.N, return_inverse=True)
        self.v = np.array([0.0] + [float(core.radial(CR, int(x)).mid()) for x in sizes[1:]])[back]
        self.h = np.append(0.0, 8 * np.pi / (OMEGA * KAPPA * sizes[1:]))[back]

    def index(self, g):
        a = g % self.n
        return (a[..., 0] * self.n + a[..., 1]) * self.n + a[..., 2]

    def mean(self, a):
        """The mean over the stars."""
        return (np.bincount(self.star, a) / self.count)[self.star]

    def wave(self, at, x):
        a = np.zeros(self.n**3)
        a[at] = x
        return sf.rfftn(a.reshape((self.n,) * 3))

    def back(self, f, at):
        return sf.irfftn(f, s=(self.n,) * 3).ravel()[at]

    def real(self, a):
        """The values of an even real function at the points j/n (half of them)."""
        return self.wave(self.at, a).real

    def grid_mean(self, f):
        w = np.full(f.shape[2], 2.0)
        w[0] = 1
        if self.n % 2 == 0:
            w[-1] = 1
        return float((f @ w).sum() / self.n**3)

    def density(self, at, vectors, weights):
        """Omega rho_G of 2 sum w |psi|^2, made symmetric."""
        f = 0
        for x, w in zip(vectors, weights, strict=True):
            psi = self.wave(at, x)
            f = f + 2 * w * (psi.real**2 + psi.imag**2)
        return self.mean(self.back(f, self.at))

    def root(self, rho, cut=CUT):
        """The coefficients of rho^(1/3), cut."""
        p = self.back(np.cbrt(np.maximum(self.real(rho) / OMEGA, 0)), self.at)
        return np.where(self.N <= int(cut**2 / KAPPA), p, 0)

    def potential(self, rho, p):
        w = self.v + self.h * rho - 4 / 3 * CX * p
        w[0] = 0
        return w

    def energy(self, one, rho):
        """E in Ry per cell from one = 2 mean <T+V> and the density."""
        return one + 0.5 * float((self.h * rho**2).sum()) - CX * OMEGA * self.grid_mean(np.maximum(self.real(rho) / OMEGA, 0) ** (4 / 3))


class Space:
    """Trial vectors on the waves g, shared by all k. They grow until the lowest vector at k has a small residual."""

    def __init__(self, box, g, w, start=None):
        self.box, self.g, self.at, self.G2 = box, g, box.index(g), square(g)
        self.cart = 2 * KAPPA * g @ METRIC                                   # 2 k.G = cart @ xi
        self.wr = box.real(w)
        self.q, self.h = np.zeros((0, len(g))), np.zeros((0, len(g)))
        self.h0, self.a = np.zeros((0, 0)), np.zeros((3, 0, 0))
        for x in (start if start is not None else [np.exp(-self.G2 / 8)]):
            self.add(x)

    def add(self, x):
        for _ in range(2):
            x = x - (self.q @ x) @ self.q
            size = np.linalg.norm(x)
            if size < 1e-13:
                return
            x = x / size
        hx = self.G2 * x + self.box.back(self.box.wave(self.at, x) * self.wr, self.at)
        self.q, self.h = np.vstack([self.q, x]), np.vstack([self.h, hx])

        def border(a, row):
            return np.block([[a, row[:-1, None]], [row[None]]])
        self.h0 = border(self.h0, self.q @ hx)
        self.a = np.array([border(a, self.q @ (self.cart[:, i] * x)) for i, a in enumerate(self.a)])

    def lowest(self, xi, tol, most=80):
        """The level at k and the coefficients of its vector in q."""
        shift = self.cart @ xi
        for _ in range(most):
            e, c = np.linalg.eigh(self.h0 + np.tensordot(xi, self.a, 1))
            r = c[:, 0] @ self.h + (shift - e[0]) * (c[:, 0] @ self.q)
            if np.linalg.norm(r) < tol:
                return e[0] + square(xi), c[:, 0]
            self.add(r / (self.G2 + shift + square(xi) + 2))
        raise RuntimeError("no convergence")


def irreducible(m):
    """The mesh j/m with its weights."""
    seen = {}
    for j in np.stack(np.meshgrid(*[np.arange(m)] * 3, indexing="ij"), -1).reshape(-1, 3):
        key = min(tuple(int(x) for x in (j @ t) % m) for t in OPS)
        seen[key] = seen.get(key, 0) + 1
    k = np.array(list(seen), dtype=float) / m
    return k - np.rint(k), np.array(list(seen.values())) / m**3


def scf(box, waves, ks, weights, cut=CUT, tol=1e-15, tol_r=1e-8):
    """waves: one set for all k, or a list with one set for each k."""
    shared = isinstance(waves, np.ndarray)
    sets = [waves] if shared else waves
    starts = [None] * len(sets)
    rho = 2 * np.exp(-box.G2 / 8)
    miss = 1.0
    for step in range(60):
        w = box.potential(rho, box.root(rho, cut))
        accuracy = max(tol_r, 1e-2 * np.sqrt(miss))
        spaces = [Space(box, g, w, s) for g, s in zip(sets, starts, strict=True)]
        new, levels, vectors = 0, [], []
        for i, (k, a) in enumerate(zip(ks, weights, strict=True)):
            s = spaces[0 if shared else i]
            e, c = s.lowest(k, accuracy)
            vectors.append(c @ s.q)
            levels.append(e)
            new = new + box.density(s.at, vectors[-1:], [a])
        one = 2 * float(np.dot(weights, levels)) - float(((w - box.v)[1:] * new[1:]).sum())
        starts = [vectors] if shared else [[x] for x in vectors]
        diff = new - rho
        miss = 0.5 * float((box.h * diff**2).sum())
        log(f"   step {step}: density term {miss:.1e} Ry, {len(spaces[0].q)} vectors, top {max(levels):.6f} Ry")
        if miss < tol:
            return {"rho": new, "levels": np.array(levels), "vectors": np.array(vectors) if shared else vectors, "ks": ks,
                    "energy": box.energy(one, new)}
        rho = rho + 0.75 * diff
    raise RuntimeError("the density did not converge")


def box_for(radius, widths=4):
    """V is kept up to 2 radius. Its products with orbitals are free of folding on the sphere (widths 4) or on all rows of the box (5)."""
    n = sf.next_fast_len(int(widths * np.abs(sphere(radius)).max() + 2 * widths), real=True)
    return Box((2 * radius) ** 2, n + n % 2)


def solved(radius, m):
    """The box and the self-consistent state on |G| <= radius and the mesh m, from cache/ when it is there."""
    path, box = CACHE / f"lda-frame-he-{radius:g}-{m}.npz", box_for(radius)
    if path.exists():
        return box, dict(np.load(path))
    x = scf(box, sphere(radius), *irreducible(m))
    CACHE.mkdir(exist_ok=True)
    np.savez(path, **x)
    return box, x


# --- snapshots, columns, polynomials ---------------------------------------------------------------------------------------------------

def place(wedge, t):
    u, v, q = (1 + np.asarray(t)) / 2
    w = WEDGES[wedge]
    return u * ((1 - v) * w[1] + v * ((1 - q) * w[2] + q * w[3]))


def gauss(orders):
    """Points t and weights of the mean over a wedge."""
    x = [np.polynomial.legendre.leggauss(m) for m in orders]
    t = np.stack(np.meshgrid(*[a for a, _ in x], indexing="ij"), -1).reshape(-1, 3)
    w = np.einsum("i,j,k->ijk", *[b / 2 for _, b in x]).ravel()
    return t, w * 6 * ((1 + t[:, 0]) / 2) ** 2 * (1 + t[:, 1]) / 2


def snapshots(space, degrees=SNAPSHOTS, tol=1e-8):
    """The lowest vectors at Lobatto points of the wedges: coefficients in space.q, which grows on the way."""
    points = {tuple(np.round(place(w, t), 12)) for w in range(3)
              for t in np.stack(np.meshgrid(*[make.lobatto(d) for d in degrees], indexing="ij"), -1).reshape(-1, 3)}
    found = [space.lowest(np.array(p), tol)[1] for p in sorted(points)]
    return np.array([np.pad(c, (0, len(space.q) - len(c))) for c in found])


def columns(space, c, count):
    """Orthonormal columns that carry most of the snapshots, measured with |G|^2 + 1."""
    weigh = np.sqrt(space.G2 + 1)
    big = (c @ space.q) * weigh
    e, v = np.linalg.eigh(big @ big.T)
    return np.linalg.qr(((v[:, np.argsort(-e)[:count]].T @ big) / weigh).T)[0].T


def rounded(u, g, occupied, noise=3e-10):
    """As in make.py: each column with the bits its weight in the density asks for."""
    weight = occupied * (square(g) ** 2).sum() / 12 * len(u) / noise
    bits = np.clip(np.ceil(np.log2(weight) / 2), 12, core.U_BITS).astype(np.int64)
    return np.rint(np.ldexp(u, bits[:, None])).astype(np.int64), core.U_BITS - bits


def projected(box, u, g, w):
    """<u,(|G|^2+W)u>, <u, g_i u>, <u,u>, as make.frame wants them."""
    at, wr = box.index(g), box.real(w)
    k0 = u @ np.array([square(g) * x + box.back(box.wave(at, x) * wr, at) for x in u]).T
    return (k0 + k0.T) / 2, np.array([(u * g[:, i]) @ u.T for i in range(3)]), u @ u.T


def save(path, box, g, small, shift, rho, frames, cutoff=40.0):
    nk, nq = int(square(g).max() / KAPPA + 0.5), int(min(cutoff**2, box.bound) / KAPPA)
    keep = (box.N > 0) & (box.N <= nq) & (box.first == np.arange(len(box.g)))
    stars = np.rint(np.ldexp(np.where(np.abs(rho[keep]) < 1e-15, 0, rho[keep]), core.V_BITS)).astype(np.int64)
    data = {"crystal": np.array(CR.name), "nk": nk, "nq": nq, "columns": len(small), "beta1024": 51, "s": check.shuffle(stars),
            "shift": shift, "u": check.shuffle(small), **{f"c{i}": f for i, f in enumerate(frames)}}
    check.save(path, data)


def build(path, box, g, u, rho, degrees, occupied, exchange=True):
    """Round the columns, project H, fit, write. exchange=False is the planted fault of the test."""
    small, shift = rounded(u, g, occupied)
    u = np.ldexp((small << shift[:, None]).astype(float), -core.U_BITS)
    k0, a, s = projected(box, u, g, box.potential(rho, box.root(rho) if exchange else 0 * rho))
    save(path, box, g, small, shift, rho, [make.frame(CR, wedge, degrees, k0, a, s) for wedge in CR.wedges])


def produce(radius, m, count, degrees, path, exchange=True):
    box, x = solved(radius, m)
    g = sphere(radius)
    space = Space(box, g, box.potential(x["rho"], box.root(x["rho"])), x["vectors"])
    c = snapshots(space)
    u = columns(space, c, count)
    build(path, box, g, u, x["rho"], degrees, ((u @ space.q.T @ c.T) ** 2).mean(1), exchange)
    log(f"{path}: {Path(path).stat().st_size / 1e6:.2f} MB, {len(c)} snapshots, {len(space.q)} vectors")


# --- measurement -----------------------------------------------------------------------------------------------------------------------

def values(frame, t):
    """The coefficient vectors c at the points t, one band."""
    a = [np.polynomial.chebyshev.chebvander(t[:, i], frame.shape[i] - 1) for i in range(3)]
    return np.einsum("pi,pj,pk,ijkr->pr", *a, frame[:, :, :, 0], optimize=True)


class State:
    """U = (columns u on the waves g) c(k) at the points of Gauss rules on the wedges. None of these points is a Lobatto point."""

    def __init__(self, box, g, u, orders):
        self.box, self.g, self.u, self.at, self.s = box, g, u, box.index(g), u @ u.T
        t, a = gauss(orders)
        self.t = t
        self.points = np.array([place(w, x) for w in range(3) for x in t])
        self.weights = np.concatenate([share * a for share in SHARES])
        self.inside = box.N <= int(square(g).max() / KAPPA + 0.5)             # box.g there is g, in the same order

    def defects(self, c):
        return np.einsum("pi,ij,pj->p", c, self.s, c) - 1

    def density(self, c, factor):
        e, v = np.linalg.eigh((c * (self.weights * factor)[:, None]).T @ c)
        keep = e > 1e-24
        return self.box.density(self.at, v[:, keep].T @ self.u, e[keep])

    def rows(self, w, kinetic=True):
        """(|G|^2 + W) u on all waves of the box."""
        wr = self.box.real(w)
        out = np.array([self.box.back(self.box.wave(self.at, x) * wr, self.box.at) for x in self.u])
        if kinetic:
            out[:, self.inside] += square(self.g) * self.u
        return out

    def squares(self, c, hu, chunk=32):
        """Mean over k of |R_G|^2, R = H U - U <U,HU>, for each G of the box; mean <H>/<U,U> for two electrons; the highest level."""
        total, level, top = np.zeros(hu.shape[1]), 0.0, -np.inf
        for i in range(0, len(c), chunk):
            x, k, a = c[i:i + chunk], self.points[i:i + chunk], self.weights[i:i + chunk]
            psi, r = x @ self.u, x @ hu
            r[:, self.inside] += (2 * KAPPA * k @ METRIC @ self.g.T + square(k)[:, None]) * psi
            lam = np.einsum("pg,pg->p", psi, r[:, self.inside])
            r[:, self.inside] -= lam[:, None] * psi
            total += a @ r**2
            lam = lam / np.einsum("pg,pg->p", psi, psi)
            level, top = level + 2 * float(a @ lam), max(top, float(lam.max()))
        return total, level, top

    def floor(self, w, p):
        """Least value on the grid, in Ha, of V + V_H - (20/9) CX p, the potential of J + nu: J = H - nu - (8/9) CX p, and w already holds
        the -(4/3) CX p of H."""
        return float(self.box.real(w - 8 / 9 * CX * p).min()) / 2

    def weigh(self, squares, w, p, top, kappas=np.linspace(0.05, 0.95, 19)):
        """kappa sum |R|^2/D in Ry^2, Lemma 2 of the note, with the best s and kappa (from kappas, in parts of the margin); its parts inside
        and outside the sphere of U."""
        m = MARGIN / 2
        floor = self.floor(w, p)
        t, inner, best = nearest(self.box.g) / 2, self.inside, None
        for kappa in np.asarray(kappas) * m:
            beta = max(top / 2 + m - kappa - floor, 0)
            for s in np.linspace(0, 1, 101)[:-1] * kappa / (kappa + beta):
                part = squares * (kappa / ((1 - s) * kappa + s * (t - beta)))
                if best is None or part.sum() < best["sum"]:
                    best = {"sum": float(part.sum()), "inside": float(part[inner].sum()), "outside": float(part[~inner].sum()),
                            "kappa_Ha": float(kappa), "beta_Ha": float(beta), "s": float(s)}
        return best


def propose(box, rho):
    """p of cuberoot.py for these floats."""
    gp = sphere(CUT)
    numbers = np.rint(np.ldexp(rho / OMEGA, 60)).astype(np.int64).tolist()
    p = cuberoot.propose(cuberoot.Density(CR, 1, box.g, numbers, Fr(1, 2**60), Fr(0)), gp)
    out = np.zeros(max(len(box.g), len(gp)))
    out[:len(gp)] = np.ldexp(p.astype(float), -cuberoot.P_BITS)               # both lists are sorted by |G|, then the same way
    return out[:len(box.g)]


class Measure(State):
    """A frame with its density rho~ and H_p from p = propose(rho~)."""

    def __init__(self, g, u, frames, orders, exchange=True):
        super().__init__(box_for(np.sqrt(square(g).max()) + 1e-9, 5), g, u, orders)
        self.frames = frames
        self.c = np.concatenate([values(f, self.t) for f in frames])
        self.defect = self.defects(self.c)
        self.rho = self.density(self.c, 1 - self.defect)
        self.p = propose(self.box, self.rho) if exchange else 0 * self.rho
        self.w = self.box.potential(self.rho, self.p)

    @cached_property
    def residual(self):
        return self.squares(self.c, self.rows(self.w))

    def random_defect(self, count=3000, seed=1):
        """max |U*U - 1| at random points of the three cubes, a third of them with coordinates pushed to faces, edges and corners."""
        rng, worst = np.random.default_rng(seed), 0.0
        for f in self.frames:
            t = rng.uniform(-1, 1, (count, 3))
            some = t[: count // 3]
            t[: count // 3] = np.where(rng.random(some.shape) < 0.5, np.sign(some), some)
            worst = max(worst, float(np.abs(self.defects(values(f, t))).max()))
        return worst

    def mean_square_defect(self):
        """q. |F|^2 times the Jacobian has degree 4d + (2, 1, 0) in t, and this rule is exact for it."""
        orders = [(4 * (n - 1) + extra) // 2 + 1 for n, extra in zip(self.frames[0].shape[:3], (2, 1, 0), strict=True)]
        t, a = gauss(orders)
        return sum(share * float(a @ self.defects(values(f, t)) ** 2) for share, f in zip(SHARES, self.frames, strict=True))

    def report(self, reference=None):
        box, inner = self.box, self.inside
        eps = max(float(np.abs(self.defect).max()), self.random_defect())
        squares, level, top = self.residual
        best = self.weigh(squares, self.w, self.p, top)
        rho = self.density(self.c, 1 / (1 + self.defect))                     # of P = U S^-1 U*
        there = np.maximum(box.real(rho) / OMEGA, 0)
        half = 0.5 * OMEGA * box.grid_mean(there * (4 / 3 * CX * (box.real(self.p) - np.cbrt(there))) ** 2)
        energy = box.energy(level - float(((self.w - box.v)[1:] * rho[1:]).sum()), rho)
        out = {"waves": len(self.g), "columns": len(self.u), "degrees": [x - 1 for x in self.frames[0].shape[:3]], "points": len(self.c),
               "eps": eps, "q": self.mean_square_defect(), "r2 Ry2": float(squares.sum()),
               "r2 inside Ry2": float(squares[inner].sum()), "r2 outside Ry2": float(squares[~inner].sum()),
               "weighted Ry2": best, "weighted, kappa half the margin, Ry2": self.weigh(squares, self.w, self.p, top, [0.5])["sum"],
               "half int rho X^2 Ry2": half,
               "omega2 Ry2": float((np.sqrt(best["sum"] / (1 - eps)) + np.sqrt(half)) ** 2), "energy Ry": energy, "top Ry": top}
        if reference is not None:
            other = np.zeros(len(rho))
            m = min(len(rho), len(reference["rho"]))
            other[:m] = reference["rho"][:m]
            d = rho - other
            hu = self.rows(self.w - box.potential(other, box.root(other)), kinetic=False)
            change = self.weigh(self.weights @ (self.c @ hu) ** 2, self.w, self.p, top)
            out["against the reference"] = {
                "density term Ry": 0.5 * float((box.h * d**2).sum()), "max density difference (mesh points), 1/bohr^3": float(np.abs(box.real(d)).max() / OMEGA),
                "L2 norm of the density difference, bohr^-3/2": float(np.sqrt((d**2).sum() / OMEGA)),
                "energy of the frame minus reference Ry": energy - float(reference["energy"]), "weighted |(H_p - H_ref) U|^2 Ry2": change["sum"]}
        return out


def load(path):
    data, sha = check.load(path)
    _, _, stars, g, _, u, _, frames = check.read(data)
    return g, np.ldexp(u.astype(float), -core.U_BITS), frames, stars, sha


# --- which error dominates ---------------------------------------------------------------------------------------------------------------

def scan(radius, m, out):
    """Each part of omega^2 alone, with H of the self-consistent density: waves, columns, degrees."""
    box, x = solved(radius, m)
    full, p = sphere(radius), box.root(x["rho"])
    w = box.potential(x["rho"], p)
    space = Space(box, full, w, x["vectors"])
    c = snapshots(space)
    log(f"{len(c)} snapshots, {len(space.q)} vectors")
    table = {"waves": {}, "columns": {}, "degrees": {}}

    def one(r, count, degrees):
        """The lowest vectors in the columns (degrees None), or their polynomials."""
        keep = square(full) <= r * r
        u = np.linalg.qr(columns(space, c, count)[:, keep].T)[0].T
        k0, a, s = projected(box, u, full[keep], w)
        z = State(box, full[keep], u, (4, 4, 3))
        if degrees is None:
            f = np.array([np.linalg.eigh(k0 + np.tensordot(2 * KAPPA * k @ METRIC, a, 1))[1][:, 0] for k in z.points])
        else:
            f = np.concatenate([values(make.frame(CR, wedge, degrees, k0, a, s), z.t) for wedge in CR.wedges])
        squares, _, top = z.squares(f, z.rows(w))
        b, d = z.weigh(squares, w, p, top), z.defects(f)
        line = {"weighted Ry2": b["sum"], "inside": b["inside"], "outside": b["outside"], "r2 Ry2": float(squares.sum()),
                "eps": float(np.abs(d).max()), "q": float(z.weights @ d**2)}
        log(f"{r:g} {count} {degrees}: " + " ".join(f"{key} {v:.2e}" for key, v in line.items()))
        return line
    most = min(60, len(c))
    for r in (26, 28, 30, 32, 34, radius):
        table["waves"][f"{r:g}"] = one(r, most, None)
    for count in (16, 20, 24, 28, 32, 36, 40, 46):
        table["columns"][str(count)] = one(radius, count, None)
    for d in ((6, 5, 4), (7, 6, 4), (8, 6, 5), (9, 7, 5), (10, 8, 6), (8, 8, 6), (10, 6, 6), (10, 8, 4)):
        table["degrees"][" ".join(map(str, d))] = one(radius, 46, d)
    Path(out).write_text(json.dumps(table, indent=1) + "\n")


def cube_root_input(path, out):
    """cuberoot_input.frame reads a fixed file and names it in its source line. Both are replaced from here; its arithmetic is not touched."""
    import cuberoot_input
    original_load, original_write = check.load, cuberoot_input.write

    def write(p, bound, numbers, unit, sup, source, **more):
        sha, tail = original_load(path)[1], source[source.index("its frame defect"):]
        original_write(p, bound, numbers, unit, sup,
                       f"density of U(1-F)U* of experiments/lda_certificate/{Path(path).name} (sha256 {sha}), made with exchange; {tail}", **more)
    check.load, cuberoot_input.write = lambda _: original_load(path), write
    try:
        cuberoot_input.frame(out)
    finally:
        check.load, cuberoot_input.write = original_load, original_write


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("scf", "scan", "make", "measure", "input"))
    p.add_argument("words", nargs="*")
    p.add_argument("--orders", type=int, nargs=3, default=(7, 6, 5), help="Gauss points of each wedge in `measure`")
    p.add_argument("--json", help="measure: also write the numbers here")
    x = p.parse_args()
    os.nice(max(0, 10 - os.nice(0)))
    w, began = x.words, time.process_time()
    if x.what == "scf":
        state = solved(float(w[0]), int(w[1]))[1]
        log(f"E {float(state['energy']):.12f} Ry, top {state['levels'].max():.9f} Ry")
    elif x.what == "scan":
        scan(float(w[0]), int(w[1]), w[2] if len(w) > 2 else CACHE / "lda-frame-scan.json")
    elif x.what == "make":
        produce(float(w[0]), int(w[1]), int(w[2]), tuple(int(d) for d in w[3:6]), w[6])
    elif x.what == "input":
        cube_root_input(w[0], w[1])
    else:
        g, u, frames, _, sha = load(w[0])
        out = Measure(g, u, frames, x.orders).report(solved(float(w[1]), int(w[2]))[1] if len(w) > 1 else None) | {"sha256": sha}
        print(json.dumps(out, indent=1))
        if x.json:
            Path(x.json).write_text(json.dumps(out, indent=1) + "\n")
    log(f"CPU {time.process_time() - began:.0f} s")


if __name__ == "__main__":
    main()
