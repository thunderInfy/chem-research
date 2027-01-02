"""Floats for notes/no-gap-route.md: two-sided rHF energy bounds without a gap. Nothing here is an enclosure.
Reduced Hartree-Fock: no exchange, no correlation. Ry per primitive cell, bohr; k in units of the reciprocal basis unless said otherwise.

    uv run experiments/nogap_float/nogap.py constants NAME              C2 of V_nl (a sampled maximum), S and the second moment of the k-mesh
    uv run experiments/nogap_float/nogap.py cells NAME ECUT M L1,L2,..  Theorems 1 and 2: both ends from constant cells; nu of the last L serves frames and fermi
    uv run experiments/nogap_float/nogap.py fermi NAME ECUT M L1,L2,..  lower end: loss of Theorem 2 in the simplices met by the Fermi surface
    uv run experiments/nogap_float/nogap.py frames NAME ECUT M L1,.. [Q] window frames (Lemma 3) against Tr(A_k)_- of the same matrices;
                                                                        Q^3 points per cell (4); with Q the file name ends in -qQ

NAME: si, na, al. ECUT in Ry; M: k-grid of the run that makes the trial density. Each run writes results/<command>-<case>.json.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "2")

import importlib.util
import json
import sys
import time
from itertools import permutations, product
from pathlib import Path

import numpy as np
import scipy.linalg as sl
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("gaproute_floats_for_nogap", HERE.parent / "gaproute_general" / "floats.py")
general = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = general
spec.loader.exec_module(general)
base = general.base
RESULTS = HERE / "results"
BOHR = 0.529177210903

# GTH-PADE, Hartree: see README.md, Sources
SI = (4, 0.44, (-7.33610297, 0.0, 0.0, 0.0))
SI_NL = ((0, 0.42273813, ((5.90692831, -1.26189397), (-1.26189397, 3.25819622))), (1, 0.48427842, ((2.72701346,),)))
NA = (1, 0.88550938, (-1.23886713, 0.0, 0.0, 0.0))
NA_NL = ((0, 0.66110390, ((1.84727135, -0.22540903), (-0.22540903, 0.58200362))), (1, 0.85711928, ((0.47113258,),)))
AL = (3, 0.45, (-8.49135116, 0.0, 0.0, 0.0))
AL_NL = ((0, 0.46010427, ((5.08833953, -1.03784325), (-1.03784325, 2.67969975))), (1, 0.53674439, ((2.19343827,),)))


def bcc(a):
    return a / 2 * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float)


CRYSTALS = {"si": (base.fcc(10.26), [(SI, np.full(3, 0.125)), (SI, np.full(3, -0.125))], 4, {SI: SI_NL}),
            "na": (bcc(4.2906 / BOHR), [(NA, np.zeros(3))], 0.5, {NA: NA_NL}),
            "al": (base.fcc(4.0495 / BOHR), [(AL, np.zeros(3))], 1.5, {AL: AL_NL})}


def crystal(name, ecut):
    A, atoms, N, table = CRYSTALS[name]
    c = general.Crystal(A, atoms, N, ecut, table=table)
    c.name = name
    return c


# --- linear algebra of the note -------------------------------------------------------------------------------------------------------

def negative(e, nu=0.0):
    """Tr(A - nu)_- from the eigenvalues, or from a symmetric matrix."""
    e = np.linalg.eigvalsh(e) if np.ndim(e) == 2 else np.asarray(e)
    return np.maximum(nu - e, 0).sum()


def excess(corners, t):
    """S = sum t_i |k_i|^2 - |sum t_i k_i|^2, which is >= 0."""
    return t @ (corners**2).sum(1) - ((t @ corners)**2).sum()


def simplex_bound(levels, t, s, nu=0.0):
    """Right side of Theorem 2 on one simplex: sum t_i Tr(A_i - s)_-, s = (1 + C2/2) S; `levels` are those of the corners."""
    return sum(x * negative(e, nu + s) for x, e in zip(t, levels))


def complement(H, Y):
    """Smallest eigenvalue of H on the orthogonal complement of the columns Y."""
    Q = np.linalg.qr(Y, mode="complete")[0][:, Y.shape[1]:]
    return sl.eigvalsh(Q.T @ H @ Q, subset_by_index=[0, 0])[0]


def window(H, Y, nu, beta=None):
    """Lemma 3 for orthonormal columns Y: (Tr(M - nu)_-, Tr(M - nu - R*R/c)_-, c, bound). With beta <= level m + 1 of H and M < beta, `bound`
    is beta - nu - |R (beta - M)^(-1) R*| (Lemma 4 before its last step, so a little better), else None. c is `bound` if that is positive;
    otherwise c is the smallest eigenvalue on the complement of this finite matrix, minus nu, which no lemma gives for the crystal."""
    HY = H @ Y
    M = Y.T @ HY
    R, M = HY - Y @ M, (M + M.T) / 2
    bound, e = None, np.linalg.eigvalsh(M)
    if beta is not None and e[-1] < beta:
        X = np.linalg.solve(np.linalg.cholesky(beta * np.eye(len(M)) - M), R.T)
        bound = beta - nu - np.linalg.eigvalsh(X @ X.T)[-1]
    c = bound if bound is not None and bound > 0 else complement(H, Y) - nu
    return negative(e, nu), (negative(M - R.T @ R / c, nu) if c > 0 else np.inf), c, bound


# --- H(k), levels, self-consistent density ----------------------------------------------------------------------------------------------

def hamiltonian(c, n, k, V=None):
    if V is None:
        V = c.W.ravel()[c.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
    P, h = c.beta(n, k)
    return V + np.diag((((n + np.array(k)) @ c.B)**2).sum(1)) + P @ h @ P.T


def solve(c, k, count=None):
    n, _ = c.ball(c.ecut, k)
    e, U = sl.eigh(hamiltonian(c, n, k), subset_by_index=None if count is None else [0, count - 1])
    return n, e, U


def fill(levels, weight, N, width=1e-6):
    """nu and the occupations of the lowest state of mean trace N; levels within `width` of nu share one fraction, which costs
    at most 4 N width in the energy of the cell."""
    w = np.broadcast_to(weight[:, None], levels.shape)
    order = np.argsort(levels, axis=None)
    nu = levels.ravel()[order[np.searchsorted(np.cumsum(w.ravel()[order]), N - 1e-12)]]
    below, at = levels < nu - width, abs(levels - nu) <= width
    return nu, below + at * (N - (w * below).sum()) / (w * at).sum()


def smear(levels, weight, N, T):
    """Occupations of the run that makes sigma only; the bounds have no smearing."""
    f = lambda nu: 1 / (1 + np.exp(np.clip((levels - nu) / T, -60, 60)))
    lo, hi = levels.min() - 1, levels.max() + 1
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if (weight @ f(mid)).sum() < N else (lo, mid)
    return f(mid)


def on_grid(c, L, occupy, count):
    """Levels on the grid L^3 (one k per orbit) at c.rho, the occupations, and the symmetrised density."""
    ks, sizes = base.grid(c.ops, (L,) * 3)
    weight = sizes / sizes.sum()
    solved = [solve(c, k, count) for k in ks]
    levels = np.array([x[1] for x in solved])
    f = occupy(levels, weight)
    new = np.zeros(c.shape)
    for (n, _, U), w, g in zip(solved, weight, f):
        for j in np.flatnonzero(g > 1e-12):
            new += w * g[j] * c.density(n, U[:, j])
    return weight, levels, f, np.where(c.G2 <= c.rho_cut, c.symmetrise(new), 0)


def bands(c):
    return int(np.ceil(c.N)) + 5


def ground(name, ecut, M, T=0.005, tol=1e-11, log=print):
    """Trial density sigma: self-consistent on M^3 with occupations of width T. It only has to be a fixed density."""
    c = crystal(name, ecut)
    path = HERE.parents[1] / "cache" / f"nogap-{name}-{ecut:g}-{M}.npz"
    if path.exists():
        c.rho = np.load(path)["rho"]
        return c
    for step in range(80):
        *_, new = on_grid(c, M, lambda e, w: smear(e, w, c.N, T), bands(c))
        diff = new - c.rho
        miss = 0.5 * c.dual2(diff)
        log(f"   step {step}: density term {miss:.1e}", flush=True)
        if miss < tol:
            break
        c.rho = c.rho + 0.6 * diff
        c.crop()
    else:
        raise RuntimeError("the density did not converge")
    path.parent.mkdir(exist_ok=True)
    np.savez(path, rho=c.rho)
    return c


# --- the mesh -----------------------------------------------------------------------------------------------------------------------

def superbase(B):
    """Integer rows U: the basis U B whose Kuhn simplices are Delaunay (obtuse superbase), found as the one with the shortest vectors."""
    rows = np.array([v for v in product((-1, 0, 1), repeat=3) if any(v)])
    best = None
    for i, j, k in product(range(len(rows)), repeat=3):
        U = rows[[i, j, k]]
        if i < j < k and abs(round(np.linalg.det(U))) == 1:
            v = np.vstack([U, -U.sum(0)]) @ B
            size = (v**2).sum()
            if best is None or size < best[0] - 1e-9:
                best = size, U
    v = np.vstack([best[1], -best[1].sum(0)]) @ B
    if (v @ v.T)[~np.eye(4, dtype=bool)].max() > 1e-9:
        raise ValueError("the superbase is not obtuse")
    return best[1]


def simplices(B):
    """The six simplices at the origin as integer corners (6 x 4 x 3); with all translates they tile space."""
    U = superbase(B)
    return np.array([[sum((U[a] for a in order[:j]), np.zeros(3, int)) for j in range(4)] for order in permutations(range(3))])


def cell_moment(B):
    """Mean of |x|^2 over the Wigner-Seitz cell of B, without sampling. Its corners are the centres of the spheres through the corners of the
    simplices that meet at the origin; the cell is cut into tetrahedra from the origin."""
    corners = []
    for s in simplices(B):
        for i in range(4):
            x = np.delete((s - s[i]) @ B, i, 0)
            corners.append(np.linalg.solve(2 * x, (x**2).sum(1)))
    corners = np.unique(np.round(corners, 12), axis=0)
    top = volume = 0.0
    for face in ConvexHull(corners).simplices:
        x = corners[face]
        v = abs(np.linalg.det(x)) / 6
        volume, top = volume + v, top + v * ((x**2).sum() + (x.sum(0)**2).sum()) / 20
    if abs(volume / abs(np.linalg.det(B)) - 1) > 1e-9:
        raise ValueError("the cell has the wrong volume")
    return top / volume


def moments(B):
    """For the grid of step B: mean and maximum of S over space, and the second moment of the Wigner-Seitz cell (divide by L^2)."""
    mean, top = 0.0, 0.0
    for s in simplices(B):
        x = s @ B
        mean += sum(((x[i] - x[j])**2).sum() for i in range(4) for j in range(i)) / 20 / 6
        top = max(top, general.chord(x))
    return mean, top, cell_moment(B)


def cell_points(B, q):
    """q^3 midpoints of the cell of B, moved into the Wigner-Seitz cell: fractional and Cartesian."""
    x = (general.cube(*[np.arange(q)] * 3) + 0.5) / q - 0.5
    shifts = np.array(list(product((-1, 0, 1), repeat=3)))
    y = (x[:, None] - shifts[None])
    best = ((y @ B)**2).sum(-1).argmin(1)
    x = y[np.arange(len(x)), best]
    return x, x @ B


def constants(c, samples=3):
    """C2 as a maximum over samples of k and directions, which is below the true one, and the mesh constants. The bounds need the larger
    constants of ../nogap_curvature/curvature.py."""
    ks = [(0, 0, 0), (.5, 0, 0), (.5, .5, 0)] + [tuple(x) for x in np.random.default_rng(5).uniform(-.5, .5, (samples, 3))]
    C2 = max(general.second(c, k, reach=5.5 / min(r for _, r, _ in c.channels), number=6) for k in ks)
    mean, top, cell = moments(c.B)
    return {"C2": C2, "S mean * L^2": mean, "S max * L^2": top, "cell * L^2": cell, "volume": c.omega}


# --- Theorems 1 and 2 ------------------------------------------------------------------------------------------------------------------------

def cells(c, Ls, z):
    """Both ends from the grid L^3 at the fixed density sigma. `grid` is the dual value of the grid, with nu chosen to make it largest (this
    nu need not be the best one in Theorem 2). `linear excess` is 2 <Tr (H - nu) gamma + Tr (H - nu)_->, zero up to the sharing in `fill`;
    it and the density term lead from `grid` to the energy of the trial state. No constant (Ewald and G = 0) part."""
    out, half = [], 0.5 * c.dual2(c.rho)
    slope = 1 + z["C2"] / 2
    for L in Ls:
        nus = []

        def occupy(levels, weight):
            nu, f = fill(levels, weight, c.N)
            nus.append(nu)
            return f

        weight, levels, f, new = on_grid(c, L, occupy, bands(c))
        nu = nus[0]
        if levels[:, -1].min() <= nu + slope * z["S max * L^2"] / L**2:
            raise ValueError("too few bands")
        grid = 2 * (c.N * nu - weight @ np.maximum(nu - levels, 0).sum(1)) - half
        count = weight @ (levels < nu + slope * z["S max * L^2"] / L**2).sum(1)
        linear = 2 * max(weight @ (f * (levels - nu) + np.maximum(nu - levels, 0)).sum(1), 0.0)
        out.append({"L": L, "orbits": len(weight), "nu": nu, "grid": grid, "linear excess": linear,
                    "density term": 0.5 * c.dual2(new - c.rho), "count": count,
                    "loss below": 2 * slope * z["S mean * L^2"] / L**2 * count, "loss below, primal": 2 * slope * z["S max * L^2"] / L**2 * c.N,
                    "loss above": 2 * slope * z["cell * L^2"] / L**2 * c.N})
        x = out[-1]
        x["lower"], x["upper"] = grid - min(x["loss below"], x["loss below, primal"]), grid + linear + x["density term"] + x["loss above"]
        print(json.dumps(x), flush=True)
    return out


def orbit_map(c, L):
    """Flat index of a grid point -> number of its orbit."""
    least = np.arange(L**3)
    for image in base.images(c.ops, (L,) * 3):
        least = np.minimum(least, image)
    return np.unique(least, return_inverse=True)[1]


def fermi(c, Ls, z, nu, q=4):
    """Lower end split over the simplices: `chord` = 2 <sum t_i g(k_i) - g(k)>, g = Tr(A_k)_-, and `S` = 2 (1 + C2/2) <S> n. A simplex is a
    Fermi simplex if the number of levels below nu changes among its points (the grid (qL)^3); a surface between the points is not seen. <g> is
    a trapezoidal sum over q^3 parts of each simplex. Each corner gets a quarter of <S>, which is right for the sum over the mesh only."""
    parts = list(general.cells(np.vstack([np.zeros(3), np.tril(np.ones((3, 3)))]), q))      # path simplex 0, e1, e1+e2, e1+e2+e3
    weight = {}
    for p in parts:
        for x in np.rint(p * q).astype(int):
            weight[tuple(x)] = weight.get(tuple(x), 0) + 1 / (4 * len(parts))
    points = np.array(list(weight))
    t = np.column_stack([q - points[:, 0], points[:, 0] - points[:, 1], points[:, 1] - points[:, 2], points[:, 2]])
    w, out, slope = np.array(list(weight.values())), [], 1 + z["C2"] / 2
    for L in Ls:
        m = q * L
        ks, _ = base.grid(c.ops, (m,) * 3)
        e = np.array([sl.eigvalsh(hamiltonian(c, c.ball(c.ecut, k)[0], k), subset_by_index=[0, bands(c) - 1]) for k in ks])
        where = orbit_map(c, m)
        g, count = np.maximum(nu - e, 0).sum(1)[where], (e < nu).sum(1)[where]
        more = (e < nu + slope * z["S max * L^2"] / L**2).sum(1)[where]
        start = general.cube(*[np.arange(L)] * 3)
        x = dict.fromkeys(("chord", "chord in Fermi", "S", "S in Fermi", "Fermi share"), 0.0)
        for s in simplices(c.B):
            at = (q * start[:, None] + (t @ s)[None]) % m
            at = (at[..., 0] * m + at[..., 1]) * m + at[..., 2]
            corner = [int(np.flatnonzero((t == q * np.eye(4, dtype=int)[i]).all(1))[0]) for i in range(4)]
            d = 2 * (g[at[:, corner]].mean(1) - g[at] @ w)
            y = s @ c.B / L
            S = sum(((y[i] - y[j])**2).sum() for i in range(4) for j in range(i)) / 20
            loss = 2 * slope * S * more[at[:, corner]].mean(1)                 # equal shares: <t_i S> / <S> differs from 1/4 by the corner
            met = count[at].min(1) != count[at].max(1)
            for key, v in (("chord", d), ("chord in Fermi", d * met), ("S", loss), ("S in Fermi", loss * met), ("Fermi share", met)):
                x[key] += v.mean() / 6
        out.append({"L": L, "nu": nu, **x})
        print(json.dumps(out[-1]), flush=True)
    return out


# --- window frames ---------------------------------------------------------------------------------------------------------------------

def choose(e, least, nu, room=0.3, extra=12):
    """Number of columns: the widest step e[m] - e[m-1] among m >= least with e[m] > nu + room (the lowest such m if the steps tie)."""
    options = [m for m in range(max(1, least), least + extra + 8) if e[m] > nu + room][:extra]
    return max(options, key=lambda m: round(e[m] - e[m - 1], 6))


def first_order(c, n, k, e, U, m, step=1e-3):
    """d/dk_a of the window frame (Cartesian a): - sum over l > m of u_l <u_l, dH u_j> / (e_l - e_j)."""
    out = []
    for a in range(3):
        d = step * np.linalg.solve(c.B.T, np.eye(3)[a])
        (p, h), (o, _) = c.beta(n, np.array(k) + d), c.beta(n, np.array(k) - d)
        dHU = 2 * ((n + np.array(k)) @ c.B)[:, a, None] * U[:, :m] + (p @ (h @ (p.T @ U[:, :m])) - o @ (h @ (o.T @ U[:, :m]))) / (2 * step)
        out.append(-U[:, m:] @ ((U[:, m:].T @ dHU) / (e[m:, None] - e[None, :m])))
    return np.array(out)


def frames(c, Ls, nu, q=4):
    """Means over q^3 points per cell, each against 2 Tr(A_k)_- of the same matrix. The waves are those of the centre of the cell, for all its
    points, and the lowest m + 2 levels are summed. `smallest c` is over the linear windows only. `up`: 2 (Tr A_k gamma_k + Tr(A_k)_-) of
    trial states; `low`: 2 (upper bound of Tr(A_k)_- by Lemma 3, minus it)."""
    out = []
    for L in Ls:
        begin = time.process_time()
        ks, sizes = base.grid(c.ops, (L,) * 3)
        fraction, shift = cell_points(c.B / L, q)
        total, least_c, columns = {}, np.inf, []
        for k, size in zip(ks, sizes):
            n, e, U = solve(c, k)
            V = c.W.ravel()[c.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
            count = int((e < nu).sum())
            m = choose(e, max(count, 1), nu)
            columns.append(m)
            D = first_order(c, n, k, e, U, m)
            Dn = first_order(c, n, k, e, U, count) if count else None
            rows, numbers = [], []
            for x, y in zip(fraction / L, shift):
                H = hamiltonian(c, n, np.array(k) + x, V)
                low = sl.eigvalsh(H, subset_by_index=[0, m + 1])
                exact = negative(low, nu)
                numbers.append(int((low < nu).sum()))
                row = {}
                for label, derivative in (("constant", None), ("linear", D)):
                    Y = U[:, :m] if derivative is None else np.linalg.qr(U[:, :m] + np.tensordot(y, derivative, 1))[0]
                    a, b, gap, _ = window(H, Y, nu, low[m])
                    row[f"window {label} up"], row[f"window {label} low"] = 2 * (exact - a), 2 * (b - exact)
                    if derivative is not None:
                        least_c = min(least_c, gap)
                for label, Y in (("state constant up", U[:, :count]),
                                 ("state linear up", np.linalg.qr(U[:, :count] + np.tensordot(y, Dn, 1))[0] if count else U[:, :0])):
                    row[label] = 2 * (np.trace(Y.T @ H @ Y) - nu * count + exact)
                rows.append(row)
            met = len(set(numbers + [count])) > 1
            mean = {key: np.mean([r[key] for r in rows]) for key in rows[0]}
            mean["Fermi share"] = float(met)
            for key in list(mean):
                total[key] = total.get(key, 0) + mean[key] * size / sizes.sum()
                if key != "Fermi share":
                    total[key + ", Fermi cells"] = total.get(key + ", Fermi cells", 0) + met * mean[key] * size / sizes.sum()
        t, f = total, lambda key: total[key + ", Fermi cells"]
        rest = t["state linear up"] - f("state linear up")
        summary = {"A constant state everywhere, up": t["state constant up"],
                   "B constant state in Fermi cells, linear elsewhere, up": f("state constant up") + rest,
                   "C linear state in Fermi cells too, constant occupation, up": t["state linear up"],
                   "D constant window in Fermi cells, linear elsewhere, up": f("window constant up") + rest,
                   "D low": f("window constant low") + t["window linear low"] - f("window linear low"),
                   "E linear window everywhere, up": t["window linear up"], "E low": t["window linear low"]}
        out.append({"L": L, "nu": nu, "orbits": len(ks), "points": q**3, "columns": [min(columns), max(columns)], "smallest c": least_c,
                    "cpu s": time.process_time() - begin, **summary, "parts": total})
        print(json.dumps({k: v for k, v in out[-1].items() if k != "parts"}), flush=True)
    return out


# --- commands ---------------------------------------------------------------------------------------------------------------------------

def load(key):
    return json.loads((RESULTS / f"{key}.json").read_text())


def save(key, value):
    """One file per run, so that runs side by side do not overwrite each other."""
    clean = json.loads(json.dumps(value, default=float), parse_float=lambda x: float(f"{float(x):.10g}"))
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / f"{key}.json").write_text(json.dumps(clean, indent=1) + "\n")


def main(words):
    what, name, *rest = words
    if what == "constants":
        z = constants(crystal(name, 10.0))
        print(json.dumps(z))
        return save(f"constants-{name}", z)
    ecut, M, Ls = float(rest[0]), int(rest[1]), [int(x) for x in rest[2].split(",")]
    key, z = f"{name}-{ecut:g}-{M}", load(f"constants-{name}")
    c = ground(name, ecut, M)
    if what == "cells":
        return save(f"cells-{key}", cells(c, Ls, z))
    nu = load(f"cells-{key}")[-1]["nu"]
    if what == "fermi":
        return save(f"fermi-{key}", fermi(c, Ls, z, nu))
    q = int(rest[3]) if rest[3:] else 4
    save(f"frames-{key}" + (f"-q{q}" if rest[3:] else ""), frames(c, Ls, nu, q))


if __name__ == "__main__":
    main(sys.argv[1:])
