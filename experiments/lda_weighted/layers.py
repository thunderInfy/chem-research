"""The global condition with layers of H itself: shares needed by the two layer bounds, and (D) with what is left. Floats, no proof.

    uv run experiments/lda_weighted/layers.py NAME ECUT M [STEPS [NUMBER OF k VALUES]]

With f(y) = y^(4/3) - 1 - (4/3)(y - 1) and everything in units of r = rho(x):
    g_k(t) = sup over |G| <= sqrt(t) of f(1 + 2G + t) - k G^2,
    h_k(a) = sup over t and |G| <= sqrt((1-a) t) of f(1 - a + 2G + t) - k G^2 - g_k(t).
The zone means of Tr A and Tr B agree, so each layer bound may have its own level in the gap, nu_e and nu_h. The conditions are
    (E) e Phi_x(t)   >= c r^(4/3) g_k(t/r),   Phi   from the levels of H - nu_e on the empty states,
    (H) h Phi^A_x(a) >= c r^(4/3) h_k(a/r),   Phi^A from the levels of nu_h - H on the occupied states,
    (D) Q[(H - eps_i) - e (H - nu_e) - h (nu_h - eps_i) - k c lam_i r^(-2/3) rho_lam]Q >= 0 for all i and k-points,
with shares e, h <= 1 and left = gap - e (next - nu_e) - h (nu_h - top) >= 0. With nu_e = nu_h = nu this is the version with shares
sigma = 1 - e of Tr (H - nu)B and sigma' = 1 - h of Tr (nu - H)A. (D) gets easier when e or h falls, so the least shares allowed by
(E) and (H) are the best ones, and only k, nu_e and nu_h are scanned. Result for (D): F as in weights.py (<= 1: a weight exists).
"all pairs" is the lowest level of (D) with lam = 1 between every two k-points, which is what supercells need. Energies in Ry.
"""
import copy
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("lda_weights", HERE / "weights.py")
w = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = w
spec.loader.exec_module(w)

import numpy as np

CX = w.CX
KS = (8 / 9, 1.0, 1.2, 1.6, 2.0)
LEVELS = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0)


def f(y):
    return np.maximum(y, 0) ** (4 / 3) - 1 - (4 / 3) * (y - 1)


def g(k, t, points=2001):
    """g_k at every t (grid in G, so slightly too small)."""
    z = np.linspace(-1, 1, points)
    return np.array([(f(1 + 2 * z * np.sqrt(x) + x) - k * z * z * x).max() for x in np.atleast_1d(t)])


def h(k, a, points=401):
    """h_k at every a (grid in t and G, so slightly too small); t = 0 gives f(1 - a)."""
    t = np.geomspace(1e-9, 1e3, 500)
    z, gk = np.linspace(-1, 1, points)[None], g(k, t)
    out = []
    for x in np.atleast_1d(a):
        G = z * np.sqrt((1 - x) * t)[:, None]
        out.append(max(f(1 - x), ((f(1 - x + 2 * G + t[:, None]) - k * G * G).max(1) - gk).max()))
    return np.array(out)


class Layers:
    """The staircases N(s, x) and their hole version, at one grid point of every orbit of the crystal's operations."""

    def __init__(self, s):
        self.s = s
        self.x = np.unique(np.min(np.stack(s.maps), 0))
        self.r = s.rho[self.x]
        levels, rows, holes, hrows = [], [], [], []
        for p in s.pairs:
            holes.append(p["e"])
            hrows.append(2 * p["w"] * s.sym(p["u2"])[self.x] / s.c.omega)
            if p["i"]:
                continue
            for j, e in enumerate(p["D"] + p["e"]):
                levels.append(e)
                box = np.zeros(s.size, complex)
                box[p["slot"]] = p["Q"][:, j]
                u2 = abs(w.sf.fftn(box.reshape(s.c.shape)).ravel()) ** 2
                rows.append(2 * p["w"] * s.sym(u2)[self.x] / s.c.omega)
        o, q = np.argsort(levels), np.argsort(holes)[::-1]
        self.levels, self.N = np.array(levels)[o], np.cumsum(np.array(rows)[o], 0)
        self.holes, self.M = np.array(holes)[q], np.cumsum(np.array(hrows)[q], 0)

    @staticmethod
    def phi(gaps, N, t):
        """Phi_x(t[j, x]) for layers that start at 0."""
        below = np.sqrt(np.vstack([np.zeros(N.shape[1]), N])[:-1])
        width = np.diff(gaps, prepend=0.0)
        return np.stack([width @ np.maximum(np.sqrt(row) - below, 0) ** 2 for row in t])

    def electrons(self, nu):
        """t on a grid that ends at the largest density possible in this basis, and Phi_x(t)."""
        t = np.geomspace(1e-6, 1, 90)[:, None] * self.N[-1]
        return t, self.phi(self.levels - nu, self.N, t)

    def hole(self, nu):
        a = np.linspace(0.01, 1, 60)[:, None] * self.r
        return a, self.phi(nu - self.holes, self.M, a)

    def crude(self, nu):
        """(T1): the least Phi_x(t) / (c t^(4/3)), with the place and the t where it is attained."""
        t, P = self.electrons(nu)
        q = P / (CX * t ** (4 / 3))
        j, i = np.unravel_index(q.argmin(), q.shape)
        return {"ratio": float(q[j, i]), "r": float(self.r[i]), "t": float(t[j, i])}

    def need(self, k, nu, holes):
        """Least share for which (E) or (H) holds (it has to stay below 1), with r and t/r or a/r."""
        t, P = self.hole(nu) if holes else self.electrons(nu)
        u = t / self.r
        if holes:
            table = h(k, u[:, 0])[:, None]
        else:
            grid = np.geomspace(u.min(), u.max(), 1200)
            table = np.exp(np.interp(np.log(u), np.log(grid), np.log(np.maximum(g(k, grid), 1e-300))))
        q = CX * self.r ** (4 / 3) * table / np.maximum(P, 1e-300)
        j, i = np.unravel_index(q.argmax(), q.shape)
        return {"share": float(q[j, i]), "r": float(self.r[i]), "over r": float(u[j, i])}


def rest(s, k, e, nu_e, h, nu_h):
    """The problem (D) with what the two layer bounds leave, and the constant k."""
    out = copy.copy(s)
    out.C = s.C * k / (8 / 9)
    out.pairs = [dict(p, D=p["D"] - e * (p["D"] + p["e"] - nu_e) - h * (nu_h - p["e"])) for p in s.pairs]
    return out


def all_pairs(s, k, e, nu_e, h, nu_h):
    """Lowest level of Q[(1-e) H + e nu_e - h nu_h - (1-h) top - k c r^(1/3)]Q over the k-points."""
    out, U = np.inf, k * CX * s.rho ** (1 / 3)
    for p in s.pairs:
        if p["i"] == 0:
            d = (1 - e) * (p["D"] + p["e"]) + e * nu_e - h * nu_h - (1 - h) * s.top
            out = min(out, np.linalg.eigvalsh(np.diag(d) - s.sandwich(p, U))[0])
    return float(out)


def main(name, ecut, m, steps=10, number=len(KS)):
    s = w.Problem(w.crystal(name, ecut, m))
    l, gap = Layers(s), s.next - s.top
    out = {"gap": gap, "points": len(l.x), "(T1) at nu = top": l.crude(s.top), "shares": [], "scan": []}
    print(json.dumps(out), flush=True)
    best = None
    for k in KS[:number]:
        E = [(z, l.need(k, s.top + z * gap, False)) for z in LEVELS[:-1]]
        A = [(z, l.need(k, s.top + z * gap, True)) for z in LEVELS[1:]]
        out["shares"] += [{"k": k, "bound": "(E)", "level": z} | x for z, x in E]
        out["shares"] += [{"k": k, "bound": "(H)", "level": z} | x for z, x in A]
        ways = [(1 - x["share"] * (1 - z) - a["share"] * y, z, y, x["share"], a["share"])
                for z, x in E for y, a in A if max(x["share"], a["share"]) <= 1]
        if not ways:
            out["scan"].append({"k": k, "no level": "a share is above 1 for every level", "least shares": [E[0][1]["share"], A[-1][1]["share"]]})
            print(json.dumps(out["scan"][-1]), flush=True)
            continue
        ways.sort(reverse=True)
        rows = []
        for left, z, y, e, a in [x for i, x in enumerate(ways) if i == 0 or x[0] > 0]:
            row = {"k": k, "levels": (z, y), "shares": (e, a), "left / gap": left}
            if left > 0:
                way = k, e, s.top + z * gap, a, s.top + y * gap
                p = rest(s, *way)
                both = [p.value(p.start(x), 50, 50, 0.0, False)[:2] for x in ("lam = 1", "lam = direct gap")]
                F = min(x[0] for x in both)
                row |= {"F of (D), simple weights": F, "F at least": max(x[1] for x in both), "all pairs": all_pairs(s, *way)}
                if best is None or F < best[0]:
                    best = F, p, row
            rows.append(row)
        out["scan"] += rows
        print(len(rows), json.dumps(min(rows, key=lambda x: x.get("F of (D), simple weights", np.inf))), flush=True)
    if best:
        high, low, _ = best[1].optimise(steps)
        out["best"] = best[2] | {"F upper": high, "F lower": low}
        out["largest all-pairs margin"] = max(x["all pairs"] for x in out["scan"] if "all pairs" in x)
        out["least dual bound over the scan"] = min(x["F at least"] for x in out["scan"] if "F at least" in x)
    out["verdict"] = "holds" if best and out["best"]["F upper"] <= 1 else "fails on the scan"
    return out


def short(result):
    """What goes to results.json: of the scan, the best pair of levels for every k."""
    key = "F of (D), simple weights"
    ks = sorted({x["k"] for x in result["scan"]})
    rows = [[x for x in result["scan"] if x["k"] == k] for k in ks]
    return {k: v for k, v in result.items() if k != "shares"} | {
        "pairs of levels tried": sum(key in x for x in result["scan"]), "scan": [min(x, key=lambda y: y.get(key, np.inf)) for x in rows]}


if __name__ == "__main__":
    name, ecut, m = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    result = main(name, ecut, m, *map(int, sys.argv[4:]))
    path = HERE / "results.json"
    table = json.loads(path.read_text()) if path.exists() else {}
    table[f"layers {name} {ecut:g} {m}"] = short(result)
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("scan", "shares")}, indent=1))
