"""The local condition with a weight for every band, k-point and place: the best weights, and a bound no weight can beat. Floats, no proof.

    uv run experiments/lda_weighted/weights.py NAME ECUT M [STEPS]        NAME: he-fcc, ar, c (diamond), si; ECUT in Ry; M the k-grid

Condition (D), for every occupied band i and every k, with r the density and lam_ik(x) > 0 free:
    Q [H - eps_i - (8/9) c lam_i r^(-2/3) rho_lam] Q >= 0,      rho_lam = 2 mean_k sum_i |u_i|^2 / lam_i.
With U_ik = (8/9) c lam_ik r^(-2/3) rho_lam this asks for potentials U_ik > 0 such that
    (a) Q (H - eps_i - U_ik) Q >= 0 for all i, k,   (b) f(x) = (16/9) c r^(-2/3) mean_k sum_i |u_i|^2 / U_ik <= 1 for all x.
(a) is a convex set and f is convex in U, so F = min over U of max over x of f is a convex problem; (D) has a solution if and only
if F <= 1. Every U with (a) bounds F from above. From below (`dual`): for a probability mu on the cell and Gamma_ik >= 0 on Ran Q with
density n_ik,  F >= mean_k sum_i (int sqrt((16/9) c r^(-2/3) mu |u_i|^2 n_ik))^2 / Tr Gamma_ik (H - eps_i).
Both are evaluated on the real-space grid of the plane waves. 1/F is the factor by which c could grow. Energies in Ry.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")

import importlib.util
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
import scipy.fft as sf
import scipy.linalg as sl
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("lda_study_for_weights", HERE.parent / "lda_modified_gap" / "study.py")
st = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = st
spec.loader.exec_module(st)
fl, CX = st.fl, st.CX
EV = 13.605693

# Si GTH-PADE-q4 (Hartree) and the lattice constant: README.md, Sources
SI = (4, 0.44, (-7.33610297, 0.0, 0.0, 0.0))
SI_NL = ((0, 0.42273813, ((5.90692831, -1.26189397), (-1.26189397, 3.25819622))), (1, 0.48427842, ((2.72701346,),)))
A_SI = 5.431020511 / 0.529177210903


def crystal(name, ecut, m):
    if name != "si":
        return st.crystal(name, ecut, m)
    c = st.Crystal(fl.base.fcc(A_SI), [(SI, np.full(3, 0.125)), (SI, np.full(3, -0.125))], 4, ecut, table={SI: SI_NL})
    path = HERE.parents[1] / "cache" / f"lda-weighted-si-{ecut:g}-{m}.npz"
    if path.exists():
        c.rho = np.load(path)["rho"]
        c.ks, c.sizes = fl.base.grid(c.ops, (m,) * 3)
        return c
    c.scf_dense(m)
    path.parent.mkdir(exist_ok=True)
    np.savez(path, rho=c.rho)
    return c


def maps(c):
    """Grid indices of x R + t for every operation: the mean of a function over them is its mean over the star of k."""
    L = np.array(c.shape)
    j, out = np.indices(c.shape).reshape(3, -1).T, []
    for R, t in c.ops:
        y = (j / L) @ R + t
        i = np.rint(y * L).astype(int)
        if abs(y * L - i).max() > 1e-6:
            raise ValueError(f"the grid {c.shape} does not carry the translations of the crystal: take another ECUT")
        i %= L
        out.append((i[:, 0] * L[1] + i[:, 1]) * L[2] + i[:, 2])
    return out


class Problem:
    """Everything fixed: levels, occupied |u|^2 on the grid, and the empty states at every irreducible k."""

    def __init__(self, c):
        self.c, self.weight, self.maps = c, c.sizes / c.sizes.sum(), maps(c)
        self.rho = np.maximum(c.rho_real().ravel(), 1e-9)
        self.size, self.C = self.rho.size, 16 / 9 * CX * self.rho ** (-2 / 3) / c.omega
        self.pairs, W, self.top, self.next = [], c.W, -np.inf, np.inf
        back = np.zeros(self.size)
        for w, k in zip(self.weight, c.ks):
            n, _, H = c.hamiltonian(k, W)
            e, V = np.linalg.eigh(H)
            at = c.index((n[:, None] - n[None]).reshape(-1, 3))
            self.top, self.next = max(self.top, e[c.N - 1]), min(self.next, e[c.N])
            for i in range(c.N):
                box = np.zeros(self.size)
                box[c.index(n)] = V[:, i]
                u2 = abs(sf.fftn(box.reshape(c.shape)).ravel()) ** 2
                back += w * 2 * u2 / c.omega
                self.pairs.append({"w": w, "u2": np.maximum(u2, 1e-12), "D": e[c.N:] - e[i], "e": e[i], "Q": V[:, c.N:], "at": at, "slot": c.index(n), "i": i})
        self.miss = abs(self.sym(back) - c.rho_real().ravel()).max() / self.rho.max()

    def sym(self, f):
        return sum(f[m] for m in self.maps) / len(self.maps)

    def sandwich(self, p, V):
        """Q^T V Q on the empty states."""
        F = sf.ifftn(V.reshape(self.c.shape)).real.ravel()
        n = len(p["Q"])
        return p["Q"].T @ F[p["at"]].reshape(n, n) @ p["Q"]

    def density(self, p, G):
        """The density (cell mean = trace) of the operator G on the empty states."""
        full = p["Q"] @ G @ p["Q"].T
        return sf.fftn(np.bincount(p["at"], full.ravel(), self.size).reshape(self.c.shape)).real.ravel()

    def value(self, a, q, p_norm, kappa=0.0, gradient=True):
        """log of the smoothed F for U_ik = exp(a_ik) scaled to touch (a); q, p_norm -> infinity give F. With `gradient` False:
        F itself, the dual bound and the potentials."""
        a, terms, S, states = a.reshape(len(self.pairs), -1), [], [], []
        f = np.zeros(self.size)
        for p, x in zip(self.pairs, a):
            d = (p["D"] - kappa) ** -0.5
            V = np.exp(x)
            M = d[:, None] * self.sandwich(p, V) * d
            l, Y = np.linalg.eigh((M + M.T) / 2)
            l = np.maximum(l, 0)
            s = np.log(l[-1]) + np.log(((l / l[-1]) ** q).sum()) / q
            g = (l / l[-1]) ** (q - 1)
            g = g / (l * g).sum()                                              # trace of M^(q-1) M = 1
            states.append((d[:, None] * Y * g) @ Y.T * d)
            size = np.log(l[-1]) if not gradient else s
            S.append(size)
            terms.append(p["w"] * self.C * p["u2"] / V * np.exp(size))
            f += terms[-1]
        f = self.sym(f)
        high = f.max()
        norm = ((f / high) ** p_norm).sum()
        mu = (f / high) ** (p_norm - 1)
        if not gradient:
            mu = mu / mu.sum()
            low = 0.0
            for p, G in zip(self.pairs, states):
                n = np.maximum(self.density(p, G), 0)
                energy = float((np.diag(G) * (p["D"] - kappa)).sum())
                low += p["w"] * np.sqrt(self.C * mu * p["u2"] * n / self.size).sum() ** 2 / energy
            return float(high), float(low), [np.exp(x - s) for x, s in zip(a, S)], f
        mu = mu / (norm * high)
        out = np.empty_like(a)
        for j, (p, x, t, G) in enumerate(zip(self.pairs, a, terms, states)):
            out[j] = -mu * t + (mu * t).sum() * np.exp(x) * self.density(p, G) / self.size
        return float(np.log(high) + np.log(norm) / p_norm), out.ravel()

    def start(self, kind):
        """log U of the simple families: lam = 1, the direct gap of the band, its square root."""
        gap = np.array([p["D"][0] for p in self.pairs])
        lam = {"lam = 1": gap * 0 + 1, "lam = direct gap": gap, "lam = sqrt(gap)": gap**0.5}[kind]
        r = self.sym(sum(p["w"] * p["u2"] / l for p, l in zip(self.pairs, lam))) / self.c.omega
        return np.stack([np.log(l * self.rho ** (-2 / 3) * r) for l in lam])

    def unscaled(self, kind, factor=1.0):
        """Lowest eigenvalue of (D) as it stands for a simple family."""
        out = []
        gap = np.array([p["D"][0] for p in self.pairs])
        lam = {"lam = 1": gap * 0 + 1, "lam = direct gap": gap, "lam = sqrt(gap)": gap**0.5}[kind]
        r = self.sym(sum(2 * p["w"] * p["u2"] / l for p, l in zip(self.pairs, lam))) / self.c.omega
        for p, l in zip(self.pairs, lam):
            M = np.diag(p["D"]) - self.sandwich(p, 8 / 9 * CX * l * self.rho ** (-2 / 3) * r * factor)
            out.append(sl.eigvalsh(M, subset_by_index=[0, 0])[0])
        return float(min(out))

    def optimise(self, steps, kappa=0.0, a=None, log=True):
        """Best F and best dual bound; the smoothing is sharpened in stages."""
        if a is None:
            a = min((self.start(k) for k in ("lam = 1", "lam = direct gap", "lam = sqrt(gap)")),
                    key=lambda x: self.value(x, 20, 20, kappa, False)[0])
        high, low, keep = np.inf, 0.0, a
        for q in (10, 30, 100, 300):
            a = minimize(self.value, a.ravel(), (q, q, kappa), jac=True, method="L-BFGS-B",
                         options={"maxiter": steps, "maxcor": 15, "ftol": 1e-10, "gtol": 1e-10}).x
            h, l, _, _ = self.value(a, q, q, kappa, False)
            if h < high:
                high, keep = h, a
            low = max(low, l)
            if log:
                print(f"   sharpness {q}: F between {low:.4f} and {high:.4f}", flush=True)
        return high, low, keep.reshape(len(self.pairs), -1)

    def margin(self, U, F):
        """Lowest eigenvalue of Q(H - eps_i - F U_ik)Q over i, k: the potentials raised until f <= 1."""
        return float(min(sl.eigvalsh(np.diag(p["D"]) - self.sandwich(p, F * u), subset_by_index=[0, 0])[0] for p, u in zip(self.pairs, U)))

    def best_margin(self, a, low, steps=12, rounds=7):
        """Largest kappa for which weights with Q(H - eps_i - U_ik)Q >= kappa and f <= 1 were found, and the least kappa for which the
        dual bound excludes them. `low` is a margin already reached by the potentials exp(a)."""
        high = proved = float(min(p["D"][0] for p in self.pairs))
        for _ in range(rounds):
            kappa = (low + high) / 2
            b = a.ravel()
            for q in (30, 200):
                b = minimize(self.value, b, (q, q, kappa), jac=True, method="L-BFGS-B", options={"maxiter": steps, "maxcor": 15}).x
            F, dual, _, _ = self.value(b, 200, 200, kappa, False)
            if F <= 1:
                low, a = kappa, b
            else:
                high = kappa
                if dual > 1:
                    proved = kappa
        return low, proved


def main(name, ecut, m, steps=60):
    c, began = crystal(name, ecut, m), time.time()
    s = Problem(c)
    out = {"plane waves at 0": len(c.ball(ecut)[0]), "k-points": len(c.ks), "grid": list(c.shape), "density against the SCF": float(s.miss),
           "top": s.top, "indirect gap on the grid": s.next - s.top, "direct gap": float(min(p["D"][0] for p in s.pairs)),
           "rho min": float(s.rho.min()), "rho max": float(s.rho.max())}
    print(json.dumps(out), flush=True)
    out["simple weights"] = {}
    for kind in ("lam = 1", "lam = direct gap", "lam = sqrt(gap)"):
        out["simple weights"][kind] = {"lowest": s.unscaled(kind), "F, bands rescaled": s.value(s.start(kind), 50, 50, 0.0, False)[0]}
        print(f"   {kind}: {out['simple weights'][kind]}", flush=True)
    high, low, a = s.optimise(steps)
    _, _, U, f = s.value(a, 300, 300, 0.0, False)
    out["lowest eigenvalue, best weights"] = margin = s.margin(U, high)
    if high <= 1 and steps >= 10:                                              # the costly part, left out in the convergence runs
        out["best margin at least"], out["best margin at most"] = s.best_margin(a, margin)
    out |= {"F upper": high, "F lower (no weight does better)": low,
            "verdict": "a weight exists" if high <= 1 else "no weight" if low > 1 else "undecided", "steps": steps,
            "seconds": round(time.time() - began, 1), "numpy": np.__version__, "scipy": scipy.__version__, "python": platform.python_version()}
    return out


if __name__ == "__main__":
    os.nice(10)
    name, ecut, m = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    result = main(name, ecut, m, *map(int, sys.argv[4:]))
    path = HERE / "results.json"
    table = json.loads(path.read_text()) if path.exists() else {}
    table[f"weights {name} {ecut:g} {m}"] = result
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps(result, indent=1))
