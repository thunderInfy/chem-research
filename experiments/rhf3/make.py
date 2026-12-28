# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Search for certificates. Nothing here is trusted: check.py decides.

    uv run experiments/rhf3/make.py            # all certificates
    uv run experiments/rhf3/make.py NAME ...   # some of them

1. Damped SCF in double precision in a plane-wave basis, going up in Ecut.
2. The lowest eigenvectors, rounded to integers, are the trial state. Its density, cut off and rounded, is the trial rho.
3. The levels are the lowest eigenvalues of the matrix S of the proof, minus a small margin.
E_low and E_high are the bounds that check.py computes from these data, rounded outward.
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr
from itertools import product
from math import ceil, floor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
import scipy.linalg as sl
from flint import ctx

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402

OUT = Path(__file__).parent / "certificates"
MODEL = {**check.FIXED, "a_bohr": "8", "grid": 2, "pairs_per_cell": 4,
         "V_ry": {"1 1 1": "3/5", "1 1 -1": "-3/5", "2 2 0": "-1/10", "2 -2 0": "1/10",
                  "3 1 1": "-1/10", "3 1 -1": "-1/10", "3 -1 -1": "1/10"}}
# name: grid, Ecut of the lower bound, |G|^2 cutoff of rho, Ecut of the trial state; all in units of (2 pi/a)^2
CASES = {"tiny": (2, 14, 11, 14), "small": (2, 40, 40, 50), "full": (2, 80, 80, 100), "grid4": (4, 60, 60, 70)}
MARGIN, BITS, DIGITS = 1e-11, 128, 8


def grid(m):
    """One k-point from each symmetry orbit of the m x m x m grid, with the orbit sizes."""
    model, reps = check.Model({**MODEL, "grid": m}), []
    seen = set()
    for c in product(range(m), repeat=3):
        k = tuple(Fr(s, m) for s in (-c[0] + c[1] + c[2], c[0] - c[1] + c[2], c[0] + c[1] - c[2]))
        # the shortest equivalent point, only to keep the basis centred
        k = min((tuple(x + g for x, g in zip(k, G)) for G in product(range(-3, 4), repeat=3) if check.in_lattice(G)),
                key=lambda p: (sum(x * x for x in p), p))
        keys = {tuple((p[i] + p[j]) / 2 % 1 for i, j in ((1, 2), (0, 2), (0, 1))) for p in check.orbit(k)}
        if not keys & seen:
            seen |= keys
            reps.append(k)
    return reps, model.orbit_sizes(reps)


class Float:
    """The model in double precision. Functions of G are arrays indexed by G mod M, for |G_i| <= R."""

    def __init__(self, model, ks, sizes, R):
        self.R, self.M, self.ks = R, 2 * R + 1, ks
        self.w = np.array(sizes) / sum(sizes)
        m = check.Model(model)
        self.pairs, self.unit, self.kappa = m.pairs, float(m.unit), float(m.kappa)
        f = np.fft.fftfreq(self.M, 1 / self.M).round().astype(int)
        self.G = np.array(np.meshgrid(f, f, f, indexing="ij"))
        self.G2 = (self.G**2).sum(0)
        self.V = np.zeros(self.G2.shape)
        for G, v in m.V.items():
            self.V[G] = float(Fr(int(v.p), int(v.q)))
        self.Vh = np.zeros_like(self.V)

    def waves(self, k, ecut):
        P = np.array(check.plane_waves(k, ecut))
        return P, self.unit * ((P + np.array(k, float))**2).sum(1)

    def look(self, F, d):
        inside = (abs(d) <= self.R).all(-1)
        return np.where(inside, F[tuple(np.moveaxis(d % self.M, -1, 0))], 0)

    def solve(self, k, ecut):
        P, kin = self.waves(k, ecut)
        H = self.look(self.V + self.Vh, P[:, None] - P[None]) + np.diag(kin)
        return P, *sl.eigh(H, subset_by_index=[0, self.pairs])

    def density(self, P, U):
        L = 2 * abs(P).max() + self.R + 2
        n = np.zeros((L,) * 3)
        for u in U.T:
            c = np.zeros((L,) * 3)
            c[tuple(P.T % L)] = u
            n += abs(np.fft.ifftn(c) * L**3)**2
        n = (np.fft.fftn(n) / L**3).real[tuple(self.G % L)]
        return sum(n[tuple((s * self.G[i]) % self.M for i in p)] for p, s in check.SYMMETRIES) / len(check.SYMMETRIES)

    def scf(self, ecut, tol=1e-11):
        for _ in range(100):
            states = [self.solve(k, ecut) for k in self.ks]
            rho = sum(2 * w * self.density(P, U[:, :self.pairs]) for w, (P, _, U) in zip(self.w, states))
            rho[0, 0, 0] = 0
            new = self.kappa * rho / np.maximum(self.G2, 1)
            if abs(new - self.Vh).max() < tol:
                break
            self.Vh = self.Vh + (new - self.Vh) / 2
        return states, rho


def ground_state(model, ks, sizes, ecut, tol=1e-11):
    f = Float(model, ks, sizes, 2 * int(ecut**0.5) + 1)
    for e in [e for e in (15, 30, 50, 70) if e < ecut]:
        f.scf(e, 1e-6)
    return f, *f.scf(ecut, tol)


def certificate(model, ks, sizes, state, ecut, cut, digits=DIGITS, jobs=2):
    """A certificate from a converged state, its width and the density term; `cut` is the largest |G|^2 kept in rho."""
    f, states, rho, ecut_up = state
    top = max(e[f.pairs - 1] for _, e, _ in states)
    m = Fr(ceil((top + 0.01) * 1000), 1000)
    trial, done = {}, set()
    for G in sorted(check.plane_waves((0, 0, 0), cut), key=lambda G: (check.norm2(G, (0, 0, 0)), [-x for x in G])):
        if any(G) and G not in done:
            done |= check.orbit(G)
            if (value := round(rho[G] * 10**12)) != 0:
                trial[" ".join(map(str, G))] = f"{value}e-12"
    F = np.zeros_like(f.V)
    for G, r in check.coefficients(trial).items():
        F[G] = f.kappa * float(Fr(int(r.p), int(r.q))) / sum(x * x for x in G)
    F += f.V
    levels = []
    for k in ks:
        P, kin = f.waves(k, ecut)
        reach = ecut**0.5 + max(cut, 11)**0.5 + 1e-6
        Q, kin_q = f.waves(k, Fr(reach**2))
        Q, kin_q = Q[kin_q > kin.max() + 1e-9], kin_q[kin_q > kin.max() + 1e-9]
        W = f.look(F, P[:, None] - Q[None])
        S = f.look(F, P[:, None] - P[None]) + np.diag(kin) - (W / (kin_q - abs(F).sum() - float(m))) @ W.T
        e = sl.eigh(S, eigvals_only=True, subset_by_index=[0, f.pairs - 1])
        for j in range(1, len(e)):                      # one number, so one inertia count, for equal levels
            if e[j] - e[j - 1] < 1e-9:
                e[j] = e[j - 1]
        levels.append([f"{floor((x - MARGIN) * 1e12)}e-12" for x in e] + [str(m)])
    C = [[[round(x * 10**digits) for x in column] for column in (U[:, :f.pairs] / abs(U[:, :f.pairs]).max()).T.tolist()]
         for _, _, U in states]
    cert = {"format": "rhf3/1", "description": "model crystal with the diamond structure; made by make.py",
            "model": model, "precision_bits": BITS, "E_low": "", "E_high": "",
            "kpoints": [[str(x) for x in k] for k in ks],
            "lower": {"ecut": str(ecut), "level_max": str(m), "rho": trial, "levels": levels},
            "upper": {"ecut": str(ecut_up), "C": C}}
    ctx.prec = BITS
    exact_model = check.Model(model)
    up, rho_up = check.upper_bound(cert["upper"], exact_model, ks, sizes)
    low, rho_low = check.lower_bound(cert, exact_model, ks, sizes, jobs)
    cert["E_low"] = f"{int(((low * 10**12).floor()).unique_fmpz())}e-12"
    cert["E_high"] = f"{int(((up * 10**12).ceil()).unique_fmpz())}e-12"
    density = exact_model.half_d({G: rho_up.get(G, 0) - rho_low.get(G, 0) for G in set(rho_up) | set(rho_low)})
    return cert, float(up - low), float(density)


def main(names):
    for name in names or CASES:
        t = time.time()
        m, ecut, cut, ecut_up = CASES[name]
        ks, sizes = grid(m)
        model = {**MODEL, "grid": m}
        f, states, rho = ground_state(model, ks, sizes, ecut_up)
        gap = min(e[f.pairs] for _, e, _ in states) - max(e[f.pairs - 1] for _, e, _ in states)
        print(f"{name}: {len(ks)} k-points, sizes {sizes}, gap {gap:.4f} Ry, SCF {time.time() - t:.0f}s", flush=True)
        if gap < 0.1:
            sys.exit("no clear gap on this grid")
        cert, _, _ = certificate(model, ks, sizes, (f, states, rho, ecut_up), ecut, cut)
        OUT.mkdir(exist_ok=True)
        (OUT / f"{name}.json").write_text(json.dumps(cert, separators=(",", ":")).replace("],[", "],\n[") + "\n")
        print(f"{name}: [{cert['E_low']}, {cert['E_high']}] {time.time() - t:.0f}s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
