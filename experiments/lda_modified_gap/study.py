"""Do the gap conditions of notes/lda-lower-bound.md hold for a crystal? Floats at small cutoffs; nothing here is a proof.

    uv run experiments/lda_modified_gap/study.py gaps NAME ECUT M        NAME: he-fcc, ar, c (diamond); ECUT in Ry; M the k-grid
    uv run experiments/lda_modified_gap/study.py response NAME ECUT M    the second variation with and without the Hartree term
    uv run experiments/lda_modified_gap/study.py radius NAME ECUT M      the n_0 of Theorem 2 (local potentials only), after gaps and filling

Self-consistent field with exchange only (no correlation), then the conditions at the irreducible points of the grid, W, K and
0.85 X. Energies are in Ry as in the rest of the repository: potentials of inequality.py (Hartree) are doubled. Each run
writes its entry of results.json.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")

import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.fft as sf
import scipy.linalg as sl

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


fl = load("gaproute_general_for_lda", HERE.parent / "gaproute_general" / "floats.py")
iq = load("lda_modified_gap_inequality", HERE / "inequality.py")
CX = 2 * iq.CX                                                               # Ry
SHARES = (0.1, 0.2, 0.3, 0.4, 0.5, 0.65)
EXTRA = {"W": (0.5, 0.25, 0.75), "K": (0.375, 0.375, 0.75), "0.85 X": (0.0, 0.425, 0.425)}


class Crystal(fl.Crystal):
    """The crystal of ../gaproute_general with the exchange potential, diagonalised densely."""

    def rho_real(self):
        return np.maximum(self.real_space(self.rho) / self.omega, 0)

    def coefficients(self, f):
        return sf.ifftn(f).real

    @property
    def W(self):
        return super().W - self.coefficients(4 / 3 * CX * self.rho_real() ** (1 / 3))

    def matrix(self, F, n):
        """F_(G-G') on the plane waves n."""
        d = (n[:, None] - n[None]).reshape(-1, 3)
        return F.ravel()[self.index(d)].reshape(len(n), len(n))

    def hamiltonian(self, k, W):
        n, T = self.ball(self.ecut, k)
        H = np.diag(T) + self.matrix(W, n)
        if self.channels:
            beta, c = self.beta(n, k)
            H += beta @ c @ beta.T
        return n, T, H

    def scf_dense(self, m, tol=1e-10):
        self.ks, self.sizes = fl.base.grid(self.ops, (m,) * 3)
        weight = self.sizes / self.sizes.sum()
        for step in range(80):
            W, new = self.W, np.zeros(self.shape)
            for c, k in zip(weight, self.ks):
                n, _, H = self.hamiltonian(k, W)
                _, U = sl.eigh(H, subset_by_index=[0, self.N - 1])
                new += c * sum(self.density(n, U[:, j]) for j in range(self.N))
            diff = np.where(self.G2 <= self.rho_cut, self.symmetrise(new) - self.rho, 0)
            miss = 0.5 * self.dual2(diff)
            print(f"   step {step}: density term {miss:.1e} Ry", flush=True)
            if miss < tol:
                return self
            self.rho = self.rho + 0.6 * diff
            self.crop()
        raise RuntimeError("the density did not converge")


def crystal(name, ecut, m):
    if name == "c":
        (A, atoms, N), table = fl.DIAMOND, {fl.C: fl.C_NL}
    elif name in fl.nl.CRYSTALS:
        (A, atoms, N), table = fl.nl.CRYSTALS[name][0](), fl.nl.CRYSTALS[name][1]
    else:
        (A, atoms, N), table = fl.base.CRYSTALS[name](), {}
    c, path = Crystal(A, atoms, N, ecut, table=table), HERE.parents[1] / "cache" / f"lda-modified-gap-{name}-{ecut:g}-{m}.npz"
    if path.exists():
        c.rho = np.load(path)["rho"]
        c.ks, c.sizes = fl.base.grid(c.ops, (m,) * 3)
        return c
    c.scf_dense(m)
    path.parent.mkdir(exist_ok=True)
    np.savez(path, rho=c.rho)
    return c


def gaps(name, ecut, m):
    c, began = crystal(name, ecut, m), time.time()
    rho, W = c.rho_real(), c.W
    third, price = CX * rho ** (1 / 3), iq.v(8 / 9)
    fields = {"local": 8 / 9 * third, **{s: 2 * iq.potential(rho, s) for s in SHARES}}
    fields = {key: c.coefficients(f) for key, f in fields.items()}
    hold = c.coefficients(price * third)
    top, below, low = [], [], {key: [] for key in ("plain", *fields)}
    names = [*(str(tuple(k)) for k in c.ks), *EXTRA]
    for k in [*c.ks, *EXTRA.values()]:
        n, T, H = c.hamiltonian(k, W)
        e, U = np.linalg.eigh(H)
        P, Q = U[:, : c.N], U[:, c.N:]
        top.append(e[c.N - 1])
        below.append(np.linalg.eigvalsh(np.diag(e[: c.N]) + P.T @ c.matrix(hold, n) @ P)[-1])
        low["plain"].append(e[c.N])
        kinetic = Q.T @ (T[:, None] * Q)
        for key, F in fields.items():
            M = np.diag(e[c.N:]) - Q.T @ c.matrix(F, n) @ Q
            if key != "local":
                M -= key * kinetic
            low[key].append(sl.eigvalsh(M, subset_by_index=[0, 0])[0])
        print(f"   k {names[len(top) - 1]}: top {top[-1]:.4f} next {e[c.N]:.4f} local {low['local'][-1]:.4f}", flush=True)
    margins = {str(s): round(min(low[s]) - max(below), 4) for s in SHARES}
    best = max(SHARES, key=lambda s: margins[str(s)])
    return {"plane waves at 0": len(c.ball(ecut)[0]), "rho min": float(rho.min()), "rho max": float(rho.max()),
            "top": max(top), "top at": names[int(np.argmax(top))], "next": min(low["plain"]), "next at": names[int(np.argmin(low["plain"]))],
            "gap": min(low["plain"]) - max(top), "local: lowest": min(low["local"]), "local at": names[int(np.argmin(low["local"]))],
            "local margin": min(low["local"]) - max(top), "price v": price, "occupied with price": max(below),
            "global margins": margins, "best share": best, "global margin": margins[str(best)], "seconds": round(time.time() - began, 1)}


def response(name, ecut, m, reach=None):
    """Largest eigenvalue of (-chi_0) K, K = -v_x' - v_C (with Hartree) or -v_x' (without): below 1 the second variation at the
    closed-shell state is positive on lattice-periodic changes. chi_0 by a full sum over the empty states of the basis."""
    c, began = crystal(name, ecut, m), time.time()
    W, rho = c.W, c.rho_real()
    n = c.ball(reach or ecut)[0]
    at, minus = c.index(n), c.index(-n)
    chi = np.zeros((len(n),) * 2)
    full = np.stack(np.meshgrid(*(np.arange(m),) * 3, indexing="ij"), -1).reshape(-1, 3)
    seen = {}
    for j in full:                                                           # k and -k give the same after G -> -G
        key = min(tuple(j), tuple(-j % m))
        seen[key] = seen.get(key, 0) + 1
    for j, count in seen.items():
        k = np.where(np.array(j) > m / 2, np.array(j) - m, np.array(j)) / m
        g, _, H = c.hamiltonian(k, W)
        e, U = np.linalg.eigh(H)
        box = np.zeros((len(e), c.G2.size))
        box[:, c.index(g)] = U.T
        waves = np.stack([sf.fftn(x.reshape(c.shape)) for x in box])
        for i in range(c.N):
            pair = np.stack([sf.ifftn(x.conj() * waves[i]).real.ravel() for x in waves[c.N:]])
            pair /= np.sqrt(e[c.N:] - e[i])[:, None]
            for place in (at, minus):
                chi += 4 / c.omega * count / len(full) / 2 * pair[:, place].T @ pair[:, place]
    exchange = c.matrix(c.coefficients(4 / 9 * CX * np.maximum(rho, 1e-12) ** (-2 / 3)), n)
    hartree = np.diag(8 * np.pi * c.inv.ravel()[at])
    R = np.linalg.cholesky(chi + 1e-14 * np.eye(len(n)))
    out = {key: float(np.linalg.eigvalsh(R.T @ K @ R)[-1]) for key, K in (("exchange alone", exchange), ("with Hartree", exchange - hartree))}
    return {**out, "density waves": len(n), "k-points": len(full), "seconds": round(time.time() - began, 1)}


def radius(name, ecut, m):
    """Largest n_0 of Theorem 2 over the place of nu, from the local margin and M of earlier runs in results.json. Hartree units."""
    c, table = crystal(name, ecut, m), json.loads((HERE / "results.json").read_text())
    assert not c.channels, "beta is read off a local potential"
    rho, old = c.rho_real(), table[f"gaps {name} {ecut:g} {m}"]
    margin, M = old["local margin"] / 2, table[f"filling {name} {ecut:g} {m}"]["M (float)"]
    potential = (c.real_space(c.W) - 8 / 9 * CX * rho ** (1 / 3)).real / 2
    S = float(((1 + c.G2) ** -2.0).sum()) + 4 * np.pi * c.omega / (2 * np.pi) ** 3 / np.sqrt(c.G2.max())      # the tail as an integral
    R, n, best = rho.max() ** (1 / 3), np.geomspace(1e-7, 1, 4000), (0.0,)
    for kappa in np.linspace(0.05, 1, 20) * margin:
        beta = max(old["top"] / 2 + margin - kappa - potential.min(), 0)
        L = 2 ** (2 / 3) * (S / c.omega) ** (1 / 3) * (2 * kappa) ** (-1 / 3) * (2 + (1 + 2 * beta) / kappa) ** (2 / 3)
        loss, eta = iq.CX * L * n ** (1 / 3), np.sqrt(M * n)
        good = (loss <= 1) & (kappa * (1 - loss) + margin - kappa > 8 / 9 * iq.CX * R * (2 * eta + eta**2))
        if good[0]:
            best = max(best, (float(n[np.argmin(good) - 1]), float(kappa), float(beta), float(L)))
    return dict(zip(("n_0", "kappa", "beta", "L"), best))


if __name__ == "__main__":
    os.nice(19)
    command, name, ecut, m = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
    result = {"gaps": gaps, "response": response, "radius": radius}[command](name, ecut, m)
    path = HERE / "results.json"
    table = json.loads(path.read_text()) if path.exists() else {}
    table[f"{command} {name} {ecut:g} {m}"] = result
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps(result, indent=1))
