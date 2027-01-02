"""How small must the residual be for the local theorem of notes/lda-certificate.md, and at what cutoff is it? Floats only, no proof.

    nice -n 19 uv run experiments/lda_certificate/residual.py NAME M REACH ECUT [ECUT ...]        (NAME he-fcc, ar or c; Ry)

For each cutoff: self-consistent density with exchange on an M^3 mesh, the occupied states P in that basis, H = H[rho_P] on all waves
up to REACH Ry, r^2 = mean of ||QHP||^2, and the two sides of the theorem. Everything below `hartree` is in Hartree units.
"""
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")
import numpy as np
import scipy.linalg as sl

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("lda_study", HERE.parent / "lda_modified_gap" / "study.py")
study = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = study
spec.loader.exec_module(study)
C_X = study.CX / 2                                                             # c in Hartree


def larger(small, name, reach):
    """The crystal with every wave up to `reach`, holding the density of `small`."""
    if name == "c":
        A, atoms, N = study.fl.DIAMOND
    elif name in study.fl.nl.CRYSTALS:
        A, atoms, N = study.fl.nl.CRYSTALS[name][0]()
    else:
        A, atoms, N = study.fl.base.CRYSTALS[name]()
    big = study.Crystal(A, atoms, N, reach, table=small.table)
    n = small.ball(small.rho_cut)[0]
    big.rho = np.zeros(big.shape)
    big.rho.ravel()[big.index(n)] = small.rho.ravel()[small.index(n)]
    big.ks, big.sizes = small.ks, small.sizes
    return big


def columns(c, k, ecut, W):
    """T on all waves of c, and H from the waves below `ecut` to all waves; `inside` marks the former."""
    n, T = c.ball(c.ecut, k)
    inside = T <= ecut
    d = (n[:, None] - n[inside][None]).reshape(-1, 3)
    H = W.ravel()[c.index(d)].reshape(len(n), -1)
    H[inside, np.arange(inside.sum())] += T[inside]
    if c.channels:
        beta, h = c.beta(n, k)
        H += beta @ h @ beta[inside].T
    return n, T, inside, H


def main(name, m, reach, ecut, before=None):
    """`before`: a converged density of a smaller cutoff, used as the start."""
    began = time.time()
    path = HERE.parents[1] / "cache" / f"lda-modified-gap-{name}-{ecut:g}-{m}.npz"
    if before is not None and not path.exists():
        small = larger(before, name, ecut)
        small.scf_dense(m, tol=1e-9)
        np.savez(path, rho=small.rho)
    small = study.crystal(name, ecut, m)
    c = larger(small, name, reach)
    weight, W = c.sizes / c.sizes.sum(), c.W
    states, new, filling = [], np.zeros(c.shape), []
    for a, k in zip(weight, c.ks):
        n, _, inside, H = columns(c, k, ecut, W)
        _, U = sl.eigh(H[inside], subset_by_index=[0, c.N - 1])
        full = np.zeros((len(n), c.N))
        full[inside] = U
        here = sum(c.density(n, full[:, j]) for j in range(c.N))
        filling.append(here)
        states.append(U)
        new += a * here
    c.rho = c.symmetrise(new)                                                  # the density of P on this mesh
    rho, W = c.rho_real(), c.W
    M = max(float((c.real_space(f).real / c.omega / rho).max()) for f in filling)
    local = c.coefficients(8 / 9 * study.CX * rho ** (1 / 3))
    r2, damped, top, low, nonlocal_part = 0.0, [], [], [], 0.0
    for a, k, U in zip(weight, c.ks, states):
        n, T, inside, H = columns(c, k, ecut, W)
        if c.channels:
            beta, h = c.beta(n, k)
            nonlocal_part = min(nonlocal_part, np.linalg.eigvals(h @ (beta.T @ beta)).real.min())
        HU = H @ U
        small_h = U.T @ HU[inside]
        HU[inside] -= U @ small_h
        r2 += a * float((HU**2).sum())
        damped.append((a, T, (HU**2).sum(1)))
        top.append(np.linalg.eigvalsh(small_h)[-1])
        F = H[inside] - c.matrix(local, n[inside])
        F -= U @ (U.T @ F)
        F -= (F @ U) @ U.T
        low.append(sl.eigvalsh(F + 1e3 * U @ U.T, subset_by_index=[0, 0])[0])   # the lowest level on the range of Q
    potential = (c.real_space(W) - 8 / 9 * study.CX * rho ** (1 / 3)).real
    floor, margin = (float(potential.min()) + nonlocal_part) / 2, (min(low) - max(top)) / 2
    S = float(((1 + c.G2) ** -2.0).sum()) + 4 * np.pi * c.omega / (2 * np.pi) ** 3 / np.sqrt(c.G2.max())      # the tail as an integral
    R, n, r = float(rho.max() ** (1 / 3)), np.geomspace(1e-12, 0.1, 6000), np.sqrt(r2) / 2
    out = {"waves": int(inside.sum()), "rho min": float(rho.min()), "rho max": float(rho.max()), "M": M, "margin Ry": 2 * margin, "r2 Ry2": r2}
    if margin > 0:
        best = None
        for kappa in np.linspace(0.05, 0.95, 19) * margin:
            beta = max(max(top) / 2 + margin - kappa - floor, 0)
            L = 2 ** (2 / 3) * (S / c.omega) ** (1 / 3) * (2 * kappa) ** (-1 / 3) * (2 + (1 + 2 * beta) / kappa) ** (2 / 3)
            eta = np.sqrt(M * n)
            left = 1 - C_X * L * n ** (1 / 3)
            b = np.where(left > 0, kappa * left + margin - kappa - 8 / 9 * C_X * R * (2 * eta + eta**2), -1)
            allowed = np.sqrt(n) * b / 2                                       # the ball of radius n is a trap when r is below this
            if best is None or allowed.max() > best[0]:
                i = int(allowed.argmax())
                best = float(allowed[i]), float(n[i]), float(b[i]), float(n[b > 0][-1]), float(kappa), float(beta), float(L), b, allowed
        allow, n0, tau, zero, kappa, beta, L, b, allowed = best
        share = np.linspace(0, 1, 201)[:-1] * kappa / (kappa + beta)           # K >= (1-s) kappa + s (T - beta)
        D = [sum(a * (f / 4 / (kappa - s * (kappa + beta) + s * T / 2)).sum() for a, T, f in damped) for s in share]
        h = {"r": float(r), "r allowed": allow, "at n0": n0, "tau' there": tau, "bracket zero at n": zero, "kappa": kappa, "beta": beta, "L": L,
             "damped r^2 kappa / r^2": float(min(D) * kappa / r**2)}
        if r < allow:
            i = int(np.argmax(allowed >= r))
            h |= {"n1 (the minimiser is within)": float(n[i]), "width 2r^2/tau'": float(2 * r**2 / b[i])}
        out["hartree"] = h
    return out | {"seconds": round(time.time() - began, 1)}, small


if __name__ == "__main__":
    os.nice(max(0, 19 - os.nice(0)))
    name, m, reach = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
    path = HERE / "results.json"
    small = None
    for ecut in map(float, sys.argv[4:]):
        result, small = main(name, m, reach, ecut, small)
        table = json.loads(path.read_text()) if path.exists() else {}
        table[f"{name} m={m} {ecut:g} of {reach:g} Ry"] = result
        path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
        print(json.dumps(result), flush=True)
