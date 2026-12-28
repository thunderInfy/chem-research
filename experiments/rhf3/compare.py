# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Independent double-precision energy of the model crystal, by finite differences in real space. No proof here.

    uv run experiments/rhf3/compare.py

Shares no code with make.py or check.py, and uses another cell: the cubic one (4 fcc cells, 16 electron pairs), where the
2x2x2 fcc grid folds onto k = 0 and k = (1/2, 1/2, 1/2) in units of 2 pi/a. The Laplacian is the 8th-order central
difference in the kinetic term and in the Poisson equation; it is applied through its eigenvalues on plane waves. The
potential is written as two atoms at +-(1/8, 1/8, 1/8) a. The energy should converge as h^8, which gives the last column.
"""
import json
import os
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
import scipy.fft as fft
import scipy.linalg as sl

A, PAIRS, EXTRA = 8.0, 16, 4
AMPLITUDE = {3: -0.6 * 2**0.5, 8: 0.1, 11: 0.1 * 2**0.5}       # V_G = AMPLITUDE[|G|^2] cos(pi (h+k+l) / 4)
STENCIL = [-205 / 72, 8 / 5, -1 / 5, 8 / 315, -1 / 560]
AXES = (1, 2, 3)


def laplacian(n, k):
    """Eigenvalues of minus the difference Laplacian on exp(i 2 pi (g + k) x / a)."""
    h, g = A / n, fft.fftfreq(n, 1 / n)
    one = -(STENCIL[0] + 2 * sum(c * np.cos(2 * np.pi * j * (g + k) / n) for j, c in enumerate(STENCIL[1:], 1))) / h**2
    return one[:, None, None] + one[None, :, None] + one[None, None, :]


def potential(n):
    x, v = np.arange(n) / n, np.zeros((n,) * 3)
    shells = np.arange(-3, 4)
    for h in shells:
        for k in shells:
            for l in shells:
                if h % 2 == k % 2 == l % 2 and h * h + k * k + l * l in AMPLITUDE:
                    phase = 2 * np.pi * (h * x[:, None, None] + k * x[None, :, None] + l * x[None, None, :])
                    v += AMPLITUDE[h * h + k * k + l * l] * np.cos(np.pi * (h + k + l) / 4) * np.cos(phase)
    return v


def refine(f, n):
    """The same Fourier series on a finer grid of n points; the grid axes are the last three."""
    old = f.shape[-1]
    g = np.arange(-(old // 2) + 1, old // 2)            # leaves out the unpaired highest frequency
    F, out = fft.fftn(f, axes=(-3, -2, -1)), np.zeros((*f.shape[:-3], n, n, n), complex)
    out[(..., *np.ix_(g % n, g % n, g % n))] = F[(..., *np.ix_(g % old, g % old, g % old))]
    return fft.ifftn(out, axes=(-3, -2, -1)) * (n / old)**3


def lowest(T, v, X, steps):
    """Block Davidson steps with X, the preconditioned residual and the previous direction. Bands are rows."""
    n, P = v.shape[0], []

    def diagonal(f, Y):         # multiply by f in Fourier space
        Z = fft.fftn(Y.reshape(-1, n, n, n), axes=AXES, workers=2)
        return fft.ifftn(f * Z, axes=AXES, workers=2).reshape(Y.shape)

    def rotate(Y, count):       # the lowest `count` Ritz pairs in the span of the rows of Y
        Y = sl.qr(Y.T, mode="economic", check_finite=False)[0].T
        HY = diagonal(T, Y) + v.ravel() * Y
        e, U = sl.eigh(Y.conj() @ HY.T, subset_by_index=[0, count - 1])
        return e, U.T @ Y, U.T @ HY

    e, X, HX = rotate(X, len(X))
    for _ in range(steps):
        R = diagonal(1 / (T + 1), HX - e[:, None] * X)
        old = X
        e, X, HX = rotate(np.concatenate([X, R, *P]), len(X))
        P = [X - (X @ old.conj().T) @ old]
    return e, X


def energy(n, start=None):
    """Energy per fcc cell, gap, last SCF change, and the state from which a finer grid can start."""
    volume, points, shape = A**3, n**3, (PAIRS + EXTRA, n, n, n)
    v, T = potential(n), [laplacian(n, k) for k in (0.0, 0.5)]
    poisson = T[0].copy()
    poisson[0, 0, 0] = 1
    if start:
        states, hartree = [refine(X, n).reshape(shape[0], -1) for X in start[0]], refine(start[1], n).real
    else:
        noise = fft.fftn(np.random.default_rng(0).standard_normal(shape), axes=AXES)
        states, hartree = [fft.ifftn(noise / (t + 1)**2, axes=AXES).reshape(shape[0], -1) for t in T], np.zeros_like(v)
    last = 0.0
    for it in range(80):
        done = [lowest(t, v + hartree, X, 2 if it or start else 12) for t, X in zip(T, states)]
        states = [X for _, X in done]
        # two electrons per state, weight 1/2 for each k
        rho = sum((abs(X[:PAIRS])**2).sum(0) for X in states).reshape(v.shape) * points / volume
        f = fft.fftn(rho)
        f[0, 0, 0] = 0
        new = fft.ifftn(8 * np.pi * f / poisson).real
        E = sum(e[:PAIRS].sum() for e, _ in done) + volume / points * ((0.5 * new - hartree) * rho).sum()
        change = abs(E - last)
        converged = change < 1e-10 and abs(new - hartree).max() < 1e-5      # the energy error is quadratic in this
        hartree, last = hartree + 0.6 * (new - hartree), E
        if converged:
            break
    else:
        raise SystemExit("the SCF loop did not converge")
    gap = min(e[PAIRS] for e, _ in done) - max(e[PAIRS - 1] for e, _ in done)
    return E / 4, gap, change, ([X.reshape(shape) for X in states], hartree)


def main():
    before = start = None
    print("| points per a | energy (Ry per fcc cell) | gap (Ry) | last SCF change | extrapolated as h^8 |")
    print("|---|---|---|---|---|")
    for n in (16, 20, 24, 28):
        E, gap, change, start = energy(n, start)
        limit = f"{E + (E - before[1]) / ((n / before[0])**8 - 1):.9f}" if before else ""
        print(f"| {n} | {E:.9f} | {gap:.4f} | {change:.0e} | {limit} |", flush=True)
        before = n, E
    for path in sorted((Path(__file__).parent / "certificates").glob("*.json")):
        c = json.loads(path.read_text())
        if c["model"]["grid"] == 2:
            low, high = (Decimal(c[key]).quantize(Decimal("1e-9"), rounding)
                         for key, rounding in (("E_low", ROUND_FLOOR), ("E_high", ROUND_CEILING)))
            print(f"{path.stem}: [{low}, {high}]")


if __name__ == "__main__":
    main()
