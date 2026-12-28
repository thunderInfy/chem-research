# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Independent float energies: real-space finite differences of order 8, not plane waves.

    uv run experiments/rhf1/compare.py

Shares no code with make.py or check.py; reads only the model and the two bounds from each certificate. The Bloch phase is
in the kinetic matrix, the Hartree potential solves -v'' = 2 pi kappa (rho - mean) with the same stencil, the
occupations are Fermi-Dirac at temperature T. The nonlinear equations are solved by a Newton method (scipy.optimize.root),
not by SCF. Two errors are expected and must shrink: O(h^8) from the stencil, of either sign (finite differences are not
variational), and O(T^2) from the smearing where levels sit at the Fermi level (pinned).
"""
import json
import os
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import brentq, root
from scipy.special import expit

STENCIL = [-205 / 72, 8 / 5, -1 / 5, 8 / 315, -1 / 560]      # second derivative, order 8


def minus_second_derivative(n, k):
    """-d^2/dx^2 on n points of [0, 2 pi) for functions with u(x + 2 pi) = exp(2 pi i k) u(x)."""
    A, h = np.zeros((n, n), complex), 2 * np.pi / n
    for i in range(n):
        for s, c in enumerate(STENCIL):
            for j in {i + s, i - s}:
                A[i, j % n] -= c / h**2 * np.exp(2j * np.pi * k * (j // n))
    return A


def energy(model, n, T):
    x, h = 2 * np.pi * np.arange(n) / n, 2 * np.pi / n
    vext = sum(2 * float(Fraction(v)) * np.cos(int(G) * x) for G, v in model["V"].items())
    nk, kappa = model["grid"]["n"], float(Fraction(model["kappa"]))
    kinetic = [minus_second_derivative(n, float(Fraction(model["grid"]["shift"]) + Fraction(i, nk))) for i in range(nk)]
    # the same stencil for -v'' is diagonal in Fourier space; the sin^2 form keeps the small symbols accurate
    g = np.arange(1, n // 2 + 1)
    symbol = sum(4 * c * np.sin(s * g * h / 2) ** 2 for s, c in enumerate(STENCIL)) / h**2

    def poisson(rho):
        r = np.fft.rfft(rho)
        r[0], r[1:] = 0, 2 * np.pi * kappa * r[1:] / symbol
        return np.fft.irfft(r, n)
    pairs = model["pairs_per_cell"] * nk
    half = n // 2 + 1                      # unknowns: v on [0, pi]; v(-x) = v(x)
    full = np.array([min(i, n - i) for i in range(n)])

    def solve(v):
        levels = [np.linalg.eigh(K + np.diag(vext + v)) for K in kinetic]
        e = np.concatenate([a for a, _ in levels])
        srt = np.sort(e)
        mu = brentq(lambda m: expit((m - e) / T).sum() - pairs, srt[0] - 1, srt[pairs] + 1, xtol=1e-15)
        rho, band = np.zeros(n), 0.0
        for (a, U), K in zip(levels, kinetic):
            f = expit((mu - a) / T)
            rho += 2 / nk * (np.abs(U) ** 2 @ f) / h
            band += 2 / nk * f @ np.einsum("ij,ij->j", U.conj(), (K + np.diag(vext)) @ U).real
        out = poisson(rho)
        return out, band + 0.5 * h * rho @ out

    v = np.zeros(n)
    for t in [1.0, 0.1, 0.01, 1e-3, 1e-4]:
        if t < T * 0.99:
            break
        T_target, T = T, t
        sol = root(lambda y: solve(y[full])[0][:half] - y, v[:half], tol=1e-13)
        v, T = sol.x[full], T_target
    residual = np.abs(solve(v)[0] - v).max()
    return solve(v)[1], residual


def job(args):
    path, n, T = args
    cert = json.loads(Path(path).read_text())
    e, r = energy(cert["model"], n, T)
    low, high = Fraction(cert["E_low"]), Fraction(cert["E_high"])
    # signed distance to the enclosure: 0 if inside
    outside = float(max(Fraction(e) - high, 0) or min(Fraction(e) - low, 0))
    return f"{Path(path).stem:10} n={n:3} T={T:.0e} E={e:.13f} outside the enclosure by {outside:+.1e}  (residual {r:.0e})"


def main():
    paths = sorted((Path(__file__).parent / "certificates").glob("*.json"))
    jobs = [(str(p), n, T) for p in paths for n, T in ((32, 1e-3), (64, 1e-3), (128, 1e-3), (128, 1e-4))]
    with ProcessPoolExecutor(2) as pool:
        for line in pool.map(job, jobs):
            print(line, flush=True)


if __name__ == "__main__":
    main()
