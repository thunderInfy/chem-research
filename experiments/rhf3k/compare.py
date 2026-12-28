# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5"]
# ///
"""Energies of the crystal of make.py on fine k-grids in floats, to compare with the certificate. Not a proof.

    uv run experiments/rhf3k/compare.py [M ECUT SHIFT] ...

Independent of make.py and check.py: nothing is imported from this repository, only the model is typed in again. Vectors
are in the primitive reciprocal basis, every k of the grid is solved (only k ~ -k is used, no other symmetry), the density is
built on a real-space grid by FFT. The SCF starts from V alone on a 4 x 4 x 4 grid and goes on from there. SHIFT = 1 moves the
k-grid by half a step in every direction. Energies are variational in Ecut, so they are above the value for a complete basis.
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

A = 8.0                                                                 # bohr
B = 2 * np.pi / A * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])      # primitive reciprocal vectors, rows
OMEGA = A**3 / 4
SHORT = {3: -0.5, 4: -0.3}                                              # V_G in Ry by |G|^2 in units of (2 pi/a)^2
CASES = [(10, 26, 0), (12, 26, 0), (10, 26, 1), (16, 26, 0), (10, 36, 0)]


def energy(m, ecut, shift, Vh=0.0, tol=1e-10):
    unit = (2 * np.pi / A) ** 2
    n = 4 * int(np.ceil(0.9 * ecut**0.5)) + 4                           # FFT grid: holds all differences of two waves
    f = np.fft.fftfreq(n, 1 / n).round().astype(int)
    box = np.array(np.meshgrid(f, f, f, indexing="ij"))
    G2 = (np.tensordot(B.T, box, 1) ** 2).sum(0)
    V = np.select([abs(G2 / unit - s) < 1e-6 for s in SHORT], list(SHORT.values()), 0.0)
    assert np.count_nonzero(V) == 14

    # k and -k have the same energy and densities that are complex conjugates: keep one of them with weight 2
    grid, points = [tuple(i) for i in np.ndindex(m, m, m)], []
    for i in grid:
        j = tuple((-x - shift) % m for x in i)
        if i <= j:
            points.append((np.array(i) + shift / 2, 1 if i == j else 2))
    span = np.arange(-n // 4 - 1, n // 4 + 2)
    waves = np.array(np.meshgrid(span, span, span, indexing="ij")).reshape(3, -1).T
    setup = []
    for i, weight in points:
        kin = (((waves + i / m) @ B) ** 2).sum(1)
        keep = kin <= ecut * unit
        assert abs(waves[keep]).max() < n / 2
        d = waves[keep][:, None] - waves[keep][None]
        place = np.ravel_multi_index(tuple(np.moveaxis(d % n, -1, 0)), (n, n, n)).astype(np.int32)
        setup.append((waves[keep], place, kin[keep], weight / m**3))

    Vh = Vh + np.zeros_like(V)
    for step in range(60):
        rho, band = np.zeros((n, n, n)), 0.0                            # rho(r) times the cell volume
        for P, place, kin, w in setup:
            H = np.take(V + Vh, place) + np.diag(kin)
            e, U = np.linalg.eigh(H)
            c = np.zeros((n, n, n))
            c[tuple(P.T % n)] = U[:, 0]
            rho += 2 * w * abs(np.fft.ifftn(c) * n**3) ** 2
            band += 2 * w * e[0]
        r = (np.fft.fftn(rho) / n**3).real                              # rho_G; real, because V and rho are even
        new = 8 * np.pi / OMEGA * r / np.where(G2 > 0, G2, np.inf)      # Ry: 2 * 4 pi / G^2
        change = abs(new - Vh).max()
        total = band - (Vh * r).sum() + 0.5 * (new * r).sum()           # <T + V> + the Hartree energy of the new density
        if change < tol:
            break
        Vh = Vh + 0.7 * (new - Vh)
    return total, change, step + 1, len(points), Vh


def main(args):
    cases = [tuple(map(int, args[i:i + 3])) for i in range(0, len(args), 3)] or CASES
    for m, ecut, shift in cases:
        t = time.time()
        start = energy(4, ecut, 0, tol=1e-6)[-1]
        total, change, steps, points, _ = energy(m, ecut, shift, start)
        print(f"m={m:2} {'shifted' if shift else 'Gamma  '} Ecut {ecut}: E = {total:.9f} Ry per cell; SCF residual (largest change "
              f"of V_rho) {change:.1e} Ry after {steps} steps; {points} k-points, {time.time() - t:.0f}s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
