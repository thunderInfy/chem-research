# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# ///
"""Ion-ion energy of fcc and hcp helium without Ewald: a direct sum, smoothly cut.

Nuclei of charge Z in a uniform background of charge -Z per atom. With f a smooth cutoff
(1 near 0, 0 from r = S on) the energy per atom, in Ry, is the limit S -> infinity of

    Z^2 [ sum_{R != 0} f(|R|/S)/|R| - (4 pi/Omega) int_0^S r f(r/S) dr ],

because the potential of the nuclei and background, averaged to zero over the cell, is what
Ewald's formula returns, and for a C-infinity f the error falls faster than any power of 1/S
(Poisson: it is a sum over reciprocal vectors G != 0 of the transform of f(r/S)/r, that is
S^2 * g(|G| S) with g falling faster than any power). No split parameter and no
reciprocal-space sum enter. The transform of f(r/S)/r at small G carries no extra constant:
crystals with inversion and cubic or ideal hexagonal shape need no dipole or quadrupole
correction here, since the G = 0 term is removed analytically by the integral.

The difference hcp - fcc is also computed plane by plane, a second method without Ewald.

    uv run experiments/fcchcp/ion.py
"""

import json
import os
import resource
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
Z = 2.0
A2 = 54.76 / 2  # squared nearest-neighbour distance, bohr^2
VOLUME = 7.4**3 / 4  # per atom
PLANE = np.sqrt(2 * A2 / 3)
TABLE = {"fcc": -0.895873615195, "hcp": -0.895838120459}  # Ha, Z^2/r_s: physics/0109018, table 1
EWALD = {"fcc": -2.4783038238, "hcp": -2.4782056328}  # Ry per atom, our Ewald sums


def f(x):
    s = np.clip((x - 0.25) / 0.75, 1e-9, 1 - 1e-9)
    with np.errstate(over="ignore"):
        inner = 1 / (1 + np.exp(np.clip(1 / (1 - s) - 1 / s, -700, 700)))
    return np.where(x <= 0.25, 1.0, np.where(x >= 1, 0.0, inner))


def shifts(name, n):
    return n % (3 if name == "fcc" else 2)


def direct(name, S):
    a = np.sqrt(A2)
    top = int(S / (a * np.sqrt(3) / 2)) + 3
    i, j = np.meshgrid(np.arange(-2 * top, 2 * top + 1), np.arange(-top, top + 1), indexing="ij")
    total = 0.0
    for n in range(-int(S / PLANE) - 1, int(S / PLANE) + 2):
        t = shifts(name, n)
        x = a * (i + t / 3 - (j + 2 * t / 3) / 2)
        y = a * np.sqrt(3) / 2 * (j + 2 * t / 3)
        r = np.sqrt(x**2 + y**2 + (n * PLANE) ** 2).ravel()
        r = np.sort(r[(r > 1e-9) & (r < S)])[::-1]
        total += float(np.sum(f(r / S) / r))
    nodes, weights = np.polynomial.legendre.leggauss(400)
    x = 0.25 + 0.375 * (nodes + 1)
    integral = 0.25**2 / 2 + 0.375 * float(np.sum(weights * x * f(x)))
    return Z**2 * (total - 4 * np.pi / VOLUME * S**2 * integral)


def planes(terms=14, reach=12):
    """hcp minus fcc, Ry per atom: planes n apart interact through e^{-g n D}/g, and a
    shifted stacking changes only the phase of each in-plane reciprocal vector."""
    a = np.sqrt(A2)
    area = a**2 * np.sqrt(3) / 2
    i, j = np.meshgrid(np.arange(-reach, reach + 1), np.arange(-reach, reach + 1), indexing="ij")
    keep = (i != 0) | (j != 0)
    i, j = i[keep], j[keep]
    # reciprocal vectors of [[1,0],[-1/2,sqrt3/2]] a: |g|^2 = (2 pi/a)^2 (4/3)(i^2 + ij + j^2)
    g = 2 * np.pi / a * np.sqrt(4 / 3 * (i * i + i * j + j * j))

    def energy(name):
        s = 0.0
        for n in range(1, terms):
            phase = np.cos(2 * np.pi * shifts(name, n) * (i + 2 * j) / 3)
            s += 2 * float(np.sum(2 * np.pi / area * np.exp(-g * n * PLANE) / g * phase))
        return Z**2 * s

    return energy("hcp") - energy("fcc")


def main():
    start = time.process_time()
    rs = (3 * VOLUME / (4 * np.pi)) ** (1 / 3)
    out = {"table_Ry": {k: 2 * Z**2 / rs * v for k, v in TABLE.items()}, "ewald_Ry": EWALD, "direct_Ry": {}}
    for S in (60, 90, 120, 160, 200, 240, 300):
        row = {k: direct(k, float(S)) for k in ("fcc", "hcp")}
        row["difference_uRy"] = (row["hcp"] - row["fcc"]) * 1e6
        out["direct_Ry"][S] = row
        print(S, *(f"{v:.12f}" for v in row.values()), flush=True)
    out["planes_difference_uRy"] = planes() * 1e6
    out["table_difference_uRy"] = (out["table_Ry"]["hcp"] - out["table_Ry"]["fcc"]) * 1e6
    out["cpu_s"], out["peak_MB"] = round(time.process_time() - start, 1), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "ion.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "direct_Ry"}, indent=1))


if __name__ == "__main__":
    os.nice(10)
    main()
