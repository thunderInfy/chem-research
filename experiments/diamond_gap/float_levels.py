"""Levels of H(k) in plain floats, as a comparison for diamond_gap.py. Nothing here is an enclosure.

    uv run python experiments/diamond_gap/float_levels.py TRIAL.xz [ECUT Ry]      levels 1 to 6 at a few k

The matrix is made from the formulas of the pseudopotential and the places of the two atoms, in complex exponentials: no cosine and sine columns
and no sign rule, except that the density of the file is taken to its stars with the 48 operations themselves (`spread`).
"""
import math
import sys
from itertools import permutations, product
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

A = 3.566810 / 0.529177210903                                                # bohr
U, OMEGA = 2 * math.pi / A, A**3 / 4
ATOMS = np.array([[1, 1, 1], [-1, -1, -1]]) / 8                              # in units of a
Z, RLOC, C1, C2, R0, H0 = 4, 0.34883045, -8.51377110, 1.22843203, 0.30455321, 9.52284179      # Hartree, bohr


def local(q2, c2=C2):
    """One atom, Ry, for q2 > 0."""
    x = q2 * RLOC**2
    return 2 / OMEGA * np.exp(-x / 2) * (-4 * np.pi * Z / q2 + (2 * np.pi)**1.5 * RLOC**3 * (C1 + c2 * (3 - x)))


def projector(q2):
    """The Fourier integral of the normalised Gaussian c exp(-r^2 / (2 R0^2)) over sqrt(Omega); c^2 = (pi R0^2)^(-3/2)."""
    return (np.pi * R0**2)**-0.75 * (2 * np.pi * R0**2)**1.5 * np.exp(-q2 * R0**2 / 2) / math.sqrt(OMEGA)


def spread(stars, values):
    """{m: density} from the values at the representatives. An operation is a signed permutation about the middle of the bond; those that exchange
    the two fcc lattices wrongly need a shift by a (1,1,1)/4 type vector, found here by trying it on the atoms."""
    out = {(0, 0, 0): None}
    for p in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            T = np.zeros((3, 3), int)
            T[range(3), p] = signs
            shift = next(t for t in np.array(list(product(range(4), repeat=3))) / 4 if fits(T, t))
            # rho(x) = rho(T x + t) gives rho_(m T) = rho_m exp(2 pi i m.t)
            for m, y in zip(stars @ T, np.asarray(values) * np.exp(2j * np.pi * (stars @ shift)), strict=True):
                out.setdefault(tuple(m.tolist()), y)
    return out


def fits(T, t):
    """Does x -> T x + t take the crystal to itself? Coordinates in units of a."""
    def same(x, y):
        d = 2 * (x - y)                                                      # fcc: 2 d integer with an even sum
        return np.allclose(d, np.rint(d)) and int(np.rint(d).sum()) % 2 == 0
    return all(any(same(T @ x + t, y) for y in ATOMS) for x in ATOMS)


def matrix(k, ecut, stars, values, atoms=ATOMS, c2=C2):
    """H(k) in the waves with |k+G|^2 < ecut; k in units of 2 pi / a."""
    k = np.array([float(x) for x in k])
    n = int(math.sqrt(ecut) / U) + 3
    m = np.array([x for x in product(range(-n, n + 1), repeat=3) if len({y % 2 for y in x}) == 1])
    kin = U**2 * ((m + k)**2).sum(1)
    m, kin = m[kin < ecut], kin[kin < ecut]
    rho = spread(np.asarray(stars), values)
    names, back = np.unique((m[:, None] - m[None]).reshape(-1, 3), axis=0, return_inverse=True)
    q2 = U**2 * (names * names).sum(1)
    zero = q2 == 0
    q2[zero] = 1
    w = local(q2, c2) * np.exp(-2j * np.pi * names @ atoms.T).sum(1) + 8 * np.pi / (OMEGA * q2) * np.array([rho.get(tuple(x), 0) or 0 for x in names.tolist()])
    w[zero] = 0
    P = projector(kin)[:, None] * np.exp(-2j * np.pi * m @ atoms.T)
    return np.diag(kin) + w[back.ravel()].reshape(len(m), -1) + 2 * H0 * P @ P.conj().T


def levels(k, ecut, stars, values, count=6, **kind):
    return eigh(matrix(k, ecut, stars, values, **kind), eigvals_only=True, subset_by_index=[0, count - 1])


def main(path, ecut=60.0):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import diamond_model as dm
    t = dm.read_trial(path)
    for name, k in {"Gamma": (0, 0, 0), "0.8125 X": (0.8125, 0, 0), "X": (1, 0, 0), "L": (.5, .5, .5), "W": (1, .5, 0), "K": (.75, .75, 0)}.items():
        print(f"{name:9s}", *(f"{x:9.5f}" for x in levels(k, float(ecut), t.stars, np.ldexp(t.s.astype(float), -dm.RHO_BITS))))


if __name__ == "__main__":
    main(*sys.argv[1:])
