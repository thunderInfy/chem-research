"""The new formulas of experiments/rhflih/estimate.py: the potentials of H and Li, the phase of Li, the number of orbits."""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("rhflih_estimate", ROOT / "experiments" / "rhflih" / "estimate.py")
lih = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lih)


@pytest.mark.parametrize("atom", [lih.H, lih.LI])
@pytest.mark.parametrize("K", [0.3, 1.4, 4.0, 9.0])
def test_fourier_form_against_integration(atom, K):
    Z = atom[0]
    # v + Z/r has short range; the transform of -Z/r is -4 pi Z/K^2. Hartree to Rydberg: factor 2.
    short = quad(lambda r: (lih.v_real(r, atom) + Z / r) * r * math.sin(K * r), 1e-12, 6, epsabs=1e-12, epsrel=1e-12, limit=400)[0]
    want = 2 * (4 * math.pi / K * short - 4 * math.pi * Z / K**2)
    assert abs(lih.v_loc(K, 1.0, atom) - want) < 1e-8


def test_potential_of_the_crystal():
    c = lih.LiH(40)
    for G, sign in (((1, 1, 1), -1), ((2, 0, 0), 1), ((-1, 1, 3), -1), ((2, 2, 0), 1)):
        K = 2 * math.pi / lih.A_LIH * math.dist(G, (0, 0, 0))
        want = lih.v_loc(K, c.omega, lih.H) + sign * lih.v_loc(K, c.omega, lih.LI)
        assert abs(c.V.ravel()[c.index(np.array([G]))[0]] - want) < 1e-12
    assert c.V[0, 0, 0] == 0 and c.rho[0, 0, 0] == 4


@pytest.mark.parametrize("m", [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12])
def test_orbits_against_the_grid(m):
    assert lih.orbits(m) == len(lih.base.grid(m)[0])


def test_residual_bound_close_to_nu():
    """rho 0.045 Ry below nu, as at X: only sigma < 0.02 leaves positive denominators, and (6) must still give a number."""
    T, ab = np.linspace(0.66, 600, 50), [(0.05, 1.87), (0.45, 5.59)]
    got = lih.weighted(np.full(50, 1e-6), T, 0.7585, 0.8038, ab)
    assert 50e-6 / 600 < got < 50e-6 / 0.01


def test_orbits_of_helium():
    assert lih.orbits(40) == 1661
