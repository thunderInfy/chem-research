"""Fast tests of the formulas that experiments/rhfscreen/estimate.py adds to the older estimators."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("rhfscreen_estimate", ROOT / "experiments" / "rhfscreen" / "estimate.py")
s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)


@pytest.mark.parametrize("name, count", [("he-fcc", 48), ("lih", 48), ("he-hcp", 24), ("h2-pa3", 24), ("h2-pa3-half", 24), ("h2-hcp", 24)])
def test_symmetry(name, count):
    A, atoms, _ = s.CRYSTALS[name]()
    assert len(s.operations(A, atoms)) == count


def test_wrong_origin_is_refused():
    A, atoms, N = s.CRYSTALS["he-hcp"]()
    with pytest.raises(ValueError, match="inversion"):
        s.Crystal(A, [(p, x - atoms[0][1]) for p, x in atoms], N, 5)


def test_orbits():
    A, atoms, _ = s.CRYSTALS["he-fcc"]()
    ops = s.operations(A, atoms)
    assert [s.orbits(ops, (m,) * 3) for m in (4, 13, 40)] == [s.lih.orbits(m) for m in (4, 13, 40)]
    A, atoms, _ = s.CRYSTALS["he-hcp"]()
    ops = s.operations(A, atoms)
    ks, sizes = s.grid(ops, (6, 6, 4))
    assert len(ks) == s.orbits(ops, (6, 6, 4)) and sizes.sum() == 144


def test_covering_radius():
    A = s.fcc(7.4)
    assert s.covering_radius(2 * np.pi * np.linalg.inv(A).T / 5) == pytest.approx(5**0.5 / 2 * 2 * np.pi / 7.4 / 5)
    A = s.CRYSTALS["he-hcp"]()[0]
    B = 2 * np.pi * np.linalg.inv(A).T / np.array([[7], [7], [4]])
    a, c = np.linalg.norm(B[0]), np.linalg.norm(B[2])
    assert s.covering_radius(B) == pytest.approx(np.hypot(a / 3**0.5, c / 2))


def test_density_symmetrisation():
    """The average over the group is a projection, leaves the density of the atoms alone and commutes with the levels."""
    A, atoms, N = s.CRYSTALS["h2-hcp-half"]()
    c = s.Crystal(A, atoms, N, 10)
    assert np.abs(c.symmetrise(c.rho) - c.rho).max() < 1e-12
    x = np.random.default_rng(0).normal(size=c.shape)
    x = c.symmetrise(x)
    assert np.abs(c.symmetrise(x) - x).max() < 1e-12
    W_r = c.real_space(c.W + 0.001 * x)
    k = np.array([0.3, 0.1, 0.2])
    levels = [c.solve(R @ k, W_r, N)[2][:2] for R, _ in c.ops[1::7]]
    assert np.abs(np.diff(levels, axis=0)).max() < 1e-6


def test_c_w_against_dense_matrix():
    """|| T^-1/2 w T^-1/2 || <= c_w |w| for three real perturbations, at a k on the zone face."""
    A, atoms, N = s.CRYSTALS["he-hcp"]()
    c = s.Crystal(A, atoms, N, 8)
    k, t = (0.5, 0.0, 0.0), 1.0
    bound = s.c_w(c, t, [k])
    n, T = c.ball(8, k)
    rng = np.random.default_rng(1)
    for G in (np.array([-1, 0, 0]), np.array([0, 0, 1]), rng.integers(-2, 3, 3)):
        w = (np.abs(n[:, None] - n[None] - G).max(2) == 0).astype(float)
        w = w + w.T
        g2 = ((G @ c.B)**2).sum()
        size = (2 * g2 / c.kappa)**0.5                                         # D(w, w)^(1/2) of the potential
        assert np.linalg.norm(w / (T + t)[:, None]**0.5 / (T + t)**0.5, 2) <= bound * size


def test_count_in_pieces():
    """The float count does not depend on the size of the pieces, and is below the level N + 1 it bounds."""
    A, atoms, N = s.CRYSTALS["he-hcp"]()
    d = s.moved(s.Crystal(A, atoms, N, 30), 30)
    k = (0.1, 0.0, 0.25)
    G, _, e, U = d.solve(k, d.real_space(d.W), N, None, 1e-6)
    X = np.linalg.qr(U[:, :N])[0]
    nu, ab = e[N] - 0.1, [(0.5, 3.0)]
    one, two = (s.count_float(d, k, G, X, nu, ab, [15.0], far=60.0, chunk=z)[15.0] for z in (10000, 97))
    assert one[0] == pytest.approx(two[0], abs=1e-9) and one[2] == two[2]
    assert one[0] <= e[N] - nu + 1e-6
