"""The float programs behind notes/gap-route-general.md: the helium energy of T10, the projectors, the mesh. No enclosure anywhere."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("gaproute_general_floats", ROOT / "experiments" / "gaproute_general" / "floats.py")
f = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = f
spec.loader.exec_module(f)

T10 = (-1.40582179996821, -1.40582178656702)                                       # notes/theorems.md, fcc helium, Ry per cell


def helium(ecut, m=2):
    A, atoms, N = f.base.CRYSTALS["he-fcc"]()
    return f.Crystal(A, atoms, N, ecut).scf((m,) * 3, 1e-8, lambda *a, **b: None)


def diamond(ecut=20.0):
    A, atoms, N = f.DIAMOND
    return f.Crystal(A, atoms, N, ecut, table={f.C: f.C_NL})


def test_helium_energy_of_t10_within_the_shown_error():
    """Two cutoffs on the 3^3 grid. What is left after the second is less than what the second gained; the grid may add its own error,
    shown by the 4^3 grid at a low cutoff."""
    coarse, fine = helium(110.0, 3).energy, helium(170.0, 3).energy
    grid = abs(helium(40.0, 3).energy - helium(40.0, 4).energy)
    assert grid < 2e-3
    assert coarse > fine > T10[0] - grid
    assert fine - T10[1] < coarse - fine


def test_polynomial_frame_reproduces_the_exact_frame():
    c = helium(40.0)
    columns = f.Columns(c, 7.0, 9.0, 30, steps=2)
    exact, coarse, fine = columns.rehearse(30, None, 3), columns.rehearse(30, (2, 2, 2), 3), columns.rehearse(30, (6, 6, 4), 3)
    assert abs(fine["B0"] - exact["B0"]) < 1e-5 < abs(coarse["B0"] - exact["B0"])
    assert fine["R inside"] < coarse["R inside"] / 10 and exact["q"] < 1e-20 and fine["R inside"] < fine["R"]


def test_pair_of_atoms_gives_the_same_operator_as_two_complex_projectors():
    c, k = diamond(), (0.1, 0.23, -0.31)
    n = c.ball(20.0, k)[0]
    P, h = c.beta(n, k)
    one, h1 = f.nl.projectors(c.channels, (n + np.array(k)) @ c.B, c.omega)
    direct = sum((np.exp(-2j * np.pi * (n @ x))[:, None] * one) @ h1 @ (np.exp(-2j * np.pi * (n @ x))[:, None] * one).conj().T
                 for _, x in c.atoms)
    assert np.abs(direct - P @ h @ P.T).max() < 1e-13


def test_taylor_polynomials_of_the_projectors():
    A, atoms, N = f.nl.CRYSTALS["ar"][0]()
    c = f.Crystal(A, atoms, N, 14.0, table={f.nl.AR: f.nl.AR_NL})                    # s and p channels, two projectors for s
    centre, d = np.array([0.1, -0.2, 0.05]), np.array([0.21, 0.13, -0.17])
    errors = []
    for degree in (3, 5, 7):
        n, powers, X = f.taylor(c, centre, degree, 8.0)
        exact = c.beta(n, (centre + d) @ c.A.T / (2 * np.pi))[0]
        errors.append(np.abs(X @ np.array([np.prod(d**np.array(p)) for p in powers]) - exact).max())
    assert errors[0] < 1e-3 and errors[1] < errors[0] / 50 and errors[2] < errors[1] / 50


def test_cells_fill_the_wedges_and_the_loss_is_that_of_the_note():
    c = diamond()
    for w in f.wedges(c):
        t, = f.tetrahedra(w)
        cells = list(f.cells(t, 3))
        volume = [abs(np.linalg.det(np.diff(x, axis=0))) for x in cells]
        assert len(cells) == 27 and np.isclose(sum(volume), abs(np.linalg.det(np.diff(t, axis=0))))
        E = np.diff(t, axis=0)
        longest = max(((np.array(s) @ E)**2).sum() for s in np.ndindex(2, 2, 2))
        assert max(map(f.chord, cells)) <= 3 / 8 * longest / 9 + 1e-12
    assert np.isclose(sum(w[2] for w in f.wedges(c)), 1)


def test_curvature_bounds_the_chord_of_the_nonlocal_term():
    c = diamond()
    t = f.tetrahedra(f.wedges(c)[0])[0] * 0.5
    C2 = max(f.second(c, k @ c.A.T / (2 * np.pi)) for k in list(t) + [t.mean(0)])
    n = c.ball(40.0)[0]
    V = lambda k: (lambda P, h: P @ h @ P.T)(*c.beta(n, k @ c.A.T / (2 * np.pi)))
    gap = sum(V(k) for k in t) / 4 - V(t.mean(0))
    assert np.linalg.eigvalsh(gap)[-1] <= C2 / 2 * ((t - t.mean(0))**2).sum(1).mean() * 1.1
