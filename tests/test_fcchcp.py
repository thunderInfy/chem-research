"""The hexagonal fcc cell of experiments/fcchcp: at one k its three lowest levels are the lowest level of the primitive cell at the three k
it folds together, exactly, at the same cutoff. Float tests; they prove nothing."""

import importlib.util
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("flint")
pytest.importorskip("scipy")

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(f"fcchcp_{name}", ROOT / "experiments" / "fcchcp" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


crystal, ion = load("crystal"), load("ion")
ECUT, K = 30, (0.25, 0.0, 0.5)


def levels(cell, k, count):
    return cell.levels_at(k, cell.real_space(cell.W), tol=1e-7)[1][:count]


@pytest.fixture(scope="module")
def primitive():
    c = crystal.Cell("fcc1", ECUT)
    return sorted(levels(c, k, 1)[0] for k in crystal.folded(K))


def test_geometry():
    A3, atoms, N = crystal.CELLS["fcc3"]()
    A1 = crystal.CELLS["fcc1"]()[0]
    assert N == len(atoms) == 3
    assert np.allclose(crystal.P @ A3 @ (crystal.P @ A3).T, A1 @ A1.T)  # P spans the primitive cell, up to a rotation
    sites = np.array([x for _, x in atoms])
    for p in crystal.P:  # each primitive vector maps the atoms to atoms
        moved = (sites + p)[:, None] - sites[None]
        assert (abs(moved - np.rint(moved)).max(-1).min(1) < 1e-12).all()
    for name, operations in (("fcc1", 48), ("fcc3", 12), ("hcp", 24)):
        c = crystal.Cell(name, 10)
        assert len(c.ops) == operations and c.omega / c.N == pytest.approx(7.4**3 / 4, rel=1e-13)


def test_hexagonal_cell_is_fcc(primitive):
    assert levels(crystal.Cell("fcc3", ECUT), K, 3) == pytest.approx(primitive, abs=1e-9)


def test_wrong_stacking_is_seen(primitive, monkeypatch):
    """One layer of three at a wrong height: the volume and the number of atoms stay, the levels do not."""
    monkeypatch.setitem(crystal.CELLS, "wrong", lambda: crystal.hexagonal(3, [(0, 0, 0), (1 / 3, 2 / 3, 0.30), (2 / 3, 1 / 3, 0.70)]))
    assert max(abs(levels(crystal.Cell("wrong", ECUT), K, 3) - primitive)) > 1e-4


def test_meshes_have_the_same_waves():
    """hcp (m, m, 3j) and fcc3 (m, m, 2j): the points k + G are the same set."""
    sets = []
    for name, shape in (("hcp", (2, 2, 3)), ("fcc3", (2, 2, 2))):
        c = crystal.Cell(name, 12)
        n = [(np.array(k) / shape) for k in np.ndindex(shape)]
        points = np.vstack([(c.ball(12, k)[0] + k) @ c.B for k in n])
        sets.append(np.unique(np.round(points, 6) + 0.0, axis=0))
    assert sets[0].shape == sets[1].shape and np.allclose(*sets)


def test_ion_ion_difference():
    """Two sums without Ewald against the published constants (physics/0109018, table 1), Ry per atom."""
    assert ion.planes() == pytest.approx(98.19101541e-6, abs=2e-11)
    assert ion.direct("fcc", 200.0) == pytest.approx(-2.47830382384, abs=1e-8)
