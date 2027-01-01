"""The float programs of experiments/diamond_float on small cases: the self-consistent field against dense matrices, the residual integral
against the program of the general note, the margin of Lemma 7 against the level it bounds, and the rule of the cost estimate on argon.
Reduced Hartree-Fock, no exchange, no correlation; no enclosure anywhere."""
import json
from pathlib import Path

import numpy as np
import pytest
from plain_imports import PlainImports

HERE = Path(__file__).parents[1] / "experiments" / "diamond_float"
PROGRAMS = PlainImports(HERE)
with PROGRAMS:
    import degrees
    import diamond
    import estimate
    import mesh
scf, frame, lemma7 = diamond.scf, diamond.frame, diamond.lemma7
K, Q = 4.6, 9.0


@pytest.fixture(autouse=True)
def programs():
    with PROGRAMS:                                                                  # for imports inside functions
        yield


@pytest.fixture(scope="module")
def label(tmp_path_factory):
    """Diamond at 21 Ry on the grid 2^3: far from converged, and enough to compare programs."""
    scf.SCRATCH = tmp_path_factory.mktemp("diamond")
    scf.RESULTS = scf.SCRATCH / "results.json"                                      # the committed file is not touched
    return scf.run("c", K, Q, "2", tol=1e-12, log=lambda *a, **b: None)


def dense(c, n, k):
    """T + v + V_nl on the waves n, written out."""
    v = c.W.ravel()[c.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
    far = (((n[:, None] - n[None]) @ c.B)**2).sum(-1) > c.Q**2
    P, h = c.beta(n, k @ c.A.T / (2 * np.pi))
    return np.where(far, 0, v) + np.diag(((n @ c.B + k)**2).sum(1)) + P @ h @ P.T


def test_the_levels_and_the_energy_are_those_of_dense_matrices(label):
    c = scf.load(label, False)
    assert c.N == 4 and c.beta(c.ball(4.0)[0], np.zeros(3))[0].shape[1] == 2        # one s projector on each of two atoms
    n, energy = c.ball(K * K)[0], 0.0
    for k, w, levels in zip(c.ks, c.weights, c.levels):
        e = np.linalg.eigvalsh(dense(c, n, k))
        assert np.abs(e[:c.N + 1] - levels).max() < 1e-6
        energy += 2 * w * e[:c.N].sum()
    assert abs(energy - 0.5 * c.dual2(c.rho) - c.energy) < 1e-9


def test_residual_is_that_of_the_general_note(label):
    f = frame.Columns(label, K, 24, 2)
    g = scf.fl.Columns(f.c, K, Q, 24, 2)
    for degrees in (None, (3, 3, 2)):
        mine, note = f.residual(20, degrees, 2), g.rehearse(20, degrees, 2)
        assert all(abs(mine[x] / note[x] - 1) < 1e-6 for x in ("R", "R inside", "top", "bottom"))
        assert abs(mine["B0"] - note["B0"]) < 1e-9 and mine["R inside"] < 0.99 * mine["R"]
    assert mine["q"] > 1e-9 and abs(mine["q"] / note["q"] - 1) < 1e-6


def test_the_scan_of_the_degrees_adds_up_to_the_residual(label):
    """R of the degrees and R of the exact frames of the same columns add up to R of the whole frame, up to the cross terms."""
    f = frame.Columns(label, K, 24, 2)
    row, = degrees.scan(f, 20, [(3, 3, 2)], 3)
    whole, exact = f.residual(20, (3, 3, 2), 3), f.residual(20, None, 3)
    assert abs(row["q"] / whole["q"] - 1) < 1e-6
    rise = whole["R inside"] - exact["R inside"]                                    # this small cutoff has nearly all of R beyond K
    assert rise > 0 and abs(row["R of the degrees"] / rise - 1) < 0.1


class Soft:
    """Diamond with a weak local potential, so that a small block has c > 0."""

    def __init__(self, c, factor):
        self.c, self.W, self.Q = c, factor * c.W, 5.0                                # v cut at Q = 5

    def __getattr__(self, name):
        return getattr(self.c, name)


def test_a_margin_above_zero_bounds_the_fifth_level_in_the_cell(label):
    """beta' is raised until no eta and no T holds. Level 5 at points inside the cell stays above the last value that held."""
    c = Soft(scf.load(label, False), 0.1)
    P, J = 30.0, 6.0
    b = lemma7.Block(c, c.Q, P**0.5 + 2.5)
    cell = scf.mesh_points(c, 2)[0][0]
    loss = (1 + lemma7.C2 / 2) * mesh.LOSS["ball"](cell)
    assert mesh.LOSS["ball"](cell) < mesh.LOSS["note"](cell)
    held = None
    for beta in np.arange(-3.0, 3.0, 0.25):
        x = mesh.one_cell(c, b, cell, beta, loss, P, J, [0.35])
        if x["margin"] is None or x["margin"] <= 0:
            break
        held = beta
    assert held is not None and beta < 2.9
    n, rng = c.ball(36.0)[0], np.random.default_rng(2)
    levels = [np.linalg.eigvalsh(dense(c, n, t @ cell))[c.N] for t in np.r_[rng.dirichlet(np.ones(4), 3), np.eye(4)]]
    assert min(levels) - 2 < held <= min(levels)


def test_the_rule_of_the_estimate_on_argon():
    """The same rule gives the numbers ../argon_float has, and its error against the measured runs is the one in the README."""
    for name, row in estimate.argon().items():
        assert abs(row["CPU h"] / row["CPU h in ../argon_float"] - 1) < 0.02
        assert 1.2 < row["rule / measured"] < 1.7


def test_the_committed_numbers_are_those_of_the_readme():
    data = json.loads((HERE / "results.json").read_text())
    text = (HERE / "README.md").read_text()
    assert f"{data['scf']['c-24-24-g5']['energy']:.9f}" in text
    assert f"{data['edges']['c-24-24-g5']['indirect gap']:.4f}" in text
    for row in data["estimate"]["diamond"].values():
        assert f"{row['width, uRy per cell']:.3g}" in text and f"{row['CPU h']:.1f}" in text
