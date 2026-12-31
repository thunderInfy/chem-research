"""The float programs of experiments/argon_float on small cases: the self-consistent field against dense matrices, the residual integral
against the program of the general note, and the matrix W of Lemma 7 against exact Schur complements, with wrong versions of it. Reduced
Hartree-Fock, no exchange, no correlation; no enclosure anywhere."""
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parents[1] / "experiments" / "argon_float"
before = set(sys.modules)
sys.path.insert(0, str(HERE))
scf, frame, lemma7 = (importlib.import_module(x) for x in ("scf", "frame", "lemma7"))
sys.path.remove(str(HERE))
for name in set(sys.modules) - before:                                              # our own programs only; libraries stay
    if "experiments" in str(getattr(sys.modules[name], "__file__", "")):
        del sys.modules[name]
K, Q = 4.6, 9.0


@pytest.fixture(scope="module")
def label(tmp_path_factory):
    """Argon at 21 Ry on the grid 2^3: far from converged, and enough to compare programs."""
    scf.SCRATCH = tmp_path_factory.mktemp("argon")
    return scf.run("ar", K, Q, "2", tol=1e-12, log=lambda *a, **b: None)


def dense(c, n, k):
    """T + v, P and h on the waves n, written out."""
    v = c.W.ravel()[c.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
    far = (((n[:, None] - n[None]) @ c.B)**2).sum(-1) > c.Q**2
    P, h = c.beta(n, k @ c.A.T / (2 * np.pi))
    return np.where(far, 0, v) + np.diag(((n @ c.B + k)**2).sum(1)), P, h


def test_the_density_is_that_of_the_dense_eigenvectors(label):
    """At the converged density the dense matrices give the same levels, energy and density."""
    c = scf.load(label, False)
    n, total, energy = c.ball(K * K)[0], np.zeros(c.shape), 0.0
    x = np.stack(np.meshgrid(*[np.arange(m) for m in c.shape], indexing="ij"), -1).reshape(-1, 3)[:1]      # one point of space: r = 0
    for k, w, levels in zip(c.ks, c.weights, c.levels):
        H, P, h = dense(c, n, k)
        e, U = np.linalg.eigh(H + P @ h @ P.T)
        assert np.abs(e[:c.N + 1] - levels).max() < 1e-6
        energy += 2 * w * e[:c.N].sum()
        total[tuple(x[0])] += 2 * w * (U[:, :c.N].sum(0)**2).sum()
    assert abs(energy - 0.5 * c.dual2(c.rho) - c.energy) < 1e-9
    everywhere = c.ball((2 * K)**2)[0]
    inside = ((everywhere @ c.B)**2).sum(1) <= Q * Q
    assert inside.sum() < len(everywhere)
    assert abs(c.rho.ravel()[c.index(everywhere[inside])].sum() / total.flat[0] - 1) < 2e-3                  # the rest lies beyond Q


def test_residual_is_that_of_the_general_note(label):
    f = frame.Columns(label, K, 24, 2)
    g = scf.fl.Columns(f.c, K, Q, 24, 2)
    for degrees in (None, (3, 3, 2)):
        mine, note = f.residual(20, degrees, 2), g.rehearse(20, degrees, 2)
        assert all(abs(mine[x] / note[x] - 1) < 1e-6 for x in ("R", "R inside", "top", "bottom"))
        assert abs(mine["B0"] - note["B0"]) < 1e-9 and mine["R inside"] < 0.99 * mine["R"]
    assert mine["q"] > 1e-9 and abs(mine["q"] / note["q"] - 1) < 1e-6


class Soft:
    """Argon with a weak local potential, so that a small block has c > 0."""

    def __init__(self, c, factor):
        self.c, self.W, self.Q = c, factor * c.W, 5.0                                        # v cut at Q = 5

    def __getattr__(self, name):
        return getattr(self.c, name)


def schur(H, J):
    return H[:J, :J] - H[:J, J:] @ np.linalg.solve(H[J:, J:], H[J:, :J])


def test_w_of_lemma7_is_below_the_exact_form(label):
    """Eliminate every wave but those of J from the dense H(k) - alpha: the result is >= W. Without r and with all of V_nl kept (eta = 0
    in Z), or without the coupling E, the same comparison fails."""
    c = Soft(scf.load(label, False), 0.12)
    P, J, eta, alpha = 30.0, 6.0, 0.35, 0.7
    b = lemma7.Block(c, c.Q, P**0.5 + 1.5)
    cell = scf.mesh_points(c, 2)[0][0]
    n, x, j, X_Q = lemma7.cell_waves(c, cell, P, J)
    everything = c.ball(9.5**2)[0]
    all_n = np.concatenate([n, everything[~np.isin(lemma7.key(everything), lemma7.key(n))]])
    assert len(all_n) > 3 * len(n)
    k = cell[1]
    H, beta, h = dense(c, all_n, k)
    v, E = b.pair(n)
    kinetic = ((n @ c.B + k)**2).sum(1)
    assert np.abs(v + np.diag(kinetic) - H[:len(n), :len(n)]).max() < 1e-12                                   # v on the block
    row = H[:len(n), len(n):]
    near = np.linalg.norm(n @ c.B, axis=1) + c.Q < 9.5                                  # all partners are in `everything`
    assert near.sum() > 5 and np.abs((E - row @ row.T)[np.ix_(near, near)]).max() < 1e-12                    # v_PQ v_QP
    exact = schur(H + beta @ h @ beta.T - alpha * np.eye(len(H)), j)

    def excess(W):
        return np.linalg.eigvalsh(exact - W)[0]
    W, level, a, r = lemma7.form(c, b, n, j, x, k, X_Q, alpha, eta)
    assert level > 0 and a > 0 and r > 0
    assert excess(W) > -1e-10
    assert np.linalg.eigvalsh(exact - W)[-1] < 5                                                             # and not absurdly low

    def wrong(E, eta):
        Z = v + (1 - eta) * beta[:len(n)] @ h @ beta[:len(n)].T - E + np.diag(np.r_[kinetic[:j], kinetic[j:]] - alpha)
        return excess(schur(Z, j))
    assert wrong(E / level, 0.0) < -1e-4                                                                     # r forgotten
    assert wrong(0 * E, 0.0) < -1e-4                                                                         # no coupling at all


def test_margin_bounds_the_level_inside_the_cell(label):
    """beta' is raised until the margin is 0: the fifth level at points inside the cell stays above it."""
    c = Soft(scf.load(label, False), 0.12)
    b = lemma7.Block(c, c.Q, 30.0**0.5 + 1.5)
    s = scf.Sphere(c, 6.0, c.Q)
    cell = scf.mesh_points(c, 2)[0][0]
    loss = (1 + lemma7.C2 / 2) * 3 / 8 * lemma7.longest(cell)

    def margin(beta):
        x = lemma7.one_cell(c, b, cell, beta, loss, 30.0, 6.0, 0.35, 1.0)["margin"]
        return -1 if x is None else x
    low, high = -3.0, 3.0
    assert margin(low) > 0 > margin(high)
    for _ in range(5):
        middle = (low + high) / 2
        low, high = (middle, high) if margin(middle) >= 0 else (low, middle)
    rng, levels = np.random.default_rng(2), []
    for t in np.r_[rng.dirichlet(np.ones(4), 3), np.eye(4)]:
        levels.append(s.solve(t @ cell, c.N + 1)[0][c.N])
    assert min(levels) - 2 < low <= min(levels)


def test_the_committed_numbers_are_those_of_the_readme():
    data = json.loads((HERE / "results.json").read_text())
    text = (HERE / "README.md").read_text()
    for x in ("ar-21-21-8", "ar-21-21-g5"):
        assert f"{data['scf'][x]['energy']:.9f}".replace("-", "−") in text
    for x, width in (("fine", "0.0129"), ("coarse", "1.315"), ("fine, d = 9", "0.0100"), ("coarse, d = 9", "1.312")):
        row = data["estimate"][x]
        assert f"{row['width, uRy']:.{len(width) - 2}f}" == width and f"{width} µRy" in text
        assert all(f"{row[y]:,}".replace(",", " ") in text for y in ("Gauss points", "Chebyshev points"))
