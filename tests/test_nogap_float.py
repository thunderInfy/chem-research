"""The inequalities of notes/no-gap-route.md on random matrices, with no gap at nu, and the float program on small cases.
Each inequality is also run with its constant or sign wrong, and must then fail. Floats only, no enclosure."""
import json
from pathlib import Path

import numpy as np
import pytest
from plain_imports import PlainImports

HERE = Path(__file__).parents[1] / "experiments" / "nogap_float"
PROGRAMS = PlainImports(HERE)
with PROGRAMS:
    import nogap


@pytest.fixture(autouse=True)
def programs():
    with PROGRAMS:
        yield


SIMPLEX = np.array([[0.0, 0, 0], [0.9, 0.1, 0], [0.2, 0.8, 0.1], [0.1, 0.3, 0.7]])


def symmetric(rng, n):
    x = rng.normal(size=(n, n))
    return (x + x.T) / 2


def family(rng, n=9):
    """H(k) = |k + g|^2 + V on waves g: affine in k plus |k|^2."""
    g, V = rng.normal(size=(n, 3)) * 2, symmetric(rng, n)
    return lambda k: np.diag(((g + k)**2).sum(1)) + V


def violations(sign, trials=300):
    """How often Tr(H(k) - nu)_- exceeds its bound from the corners with the loss sign * S, nu in the middle of the levels."""
    rng, bad = np.random.default_rng(7), 0
    for _ in range(trials):
        H, t = family(rng), rng.dirichlet(np.ones(4))
        nu = np.linalg.eigvalsh(H(t @ SIMPLEX))[rng.integers(1, 6)] + rng.normal() * 1e-3        # a level within 1e-3 of nu
        levels = [np.linalg.eigvalsh(H(x)) for x in SIMPLEX]
        bad += nogap.negative(H(t @ SIMPLEX), nu) > nogap.simplex_bound(levels, t, sign * nogap.excess(SIMPLEX, t), nu) + 1e-10
    return bad


def test_bound_from_the_corners_and_the_sign_of_the_excess():
    assert violations(1.0) == 0
    assert violations(0.0) > 30 and violations(-1.0) > 30                            # no loss, or e(k) with the wrong sign


def test_the_excess_is_exact_for_affine_families():
    rng = np.random.default_rng(1)
    H, t = family(rng), rng.dirichlet(np.ones(4))
    s = nogap.excess(SIMPLEX, t)
    assert s > 0 and np.abs(sum(x * H(k) for x, k in zip(t, SIMPLEX)) - H(t @ SIMPLEX) - s * np.eye(9)).max() < 1e-12


def ring(waves=7, seed=3):
    """A crystal on a line: H(k) = (G + k)^2 + V(G - G') for G = -waves..waves, reciprocal lattice Z."""
    rng, G = np.random.default_rng(seed), np.arange(-waves, waves + 1)
    v = np.r_[0.0, rng.normal(size=3) * 0.1, np.zeros(2 * waves)]
    V = v[abs(G[:, None] - G[None])]
    return lambda k: np.diag((G + k)**2.0) + V


def energies_on_a_line(L, N, fine=60):
    """The energy of the zone (fixed potential) and of the grid, both per spin, from levels; `fine` points per step."""
    H = ring()
    x = (np.arange(L * fine) + 0.5) / (L * fine) - 0.5
    sums = []
    for ks in (x, np.arange(L) / L - 0.5):
        e = np.sort(np.concatenate([np.linalg.eigvalsh(H(k)) for k in ks])) / len(ks)
        whole = int(N * len(ks))
        sums.append(e[:whole].sum() + (N * len(ks) - whole) * e[whole])
    return sums


@pytest.mark.parametrize("N", [0.5, 1.3, 2.6])
def test_bracket_around_the_grid_energy_of_a_metal_on_a_line(N):
    """Theorem 1 for a linear functional: S_max = h^2 / 4 and <|delta|^2> = h^2 / 12 on a line. Free waves come near the upper constant."""
    for L in (3, 5, 8):
        zone, grid = energies_on_a_line(L, N)
        assert grid - N / (4 * L * L) - 1e-3 / L**2 <= zone <= grid + N / (12 * L * L) + 1e-3 / L**2


def test_averaging_keeps_trace_and_density_and_costs_at_most_the_excess():
    """The states gamma~_i = mean of phi_i gamma_k on a line, with a random measurable gamma_k between 0 and 1."""
    L, fine, waves, rng = 4, 20, 3, np.random.default_rng(5)
    n = 2 * waves + 1 + 2                                                                       # room for the shift by one G
    G = np.arange(n) - waves - 1
    V = symmetric(np.random.default_rng(2), 2 * n)[0]
    V = V[abs(G[:, None] - G[None])]
    H = lambda k: np.diag((G + k)**2.0) + V
    x = (np.arange(L * fine) + 0.5) / (L * fine)                                                 # zone [0, 1)
    states = []
    for _ in x:
        Q = np.linalg.qr(rng.normal(size=(n - 2, n - 2)))[0]
        g = np.zeros((n, n))
        g[1:-1, 1:-1] = Q @ np.diag(rng.uniform(size=n - 2)) @ Q.T
        states.append(g)
    grid, loss = [np.zeros((n, n)) for _ in range(L)], 0.0
    for k, g in zip(x, states):
        i = int(k * L)
        t = k * L - i
        loss += t * (1 - t) / L**2 * np.trace(g) / len(x)
        grid[i] += (1 - t) * g / fine
        if i + 1 < L:
            grid[i + 1] += t * g / fine
        else:                                                                                   # vertex 1 = vertex 0 + G: gamma_0 is the shift
            s = np.zeros((n, n))
            s[1:, 1:] = g[:-1, :-1]
            grid[0] += t * s / fine
    density = lambda family: np.array([np.mean([np.trace(g, j) for g in family]) for j in range(n)])
    assert np.abs(density(grid) - density(states)).max() < 1e-12                                 # j = 0 is the trace
    assert all(-1e-12 < np.linalg.eigvalsh(g)[0] and np.linalg.eigvalsh(g)[-1] < 1 + 1e-12 for g in grid)
    rise = np.mean([np.trace(H(i / L) @ g) for i, g in enumerate(grid)]) - np.mean([np.trace(H(k) @ g) for k, g in zip(x, states)])
    assert abs(rise - loss) < 1e-10 and loss > 1e-3                                              # equal: V does not depend on k


def near_degenerate(rng, close):
    """A 14 x 14 matrix with levels at nu = 0 +- close, and a frame of 5 columns turned away from its 5 lowest vectors."""
    e = np.r_[-2.0, -1.0, -close, close, 0.4, 1.5 + rng.uniform(0, 5, 9)]
    Q = np.linalg.qr(rng.normal(size=(14, 14)))[0]
    return Q @ np.diag(e) @ Q.T, np.linalg.qr(Q[:, :5] + 0.05 * rng.normal(size=(14, 5)))[0]


def window_losses(close):
    """The checks of the window lemma for one distance of the levels to nu; returns the largest loss and how often a wrong c fails."""
    rng, worst, tight = np.random.default_rng(11), 0.0, 0
    for _ in range(60):
        H, Y = near_degenerate(rng, close)
        exact = nogap.negative(H, 0.0)
        low, high, c, bound = nogap.window(H, Y, 0.0)
        _, high_beta, c_beta, bound_beta = nogap.window(H, Y, 0.0, np.linalg.eigvalsh(H)[5])
        assert bound is None and bound_beta == c_beta
        R = H @ Y - Y @ (Y.T @ H @ Y)
        assert low <= exact + 1e-12 <= high + 2e-12 and exact <= high_beta + 1e-12
        assert 0 < c_beta <= c + 1e-10                                                          # the bound of Lemma 4 against the true one
        assert high <= low + (R**2).sum() / c + 1e-12
        worst = max(worst, high - low)
        M = Y.T @ H @ Y
        tight += exact > nogap.negative(M - R.T @ R / (8 * c), 0.0) + 1e-12                       # c eight times too large must fail sometimes
    return worst, tight


def test_window_lemma_with_a_level_at_nu():
    """The loss does not grow when a level comes to nu from both sides; a division by its distance would multiply it by 1e8."""
    far, tight = window_losses(1e-1)
    assert far > 0 and tight > 0
    for close in (1e-4, 1e-9, 0.0):
        near, tight = window_losses(close)
        assert near < 1.2 * far and tight > 0


def test_second_derivative_bounds_the_projectors_from_above():
    """V_nl(k) >= sum t_i V_nl(k_i) - (C2 / 2) S for silicon, and it fails without the C2 term."""
    c, rng = nogap.crystal("si", 6.0), np.random.default_rng(4)
    C2 = json.loads((HERE / "results" / "constants-si.json").read_text())["C2"]
    n, corners = c.ball(30.0)[0], nogap.simplices(c.B)[0] / 2.0
    V = lambda k: (lambda P, h: P @ h @ P.T)(*c.beta(n, k))
    fails = 0
    for _ in range(4):
        t = rng.dirichlet(np.ones(4))
        S = nogap.excess(corners @ c.B, t)
        lowest = np.linalg.eigvalsh(V(t @ corners) - sum(x * V(k) for x, k in zip(t, corners)))[0]
        assert lowest >= -C2 / 2 * S - 1e-9
        fails += lowest < -0.02 * S
    assert fails


@pytest.mark.parametrize("name, mean, top, cell", [("si", 1 / 4, 5 / 16, 19 / 128), ("na", 1 / 6, 1 / 4, 3 / 32)])
def test_mesh_constants(name, mean, top, cell):
    """In units of the squared cube edge of the reciprocal lattice (bcc for si, fcc for na)."""
    c = nogap.crystal(name, 6.0)
    edge = (c.B**2).sum(1)[0] * (4 / 3 if name == "si" else 2)
    found = np.array(nogap.moments(c.B)) / edge
    assert np.abs(found - [mean, top, cell]).max() < 1e-9
    sampled = (nogap.cell_points(c.B, 40)[1]**2).sum(1).mean() / edge                             # the value in the saved constants
    assert abs(sampled - {"si": 7599 / 51200, "na": 2401 / 25600}[name]) < 1e-9
    assert abs(sum(abs(np.linalg.det(s[1:] - s[0])) for s in nogap.simplices(c.B)) / 6 - 1) < 1e-12


def test_exact_number_of_electrons():
    levels, weight = np.array([[0.0, 1.0, 2.0], [0.5, 1.0, 1.0]]), np.array([0.25, 0.75])
    nu, f = nogap.fill(levels, weight, 1.5)
    assert nu == 1.0 and abs((weight @ f).sum() - 1.5) < 1e-14 and f.min() >= 0 and f.max() <= 1 and 0 < f[0, 1] < 1


def test_energy_is_that_of_the_older_program_for_argon(monkeypatch, tmp_path):
    nl = nogap.general.nl
    (A, atoms, N), table = nl.CRYSTALS["ar"][0](), nl.CRYSTALS["ar"][1]
    monkeypatch.setitem(nogap.CRYSTALS, "ar", (A, atoms, N, table))
    monkeypatch.setattr(nogap, "HERE", tmp_path / "a" / "b")
    (tmp_path / "a" / "b").mkdir(parents=True)
    old = nl.Crystal(A, atoms, N, 8.0, table=table)
    old.scf((2, 2, 2), 1e-10, lambda *a, **b: None)
    c = nogap.ground("ar", 8.0, 2, log=lambda *a, **b: None)
    row, = nogap.cells(c, [2], {"C2": 0.0, "S max * L^2": 0.0, "S mean * L^2": 0.0, "cell * L^2": 0.0})
    assert abs(row["grid"] - old.energy) < 1e-7 and row["density term"] < 1e-9
