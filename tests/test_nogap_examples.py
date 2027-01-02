"""The examples and counterexamples of notes/no-gap-route.md, in numbers. Floats only; the arguments are in the note."""
import itertools

import numpy as np
import pytest
from scipy.optimize import linprog

E1 = np.array([1.0, 0, 0])
WAVES = np.array(list(itertools.product(range(-2, 3), repeat=3)), float)                     # enough for a radius below 1.5


def minus(H, nu=0.0):
    """Tr(H - nu)_-"""
    return np.maximum(nu - np.linalg.eigvalsh(H), 0).sum()


def ball_matrix(k, radius, A, step):
    """|G + k|^2 on the waves |G + k| < radius of Z^3, with the potential 2 A cos(step x)."""
    G = WAVES[((WAVES + k)**2).sum(1) < radius**2]
    d = G[:, None] - G[None]
    return np.diag(((G + k)**2).sum(1)) + A * (np.abs(np.abs(d) - step * E1).max(2) < 1e-9)


# ---- section 2

def test_largest_excess_is_needed_in_theorem_1():
    """One projector column: the least level of the zone lies 2 r^2 = c S_max below that of the grid, more than c <S>."""
    L = 4
    p = np.ones(3) / (2 * L)
    r2 = p @ p
    level = lambda q: (q**2).sum(-1) - np.maximum(5 * r2 - ((q - 2 * p)**2).sum(-1), 0)
    grid = np.array(list(itertools.product(range(-2 * L, 2 * L + 1), repeat=3))) / L
    assert abs(level(grid).min() + r2) < 1e-12 and abs(level(p) + 3 * r2) < 1e-12
    fine = np.random.default_rng(1).uniform(-1, 1, (200000, 3))
    assert level(fine).min() >= -3 * r2 - 1e-12
    path = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]]) / L
    edges = sum(((a - b)**2).sum() for a, b in itertools.combinations(path, 2))
    mean, top = edges / 20, ((path[0] - p)**2).sum()                                          # p has the same distance to all corners
    assert abs(mean - 2 * r2 / 3) < 1e-12 and abs(top - r2) < 1e-12
    c, drop = 2, level(grid).min() - level(p)
    assert abs(drop - c * top) < 1e-12 and drop > c * mean + r2 / 2
    assert np.sqrt(5 * r2) < 0.5                                                               # no two waves in the support: V_nl is diagonal
    x, h = fine[:2000] * 0.9, 1e-3                                                             # second differences of V_nl stay below C2 = 2
    V = lambda q: -np.maximum(5 * r2 - ((q - 2 * p)**2).sum(-1), 0)
    u = np.random.default_rng(2).normal(size=x.shape)
    u *= h / np.linalg.norm(u, axis=1)[:, None]
    second = (V(x + u) + V(x - u) - 2 * V(x)) / h**2
    assert second.max() <= 2 + 1e-6 and second.max() > 1.99


def test_upper_end_needs_the_linear_term():
    """One occupied level at 1 with nu = 0 costs 2, with the density of sigma itself."""
    H, g = np.diag([1.0, 3.0]), np.diag([1.0, 0.0])
    N, nu = 1, 0.0
    dual, energy = 2 * N * nu - 2 * minus(H, nu), 2 * np.trace(H @ g)
    excess = 2 * (np.trace((H - nu * np.eye(2)) @ g) + minus(H, nu))
    assert dual == 0 and energy == 2 and dual + excess == energy


def test_theorem_2_can_stay_behind_theorem_1():
    """A flat half filled band at nu: the count is 1 and N = 1/2, so count * <S> > N S_max for both meshes of the note."""
    for mean, top in ((1 / 4, 5 / 16), (1 / 6, 1 / 4)):
        assert 1 * mean > 0.5 * top


def test_best_nu_of_the_dual_value_is_not_the_best_of_theorem_2():
    """One grid point, N = 1, levels 0 and a = c S_max - eps: the dual value is flat on [0, a], the loss of Theorem 2 is not."""
    shift, mean, eps = 1.0, 0.6, 0.1                                                           # c S_max, c <S>
    levels = np.array([0.0, shift - eps])
    dual = lambda nu: 2 * nu - 2 * np.maximum(nu - levels, 0).sum()
    lower = lambda nu: dual(nu) - 2 * mean * (levels < nu + shift).sum()
    assert dual(0.0) == dual(0.5) == 0 and dual(-0.15) < 0
    assert lower(-0.15) > lower(0.0) == lower(0.5)                                             # a worse dual value, a better lower end


def test_a_gap_alone_gives_no_exponential_rate():
    """Filled band eps sum_j j^-4 cos(2 pi j x): the grid error is eps zeta(4) / L^4."""
    j = np.arange(1, 20001)
    for L in (2, 5, 9):
        x = np.arange(L) / L
        mean = np.mean([(j**-4.0 * np.cos(2 * np.pi * ((j * i) % L) / L)).sum() for i in range(L)])
        assert len(x) == L and abs(mean * L**4 - np.pi**4 / 90) < 1e-6


# ---- free energy

def fermi(p):
    p = np.clip(p, 1e-300, 1 - 1e-16)
    return -(p * np.log(p) + (1 - p) * np.log1p(-p))


@pytest.mark.parametrize("s", [fermi, lambda p: np.minimum(p, 1 - p), lambda p: np.sqrt(np.clip(p, 0, 1)) - p])
def test_averaging_raises_the_entropy(s):
    """Tr s(mean) >= mean Tr s, and each of the two Jensen steps; with a convex function in place of s it fails."""
    rng, n = np.random.default_rng(3), 6
    S = lambda g, f: f(np.clip(np.linalg.eigvalsh(g), 0, 1)).sum()
    for _ in range(50):
        w, states = rng.dirichlet(np.ones(4)), []
        for _ in w:
            Q = np.linalg.qr(rng.normal(size=(n, n)))[0]
            states.append(Q @ np.diag(rng.uniform(size=n) * (rng.uniform(size=n) < 0.7)) @ Q.T)
        mean = sum(a * g for a, g in zip(w, states))
        before = sum(a * S(g, s) for a, g in zip(w, states))
        _, U = np.linalg.eigh(mean)
        between = sum(a * s(np.clip(np.diag(U.T @ g @ U), 0, 1)).sum() for a, g in zip(w, states))
        assert before <= between + 1e-9 and between <= S(mean, s) + 1e-9
        assert S(mean, lambda p: -s(p)) < sum(a * S(g, lambda p: -s(p)) for a, g in zip(w, states))


def test_entropy_against_kinetic_energy():
    p, y = np.meshgrid(np.linspace(0, 1, 301), np.linspace(-5, 40, 301))
    gap = y * p + np.log1p(np.exp(-y)) - fermi(p)
    assert gap.min() > -1e-12 and gap.min() < 1e-4                                             # true, and nearly attained


# ---- section 3

def parts(H, Y):
    M = Y.T @ H @ Y
    return M, H @ Y - Y @ M


def test_a_bad_column_spoils_c0():
    """H = diag(0, 10): with Y close to the second vector the complement is close to the level 0, not to 10."""
    Y, w = np.array([0.1, np.sqrt(0.99)]), np.array([np.sqrt(0.99), -0.1])
    assert abs(Y @ w) < 1e-15 and w @ np.diag([0.0, 10.0]) @ w < 0.11


def test_columns_outside_the_block_need_two_more_conditions():
    H, Y = np.diag([0.0, 2, 4]), np.sqrt([[0.1], [0.9], [0]])
    M, _ = parts(H, Y)
    alpha = 1.0                                                                                # T = 2 on the first coordinate: H + T T* >= alpha
    assert np.linalg.eigvalsh(H + np.diag([4.0, 0, 0]))[0] >= alpha and abs(M[0, 0] - 1.8) < 1e-12 and M[0, 0] > alpha
    H, Y = np.diag([0.0, 2]), np.sqrt([[0.6], [0.4]])
    M, R = parts(H, Y)
    square = (R.T @ R)[0, 0]
    assert abs(M[0, 0] - 0.8) < 1e-12 and abs(square - 0.96) < 1e-12 and abs(alpha - square / (alpha - M[0, 0]) + 3.8) < 1e-9


def test_residual_from_the_parts():
    """R*R = U*U + U*PB + B*P*U + B*(P*P)B - M^2 with HY = U + PB; without the mixed terms it is wrong."""
    rng = np.random.default_rng(5)
    K, h = (lambda x: x + x.T)(rng.normal(size=(8, 8))), np.diag([1.0, -2])
    P, Y = rng.normal(size=(8, 2)), np.linalg.qr(rng.normal(size=(8, 3)))[0]
    M, R = parts(K + P @ h @ P.T, Y)
    U, B = K @ Y, h @ P.T @ Y
    plain = U.T @ U + B.T @ (P.T @ P) @ B - M @ M
    assert np.abs(plain + U.T @ P @ B + B.T @ P.T @ U - R.T @ R).max() < 1e-10 and np.abs(plain - R.T @ R).max() > 0.1


# ---- section 4

def test_a_common_corner_counts_once_per_cell():
    H = np.diag([-1.0, 1, 2])
    assert [parts(H, np.eye(3)[:, [i]])[0][0, 0] for i in (0, 1)] == [-1, 1]


def test_moments_of_the_hat_functions():
    """<t_i S> = sum |k_a - k_b|^2 (1/60 if i is a or b, else 1/120) on a tetrahedron, and the bound of section 4 cell by cell."""
    rng = np.random.default_rng(6)
    k, pairs = rng.normal(size=(4, 3)), list(itertools.combinations(range(4), 2))
    q = [((k[a] - k[b])**2).sum() for a, b in pairs]
    exact = [sum(x * (1 / 60 if i in ab else 1 / 120) for x, ab in zip(q, pairs)) for i in range(4)]
    t = rng.dirichlet(np.ones(4), 400000)
    S = sum(x * t[:, a] * t[:, b] for x, (a, b) in zip(q, pairs))
    assert np.abs((t * S[:, None]).mean(0) - exact).max() < 0.01 * sum(q) / 20 and abs(sum(exact) - sum(q) / 20) < 1e-12
    g, V = rng.normal(size=(7, 3)), rng.normal(size=(7, 7))
    H = lambda x: np.diag(((g + x)**2).sum(1)) + V + V.T
    Y, nu = np.linalg.qr(rng.normal(size=(7, 3)))[0], 1.0
    M = lambda x: Y.T @ H(x) @ Y
    left = np.array([minus(M(x @ k), nu) for x in t[:4000]])
    count = [(np.linalg.eigvalsh(M(x)) < nu + S.max()).sum() for x in k]
    right = sum(minus(M(x), nu) / 4 for x in k) + sum(n * x for n, x in zip(count, exact))
    assert left.mean() - 4 * left.std() / 4000**0.5 <= right


def test_a_direct_gap_does_not_allow_m_equal_n():
    """Levels d and d + 1 with d = 2 cos k - 1/2: gap 1, mean filling one at nu = 0, and two occupied levels where cos k < -1/4."""
    k = 2 * np.pi * (np.arange(30000) + 0.5) / 30000
    d = 2 * np.cos(k) - 0.5
    count = (d < 0) * 1 + (d + 1 < 0)
    assert abs(count.mean() - 1) < 1e-3 and np.array_equal(count == 2, np.cos(k) < -0.25) and (count == 2).any()


# ---- section 5

def test_loss_of_constant_occupations_in_one_cell():
    v, h = 3.0, 0.2
    x = (np.arange(20000) + 0.5) / 20000 * h
    for t in (0.1, 0.5, 0.8):
        e = v * (x - t * h)
        exact = np.minimum(e, 0).mean()
        assert abs(-exact - v * h * t * t / 2) < 1e-6
        loss = lambda q: q * e.mean() - exact
        assert abs(loss(t) - v * h * t * (1 - t) / 2) < 1e-6
        corners = (max(v * t * h, 0) + max(-v * (1 - t) * h, 0)) / 2                            # mean of the interpolated negative part
        assert abs(corners + exact - v * h * t * (1 - t) / 2) < 1e-6
        assert abs(min(loss(q) for q in np.linspace(0, 1, 11)) - v * h * min(t, 1 - t)**2 / 2) < 1e-6


def best_constant_occupations(L, fine=2000):
    """Loss for cos(2 pi x), half filling, with one occupation per cell [i/L, (i+1)/L]."""
    x = (np.arange(L * fine) + 0.5) / (L * fine)
    e = np.cos(2 * np.pi * x)
    cells = e.reshape(L, fine).mean(1)
    best = linprog(cells / L, A_eq=np.ones((1, L)) / L, b_eq=[0.5], bounds=[(0, 1)] * L)
    return best.fun - np.minimum(e, 0).mean()


def test_the_position_of_the_cells_matters():
    for L in (18, 42):
        assert abs(best_constant_occupations(L) * L * L / (np.pi / 2) - 1) < 0.02
    for L in (20, 40):
        assert abs(best_constant_occupations(L)) < 1e-9


# ---- section 6

@pytest.mark.parametrize("A", [50.0, 100.0])
def test_lower_end_in_a_finite_basis_is_no_bound(A):
    """Radius 0.9, potential 2 A cos x: one wave at k = 0, two coupled ones near (1/2, 0, 0)."""
    assert np.array_equal(ball_matrix(np.zeros(3), 0.9, A, 1), [[0.0]])
    k = np.array([[0.5, 0, 0], [0.45, 0.1, 0], [0.5, 0.2, 0.2]])
    lowest = [np.linalg.eigvalsh(ball_matrix(x, 0.9, A, 1))[0] for x in k]
    assert abs(lowest[0] - (0.25 - A)) < 1e-9 and max(lowest) < 0.5 - A
    share = np.mean([np.linalg.eigvalsh(ball_matrix(x, 0.9, A, 1))[0] < -A / 2
                     for x in np.random.default_rng(7).uniform(-0.5, 0.5, (1500, 3))])
    assert share > 0.1                                                                         # so E^K goes to -infinity like A


def test_upper_end_in_a_finite_basis_is_no_bound_of_the_moving_basis():
    """Radius 1.1, potential 2 A cos 2x: coupled at k = 0, and only for a share 0.067 of the zone."""
    A = 100.0
    assert abs(np.linalg.eigvalsh(ball_matrix(np.zeros(3), 1.1, A, 2))[0] - (1 - A)) < 1e-9
    cap = 1.1 - 1
    share = 2 * np.pi * cap**2 * (3 * 1.1 - cap) / 3
    assert abs(share - 0.0670) < 1e-4 and 2 * share < 0.14
    traces = [minus(ball_matrix(k, 1.1, A, 2)) for k in np.random.default_rng(8).uniform(-0.5, 0.5, (6000, 3))]
    assert abs(np.mean(traces) / A - share) < 0.012                                            # E^K >= -2 * mean with nu = 0
    assert -2 * A + 10 < -0.14 * A
