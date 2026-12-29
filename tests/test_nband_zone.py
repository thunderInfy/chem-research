"""The formulas of notes/nband-zone.md: covering radii, tails, the triangles for hcp, the density of a trial state that is not orthonormal.
Every bound is also tried with a wrong constant, which must fail. There is no zone checker yet; the functions here are for the tests."""
import importlib.util
from fractions import Fraction as Fr
from itertools import product
from math import exp, pi, sqrt
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("flint")
ROOT = Path(__file__).resolve().parents[1] / "experiments"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


kp = load("nband_hcp_kpoint", ROOT / "rhfhcp" / "kpoint.py")

# |z|^2 = z A z' for z in reciprocal coordinates, and the inverse of A. Units: (2 pi / a)^2 for fcc, 4 pi^2 / a^2 for hcp.
METRIC = {"fcc": [[3, -1, -1], [-1, 3, -1], [-1, -1, 3]], "hcp": [[Fr(4, 3), Fr(2, 3), 0], [Fr(2, 3), Fr(4, 3), 0], [0, 0, Fr(3, 8)]]}
INVERSE = {"fcc": [[Fr(1, 2), Fr(1, 4), Fr(1, 4)], [Fr(1, 4), Fr(1, 2), Fr(1, 4)], [Fr(1, 4), Fr(1, 4), Fr(1, 2)]],
           "hcp": [[1, Fr(-1, 2), 0], [Fr(-1, 2), 1, 0], [0, 0, Fr(8, 3)]]}
CELL = {"fcc": 4.0, "hcp": sqrt(0.5)}                                       # V_r, the square root of det A
COVER = {"fcc": Fr(5, 4), "hcp": Fr(155, 288)}                              # c^2 of the reciprocal lattice


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def form(A, x):
    return dot(x, [dot(row, x) for row in A])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm2(A, x):
    return np.einsum("ni,ij,nj->n", x, np.array(A, float), x)


def points(A, inner, outer, k=(0, 0, 0), units=1.0):
    """The lengths of n + k, n integer, with inner < |n + k| <= outer, and n + k."""
    A = np.array(A, float) * units
    half = [int(outer * sqrt(x)) + 1 for x in np.diag(np.linalg.inv(A))]    # |x_i| <= |x| sqrt((A^-1)_ii)
    x, y, z = np.meshgrid(*[np.arange(-h - 1, h + 2) + s for h, s in zip(half, k)], indexing="ij", sparse=True)
    d = A[0, 0] * x * x + A[1, 1] * y * y + A[2, 2] * z * z + 2 * (A[0, 1] * x * y + A[0, 2] * x * z + A[1, 2] * y * z)
    at = np.nonzero((d > inner**2) & (d <= outer**2))
    return np.sqrt(d[at]), np.stack([v.ravel()[i] for v, i in zip((x, y, z), at)], 1)


# --- covering radii ---------------------------------------------------------------------------------------------------------------

def largest_distance2(A, den):
    """The largest squared distance to the lattice over the points of (1/den) Z^3: a lower bound on c^2, exact when a deep hole is there."""
    scale = 288                                                             # makes every A used here an integer matrix
    B = np.array([[int(x * scale) for x in row] for row in A])
    assert all(B[i, j] == A[i][j] * scale for i in range(3) for j in range(3))
    x = np.array(list(product(range(den), repeat=3)))[:, None] - den * np.array(list(product((-1, 0, 1, 2), repeat=3)))
    return Fr(int(np.einsum("pni,ij,pnj->pn", x, B, x).min(1).max()), scale * den**2)


def scaled(A, m1, m3):
    """The metric of the lattice m1 a1, m1 a2, m3 a3, for a metric that does not couple the third direction to the others."""
    return [[x * (m1 * m1 if i < 2 else m3 * m3) for x in row] for i, row in enumerate(A)]


def test_metric_and_covering_radii():
    for name, A in METRIC.items():
        assert all(dot(A[i], [r[j] for r in INVERSE[name]]) == (i == j) for i in range(3) for j in range(3))
        assert dot(A[0], cross(A[1], A[2])) == {"fcc": 16, "hcp": Fr(1, 2)}[name]
        assert largest_distance2(A, 12) == COVER[name]
    for m1, m3 in ((1, 1), (2, 5), (41, 24)):
        h2 = Fr(4, 9 * m1**2) + Fr(3, 32 * m3**2)                           # the cell of the grid, times (m1 m3)^2 to have integers
        assert largest_distance2(scaled(METRIC["hcp"], m3, m1), 6) == h2 * (m1 * m3)**2
        assert largest_distance2(scaled(INVERSE["hcp"], m1, m3), 6) == Fr(m1**2 + 2 * m3**2, 3)
    assert largest_distance2([[4 * x for x in row] for row in INVERSE["fcc"]], 4) == 1


def test_operations_keep_the_metric_and_the_grid():
    A = METRIC["hcp"]
    assert len(kp.GROUP) == 24
    for M, _ in kp.GROUP:
        M = M.tolist()
        assert all(form(A, [dot(z, c) for c in zip(*M)]) == form(A, z) for z in product((-1, 0, 1, 2), repeat=3))
        assert M[0][2] == M[1][2] == M[2][0] == M[2][1] == 0 and abs(M[2][2]) == 1


# --- tails ------------------------------------------------------------------------------------------------------------------------

def tail_R(eta, r, V, c):
    """A bound on the sum of exp(-eta |R|) over |R| > r."""
    assert r >= c
    x = r - c
    return 4 * pi / V * exp(eta * (c - x)) * (x * x / eta + 2 * x / eta**2 + 2 / eta**3)


def tail_L(r, V, c, G):
    """A bound on the sum of 1/(|K|^2 |K+G|^2) over |K| > r."""
    s, c1 = r - 2 * c - G, c + G
    assert s > 0
    return 4 * pi / V * (1 / s + c1 / s**2 + c1**2 / (3 * s**3))


def aliasing(name, m1=1, m3=1):
    """Metric, its unit, volume and covering radius of the aliasing lattice; fcc in units of a/2, hcp in the units of the note."""
    if name == "fcc":
        return [[4 * x for x in row] for row in INVERSE["fcc"]], 1.0, 2.0, 1.0
    return scaled(INVERSE["hcp"], m1, m3), 4 * pi**2, (2 * pi)**3 * sqrt(2) * m1**2 * m3, 2 * pi * sqrt((m1**2 + 2 * m3**2) / 3)


@pytest.mark.parametrize("name,m1,m3", [("fcc", 1, 1), ("hcp", 1, 1), ("hcp", 41, 24)])
def test_tail_of_the_sum_over_R(name, m1, m3):
    B, units, V, c = aliasing(name, m1, m3)
    assert abs(sqrt(np.linalg.det(np.array(B, float) * units)) / V - 1) < 1e-12
    eta, r = 0.2 / c, 1.5 * c                                               # a slow decay: the volume is what counts
    direct = np.exp(-eta * points(B, r, 100 * c, units=units)[0]).sum()
    assert direct <= tail_R(eta, r, V, c) < 2 * direct
    assert direct > tail_R(eta, r, 2 * V, c)                                # a wrong volume fails
    eta, failed = 6 / c, []                                                 # a fast decay, just below a shell: the covering radius counts
    size = points(B, c, 8 * c, units=units)[0]
    for r in np.unique(size[size < 2.5 * c].round(9)) * (1 - 1e-7):
        if r >= c:
            direct = np.exp(-eta * size[size > r]).sum()
            assert direct <= tail_R(eta, r, V, c)
            failed.append(direct > tail_R(eta, r, V, 0))
    assert any(failed)                                                      # no covering radius fails


@pytest.mark.parametrize("name,G", [("fcc", (1, 0, 0)), ("hcp", (0, 0, 1)), ("hcp", (1, 0, 1))])
def test_tail_of_the_sum_over_K(name, G):
    A, V, c = METRIC[name], CELL[name], sqrt(COVER[name])
    length, k, r = sqrt(form(A, G)), (0.3, 0.1, 0.45), 20.0
    size, K = points(A, r, 4 * r, k)
    direct = (1 / (size**2 * norm2(A, K + np.array(G)))).sum()
    assert direct <= tail_L(r, V, c, length) < 2 * direct
    assert direct > tail_L(r, 2 * V, c, length)                             # a wrong volume fails
    r = 2 * c + length + 0.05                                               # as small as it may be
    size, K = points(A, r, 40, k)
    assert (1 / (size**2 * norm2(A, K + np.array(G)))).sum() <= tail_L(r, V, c, length)


def test_fcc_gives_the_constants_of_the_notes():
    """(12)' has pi and sqrt(5)/2, (14)' has 2 pi and 1; the checker of rhf3k computes the whole sum of (14)'."""
    c, G, r, s = sqrt(5) / 2, sqrt(3), 14, 14 - sqrt(5) - sqrt(3)
    old = pi * (1 / s + (c + G) / s**2 + (c + G)**2 / (3 * s**3))
    assert abs(tail_L(r, CELL["fcc"], sqrt(COVER["fcc"]), G) / old - 1) < 1e-14
    check = load("nband_rhf3k_check", ROOT / "rhf3k" / "check.py")
    B, _, V, c = aliasing("fcc")
    for sigma in (0.3, 1.1):
        near = np.exp(-sigma * points(B, 0.5, 12 + 1e-9)[0]).sum()
        old = float(check.shell_sum(check.arb(sigma)).mid())
        assert abs((near + tail_R(sigma, 12, V, c)) / old - 1) < 1e-12
        for v, x in ((V / 2, c), (V, 0.9)):
            assert abs(tail_R(sigma, 12, v, x) / tail_R(sigma, 12, V, c) - 1) > 0.01


def test_short_vectors_of_hcp():
    """The 36 vectors with 0 < |G|^2 < 4, and which of them the symmetry forces to 0."""
    A = METRIC["hcp"]
    short = [G for G in product(range(-1, 2), range(-1, 2), range(-3, 4)) if 0 < form(A, G) < 4]
    size, G = points(A, 1e-9, 2.0)
    G = G[size**2 < 4 - 1e-9]
    assert set(map(tuple, G.tolist())) == set(short) and len(short) == 36
    zero = kp.symmetry(np.array(short))[2]
    assert {G for G, z in zip(short, zero) if z} == {(0, 0, 1), (0, 0, -1), (0, 0, 3), (0, 0, -3)}
    assert min(form(A, G) for G, z in zip(short, zero) if not z) == Fr(4, 3)


# --- all directions from finitely many --------------------------------------------------------------------------------------------

V8 = [(6, 0, 5), (0, 6, 5), (-6, -6, 5), (-10, 0, 1), (0, -10, 1), (10, 10, 1)]         # 8 v_1 ... 8 v_6; the others are their negatives
TEN = [(1, 2, 3), (1, 6, 2), (1, 3, 5), (2, 4, 3), (1, 5, -4), (1, -4, 6), (2, -5, 4), (2, 6, -5), (3, 4, -6), (3, -6, 5)]


def triangles():
    """All 20 as triples of names of rational vertices: the ten of the note and their negatives, oriented outwards."""
    at = {s * (i + 1): tuple(Fr(s * x, 8) for x in v) for i, v in enumerate(V8) for s in (1, -1)}
    return at, [t for a in TEN for t in (a, (-a[0], -a[2], -a[1]))]


def problem(at, faces, A):
    """None if the faces are closed, oriented outwards and outside the unit ball, for the metric A of wave vectors; else what is wrong."""
    edges = [e for a, b, c in faces for e in ((a, b), (b, c), (c, a))]
    if not faces or len(set(edges)) != len(edges) or any((b, a) not in edges for a, b in edges):
        return "not closed"
    for f in faces:
        a, b, c = (at[i] for i in f)
        d = dot(a, cross(b, c))
        if d <= 0:
            return "orientation"
        n = [Fr(x + y + z) / d for x, y, z in zip(cross(b, c), cross(c, a), cross(a, b))]
        assert dot(n, a) == dot(n, b) == dot(n, c) == 1
        if form(A, n) > 1:
            return "cuts the ball"
    return None


def test_triangles_for_hcp():
    at, faces = triangles()
    A = METRIC["hcp"]
    assert len(at) == 12 and len(set(faces)) == 20 and problem(at, faces, A) is None
    assert max(form(INVERSE["hcp"], v) for v in at.values()) == Fr(77, 48)
    for i in range(20):
        assert problem(at, faces[:i] + faces[i + 1:], A) == "not closed"
    assert problem({i: tuple(x * Fr(99, 100) for x in v) for i, v in at.items()}, faces, A) == "cuts the ball"
    assert problem(at, faces, METRIC["fcc"]) == "cuts the ball"
    assert problem(at, [(a, c, b) for a, b, c in faces], A) == "orientation"


def test_triangles_in_floats():
    """Every vector of the unit ball is a combination of the vertices of one triangle with coefficients >= 0 and sum <= 1."""
    at, faces = triangles()
    e = np.random.default_rng(1).normal(size=(2000, 3))
    e /= np.sqrt(norm2(INVERSE["hcp"], e))[:, None]
    c = np.stack([e @ np.linalg.inv(np.array([at[i] for i in f], float)) for f in faces])
    inside = c.min(2) >= -1e-12
    assert (inside.sum(0) >= 1).all() and c.sum(2)[inside].max() <= 1 + 1e-12


# --- the density ------------------------------------------------------------------------------------------------------------------

def inverse(M):
    n = len(M)
    rows = [[Fr(x) for x in r] + [Fr(i == j) for j in range(n)] for i, r in enumerate(M)]
    for i in range(n):
        p = next(j for j in range(i, n) if rows[j][i] != 0)
        rows[i], rows[p] = rows[p], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def density(waves, X, weights):
    """2 sum_ij weights_ij sum_K x_i(K+G) conj(x_j(K)); X has one row for each wave."""
    N, rho = len(X[0]), {}
    for (p, K1), (q, K2) in product(enumerate(waves), repeat=2):
        G = tuple(a - b for a, b in zip(K1, K2))
        rho[G] = rho.get(G, 0) + 2 * sum(weights[i][j] * X[p][i] * X[q][j].conjugate() for i in range(N) for j in range(N))
    return rho


@pytest.mark.parametrize("N", [2, 4])
def test_density_of_a_trial_state_that_is_not_orthonormal(N):
    rng = np.random.default_rng(N)
    waves = [K for K in product((-1, 0, 1), repeat=3) if sum(map(abs, K)) <= 2][:14]
    X = rng.integers(-40, 41, (len(waves), N)).tolist()
    gram = [[sum(x[i] * x[j] for x in X) for j in range(N)] for i in range(N)]
    exact = density(waves, X, inverse(gram))
    assert exact[0, 0, 0] == 2 * N
    assert all(isinstance(x, Fr) and x == exact[tuple(-i for i in G)] for G, x in exact.items())
    V = np.linalg.qr(np.array(X, float))[0]
    floats = density(waves, V.tolist(), np.eye(N))
    assert max(abs(float(x) - floats[G]) for G, x in exact.items()) < 1e-12
    # columns scaled to length 1 but not made orthogonal: rho_0 is right, the density is not
    wrong = density(waves, X, [[Fr(int(i == j), gram[i][i]) for j in range(N)] for i in range(N)])
    assert wrong[0, 0, 0] == 2 * N and max(abs(float(x) - floats[G]) for G, x in wrong.items()) > 1e-2


def test_average_over_the_operations():
    """The images of a trial state at a general k carry complex phases; the average of their densities needs only the sign (-1)^l of G."""
    rng = np.random.default_rng(5)
    waves, kz = [(0, 0, 0), (1, 0, 0), (0, 1, 1), (0, 0, 1), (-1, 1, 0), (0, -1, 2)], 7 / 24
    V = np.linalg.qr(rng.integers(-9, 10, (6, 2)).astype(float))[0]
    rho, mean, by_sign, no_sign = density(waves, V.tolist(), np.eye(2)), {}, {}, {}
    for M, flip in kp.GROUP:
        moved = [tuple(int(x) for x in np.array(K) @ M) for K in waves]
        phase = np.array([np.exp(1j * pi * flip * (K[2] + kz)) for K in waves])
        for G, x in density(moved, (V * phase[:, None]).tolist(), np.eye(2)).items():
            mean[G] = mean.get(G, 0) + x / 24
        for G, x in rho.items():
            image = tuple(int(y) for y in np.array(G) @ M)
            by_sign[image] = by_sign.get(image, 0) + (-1)**(flip * (G[2] % 2)) * x / 24
            no_sign[image] = no_sign.get(image, 0) + x / 24
    assert max(abs(mean[G] - by_sign[G]) for G in mean) < 1e-14
    assert max(abs(mean[G] - no_sign[G]) for G in mean) > 1e-3
    keys = np.array(list(mean))
    assert max(abs(mean[tuple(G)]) for G, z in zip(keys.tolist(), kp.symmetry(keys)[2]) if z) < 1e-14
    size = [sum(abs(x)**2 / float(form(METRIC["hcp"], G)) for G, x in f.items() if any(G)) for f in (mean, rho)]
    assert size[0] <= size[1]


# --- the error of the trial states ------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("N", [1, 2, 4])
def test_error_of_the_trial_states(N):
    """For matrices, against the worst w: the largest Tr(wQ) with |T^-1/2 w T^-1/2|_HS <= 1 is |T^1/2 Q T^1/2|_HS."""
    rng, n, t, a = np.random.default_rng(N), 40, 0.4, 0.6
    T0 = np.sort(rng.uniform(0, 30, n))
    T0[:N] = rng.uniform(0, 1, N)
    W = rng.normal(size=(n, n)) * 0.3
    H = np.diag(T0) + W + W.T - np.diag([6.0] * N + [0.0] * (n - N))
    b = -np.linalg.eigvalsh(H - a * np.diag(T0))[0]
    level, U = np.linalg.eigh(H)
    g, mu = (level[N] - level[N - 1]) / 2, (level[N] + level[N - 1]) / 2
    beta, tau = ((g + mu + b) / a + t) / g, (mu + b - g) / a + t
    P, root, larger = U[:, :N] @ U[:, :N].T, np.sqrt(T0 + t), []
    for size in (1e-3, 1e-2, 0.1, 0.4):
        for _ in range(20):
            V = np.linalg.qr(U[:, :N] + size * rng.normal(size=(n, N)) / (1 + T0[:, None]))[0]
            e = np.trace(V.T @ H @ V) - level[:N].sum()
            left = np.linalg.norm(root[:, None] * (V @ V.T - P) * root)
            assert left <= beta * e + 2 * sqrt(beta * tau * e)
            larger.append(left > beta * e)
    assert any(larger)                                                      # without the square root it is false
