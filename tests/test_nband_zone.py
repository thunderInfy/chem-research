"""The formulas of notes/nband-zone.md: covering radii, tails, the triangles for hcp, the density of a trial state that is not orthonormal,
the grids and phases that the symmetry allows, the units of a test function, the contour of the aliasing bound.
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


# --- the symmetry of the grid and the phases --------------------------------------------------------------------------------------

HCP = [(M.tolist(), int(flip)) for M, flip in kp.GROUP]


def times(z, M):
    return tuple(dot(z, c) for c in zip(*M))


def grid_problem(m, d, group=HCP):
    """None if all operations map d + L to itself, L = the (j_1/m_1, j_2/m_2, j_3/m_3) with integer j; else what is wrong. (Z4b)"""
    def inside(x):
        return all((Fr(c) * n).denominator == 1 for c, n in zip(x, m))
    for M, _ in group:
        if not all(inside(times([Fr(int(i == j), m[i]) for j in range(3)], M)) for i in range(3)):
            return "lattice"
        if not inside([a - b for a, b in zip(times(d, M), d)]):
            return "shift"
    return None


def grid(m, d):
    return {tuple((Fr(j, n) + s) % 1 for j, n, s in zip(J, m, d)) for J in product(*map(range, m))}


def test_which_grids_the_hcp_operations_allow():
    q, h = Fr(1, 4), Fr(1, 2)
    for m1, m3 in ((1, 1), (3, 2), (4, 3), (41, 24)):
        assert grid_problem((m1, m1, m3), (0, 0, 0)) is None
        assert grid_problem((m1, m1, m3), (0, 0, h / m3)) is None           # half a step along 3
        assert grid_problem((m1, m1, m3), (0, 0, q / m3)) == "shift"        # a quarter of a step
        assert grid_problem((m1, m1, m3), (h / m1, 0, 0)) == "shift"
    assert grid_problem((1, 1, 1), (q, 0, q)) == "shift"
    assert grid_problem((2, 3, 1), (0, 0, 0)) == "lattice"
    for m1, m3 in ((1, 1), (2, 1), (1, 2)):                                 # against the images of the points, and against (Z4c)
        for d in product([Fr(i, 12) for i in range(0, 12, 2)] + [q], repeat=3):
            m, K = (m1, m1, m3), grid((m1, m1, m3), d)
            allowed = grid_problem(m, d) is None
            assert allowed == all((x * n).denominator == 1 for x, n in zip(d, (m1, m1, 2 * m3)))
            assert allowed == all({tuple(x % 1 for x in times(k, M)) for k in K} == K for M, _ in HCP)


def phase_problem(group, chi):
    """None if the signs chi(g, G) belong to operations of a crystal, on a box of G; else the condition of (Z4a) that fails."""
    box = list(product(range(-2, 3), range(-1, 2), range(-2, 3)))
    number = {str(M): g for g, M in enumerate(group)}
    for g, M in enumerate(group):
        for G, H in product(box, box[::7]):
            if chi(g, tuple(a - b for a, b in zip(G, H))) != chi(g, G) * chi(g, H):         # real, so no conjugate
                return "differences"
        for h, M2 in enumerate(group):
            gh = number[str([list(times(row, M2)) for row in M])]
            if any(chi(gh, G) != chi(g, G) * chi(h, times(G, M)) for G in box[::3]):
                return "products"
    return None


def test_the_phases_are_characters():
    group = [M for M, _ in HCP]
    assert phase_problem(group, lambda g, G: (-1)**(HCP[g][1] * G[2] % 2)) is None
    for wrong in range(0, 24, 5):                                           # one flag changed
        assert phase_problem(group, lambda g, G: (-1)**((HCP[g][1] + (g == wrong)) * G[2] % 2)) == "products"

    # an involution with S = 1 and the sign -1 at +-2 e_1 only: it keeps a W that lives on +-e_1, but not the density of that W
    def spurious(G):
        return -1 if G in ((2, 0, 0), (-2, 0, 0)) else 1
    assert all(spurious(G)**2 == 1 for G in product(range(-3, 4), repeat=3)) and spurious((1, 0, 0)) == spurious((-1, 0, 0)) == 1
    assert phase_problem([[[1, 0, 0], [0, 1, 0], [0, 0, 1]]], lambda g, G: spurious(G)) == "differences"
    v, n = 1e-3, np.arange(-5, 6)
    x = np.linalg.eigh(np.diag(n * n * 1.0) + v * (np.eye(11, k=1) + np.eye(11, k=-1)))[1][:, 0]
    assert abs(2 * (x[2:] * x[:-2]).sum() / v**2 - 3) < 1e-4                # 2 for the spin; the sign would force 0


def isometry(M, A):
    """S A S' = A, exactly. For an integer S this gives det S = +-1 too."""
    return all(dot(times(M[i], A), M[j]) == A[i][j] for i in range(3) for j in range(3))


def test_a_map_that_is_no_isometry_passes_the_other_tests():
    A, one, swap = [[1, 0, 0], [0, 2, 0], [0, 0, 1]], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 0], [1, 0, 0], [0, 0, 1]]
    group, m, shell = [one, swap], (4, 4, 4), {G for G in product((-1, 0, 1), repeat=3) if sum(map(abs, G)) == 1}
    assert [[dot(row, c) for c in zip(*swap)] for row in swap] == one                       # a finite group
    assert phase_problem(group, lambda g, G: 1) is None                                     # (Z4a)
    assert grid_problem(m, (0, 0, 0), [(M, 0) for M in group]) is None                      # (Z4b)
    assert {times(G, swap) for G in shell} == shell                                         # W_G = -1/2 on the shell is invariant
    assert isometry(one, A) and not isometry(swap, A)                                       # the test that refuses it
    assert all(isometry(M, METRIC["hcp"]) for M, _ in HCP)

    waves = list(product(range(-2, 3), repeat=3))                           # the exchange maps this list to itself
    W = np.array([[-0.5 * (tuple(a - b for a, b in zip(K, Q)) in shell) for Q in waves] for K in waves])

    def lowest(k, metric):
        return np.linalg.eigvalsh(np.diag(norm2(metric, np.array(waves) + np.array(k, float))) + W)[0]

    grid_points = list(product([Fr(j, 4) for j in range(-1, 3)], repeat=3))
    for metric, wrong in ((A, True), ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], False)):           # the exchange is an isometry of the second
        level = {k: lowest(k, metric) for k in grid_points}
        apart = max(abs(level[k] - level[times(k, swap)]) for k in grid_points)
        mean = sum(level.values()) / 64
        # one point of each orbit {k, k S}, the one with the higher level, with the number of distinct points as weight
        chosen = sum(max(level[k], level[times(k, swap)]) * len({k, times(k, swap)}) for k in grid_points if k[0] <= k[1]) / 64
        assert (apart > 0.1 and chosen - mean > 0.01) if wrong else (apart < 1e-12 and abs(chosen - mean) < 1e-12)


def test_a_moved_grid_breaks_the_symmetry():
    """One point k = (1/4, 0, 1/4), N = 2, W = lambda V with the symmetry of hcp: at the forced zero e_3 the density is not 0."""
    A, e3, V = METRIC["hcp"], (0, 0, 1), {}

    def add(*v):
        return tuple(map(sum, zip(*v)))
    for h, j in product((-1, 0, 1), repeat=2):
        if h * h + h * j + j * j == 1:
            s = 1 if (h + 2 * j) % 3 == 1 else -1
            V.update({(h, j, 2): 1, (h, j, -2): 1, (h, j, 1): s, (h, j, -1): -s})
    assert len(V) == 24 and all(V[times(G, M)] == (-1)**(flip * G[2] % 2) * x for G, x in V.items() for M, flip in HCP)
    assert kp.symmetry(np.array([e3]))[2][0]

    def second_order(k):
        """The coefficient of lambda^2 in the density of one spin at e_3, for the two lowest free waves."""
        size = {G: form(A, add(k, G)) for G in product(range(-5, 6), repeat=3)}
        low = sorted(size, key=size.get)[:3]
        assert size[low[1]] < size[low[2]]                                  # a gap above N = 2
        low, total = low[:2], Fr(0)
        first = [{G: V[add(G, (-p[0], -p[1], -p[2]))] / (size[p] - size[G]) for G in size
                  if add(G, (-p[0], -p[1], -p[2])) in V} for p in low]
        assert not any(p in f for p in low for f in first)                  # V does not couple the two
        for p, f in zip(low, first):
            total += sum(x * f.get(add(G, e3), 0) for G, x in f.items())
            for q in (add(p, e3), add(p, (0, 0, -1))):                      # the second-order part of the state, at q outside
                if q not in low:
                    total += sum(V.get(add(q, (-G[0], -G[1], -G[2])), 0) * x for G, x in f.items()) / (size[p] - size[q])
        # between the two occupied waves the second order of P is -sum of f_p f_q
        total -= sum(x * first[1].get(G, 0) for G, x in first[0].items()) * (1 if abs(low[0][2] - low[1][2]) == 1 else 0)
        return total

    q = Fr(1, 4)
    assert sorted(form(A, add((q, 0, q), G)) * 384 for G in product(range(-2, 3), repeat=3))[:3] == [41, 113, 257]
    assert abs(second_order((q, 0, q)) + Fr("0.7308987074")) < Fr(1, 10**9)
    assert second_order((-q, 0, q)) == -second_order((q, 0, q))             # the grid of both points has the zero again


# --- units and rounding -----------------------------------------------------------------------------------------------------------

def test_units_of_a_normalised_test_function():
    """From u |G|^2 and Rydberg to |G|^2: w with the norm (1)' and its c go with 1/sqrt(u), c w with 1/u. Squares only, all exact."""
    A, G, coulomb, t, c2 = METRIC["hcp"], (1, 0, 1), Fr(5, 7), Fr(2, 5), Fr(3, 11)            # coulomb stands for 8 pi / Omega
    waves = [(n + Fr(1, 4), j, m + Fr(1, 3)) for n, j, m in product((-1, 0, 1), repeat=3)]

    def norm2_of(w2, coupling):
        return 2 * form(A, G) * w2 / coupling                               # w at G and -G, scaled |G|^2 as in the note

    def constant2(w2, unit, shift):
        """The square of c_w for this w, on the few waves above."""
        return w2 * sum(1 / ((unit * form(A, K) + shift) * (unit * form(A, [a + b for a, b in zip(K, G)]) + shift)) for K in waves)
    for u in (Fr(1, 4), Fr(3, 2)):
        kappa, w2 = coulomb / u, coulomb / (2 * u * form(A, G))             # sum of u |G|^2 w^2 = 8 pi / Omega, all in Ry
        assert norm2_of(w2, kappa) == norm2_of(w2 / u, kappa / u) == 1
        assert norm2_of(w2 / u**2, kappa / u) == 1 / u                      # w converted as an energy has the wrong norm, 4 for u = 1/4
        assert constant2(w2 / u, 1, t / u) == u * constant2(w2, u, t)       # so |c| c_w does not change with c -> c / sqrt(u)
        assert (c2 / u) * constant2(w2 / u, 1, t / u) == c2 * constant2(w2, u, t)
        assert (c2 / u) * (w2 / u) == c2 * w2 / u**2                        # c w is an energy


def test_rounding_of_complex_averages():
    """chi(G) = i^(G_1) with the reversal of coordinate 1: both parts of the mean rounded to the nearest is worse than q/2."""
    rho, q = density([(0, 0, 0), (1, 0, 0)], [[1], [2]], [[Fr(1, 5)]]), Fr(1, 2**60)
    assert rho[1, 0, 0] == rho[-1, 0, 0] == Fr(4, 5)
    mean = rho[1, 0, 0] / 2, -rho[-1, 0, 0] / 2                             # (rho(e_1) + i^(-1) rho(-e_1)) / 2, real and imaginary part
    off = sum((x - q * round(x / q))**2 for x in mean)
    assert mean == (Fr(2, 5), Fr(-2, 5)) and off == 8 * q * q / 25
    assert (q / 2)**2 < off <= q * q / 2                                    # not (Z11); q/sqrt(2) holds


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


def test_average_at_a_point_with_a_stabiliser():
    """At k = 0 all operations fix k, and one image is not the average: (1, 1) on the waves 0, e_3 has the density 1 at a forced zero."""
    rho = density([(0, 0, 0), (0, 0, 1)], [[1], [1]], [[Fr(1, 2)]])
    values = [(-1)**flip * rho[times((0, 0, 1), M)] for M, flip in HCP]     # M is its own inverse on the third axis
    assert rho[0, 0, 1] == 1 and set(values) == {1, -1} and sum(values) == 0


# --- the contour ------------------------------------------------------------------------------------------------------------------

def test_the_shift_of_the_contour():
    """Two levels, x = k.R, R > 0: f = sum of f_n e^(inx), f_1 is the mean of f e^(-ix), and the contour goes to x - i eta."""
    w = np.array([[0, 1], [1, 0]])

    def coupling(x, c=0.0):
        return 0.12 + 0.3 * np.cos(x) + c

    def f(x, c=0.0):
        return -np.sqrt(1 + coupling(x, c)**2 + 0j)                         # the lower level; analytic for |Im x| <= 1.1
    x, eta, centre = 2 * pi * np.arange(256) / 256, 1.1, -1.1
    real = np.mean(f(x) * np.exp(-1j * x))
    size = max(abs(f(x + 1j * y) - centre).max() for y in np.linspace(-eta, eta, 23))
    line = {s: (f(x + s * 1j * eta) - centre) * np.exp(-1j * (x + s * 1j * eta)) for s in (1, -1)}
    bound = size * exp(-eta)
    assert all(abs(line[s].mean() - real) < 1e-12 for s in line)            # the same coefficient on both lines
    assert 1e-3 < abs(real) <= bound and abs(line[-1]).max() <= bound * (1 + 1e-12)
    assert abs(line[1]).max() > 2 * bound                                   # the other sign bounds nothing
    turn = 0.85 * np.exp(2j * pi * np.arange(256) / 256)                    # a circle around the lower level only
    for at in (0.3, 1.0 - 1.1j, 2.5 + 0.7j):
        H = np.array([[1, 0], [0, -1]]) + coupling(at) * w
        assert abs(f(at) + 1) < 0.85 < abs(-f(at) + 1)
        resolvent = [np.linalg.inv((z - 1) * np.eye(2) - H) for z in turn]
        P = sum(G * z for G, z in zip(resolvent, turn)) / 256               # dz / (2 pi i) = turn / 256
        HP = sum((z - 1) * G * z for G, z in zip(resolvent, turn)) / 256
        assert abs(P @ P - P).max() < 1e-12 and abs(np.trace(P) - 1) < 1e-12
        assert abs(np.trace(HP) - f(at)) < 1e-12                            # with the factor z; without it the trace is 1
        step = 1e-5
        assert abs((f(at, step) - f(at, -step)) / (2 * step) - np.trace(w @ P)) < 1e-8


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


# --- the strip in block form (section 6) ------------------------------------------------------------------------------------------

def finer(at, faces, length, den):
    """Each triangle cut into four at the middles of its edges, all vertices pushed to one length and rounded to multiples of 1/den."""
    def unit(v):
        v = np.array(v, float)
        return v / sqrt(norm2(INVERSE["hcp"], v[None])[0])

    at, out = {i: unit(v) for i, v in at.items()}, []
    for a, b, c in faces:
        m = [tuple(sorted(e, key=str)) for e in ((a, b), (b, c), (c, a))]
        for e in m:
            at[e] = unit(at[e[0]] + at[e[1]])
        out += [(a, m[0], m[2]), (b, m[1], m[0]), (c, m[2], m[1]), tuple(m)]
    return {i: tuple(Fr(round(length * x * den), den) for x in v) for i, v in at.items()}, out


def test_a_finer_list():
    at, faces = finer(*finer(*triangles(), 1, 10**6), 1.024, 48)
    vertices = set(at.values())
    assert len(vertices) == len(at) == 162 and len(faces) == 320 and problem(at, faces, METRIC["hcp"]) is None
    assert all(tuple(-x for x in v) in vertices for v in vertices)
    assert max(form(INVERSE["hcp"], v) for v in vertices) < Fr(10383, 10000)**2
    assert problem(at, faces[1:], METRIC["hcp"]) == "not closed"
    near = {i: tuple(x * Fr(97, 100) for x in v) if i == 1 else v for i, v in at.items()}    # one vertex pulled in: its triangles cut the ball
    assert problem(near, faces, METRIC["hcp"]) == "cuts the ball"


def transpose(M):
    return [list(c) for c in zip(*M)]


def matmul(A, B):
    return [[dot(r, c) for c in zip(*B)] for r in A]


def add(*terms):
    """The sum of c M over the pairs (c, M)."""
    return [[sum(c * M[i][j] for c, M in terms) for j in range(len(terms[0][1][0]))] for i in range(len(terms[0][1]))]


def positive(M, strict):
    """M > 0, or M >= 0, for a symmetric rational matrix: exact elimination."""
    M = [[Fr(x) for x in r] for r in M]
    while M:
        d, row = M[0][0], M[0][1:]
        if d < 0 or d == 0 and (strict or any(row)):
            return False
        M = [[x - (row[i] * y / d if d else 0) for x, y in zip(r[1:], row)] for i, r in enumerate(M[1:])]
    return True


def eye(n):
    return [[Fr(i == j) for j in range(n)] for i in range(n)]


def blocks(s, vertex, drop=()):
    """Gamma, P_0(0), P_0(v), alpha_0, alpha_1, and N, W of (Z30) at one vertex. In drop: terms left out on purpose."""
    z, X, H = s["z"], s["X"], s["H_rat"]
    h, v, rel, t, mu, si, om = (s[i] for i in ("h", "v", "rel", "t", "mu", "sigma", "omega"))
    T, Xt = [form(METRIC["hcp"], w) for w in z], transpose(X)
    G, M = matmul(Xt, X), matmul(Xt, matmul(H, X))
    a1 = si * s["a"] - h / om - rel
    a0 = (1 - si) * s["nu"] - si * s["b"] - mu - v - h * om - rel * t
    R = matmul(Xt, [[(x + t) * y for y in r] for x, r in zip(T, X)])
    lost = (0 if "h2" in drop else h * h) + (0 if "delta" in drop else s["delta"])
    P = [add((mu + w - lost, G), (-1, M), (0 if "rel" in drop else -rel, R)) for w in (0, v)]
    DX = [[dot(w, vertex) * y for y in r] for w, r in zip(z, X)]
    S = matmul(Xt, DX)
    Y = add((1, DX), (-1, matmul(X, matmul(inverse(G), S))))
    W = matmul(transpose(Y), [[4 * y / (a0 + a1 * x) for y in r] for x, r in zip(T, Y)]) if a1 >= 0 and a0 > 0 else None
    return G, P[0], P[1], a0, a1, add((2, S)), W


def strip_problem(s, at, faces, drop=()):
    """None if (C1) to (C7) hold, else the first that does not. (C2) and (C3) are tested on the full matrix, in exact arithmetic."""
    H, X, n = s["H_rat"], s["X"], len(s["z"])
    if problem(at, faces, METRIC["hcp"]):
        return "list"
    if s["omega"] <= 0 or not 0 <= s["sigma"] <= 1 or not positive(matmul(transpose(X), X), True) or not s["mu"] < s["nu"]:
        return "C1"
    P0, Pv, a0, a1 = blocks(s, (0, 0, 0), drop)[1:5]
    T = [[form(METRIC["hcp"], w) * (i == j) for j in range(n)] for i, w in enumerate(s["z"])]
    if not 0 < s["a"] < 1 or not positive(add((1, H), (-s["a"], T), (s["b"] - s["delta"], eye(n))), False):
        return "C2"
    # H + 100 XX' >= nu + delta gives <q, Hq> >= (nu + delta)|q|^2 for q orthogonal to X
    if not positive(add((1, H), (-s["nu"] - s["delta"], eye(n)), (100, matmul(X, transpose(X)))), False):
        return "C3"
    if a1 < 0 or a0 <= 0:
        return "C4"
    if not positive(P0, True):
        return "C5"
    if s["h"] * s["r1_"] >= 1 or "schur" not in drop and s["h"] * s["r1"] + s["v"] * s["r2"] >= 1:
        return "small"
    for vertex in at.values():
        N, W = blocks(s, vertex, drop)[5:]
        if not all(positive(add((s["r1_"], P0), (sign, N)), False) for sign in (1, -1)):
            return "C6"
        if "schur" not in drop and not all(positive(M, False) for M in (add((s["r1"], Pv), (1, N)), add((s["r1"], Pv), (-1, N)), add((s["r2"], Pv), (-1, W)))):
            return "C7"
    return None


def floats(M):
    return np.array(M, float)


def ratio(M, P):
    """The largest |eigenvalue| of M against P > 0."""
    L = np.linalg.inv(np.linalg.cholesky(floats(P)))
    return np.abs(np.linalg.eigvalsh(L @ floats(M) @ L.T)).max()


def model(seed, N, n=7):
    """H = T + a random rational matrix with N deep levels, X the lowest vectors with an error, mixed by a matrix that is not orthogonal."""
    rng = np.random.default_rng(seed)
    z = [tuple(Fr(int(x), 8) for x in rng.integers(-4, 5, 3) * (1 if i < N else 2)) for i in range(n)]
    B = rng.normal(size=(n, n)) * 0.2
    B = B + B.T - np.diag(np.where(np.arange(n) < N, 4.0, 0))
    H = [[Fr(round(64 * B[i, j]), 64) + (form(METRIC["hcp"], z[i]) if i == j else 0) for j in range(n)] for i in range(n)]
    e, V = np.linalg.eigh(floats(H))
    X = (V[:, :N] + 0.01 * rng.normal(size=(n, N))) @ (np.eye(N) + 0.4 * rng.normal(size=(N, N)))
    X = [[Fr(round(256 * x), 256) for x in r] for r in X]
    Q = np.linalg.qr(np.concatenate([floats(X), np.eye(n)], 1))[0][:, N:]
    T = np.diag([float(form(METRIC["hcp"], w)) for w in z])

    def below(M):
        return Fr(int(np.floor(np.linalg.eigvalsh(M)[0] * 1000)) - 1, 1000)

    s = dict(z=z, H_rat=H, X=X, delta=Fr(1, 200), a=Fr(1, 2), h=Fr(1, 50), t=Fr(2), omega=Fr(1), sigma=Fr(1, 5), rel=Fr(0))
    s["nu"] = below(Q.T @ floats(H) @ Q) - s["delta"] - Fr(1, 10)           # room for the penalty 100 XX' in the test of (C3)
    s["b"] = s["delta"] - below(floats(H) - 0.5 * T)
    s["mu"] = Fr(round(16 * (e[N - 1] + e[N])), 32)
    return s, rng


def widest(s, at):
    """The largest v = eta^2 (steps of 1/2000) for these mu, sigma, omega, and r1', r1, r2 for it, rounded up."""
    v, step, best = Fr(0), Fr(1, 4), None
    while step > Fr(1, 2000):
        s["v"] = v + step
        _, P0, Pv, a0, a1, _, _ = blocks(s, (0, 0, 0))
        if a0 > 0 and a1 >= 0 and positive(P0, True):
            r = np.max([[ratio(N, P0), ratio(N, Pv), ratio(W, Pv)] for N, W in (blocks(s, w)[5:] for w in at.values())], 0)
            r = [Fr(int(x * 10**6) + 2, 10**6) for x in r]
            if s["h"] * r[0] < 1 and s["h"] * r[1] + s["v"] * r[2] < 1:
                v, best = s["v"], r
                continue
        step /= 2
    s["v"] = v
    s["r1_"], s["r1"], s["r2"] = best
    return s


def directions(rng, number):
    e = rng.normal(size=(number, 3))
    return e / np.sqrt(norm2(INVERSE["hcp"], e))[:, None]


def levels_left(s, H, x, y, C=0.0):
    """The number of eigenvalues of H(k_0 + x + iy) + C with Re < mu."""
    e = x + 1j * y
    w = np.linalg.eigvals(H + np.diag(2 * floats(s["z"]) @ e + e @ floats(INVERSE["hcp"]) @ e) + C)
    return (w.real < float(s["mu"])).sum()


@pytest.mark.parametrize("N", [2, 3])
@pytest.mark.parametrize("seed", [0, 1])
def test_block_form_is_the_operator_form(N, seed):
    """r1', r1, r2 for columns that are not orthonormal are the norms of direct-strip.md for X Gamma^(-1/2); the list brackets the suprema."""
    s, rng = model(seed, N)
    s.update(v=Fr(1, 20), rel=Fr(1, 200), delta=Fr(0))
    z, T = floats(s["z"]), np.array([float(form(METRIC["hcp"], w)) for w in s["z"]])
    X, H = floats(s["X"]), floats(s["H_rat"])
    h, rel, mu, v, t = (float(s[i]) for i in ("h", "rel", "mu", "v", "t"))
    w, U = np.linalg.eigh(X.T @ X)
    assert abs(w - 1).max() > 0.1                                           # far from orthonormal
    O = X @ U @ np.diag(w**-0.5) @ U.T
    a0, a1 = map(float, blocks(s, (0, 0, 0))[3:5])
    roots = []
    for shift in (0, v):
        d, V = np.linalg.eigh((mu + shift - h * h) * np.eye(N) - O.T @ H @ O - rel * O.T @ np.diag(T + t) @ O)
        roots.append(V @ np.diag(d**-0.5) @ V.T)

    def operator(e):
        G = 2 * (z @ e)[:, None] * O
        q = (G - O @ (O.T @ G)) / np.sqrt(a0 + a1 * T)[:, None]
        return [np.linalg.norm(r @ O.T @ G @ r, 2) for r in roots] + [np.linalg.norm(q @ roots[1], 2)**2]

    def block(e):
        _, P0, Pv, _, _, B, W = blocks(s, e)
        return [ratio(B, P0), ratio(B, Pv), ratio(W, Pv)]

    for e in directions(rng, 5):
        assert np.allclose(operator(e), block([Fr(float(x)) for x in e]), rtol=1e-9)
    listed = np.max([block(v) for v in triangles()[0].values()], 0)
    sup = np.max([operator(e) for e in directions(rng, 2000)], 0)
    long2 = 77 / 48
    assert (sup <= listed).all() and (listed <= 1.02 * sup * [long2**0.5, long2**0.5, long2]).all()


@pytest.mark.parametrize("N", [2, 3])
@pytest.mark.parametrize("rel", [0, Fr(1, 100)])
def test_strip_in_block_form(N, rel):
    """(C1) to (C7) hold in exact arithmetic, and at 99 % of the bound N levels are left of mu, for H = H_rat plus an error of norm delta."""
    at, faces = triangles()
    for seed in (0, 1):
        s, rng = model(seed, N)
        s["rel"] = Fr(rel)
        widest(s, at)
        assert s["v"] > Fr(1, 100) and strip_problem(s, at, faces) is None
        n, w = len(s["z"]), np.sqrt([float(form(METRIC["hcp"], w) + s["t"]) for w in s["z"]])
        eta, h = float(s["v"])**0.5, float(s["h"])
        for x, y in zip(directions(rng, 60), directions(rng, 60)):
            E, C = (B + B.T for B in rng.normal(size=(2, n, n)))
            E *= float(s["delta"]) / np.linalg.norm(E, 2)
            C = float(rel) * np.exp(2j * pi * rng.random()) * w[:, None] * C / np.linalg.norm(C, 2) * w
            assert levels_left(s, floats(s["H_rat"]) + E, h * x, 0.99 * eta * y, 0.99 * C) == N
        for change, answer in (({"nu": s["nu"] + 1}, "C3"), ({"b": s["b"] - 1}, "C2"), ({"r1_": s["r1_"] * Fr(9, 10)}, "C6"), ({"r1": s["r1"] * Fr(9, 10)}, "C7"),
                               ({"r2": s["r2"] * Fr(9, 10)}, "C7"), ({"r2": 1 / s["v"]}, "small"), ({"sigma": Fr(0)}, "C4"), ({"mu": s["nu"]}, "C1"),
                               ({"mu": s["mu"] - 10}, "C5"), ({"omega": Fr(0)}, "C1")):
            assert strip_problem(s | change, at, faces) == answer, change
        assert strip_problem(s, at, faces[1:]) == "list"


def test_a_dropped_term_makes_a_false_claim_pass():
    """Four models in which the conditions without one term accept, with the term refuse, and the claim is false."""
    at, faces = triangles()
    free = dict(z=[(0, 0, 0), (0, 0, 4)], X=[[Fr(1)], [Fr(0)]], H_rat=[[Fr(-1), Fr(0)], [Fr(0), Fr(6)]], a=Fr(1, 2), b=Fr(1), nu=Fr(5), delta=Fr(0),
                h=Fr(1, 50), v=Fr(1, 100), rel=Fr(0), t=Fr(2), mu=Fr(-1), sigma=Fr(1, 2), omega=Fr(1), r1_=Fr(0), r1=Fr(0), r2=Fr(0))
    zero, small = np.zeros(3), Fr(1, 10**4)

    def seen(s, term, H, left, x=zero, y=zero, C=0.0):
        assert strip_problem(s, at, faces, (term,)) is None and strip_problem(s, at, faces) == ("small" if term == "schur" else "C5")
        assert levels_left(s, H, x, y, C) == left != len(s["X"][0])

    # the lowest wave is K = 0, so N, Y and W vanish
    s = free | {"mu": -1 + small}
    seen(s, "h2", floats(s["H_rat"]), 0, x=np.array([0, 0, 0.02 / sqrt(8 / 3)]))    # |x| = h
    s = free | {"h": small, "delta": Fr(1, 50), "mu": Fr(-99, 100), "b": Fr(51, 50)}
    seen(s, "delta", floats(s["H_rat"]) + 0.02 * np.eye(2), 0)
    s = free | {"h": small, "rel": Fr(1, 100), "mu": Fr(-99, 100)}
    seen(s, "rel", floats(s["H_rat"]), 0, C=0.01 * np.diag([2.0, 8.0]))
    # two waves with the same diagonal value, coupled by 1: levels -1 and 1. For |y.K| > 1 both have the real part -|y|^2 < mu = 0.
    s = free | {"z": [(0, 0, 0), (0, 0, 16)], "X": [[Fr(1)], [Fr(-1)]], "H_rat": [[Fr(0), Fr(1)], [Fr(1), Fr(0)]], "a": Fr(1, 100), "b": Fr(3), "nu": Fr(1),
                "h": Fr(1, 10**5), "mu": Fr(0), "sigma": Fr(1, 20), "v": Fr(1, 50), "r1_": Fr(40), "r1": Fr(40), "r2": Fr(1000)}
    assert max(ratio(blocks(s, v)[6], blocks(s, v)[2]) for v in at.values()) * float(s["v"]) > 1    # no r_2 would do
    seen(s, "schur", floats(s["H_rat"]), 2, y=np.array([0, 0, 0.99 * sqrt(0.02) / sqrt(8 / 3)]))
