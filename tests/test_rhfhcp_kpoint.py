"""The formulas of experiments/rhfhcp/kpoint.py that are new against the cubic checkers: lattice, structure factor, symmetry, Schur test, (3)'."""
import importlib.util
from fractions import Fraction as Fr
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("flint")
PATH = Path(__file__).resolve().parents[1] / "experiments" / "rhfhcp" / "kpoint.py"
spec = importlib.util.spec_from_file_location("rhfhcp_kpoint", PATH)
kp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kp)

A = 7.4 / 2**0.5
CELL = A * np.array([[1, 0, 0], [-0.5, 3**0.5 / 2, 0], [0, 0, (8 / 3)**0.5]])
DUAL = 2 * np.pi * np.linalg.inv(CELL).T
UNIT = (2 * np.pi / A)**2
SITE = np.array([1 / 3, 2 / 3, 1 / 4])


@pytest.fixture(scope="module")
def pot():
    """A small cutoff, and a density that is not the right one: the bounds do not ask for that."""
    reps = [(1, 0, 0), (1, 0, 1), (2, -1, 0)]
    G = np.array(reps)
    rep, _, zero = kp.symmetry(G)
    assert not zero.any()
    return kp.Potential({tuple(g): x for g, x in zip(rep.tolist(), (Fr(-1, 3), Fr(1, 5), Fr(1, 7)))}, g2=20, far=None)


def test_norm_and_volume(pot):
    G = np.random.default_rng(0).integers(-20, 21, (200, 3))
    for j, m in (((0, 0, 0), 12), kp.grid_point((13, 7, 5)), kp.grid_point((-20, 3, 11))):
        exact = kp.norm(G, j, m) / m**2 * UNIT
        assert np.allclose(exact, (((G + np.array(j) / m) @ DUAL)**2).sum(1), rtol=1e-12)
    assert abs(float(pot.unit) / UNIT - 1) < 1e-14 and abs(float(pot.omega) / abs(np.linalg.det(CELL)) - 1) < 1e-14


def test_lists_are_complete():
    """Against a much larger box, by floats; and a list with one wave missing or replaced is refused."""
    n = np.stack(np.meshgrid(*[np.arange(-14, 15)] * 3, indexing="ij"), -1).reshape(-1, 3)
    for point in ((0, 0, 0), (10, 10, 0), (13, 7, 5), (-20, 20, 12)):
        j, m = kp.grid_point(point)
        G, t = kp.HCP.waves(j, m, Fr(401, 10))
        size = (((n + np.array(j) / m) @ DUAL)**2).sum(1) / UNIT
        assert set(map(tuple, G.tolist())) == set(map(tuple, n[size <= 40.1].tolist())) and abs(size - 40.1).min() > 1e-9
        assert kp.HCP.count(j, m, Fr(401, 10)) == len(G)
        with pytest.raises(kp.NotProven, match="not complete"):
            kp.HCP.check_list(G[1:], t[1:], j, m, Fr(401, 10))
        with pytest.raises(kp.NotProven, match="repeated"):
            kp.HCP.check_list(G[[0, *range(len(G) - 1)]], t[[0, *range(len(G) - 1)]], j, m, Fr(401, 10))
    with pytest.raises(kp.NotProven):
        kp.HCP.waves((0, 0, 1), 41, 5)                                         # 12 does not divide m
    with pytest.raises(kp.NotProven, match="64 bits"):
        kp.HCP.fits(2**40, (0, 0, 0), 12)


def test_structure_factor_and_symmetry():
    G = kp.HCP.waves((0, 0, 0), 12, 60)[0][1:]
    S = kp.structure(G) @ [1, 3**0.5]
    assert np.allclose(S, 2 * np.cos(2 * np.pi * (G @ SITE)), atol=1e-12)
    assert len(kp.GROUP) == 24
    t = kp.norm(G, (0, 0, 0), 12)
    for M, flip in kp.GROUP:
        assert (kp.norm(G @ M, (0, 0, 0), 12) == t).all()
        assert np.allclose(kp.structure(G @ M) @ [1, 3**0.5], S * (1 - 2 * (flip * (G[:, 2] % 2))), atol=1e-12)
    rep, sign, zero = kp.symmetry(G)
    assert zero[(G == (0, 0, 1)).all(1)].all() and np.allclose(kp.structure(rep) @ [1, 3**0.5] * sign, S, atol=1e-12)


def dense(pot, cut, kinetic=1.0, j=(0, 0, 0), m=12):
    G, t = kp.HCP.waves(j, m, cut)
    box = kp.block.Box(kp.HCP, 2 * G, pot.G)
    at = box.at(G)
    return G, t, box.table(pot.G, pot.W / 2.0**kp.WBITS)[at[:, None] - at[None] + box.zero] + np.diag(kinetic * t / m**2)


def test_potential_and_products(pot):
    """W_G from its definition, and H X against a dense matrix."""
    G = np.array([[1, 0, 1]])
    g = float((G @ DUAL @ (G @ DUAL).T)[0, 0])
    x, (c1, c2) = g * 0.04, (-9.11202340, 1.69836797)
    v = 2 * np.exp(-x / 2) / 202.612 * (-8 * np.pi / g + (2 * np.pi)**1.5 * 0.008 * (c1 + c2 * (3 - x)))         # Ry; Z = 2, r = 0.2
    rep, sign, _ = kp.symmetry(G)
    rho = float(pot.rho[tuple(rep[0].tolist())]) * sign[0]
    want = v * 2 * np.cos(2 * np.pi * (G @ SITE)[0]) + 8 * np.pi / 202.612 * rho / g
    assert abs(pot.W[(pot.G == G).all(1)][0] / 2.0**kp.WBITS * float(pot.unit) - want) < 1e-9
    j, m = kp.grid_point((13, 7, 5))
    small, _ = kp.HCP.waves(j, m, 4)
    X = np.random.default_rng(1).integers(-1000, 1000, (len(small), 2))
    G, t, v, y = kp.products(pot, kp.HCP, j, m, small, X)
    full, _, H = dense(pot, 60, j=j, m=m)                                      # holds the reach of W from the small list
    place = {tuple(g): i for i, g in enumerate(full.tolist())}
    assert (t == kp.norm(G, j, m)).all()
    padded = np.zeros((len(full), 2))
    padded[[place[tuple(g)] for g in small.tolist()]] = X
    got = np.zeros((len(full), 2))
    got[[place[tuple(g)] for g in G.tolist()]] = (y / (m * m * 2**kp.WBITS)).astype(float)
    assert np.allclose(got, H @ padded, atol=1e-7)


def lowest(pot, slope, trial, count=2):
    G, _, H = dense(pot, trial, slope)
    e, U = np.linalg.eigh(H)
    return np.rint(U[:, :count] * 2.0**kp.VBITS).astype(np.int64), e


def test_kinetic(pot):
    """(3)' on a small operator: b is above the true value and close to it; false or impossible claims are refused."""
    X, e = lowest(pot, 0.7, 60)
    options = dict(E=16, F=60, floor=Fr(round((e[0] * 0.2 + e[2] * 0.8) * 1000), 1000), c=2, s=2, part="0.1", trial=60)
    out = kp.kinetic(pot, "0.3", X, **options)
    b, true = float(out["b"]), -e[0] * float(pot.unit)
    G, t, H = dense(pot, 160, 0.7)                                             # holds the reach of W from the trial vectors; no eigenvalues needed
    inside = t <= 60 * 144
    vectors = np.linalg.eigh(H[np.ix_(inside, inside)])[1][:, :2]
    rest = ((H[np.ix_(~inside, inside)] @ vectors)**2).sum()                  # residual of the exact Ritz vectors: only beyond the trial cutoff
    loss = rest / (float(options["floor"]) - e[0]) * float(pot.unit)
    assert 1e-3 < loss < 1e-2 and abs(b - (true + loss)) < 1e-6 and true <= b  # b = Ritz value + Temple term, and nothing else
    with pytest.raises(kp.NotProven, match="not proven, only"):
        kp.kinetic(pot, "0.3", X, **options, claim=str(round(true - 1e-4, 9)))
    with pytest.raises(kp.NotProven):
        kp.kinetic(pot, "0.3", X[:, :1], **options)                            # the second state is below nu'
    with pytest.raises(kp.NotProven):
        kp.kinetic(pot, "0.3", X, **{**options, "floor": Fr(round((e[2] + 0.02) * 1000), 1000)})
    with pytest.raises(kp.NotProven, match="lower bound of the Ritz values"):
        kp.kinetic(pot, "0.3", X, **{**options, "floor": Fr(round((e[0] - 0.02) * 1000), 1000)})


def test_schur_bound(pot):
    """-diag(r) lies below W on a large piece of Q, and r beyond F is an upper bound for the row sums there."""
    F, n = 30, len(kp.HCP.waves((0, 0, 0), 12, 8)[0])
    G, t = kp.HCP.waves((0, 0, 0), 12, F)
    p = np.rint(2.0**20 * (t[n] / t[n:])).astype(np.int64)
    r, far = kp.off_diagonal(pot, G, t, 12, n, F, p, int(p[-1]))
    big, tb, W = dense(pot, 90, 0.0)
    W, tb = W[n:, n:], tb[n:]
    weights = np.where(tb <= F * 144, np.concatenate([p, np.zeros(len(tb) - len(p), int)]), p[-1])
    sums = np.abs(W) @ weights / weights
    bound = np.concatenate([np.array(r, float), np.full(len(tb) - len(p), float(far))]) / 2.0**kp.RBITS
    assert (sums <= bound).all() and (big[:n + len(p)] == G).all()
    assert np.linalg.eigvalsh(W + np.diag(bound))[0] >= 0


def test_schur_bound_needs_a_python_integer():
    """Two coefficients of 8u and all weights 2^20: the sum beyond F is 2^52, and 2^52 * 2^12 is 0 in 64 bits. As a numpy integer `last` made the bound 0."""
    orbits = kp.Potential({}, g2=2, far=None).orbits
    pot = kp.Potential({}, g2=2, far=None, rational=[8 * 2**kp.WBITS * (G[:2] == (0, 0) and abs(G[2]) == 2) for G in orbits])
    assert np.count_nonzero(pot.W) == 2
    n, (G, t) = len(kp.HCP.waves((0, 0, 0), 12, 4)[0]), kp.HCP.waves((0, 0, 0), 12, 12)
    p = np.full(len(G) - n, 2**20, np.int64)
    assert kp.off_diagonal(pot, G, t, 12, n, 12, p, 2**20)[1] == 16 * 2**kp.RBITS
    with pytest.raises(kp.NotProven, match="Python integer"):
        kp.off_diagonal(pot, G, t, 12, n, 12, p, p[-1])


def test_block_check(pot):
    """A small operator with two levels below a gap: the enclosure holds the eigenvalues of the dense matrix, and only two fit."""
    j, m = kp.grid_point((3, 2, 1))
    G, _, H = dense(pot, 60, j=j, m=m)
    e, U = np.linalg.eigh(H)
    u, X = float(pot.unit), np.rint(U[:, :2] * 2.0**kp.VBITS).astype(np.int64)
    b = [(a, str(round(-lowest(pot, 1 - float(a), 60)[1][0] * u + 0.01, 4))) for a in ("0.3", "0.7")]
    options = dict(trial=60, pairs=b, nu=str(round((0.4 * e[1] + 0.6 * e[2]) * u, 4)), U=str(round((0.8 * e[1] + 0.2 * e[2]) * u, 4)), c=2, E=25, F=60)
    out = kp.block.check(pot, kp.HCP, j, m, X, **options)
    low, high = float(out["l"]), float(out["ubar"])
    assert low <= e[:2].sum() * u <= high + 1e-9 and high - low < 1e-3 and out["N"] == 2
    with pytest.raises(kp.NotProven):
        kp.block.check(pot, kp.HCP, j, m, X[:, :1], **options)
