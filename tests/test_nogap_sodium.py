"""experiments/nogap_sodium: both ends of the sodium energy against a larger basis of another program, free electrons and Mathieu's equation,
where the answer is known, and inputs that must be refused or must cost something."""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, arb_mat, ctx
from plain_imports import PlainImports
from scipy.linalg import eigh
from scipy.special import mathieu_a, mathieu_b

HERE = Path(__file__).parents[1] / "experiments" / "nogap_sodium"
PROGRAMS = PlainImports(HERE, HERE.parent / "nogap_float")
with PROGRAMS:
    import certificate as cert
    import nogap
    import residual
    import sodium as s

POINTS = [((0, 0, 0), 4), ((2, 1, 1), 4), ((7, 5, 2), 16)]
FLOOR = 0.55
WIDE = 70.0         # Ry, the cutoff of the other program; the block of the certificate has 40


@pytest.fixture(autouse=True)
def programs():
    with PROGRAMS:
        ctx.prec = s.PREC
        yield


@pytest.fixture(scope="module")
def na():
    with PROGRAMS:
        ctx.prec = s.PREC
        return s.Sodium(s.read_sigma(HERE / "sigma.json"))


@pytest.fixture(scope="module")
def wide(na):
    """{(K, L): (H in the larger basis, positions of our waves in it)}, H from ../nogap_float with our sigma."""
    with PROGRAMS:
        c = nogap.crystal("na", WIDE)
        u = 2 * np.pi / (4.2906 / nogap.BOHR)
        table = {t: float(x) for t, x in na.sigma.table().items()}
        n = np.stack(np.meshgrid(*[np.fft.fftfreq(x, 1 / x).round().astype(int) for x in c.shape], indexing="ij"), -1).reshape(-1, 3)
        m = np.sort(abs(np.rint(n @ c.B / u).astype(int)), axis=1)[:, ::-1]
        c.rho = np.array([table.get(tuple(x), 0.0) for x in m.tolist()]).reshape(c.shape)
        out = {}
        for K, L in POINTS:
            k = np.array(K) * u / L @ np.linalg.inv(c.B)
            n, _ = c.ball(c.ecut, k)
            row = {tuple(x): i for i, x in enumerate(np.rint(n @ c.B / u).astype(int).tolist())}
            out[K, L] = nogap.hamiltonian(c, n, k), [row[tuple(x)] for x in na.block(K, L)[0].tolist()]
        return out


@pytest.fixture(scope="module")
def solved(na):
    """{(K, L): (matrices, Y, alpha, low)}"""
    with PROGRAMS:
        ctx.prec = s.PREC
        out = {}
        for K, L in POINTS:
            x = residual.matrices(na, K, L)
            out[K, L] = x, *na.levels(x["F"], FLOOR)
        return out


# --- one k-point ------------------------------------------------------------------------------------------------------------------------

def test_levels_lie_around_those_of_a_larger_basis(na, wide, solved):
    """The larger basis gives upper values, so low_i <= e_i. It is nearly complete, so the ends are close to it on both sides."""
    for key, (H, at) in wide.items():
        x, Y, alpha, low = solved[key]
        e = eigh(H, eigvals_only=True, subset_by_index=[0, len(low)])
        _, up, _, _ = na.occupied(Y, x["H"], x["diff"])
        assert all(a <= b + 1e-10 for a, b in zip(low, e)) and e[len(low)] > alpha
        assert all(b <= a + 1e-10 for a, b in zip(up, e))
        assert max(a - b for a, b in zip(up, low)) < 2e-5


def test_bound_of_the_residual(wide, solved):
    """R*R <= B in matrix order, with R on the larger basis; B is not far off; B without the waves outside the block is too small."""
    for key, (H, at) in wide.items():
        x, Y, *_ = solved[key]
        big = np.zeros((len(H), Y.shape[1]))
        big[at] = np.linalg.qr(Y)[0]
        HY = H @ big
        R = HY - big @ (big.T @ HY)
        true, B = R.T @ R, residual.square(x, Y)
        turn = np.linalg.lstsq(Y, big[at], rcond=None)[0]
        bound = turn.T @ B.M @ turn
        assert np.linalg.eigvalsh(bound - true)[0] >= -1e-12 - 2 * B.e
        assert np.trace(bound) <= 10 * np.trace(true) + 2e-5
        inside = bound - turn.T @ residual.outside(x, s.Mat(Y)).M @ turn
        assert np.linalg.eigvalsh(inside - true)[0] < -1e-9


def test_gram_matrix_of_all_waves(na):
    """P*P summed to |q|^2 <= 330 Ry is below the bound at each k. The overlaps of one atom alone are not a bound."""
    above = np.array([[float(na.gram[i, j].mid()) for j in range(5)] for i in range(5)])
    own = np.array([[float(x) for x in row[:5]] for row in s.cv.gram(s.ATOM)[:5]])
    worst = np.inf
    for K, L in POINTS:
        q = L * s.dual(550) + np.array(K)
        n2 = (q * q).sum(1).tolist()
        P = np.array([[float(x.mid()) for x in row] for row in s.rows(q.tolist(), n2, L)])
        assert np.linalg.eigvalsh(above - P.T @ P)[0] > -1e-12
        worst = min(worst, np.linalg.eigvalsh(own - P.T @ P)[0])
    assert worst < -1e-6


def test_symmetric_points_give_the_same_record(na, solved):
    _, _, alpha, low = solved[(2, 1, 1), 4]
    a, b = (na.point(K, 4, FLOOR) for K in ((2, 1, 1), (-1, 2, 1)))
    assert np.allclose(a["low"], b["low"], atol=1e-7) and np.allclose(a["up"], b["up"], atol=1e-10)
    assert np.allclose(a["dens"][0], b["dens"][0], atol=1e-10) and np.allclose(a["low"], low, atol=1e-12)
    assert abs(sum(a["dens"][0][:1]) - 1) < 1e-12


def test_a_false_threshold_is_refused(na, solved):
    """F - alpha + T T^T > 0 fails if T misses one level below alpha, or if alpha is raised above the next level."""
    x, Y, alpha, low = solved[(2, 1, 1), 4]
    e, U = eigh((x["F"].M + x["F"].M.T) / 2, subset_by_index=[0, len(low)])
    a = float(np.float32(alpha))
    T = U * np.sqrt(np.maximum(a - e, 0) + s.SLACK)
    assert na.holds(x["F"], a, T[:, :len(low)])
    assert not na.holds(x["F"], a, T[:, 1:len(low)])
    assert not na.holds(x["F"], float(e[-1]) + 1e-3, T[:, :len(low)])
    with pytest.raises(s.Bad, match="TOP"):
        na.holds(x["F"], 2.5, T)


def test_columns_that_are_not_normalised(na, solved):
    x, Y, *_ = solved[(0, 0, 0), 4]
    with pytest.raises(s.Bad, match="orthonormal"):
        na.occupied(1.5 * Y, x["H"], x["diff"])
    with pytest.raises(s.Bad, match="orthonormal"):
        residual.window(x, 1.5 * Y, 0.4, 0.1)
    good, off = (na.occupied(f * Y, x["H"], x["diff"]) for f in (1.0, 0.9999))
    assert off[1][0] > good[1][0] + 1e-5 and off[3][0] > good[3][0] + 1e-5        # 0.9999 alone would lower the energy
    assert off[1][0] >= 0.9999**2 * good[1][0]


# --- Lemma 3 and Lemma 1 where the answer is known ------------------------------------------------------------------------------------------

def made_up(shift, tilt=1e-3, n=12):
    """H with the levels 0, 1 + shift, 3, 4, ..., nothing outside the block, and two columns turned by about `tilt`."""
    rng = np.random.default_rng(5)
    Q = np.linalg.qr(rng.normal(size=(n, n)))[0]
    e = np.array([0, 1 + shift, *range(3, n + 1)], float)
    zero = s.Mat(np.zeros((n, n)))
    x = dict(H=s.Mat(Q @ np.diag(e) @ Q.T, 1e-13), E=zero, h=s.Mat(np.eye(5)), P=arb_mat(n, 5), missing=arb_mat(5, 5))
    Y = np.linalg.qr(Q[:, :2] + tilt * rng.normal(size=(n, 2)))[0]
    return x, Y, e


@pytest.mark.parametrize("shift", [0.0, 1e-9, -1e-9, 1e-4, -1e-4])
def test_a_level_at_nu(shift):
    """nu = 1. The trace of (H - nu)_- is 1 + max(-shift, 0)."""
    x, Y, e = made_up(shift)
    true = np.maximum(1 - e, 0).sum()
    W = np.linalg.qr(Y, mode="complete")[0][:, 2:]
    c0 = np.linalg.eigvalsh(W.T @ x["H"].M @ W)[0] - 1 - 1e-9
    bound, size = residual.window(x, Y, 1.0, c0)
    assert true - 1e-12 <= bound <= true + 1e-3 and size < 1e-3
    assert residual.window(x, Y, 1.0, 1e6)[0] < true - 1e-6               # a false c0 gives a false bound
    with pytest.raises(s.Bad, match="c0 > 0"):
        residual.window(x, Y, 1.0, -0.1)
    with pytest.raises(s.Bad, match="c0 > 0"):
        residual.window(x, Y, 1.0, 0.0)


def mathieu(M, q=0.8, scale=0.3):
    """scale (-d^2/dx^2 + 2 q cos 2x) on period pi, in the waves |m| <= M, with the coupling to all other waves in E and in c."""
    m = np.arange(-M, M + 1)
    v = scale * q * (abs(m[:, None] - m[None]) == 1)
    E = np.diag((scale * q)**2 * (abs(m) == M))
    H = s.Mat(np.diag(scale * 4.0 * m**2) + v, 1e-13)
    c = scale * 4 * (M + 1)**2 - 2 * scale * q - float(s.TOP)
    x = dict(H=H, E=s.Mat(E, 1e-15), h=s.Mat(np.eye(5)), P=arb_mat(len(m), 5), missing=arb_mat(5, 5))
    me = SimpleNamespace(pot=SimpleNamespace(tau=arb(0)))
    me.holds = lambda *a: s.Sodium.holds(me, *a)
    return me, x, x["H"] + x["E"].times(arb(-1 / c)), [scale * float(a) for a in (mathieu_a(0, q), mathieu_b(2, q), mathieu_a(2, q))]


@pytest.mark.parametrize("M", [2, 3, 6])
def test_mathieu(M):
    """An operator with infinitely many waves and known levels. Both ways to the lower end hold, and the truncated matrix alone does not."""
    me, x, F, true = mathieu(M)
    Y, alpha, low = s.Sodium.levels(me, F, 0.5)
    assert len(low) == 1 and true[0] - (0.01 if M == 2 else 1e-4) < low[0] < true[0] and alpha < true[1]
    nu = 0.4
    bound, _ = residual.window(x, Y, nu, alpha - nu - 1e-15)
    assert nu - true[0] - 1e-13 < bound < nu - true[0] + (0.02 if M == 2 else 1e-3)
    if M == 2:
        assert np.linalg.eigvalsh(x["H"].M)[0] > true[0] + 1e-9            # so these levels are no lower bounds
        no_tail = residual.window(x | dict(E=s.Mat(0 * x["E"].M)), np.linalg.eigh(x["H"].M)[1][:, :1], nu, alpha - nu)[0]
        assert no_tail < nu - true[0] - 1e-9


# --- grid and assembly -----------------------------------------------------------------------------------------------------------------------

def test_orbits_by_hand():
    def key(K, L):
        """The class of K modulo L times the lattice of even triples."""
        x, y, z = K
        return x % L, y % L, (z - L * (x // L + y // L)) % (2 * L)
    for L in (1, 2, 3, 4, 5, 6):
        found = {}
        for K, n in s.orbits(L):
            orbit = {key([sign[i] * K[p[i]] for i in range(3)], L) for p, sign in s.OPERATIONS}
            assert len(orbit) == n and not orbit & set(found), (L, K)
            found |= dict.fromkeys(orbit)
        assert len(found) == L**3
    assert [len(s.orbits(L)) for L in (4, 8, 16)] == [8, 29, 145]        # as in ../nogap_float


def free(L, c2=0, mesh=None, move=0.0):
    """Free electrons, one per cell: levels |G + K/L|^2, sigma uniform. Then E = 3/5 k_F^2 with k_F^3 = 3 pi^2 / Omega."""
    u2, waves = float(s.unit().mid())**2, s.dual(20)
    points = []
    for K, n in s.orbits(L):
        e = np.sort(u2 * ((waves + np.array(K) / L)**2).sum(1))
        e = e[e < 3]
        points.append((dict(K=K, low=[float(x) - 1e-12 for x in e], up=[float(x) + 1e-12 + move for x in e], err=[0.0] * len(e), alpha=2.9,
                            dens=[[1.0, 0.0]] * len(e)), n))
    names = [(0, 0, 0), (1, 1, 0)]
    return cert.assemble(points, L, s.Sigma([list(t) for t in names], [2**48, 0]), names, c2, mesh)


KINETIC = 0.6 * (3 * math.pi**2 / float(2 * s.A**3 / 4))**(2 / 3)


@pytest.mark.parametrize("L", [1, 2, 4, 8, 16])
def test_free_electrons(L):
    r = free(L)
    for x in r["below"].values():
        assert "failed" in x or x["lower"] <= KINETIC
    assert r["lower"] <= KINETIC <= r["upper"] and r["width"] < 1.3 / L**2
    assert r["above"]["upper"] >= r["above"]["grid"] + float(s.mesh(L)[2].mid()) - 1e-12


def test_free_electrons_need_the_cells():
    """Without the loss at the cells each end is false on some grid; with the sign of S changed nothing is claimed; with a larger C2 the interval grows."""
    r = free(4)
    assert free(4, mesh=tuple(x / 1000 for x in s.mesh(4)))["lower"] > KINETIC + 5e-3
    assert free(1, mesh=tuple(x / 1000 for x in s.mesh(1)))["upper"] < KINETIC - 0.1
    with pytest.raises(s.Bad, match="S_max"):
        free(4, mesh=tuple(-x for x in s.mesh(4)))
    assert free(4, c2=s.C2)["width"] > r["width"]
    assert free(4, move=1e-3)["upper"] > r["upper"] + 9e-4
    with pytest.raises(s.Bad, match="lower bounds of levels"):
        free(4, move=-1e-3)


def test_theorem_2_needs_the_count():
    """One threshold below nu + c S_max takes Theorem 2 away from the whole grid; one below nu takes everything."""
    L, mesh = 4, s.mesh(4)
    record = dict(low=[0.1, 0.5], alpha=0.5)
    points = [(record, L**3 - 1), (record | dict(alpha=0.3 + float(mesh[1].mid()) / 2), 1)]
    out = cert.lower_end(points, L, arb(1), arb(0), mesh, nu=0.3)
    assert "failed" in out["Theorem 2"] and "lower" in out["Theorem 1"]
    with pytest.raises(s.Bad, match="nu <= alpha"):
        cert.lower_end(points, L, arb(1), arb(0), mesh, nu=0.45)


def test_occupations_are_exact():
    f = cert.fill([(dict(up=[0.1, 0.4]), 1), (dict(up=[0.2, 0.3]), 7)], 2)
    assert f == {(0, 0): 1, (1, 0): Fr(3, 7)}
    with pytest.raises(s.Bad, match="electrons"):
        cert.fill([(dict(up=[0.1]), 1), (dict(up=[]), 7)], 2)


# --- inputs that must be refused ----------------------------------------------------------------------------------------------------------------

def changed(change):
    data = json.loads((HERE / "sigma.json").read_text())
    change(data["stars"])
    return data


@pytest.mark.parametrize("change, why", [
    (lambda x: x[0].__setitem__(3, x[0][3] + 1), "electrons"),
    (lambda x: x[0].__setitem__(3, 2 * x[0][3]), "electrons"),
    (lambda x: x.pop(2), "complete list"),
    (lambda x: x.insert(2, [0, 1, 1, 5]), "complete list"),              # a second value for a part of the star of (1, 1, 0)
    (lambda x: x[1].__setitem__(0, -1), "complete list"),
    (lambda x: x[3].__setitem__(3, 0.5), "integers"),
])
def test_wrong_densities(tmp_path, change, why):
    (tmp_path / "sigma.json").write_text(json.dumps(changed(change)))
    r = cert.run(2, tmp_path / "sigma.json", folder=tmp_path)
    assert r["verdict"] == "UNKNOWN" and why in r["reason"] and "lower" not in r


def test_wrong_parameters(tmp_path):
    assert "C2" in cert.run(2, c2=Fr("1.38"), folder=tmp_path)["reason"]
    small = cert.run(2, cut=12, folder=tmp_path)                         # V_nl outside the block is too large for this eta
    assert small["verdict"] == "UNKNOWN" and "c > 0" in small["reason"] and "lower" not in small


def test_another_density_gives_a_wider_interval_around_the_same_energy(tmp_path):
    """Any sigma of the right form gives valid ends. One that is further from the density of the state costs width at the upper end."""
    (tmp_path / "sigma.json").write_text(json.dumps(changed(lambda x: x[1].__setitem__(3, x[1][3] + 2**43))))
    a, b = cert.run(2, folder=tmp_path), cert.run(2, tmp_path / "sigma.json", folder=tmp_path)
    assert a["verdict"] == b["verdict"] == "PROVED"
    assert max(a["lower"], b["lower"]) < min(a["upper"], b["upper"])
    assert b["above"]["density"] > a["above"]["density"] + 1e-4


def test_a_stopped_run_goes_on(tmp_path, monkeypatch, na):
    path, calls = tmp_path / "L2.jsonl", []

    def point(K, L, floor):
        calls.append(K)
        return dict(K=list(K), value=sum(K) / 3)
    fake = SimpleNamespace(point=point)
    first = cert.collect(fake, 2, 0.5, path)
    path.write_text(path.read_text()[:-9])                                # the last line is cut
    assert cert.collect(fake, 2, 0.5, path) == first and len(calls) == len(first) + 1
    assert cert.collect(fake, 2, 0.5, path) == first and len(calls) == len(first) + 1


# --- saved results --------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("L", [2, 4, 8, 16, 32])
def test_saved_results(L):
    """The two ends again from the saved levels, in floats and with the formulas written out here."""
    r = json.loads((HERE / "results" / f"L{L}.json").read_text())
    assert r["verdict"] == "PROVED" and sum(p["size"] for p in r["points"]) == L**3
    b2 = (4 * math.pi / (4.2906 / 0.529177210903) / L)**2
    c, t = 1 + 1.38603 / 2, r["below"]["Theorem 2"]
    nu, edge = t["nu"], t["nu"] + c * b2 / 4
    trace = sum(p["size"] * sum(nu - e for e in p["low"] if e < nu) for p in r["points"]) / L**3
    count = sum(p["size"] * sum(e < edge for e in p["low"]) for p in r["points"]) / L**3
    assert all(p["alpha"] >= edge for p in r["points"])
    lower = nu - r["hartree"] - 2 * trace - 2 * c * b2 / 6 * count
    left, energy = Fr(L**3, 2), 0.0
    for e, n in sorted((e, p["size"]) for p in r["points"] for e in p["up"]):
        f = min(left, n)
        energy, left = energy + 2 * float(f) * e / L**3, left - f
    upper = energy - r["hartree"] + r["above"]["density"] + c * 3 * b2 / 32
    assert abs(lower - r["lower"]) < 1e-10 and abs(upper - r["upper"]) < 1e-10 and r["lower"] < r["upper"]


def test_the_grids_agree():
    """Every pair of ends holds for one energy."""
    ends = [json.loads((HERE / "results" / f"L{L}.json").read_text()) for L in (2, 4, 8, 16, 32)]
    assert max(r["lower"] for r in ends) < min(r["upper"] for r in ends)
    assert all(a["width"] > 3 * b["width"] for a, b in zip(ends, ends[1:]))


def test_one_saved_point_again(na):
    r = json.loads((HERE / "results" / "L32.json").read_text())
    p = r["points"][500]
    new = na.point(tuple(p["K"]), 32, 0.47 + (1 + 1.38603 / 2) * float(s.mesh(32)[1].mid()))
    assert np.allclose(new["low"], p["low"], atol=1e-9) and np.allclose(new["up"], p["up"], atol=1e-10)
