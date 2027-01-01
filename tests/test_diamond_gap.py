"""The gap check of diamond (experiments/diamond_gap): the sign of each operation in exact integers, the trial file, the model against an independent
float program, a coarse run, and errors made on purpose."""
import dataclasses
import hashlib
import json
import math
from fractions import Fraction as Fr
from itertools import permutations, product
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx
from plain_imports import PlainImports
from scipy.integrate import quad
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments" / "diamond_gap"
TRIAL, RECORD = HERE / "trial.xz", HERE / "record.json"

with PlainImports(HERE):
    import diamond_gap as dg
    import diamond_model as dm
    import float_levels as fl
    import make_diamond as make
Bad, ball = dm.Bad, dm.ball
U = 2 * math.pi / (3.566810 / 0.529177210903)


@pytest.fixture(autouse=True)
def precision():
    with ctx.workprec(128):
        yield


# --- the sign: exact integers, phases in eighths of a turn -------------------------------------------------------------------------------------

# cos(pi s / 4) = a + b / sqrt(2), as the pair (a, b)
COS = np.array([(1, 0), (0, 1), (0, 0), (0, -1), (-1, 0), (0, -1), (0, 0), (0, 1)])
OPERATIONS = []
for _p in permutations(range(3)):
    for _signs in product((1, -1), repeat=3):
        _T = np.zeros((3, 3), int)
        _T[_p, range(3)] = _signs                                            # (m T)_j = sign_j m_(p_j)
        OPERATIONS.append(_T)
BOX = np.array([m for m in product(range(-18, 19), repeat=3) if len({x % 2 for x in m}) == 1 and sum(x * x for x in m) <= 300])


def c(m):
    return COS[m.sum(-1) % 8]


def d(m):
    return COS[(m.sum(-1) - 2) % 8]


def chi(T, m):
    """The formula of the note: E is the set N of components of m that change sign, or its complement if |N| is odd."""
    N = np.array([T[i].sum() < 0 for i in range(3)])
    E = N if N.sum() % 2 == 0 else ~N
    half, rest = np.divmod(m[:, E].sum(1), 2)
    assert not rest.any()
    return 1 - 2 * (half % 2)


def delta(T):
    return round(np.linalg.det(np.abs(T)) * np.linalg.det(T))


def test_cos_and_sin_go_to_themselves_up_to_one_sign():
    """Lemma D1."""
    assert len(OPERATIONS) == 48 and len(BOX) > 5000
    for T in OPERATIONS:
        x = chi(T, BOX)[:, None]
        assert (c(BOX @ T) == x * c(BOX)).all() and (d(BOX @ T) == delta(T) * x * d(BOX)).all()


def test_the_sign_is_that_of_a_translation():
    """The sketch of the task: T takes the atoms to atoms up to a translation t with G.t in pi Z, and chi = exp(i G.t). In eighths: atoms +-(1,1,1)/8."""
    atoms = np.array([[1, 1, 1], [-1, -1, -1]])
    for T in OPERATIONS:
        image = atoms @ T.T                                                  # (m T).r = m.(T r)
        t = image[0] - atoms[0 if delta(T) == 1 else 1]                      # in eighths of a
        phase = BOX @ t                                                      # G.t = 2 pi phase / 8
        assert not (phase % 4).any() and (1 - 2 * ((phase // 4) % 2) == chi(T, BOX)).all()
        assert not ((BOX @ (image[1] - atoms[1 if delta(T) == 1 else 0]) - phase) % 8).any()


def test_the_sign_is_a_character_and_a_cocycle():
    m = BOX[(BOX**2).sum(1) <= 40]
    for T in OPERATIONS:
        x = chi(T, m)
        pairs = (m[:, None] + m[None]).reshape(-1, 3)
        assert (chi(T, pairs).reshape(len(m), -1) == x[:, None] * x[None]).all()
        for S in OPERATIONS:
            assert (chi(T @ S, BOX) == chi(T, BOX) * chi(S, BOX @ T)).all()


def test_which_stars_must_vanish():
    """Killed: an operation that fixes m has sign -1. Lemma D2 says which; 200 is killed and 222 is not."""
    dead = np.zeros(len(BOX), bool)
    for T in OPERATIONS:
        dead |= (BOX @ T == BOX).all(1) & (chi(T, BOX) == -1)
    assert (dead == dm.killed(np.abs(BOX))).all()
    found = {tuple(sorted(map(abs, m), reverse=True)) for m in BOX[dead].tolist()}
    assert {(2, 0, 0), (4, 2, 0)} < found and not {(2, 2, 2), (6, 2, 2), (4, 4, 2), (1, 1, 1), (2, 2, 0)} & found
    assert not c(np.array([[2, 2, 2]])).any()                                   # but two spherical atoms give 0 at 222


def test_the_sign_rule_of_the_file():
    """v_m = sign(m) v_rep fulfils (S) for every operation, for every v that is 0 on the killed stars; and it is the sign from the representative."""
    alive = BOX[~dm.killed(np.abs(BOX))]
    for T in OPERATIONS:
        assert (dm.sign(alive @ T) == chi(T, alive) * dm.sign(alive)).all()
    rep = -np.sort(-np.abs(BOX), axis=1)
    dm.check_signs(BOX, rep, dm.sign(BOX))
    for i in (0, 7, 1000):
        signs = dm.sign(BOX)
        signs[i] *= -1
        with pytest.raises(Bad, match="signs inside a star"):
            dm.check_signs(BOX, rep, signs)
    with pytest.raises(Bad, match="parity"):
        dm.sign(np.array([[-1, -2, 0]]))                                         # an odd sum has no sign; whole stars are checked by the reader


# --- the trial file ----------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def good():
    return make.small()


def write(path, data):
    dm.check.save(path, {k: np.asarray(x) for k, x in data.items() if x is not None})
    return path


def test_digest_and_representatives(good, tmp_path):
    t = dm.read_trial(write(tmp_path / "a.xz", good))
    stars = sorted({(sum(x * x for x in m), tuple(sorted(map(abs, m), reverse=True))) for m in BOX.tolist() if 0 < sum(x * x for x in m) <= 30})
    assert [m for _, m in stars] == [tuple(x) for x in t.stars.tolist()] and stars[0][1] == (1, 1, 1)
    numbers = [30, *(x for _, m in stars for x in m), *t.s.tolist()]
    assert t.digest == hashlib.sha256(b"".join(x.to_bytes(8, "little", signed=True) for x in numbers)).hexdigest()
    at222 = t.s[[m for _, m in stars].index((2, 2, 2))]
    assert abs(at222) > 2**50                                                   # the model density has a value there
    filled = good | {"nk": 3, "columns": 2, "shift": np.zeros(2, np.int64), "u": dm.check.shuffle(np.ones((2, len(dm.lattice(3))), np.int64)),
                     **{x: np.zeros((2, 1, 1, 4, 2)) for x in ("c0", "c1", "c2")}}
    assert dm.read_trial(write(tmp_path / "b.xz", filled)).digest == t.digest       # the energy fields do not change the density


def test_the_reader_refuses(good, tmp_path):
    def s(change):
        x = dm.check.unshuffle(good["s"], (-1,)).copy()
        change(x)
        return dm.check.shuffle(x)

    def stars(i, m):
        x = good["stars"].copy()
        x[i] = m
        return x
    dead = int(np.flatnonzero(dm.killed(good["stars"]))[0])
    nan, d0 = np.full((1, 1, 1, 4, 0), np.nan), np.zeros((1, 1, 1, 4, 1))
    d0[0, 0, 0, 0] = np.nan
    row = {"nk": 3, "columns": 1, "shift": np.zeros(1, np.int64), "u": dm.check.shuffle(np.ones((1, len(dm.lattice(3))), np.int64)),
           **{x: np.zeros((1, 1, 1, 4, 1)) for x in ("c0", "c1", "c2")}}
    dm.read_trial(write(tmp_path / "ok.xz", good | row))
    cases = {
        "argon": ({"crystal": np.array("ar")}, "crystal"), "no stars": ({"stars": None}, "fields"), "a field more": ({"rho": np.zeros(1)}, "fields"),
        "not a representative": ({"stars": stars(0, (1, 1, -1))}, "representative"), "permuted": ({"stars": stars(3, (1, 1, 3))}, "representative"),
        "stars in another order": ({"stars": good["stars"][::-1].copy()}, "representative"),
        "a killed star": ({"s": s(lambda x: x.__setitem__(dead, 1))}, "symmetry allows 0 only"),
        "one star short": ({"stars": good["stars"][:-1]}, "stars: shape"), "one integer short": ({"s": good["s"][:, :-1]}, "integers for"),
        "another nq": ({"nq": 50}, "stars: shape"), "s in floats": ({"s": np.full(good["s"].shape, np.nan)}, "s: type"),
        "2^62": ({"s": s(lambda x: x.__setitem__(0, 2**62))}, "2\\^62"), "nq": ({"nq": 8000}, "sizes"), "nk alone": ({"nk": 3}, "sizes"),
        "u too short": (row | {"u": row["u"][:, :-1]}, "u"), "nan in c1": (row | {"c1": d0}, "c1: not finite"),
        "shift": (row | {"shift": np.array([-1])}, "shift"), "wrong bands": ({"c0": nan[..., :3, :]}, "c0"),
    }
    for name, (change, reason) in cases.items():
        path = write(tmp_path / "bad.xz", good | change)
        with pytest.raises(Bad, match=reason):
            dm.read_trial(path)
        last, rows = dg.run(path, log=lambda *_: None)
        assert last.startswith("UNKNOWN: ") and not rows, name


# --- the model against formulas typed in again and against the independent float program -------------------------------------------------------

def test_the_transforms_by_integration():
    """Local part and projector of one atom from their formulas in space (Hartree), the long-range part -Z erf / r by its known transform."""
    r, a, omega = 0.34883045, 0.30455321, (2 * math.pi / U)**3 / 4
    for n in (3, 11, 40, 120):
        q = U * math.sqrt(n)
        short = quad(lambda x: x * math.sin(q * x) * math.exp(-x * x / 2 / r**2) * (-8.51377110 + 1.22843203 * (x / r)**2), 0, 6, epsabs=1e-13, limit=200)[0]
        want = 2 * 4 * math.pi / omega * (short / q - 4 / q**2 * math.exp(-q * q * r * r / 2))
        assert float(dm.local(n)) == pytest.approx(want, abs=1e-10) and fl.local(q * q) == pytest.approx(want, abs=1e-10)
        f = quad(lambda x: 4 * math.pi * x * math.sin(q * x) / q * math.exp(-x * x / 2 / a**2), 0, 6, epsabs=1e-13)[0] * (math.pi * a * a)**-0.75
        assert fl.projector(q * q) == pytest.approx(f / math.sqrt(omega), abs=1e-11)
        row = dm.rows(np.array([[0, 0, 0]]), (Fr(0), Fr(0), Fr(0)))[0]
        assert float(row[1]) == 0 and float(row[0]) == pytest.approx(math.sqrt(2) * fl.projector(0))
    assert float(dm.H) == pytest.approx(2 * 9.52284179)


def ours(m, k, diamond):
    """H(k) of the checker, in floats, on the waves m."""
    diamond.tables(2 * int(np.abs(m).max()))
    P = np.array([[float(x) for x in row] for row in dm.rows(m, k)])
    q = (m + np.array([float(x) for x in k])) * U
    return np.diag((q * q).sum(1)) + diamond.v[diamond.box.index(m[:, None] - m[None])] + float(dm.H) * P @ P.T


def waves(k, ecut):
    m = dm.lattice(int(ecut / U**2) + 40)
    return m[U**2 * ((m + np.array([float(x) for x in k]))**2).sum(1) < ecut]


POINTS = [(Fr(0),) * 3, (Fr(13, 16), Fr(0), Fr(0)), (Fr(1, 2),) * 3, (Fr(5, 8), Fr(1, 4), Fr(1, 8))]


def values(t):
    return np.ldexp(t.s.astype(float), -dm.RHO_BITS)


@pytest.fixture(scope="module", params=["small", "trial"])
def case(request, tmp_path_factory):
    """A model density (222 filled, made from phases at atoms and bonds) and the density of the result."""
    # nq = 500: the local part beyond nq is not in v but in tau, and has to be far below the 1e-8 of the comparisons
    path = TRIAL if request.param == "trial" else write(tmp_path_factory.mktemp("d") / "t.xz", make.small(500))
    with ctx.workprec(128):
        trial = dm.read_trial(path)
        return trial, dg.Diamond(trial)


def test_levels_agree_with_an_independent_program(case):
    trial, diamond = case
    for k in POINTS:
        want = fl.levels(k, 25, trial.stars, values(trial))
        got = eigh(ours(waves(k, 25), k, diamond), eigvals_only=True)[:6]
        assert np.abs(got - want).max() < 1e-8


def test_levels_at_images_of_k(case):
    """The sign rule in the matrix: the same levels at k and kT. The waves |k+G|^2 < 25 go to those of kT."""
    k = np.array([Fr(5, 8), Fr(1, 4), Fr(1, 8)])
    want = eigh(ours(waves(k, 25), k, case[1]), eigvals_only=True)[:6]
    for T in OPERATIONS[1::7]:
        x = tuple(Fr(y) for y in (k @ T))
        assert np.abs(eigh(ours(waves(x, 25), x, case[1]), eigvals_only=True)[:6] - want).max() < 1e-9


def test_v_squared_and_tail(case):
    """v^2 from the table equals direct sums, with its signs; b is the sum of |v|; the tail is above the direct sum beyond the sphere."""
    trial, diamond = case
    diamond.tables(8)
    table = dict(zip(map(tuple, diamond.pot.m.tolist()), (diamond.pot.v * 2.0**-dm.V_BITS).tolist()))
    for g in ((0, 0, 0), (1, -1, 1), (2, 2, 2), (-2, 2, 2), (2, 0, 0), (4, -2, 2), (-3, 1, 1)):
        want = math.fsum(x * table.get((g[0] - a, g[1] - b, g[2] - e), 0) for (a, b, e), x in table.items())
        assert diamond.v2[diamond.box.index(np.array([g]))][0] == pytest.approx(want, abs=1e-12)
    assert float(diamond.pot.b) == pytest.approx(sum(map(abs, table.values())), abs=1e-9)
    for n0 in (30, 200):
        far = np.array([m for m in product(range(-26, 27), repeat=3) if len({x % 2 for x in m}) == 1 and n0 < sum(x * x for x in m) <= 676])
        direct = np.abs(fl.local(U**2 * (far**2).sum(1)) * 2 * np.cos(np.pi * far.sum(1) / 4)).sum()
        assert direct <= dm.local_tail(n0) < 20 * math.sqrt(n0) * direct           # 8 n a shell in the bound, about 1.6 sqrt(n) in truth


def test_norm_of_the_rows_left_out(case):
    k = POINTS[3]
    m, far = dm.lattice(60), dm.lattice(1500)
    far = far[(far * far).sum(1) > 60]
    bound = float(dm.outer_norm(dg.arb_mat(dm.rows(m, k)), case[1].gram))
    P = fl.projector(U**2 * ((far + np.array([float(x) for x in k]))**2).sum(1))[:, None] * np.exp(2j * np.pi * far @ fl.ATOMS.T)
    direct = float(dm.H) * np.linalg.norm(P, 2)**2
    assert direct - 1e-9 <= bound <= direct * (1 + 1e-3) + 1e-4


def omitted_rows(m, k, reach):
    """h times the squared norm of the projector rows with |m|^2 <= reach that are not in m, from the independent floats: a finite part of the
    rows left out, so up to rounding a lower bound of what outer_norm has to bound."""
    kept, far = set(map(tuple, m.tolist())), dm.lattice(reach)
    far = far[[tuple(x) not in kept for x in far.tolist()]]
    P = fl.projector(U**2 * ((far + np.array([float(x) for x in k]))**2).sum(1))[:, None] * np.exp(2j * np.pi * far @ fl.ATOMS.T)
    return float(dm.H) * np.linalg.norm(P, 2)**2


def longest_row(P, gram):
    """An error made on purpose: the largest Euclidean norm of a row of 1 - P^T P, plus 2e-7, in place of the largest eigenvalue. The
    arguments are those of `outer_norm`, so that it can be put in its place."""
    rows = np.array([[float(x) for x in row] for row in P.tolist()])
    return float(dm.H) * (np.linalg.norm(np.eye(2) - rows.T @ rows, axis=1).max() + 2e-7)


def test_norm_of_the_rows_left_out_with_a_mixed_block(case):
    """Cell 32, with the block that the program takes there. The two columns mix in the rows left out (the 2 x 2 matrix has equal diagonal
    entries up to 10 % and an off-diagonal one of 4 %), so a row norm is not enough. At the k of the test above they hardly mix, and the error
    made on purpose is not seen."""
    cell = [t for parts in dg.gap_cells.mesh(4).values() for t in parts][32]
    assert cell[3] == (Fr(11, 16), Fr(9, 16), Fr(1, 4))
    m = case[1].block(cell, dg.INNER, dg.OUTER)[0]
    assert len(m) == 622
    for k in cell:
        P, direct = dg.arb_mat(dm.rows(m, k)), omitted_rows(m, k, 1500)
        assert direct - 1e-9 <= float(dm.outer_norm(P, case[1].gram)) <= direct * (1 + 1e-3)
        assert longest_row(P, case[1].gram) < direct - 1e-3                      # 0.19721 against 0.20013 Ry at the last corner
    m, k = dm.lattice(60), POINTS[3]
    assert longest_row(dg.arb_mat(dm.rows(m, k)), case[1].gram) > omitted_rows(m, k, 1500)


def shifts(monkeypatch, diamond, cell, L):
    """alpha as `Diamond.cell` used it at each vertex, as balls: taken back out of c, of the diagonal on J and of the diagonal on I, which are
    caught on their way into Lemma 7."""
    class Caught(Exception):
        pass

    def stop(_):
        raise Caught
    diagonals, cs = [], []
    with monkeypatch.context() as patch:
        patch.setattr(dg.gf, "diagonal", diagonals.append)
        patch.setattr(dg.lemma, "form", lambda diagonal, J, v, E, plus, minus, c: cs.append(c))
        patch.setattr(diamond, "subspace", stop)
        with pytest.raises(Caught):
            diamond.cell(cell, L, dg.BETA, dg.ETA, dg.INNER, dg.OUTER)
    m, J, norms, x, den, XQ = diamond.block(cell, dg.INNER, dg.OUTER)
    assert len(diagonals) == len(cs) == 4 and all(len(d) == len(m) for d in diagonals) and 0 < J < len(m)
    found = {"c": [], "J": [], "I": []}
    for k, norm, d, c_ in zip(cell, norms, diagonals, cs, strict=True):
        r = (1 / ball(dg.ETA) - 1) * ball(dm.outer_norm(dg.arb_mat(dm.rows(m, k)), diamond.gram))
        found["c"].append(ball(XQ) * diamond.u2 - diamond.pot.b - r - c_)
        found["J"] += [diamond.u2 * norm[j] / den**2 - d[j] for j in range(J)]
        found["I"] += [diamond.u2 * x[j] / den**2 - d[j] for j in range(J, len(m))]
    return found


def test_the_shift_contains_tau_in_all_three_places(monkeypatch):
    """alpha = beta' + tau + (1 + C2/2) L u^2, and tau is 4e-9 Ry: no margin and no comparison of levels would show that it is missing."""
    diamond = dg.Diamond(dm.read_trial(TRIAL))
    mesh = dg.gap_cells.mesh(4)
    cell = [t for parts in mesh.values() for t in parts][136]
    tau = diamond.pot.tau
    want = ball(dg.BETA) + tau + (1 + ball(dm.C2) / 2) * ball(Fr(15, 32) / 16) * diamond.u2
    assert 3.9e-9 < float(tau) < 4.1e-9 and float(want.rad()) < 1e-20
    for alphas in shifts(monkeypatch, diamond, cell, dg.gap_cells.check(mesh)).values():
        assert all(x.overlaps(want) and float(x.rad()) < 1e-20 for x in alphas)
    monkeypatch.setattr(diamond, "pot", dataclasses.replace(diamond.pot, tau=0 * tau))      # the error made on purpose: tau left out
    for alphas in shifts(monkeypatch, diamond, cell, dg.gap_cells.check(mesh)).values():
        assert not any(x.overlaps(want) for x in alphas)


# --- runs, and errors made on purpose --------------------------------------------------------------------------------------------------------

EASY = dict(m=2, beta=Fr("1.7"), inner=12.0, outer=60.0)                      # the whole zone on a coarse mesh, below the level of the result
WORST = {136}                                                                # cell 136 has the smallest margin of the record


def quiet(path=TRIAL, **more):
    return dg.run(path, log=lambda *_: None, **more)


def test_a_coarse_run_of_the_whole_zone(tmp_path):
    last, rows = quiet(**EASY, record=tmp_path / "r.json")
    assert last.startswith("PROVED: lambda_5(H(k)) >= 17/10 Ry") and len(rows) == 24 and dm.read_trial(TRIAL).digest in last
    record = json.loads((tmp_path / "r.json").read_text())
    assert record["verdict"] == last and record["loss Ry"] == pytest.approx((1 + 1.7665430 / 2) * 3 / 8 * 1.25 / 4 * U**2, rel=1e-9)
    for y in rows:                                                           # the claim at the vertices, in independent floats
        assert len(y["vertices"]) == 4 and y["margin"] == min(v["margin"] for v in y["vertices"]) > 0
    assert quiet(**EASY, only={0})[0].startswith("PART")


def test_the_worst_cell_passes_and_a_level_above_the_gap_does_not():
    last, rows = quiet(only=WORST)
    assert last.startswith("PART: 1 of 192") and 0.01 < rows[0]["margin"] < 0.02
    for beta in ("2.30", "2.35"):                                            # lambda_5 is about 2.290 at 0.813 of Gamma-X
        last, rows = quiet(beta=Fr(beta), only=WORST)
        assert last.startswith("UNKNOWN: 1 cells failed; cell 136: W >= 0")


def test_the_record_is_of_these_programs_and_this_trial():
    record = json.loads(RECORD.read_text())
    assert record["programs sha256"] == {x: hashlib.sha256((HERE / x).read_bytes()).hexdigest() for x in dg.PROGRAMS}, "make the record again"
    assert record["trial density"] == dm.read_trial(TRIAL).digest and record["file sha256"] == hashlib.sha256(TRIAL.read_bytes()).hexdigest()
    assert record["verdict"].startswith("PROVED") and [y["cell"] for y in record["cells"]] == list(range(192))
    worst = min(record["cells"], key=lambda y: y["margin"])
    assert {worst["cell"]} == WORST and quiet(only=WORST)[1][0]["margin"] == pytest.approx(worst["margin"], rel=1e-3)


def test_planted_a_wrong_sign_for_one_operation(monkeypatch):
    """The operation that changes the sign of the first component, as it acts on the representatives: the program itself stops."""
    right = dm.sign
    monkeypatch.setattr(dm, "sign", lambda m: np.where(((np.asarray(m) < 0) == [True, False, False]).all(-1), -1, 1) * right(m))
    assert quiet(only=WORST)[0] == "UNKNOWN: the signs inside a star are not those of the two atoms"


def test_planted_sin_and_cos_swapped_for_one_atom(monkeypatch):
    """Columns (C +- S) / sqrt 2, one for each atom up to a phase; with cos and sin exchanged in the second both are the same column. What the
    rows lack against the Gram matrix of all rows is then of order h, and no cell passes."""
    right, half = dm.rows, 1 / arb(2).sqrt()

    def swapped(m, k):
        return [[(a + b) * half, (b + a) * half] for a, b in right(m, k)]
    good = [[(a + b) * half, (a - b) * half] for a, b in right(np.array([[1, 1, 1]]), POINTS[3])]
    assert float(sum(x * x for x in good[0])) == pytest.approx(float(sum(x * x for x in right(np.array([[1, 1, 1]]), POINTS[3])[0])))
    monkeypatch.setattr(dm, "rows", swapped)
    last, _ = quiet(only=WORST)
    assert last.startswith("UNKNOWN: 1 cells failed")


@pytest.mark.parametrize("error", ["C2 left out", "one atom left out"])
def test_planted_wrong_potential(monkeypatch, error):
    """The comparison with the independent program sees it at once. The verdict of the program does not have to: it is right for its own H."""
    trial, k = dm.read_trial(TRIAL), POINTS[1]
    want = fl.levels(k, 25, trial.stars, values(trial))
    if error == "C2 left out":
        monkeypatch.setattr(dm, "C2LOC", Fr(0))
        wrong = fl.levels(k, 25, trial.stars, values(trial), c2=0.0)
    else:
        right = dm.local
        monkeypatch.setattr(dm, "local", lambda n: right(n) / 2)                # cos + cos becomes cos: the even part of one atom
    got = eigh(ours(waves(k, 25), k, dg.Diamond(trial)), eigvals_only=True)[:6]
    assert np.abs(got - want).max() > 0.1
    if error == "C2 left out":
        assert np.abs(got - wrong).max() < 1e-8                                 # and this is the only error


def test_planted_half_of_the_loss(monkeypatch):
    """The loss against its definition, (1 + C2/2) 3/8 edge^2, edge^2 = 5/64 u^2: the sum of w_i |k_i - k|^2 at the middle of each cell may not
    be above it, and is above half of it. With half of it the margin of the worst cell grows by the other half, against an honest run made here."""
    mesh = dg.gap_cells.mesh(4)
    edges = {sum((a - b)**2 for a, b in zip(x, y)) for parts in mesh.values() for t in parts for x in t for y in t}
    L = dg.gap_cells.check(mesh)
    assert L == Fr(3, 8) * max(edges) and L == Fr(15, 32) / 16

    def enough(L):                                                           # at the middle of each cell, exactly
        return all(sum(sum((t[i][j] - sum(x[j] for x in t) / 4)**2 for j in range(3)) for i in range(4)) / 4 <= L for p in mesh.values() for t in p)
    assert enough(L) and not enough(L / 2)
    honest = quiet(only=WORST)[1][0]["margin"]
    right = dg.gap_cells.check
    monkeypatch.setattr(dg.gap_cells, "check", lambda cells: right(cells) / 2)
    assert quiet(only=WORST)[1][0]["margin"] > honest + 0.015


def test_planted_change_of_the_trial(tmp_path):
    """One bit: another digest. A larger change at 111: the levels move and the cell fails. A value at 200: the file is refused."""
    with_ = dict(dm.check.load(TRIAL)[0])
    s, stars = dm.check.unshuffle(with_["s"], (-1,)).copy(), with_["stars"].tolist()
    digest = dm.read_trial(TRIAL).digest
    for star, change, answer in (([1, 1, 1], 1, "PART"), ([1, 1, 1], 1 << 55, "UNKNOWN: 1 cells failed"), ([2, 0, 0], 1, "UNKNOWN: s: not 0 on a star")):
        x = s.copy()
        x[stars.index(star)] += change
        path = write(tmp_path / "x.xz", with_ | {"s": dm.check.shuffle(x)})
        assert quiet(path, only=WORST)[0].startswith(answer)
        if star == [1, 1, 1]:
            assert dm.read_trial(path).digest != digest
