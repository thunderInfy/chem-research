"""The energy half of diamond (experiments/diamond_energy) on a case with 51 waves, against direct.py. The functions of direct.py that are used here
share no code with the program: they add exp(-i G.r) over the two atoms in complex numbers and know no sign rule. The trial data of the case come from
make_trial.py, which does use our modules. Each planted error has to be seen here or refused by the program."""
import dataclasses
import itertools
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parents[1]
OURS = PlainImports(ROOT / "experiments" / "diamond_energy", ROOT / "experiments" / "diamond_gap", ROOT / "experiments" / "gaproute_bands",
                    ROOT / "experiments" / "gaproute")
with OURS:
    import direct  # isort: skip    (before the others: they put the argon folder, which has files of the same names, in front)
    import columns  # isort: skip
    import energy  # isort: skip
    sys.path.insert(0, str(ROOT / "experiments" / "diamond_energy"))
    import make_trial  # isort: skip
engine, core, dm = energy.engine, energy.core, energy.dm
pytestmark = pytest.mark.xdist_group("diamond_energy")

D, REACH, NU, GAP, STEPS = direct.DEGREE, direct.REACH, direct.NU, direct.GAP, 16
POINT = (Fr(1, 4), Fr(-1, 2), Fr(1, 8))


@pytest.fixture(autouse=True)
def precision():
    with OURS, ctx.workprec(energy.PREC):
        yield


@pytest.fixture(scope="module")
def data():
    with OURS:
        return make_trial.small(**direct.CASE)


def go(data, **change):
    return energy.check(data, **({"gap": Fr(GAP), "nu": Fr(NU), "degree": D, "reach": REACH, "steps": STEPS} | change))


@pytest.fixture(scope="module")
def run(data):
    """(the result of the program, what the long part returned for each wedge)."""
    kept, old = {}, (engine.frame_bounds, engine.integrals)
    with OURS, ctx.workprec(energy.PREC), pytest.MonkeyPatch.context() as patch:
        for f in old:
            def keep(op, wedge, frame, *rest, f=f):
                name = next(x for x in rest if isinstance(x, str))
                kept[f.__name__, name] = f(op, wedge, frame, *rest)
                return kept[f.__name__, name]
            patch.setattr(engine, f.__name__, keep)
        return go(data), kept


@pytest.fixture
def replay(run, monkeypatch):
    """The long part returns what it returned before, so a run with another error after it costs little."""
    def again(f):
        return lambda *args: run[1][f, next(x for x in args if isinstance(x, str))]
    for f in ("frame_bounds", "integrals"):
        monkeypatch.setattr(engine, f, again(f))


@pytest.fixture(scope="module")
def plain(data):
    return direct.integrate(data, NU, D, REACH)


def mid(out, key):
    return float(sum(map(Fr, out["exact"][key])) / 2)


def agree(out, plain):
    """B0, R, q and |sigma - s| of the program and of the float sum."""
    b0, residual, q, _, square = plain
    return [abs(mid(out, "B0") - b0) < 1e-11, abs(mid(out, "R") / residual - 1) < 1e-11, abs(mid(out, "q") / q - 1) < 1e-11,
            abs(mid(out, "a")**2 / square - 1) < 1e-9]


def test_the_integrals(run, plain):
    out = run[0]
    assert agree(out, plain) == [True] * 4
    mu = float(Fr(out["exact"]["mu"][0]))
    assert plain[3] <= -mu                                            # M_nu <= -mu at the points of the float sum
    assert Fr(out["lower"]) < Fr(plain[0]) < Fr(out["upper"]) and out["electrons"] == 8 and out["atoms"] == 2


def test_the_ends_from_the_float_sum(run, plain):
    """The formulas of the two ends written out again with the numbers of direct.py; eps, mbar, mu, c_K, e, tau are those of the program."""
    x = {k: mid(run[0], k) for k in run[0]["exact"]}
    b0, residual, q, _, square = plain
    beta = GAP - x["e"] - NU
    both = 2 * x["mbar"] * q / (1 - x["eps"]) + 8 * x["tau"] + 8 * x["e"]
    low = b0 - 2 * residual / ((beta + x["mu"] / (1 + x["eps"])) * (1 - x["eps"])) - both
    high = b0 + both + (square**0.5 + 2 * x["c_K"] * q)**2 / 2
    assert float(Fr(run[0]["lower"])) == pytest.approx(low, rel=1e-9) and float(Fr(run[0]["upper"])) == pytest.approx(high, rel=1e-9)


def test_e_and_tau_are_bounds(run, data):
    e, tau = direct.below(data, D, REACH)
    x = run[0]["exact"]
    assert 0.5 < e < float(Fr(x["e"][0])) and 10 < tau < float(Fr(x["tau"][0]))


# --- one point of a wedge: S and M -----------------------------------------------------------------------------------------------------------------

def at_point(data, wedge=0, pot=lambda p: p, tab=lambda t: t):
    """S and M of the program at POINT, with the potential and the table of projectors changed by `pot` and `tab`."""
    trial = energy.read(data)
    v, t = pot(energy.potential(trial.density)), tab(columns.table(energy.CR, D, REACH))
    op = engine.Operator(energy.SYSTEM, core.grams(energy.CR, v, trial.g, trial.n, trial.u, False),
                         columns.overlaps(energy.CR, v, trial.g, trial.n, trial.u, t), arb(0), D)
    axes = [[energy.ball(x)] for x in POINT]
    bands = next(iter(core.Frame(trial.frames[wedge]).slices(axes)))
    pairs, s, m, _ = engine.at_points(op, energy.CR.wedges[wedge], bands, [tuple(x[0] for x in axes)], False)
    return [np.array([[float(a[min(i, j), max(i, j)][0].mid()) for j in range(4)] for i in range(4)]) for a in (s, m)]


def off(data, wedge=0, **change):
    """The largest difference in M to direct.py."""
    s, m = at_point(data, wedge, **change)
    s0, m0 = direct.scalars(data, wedge, [float(x) for x in POINT], d=D, reach=REACH)
    assert abs(s - s0).max() < 1e-13
    return abs(m - m0).max()


@pytest.mark.parametrize("wedge", range(3))
def test_a_point_of_each_wedge(data, wedge):
    assert off(data, wedge) < 1e-13


def one_atom_projectors(tab):
    """h halved: both columns with half their weight. This is the part of a single atom that the symmetry allows, a wrong factor 2. It is not the
    operator of one atom, which also couples the cosine to the sine column and is not real here."""
    return dataclasses.replace(tab, h=tab.h / 2)


def no_sine(tab):
    q = tab.q.copy()
    q[1] = 0
    return dataclasses.replace(tab, q=q)


@pytest.mark.parametrize("change", [one_atom_projectors, no_sine])
def test_planted_in_the_projectors(data, change):
    assert off(data, tab=change) > 1e-3


def test_planted_c2_left_out(data, monkeypatch):
    """The program without C2. direct.py has its own constants."""
    monkeypatch.setattr(dm, "C2LOC", Fr(0))
    assert off(data) > 1e-3


def test_planted_one_atom_left_out_of_v(data, monkeypatch):
    """V_G = (local part of one ion) cos(G.tau): half of the structure factor, again a wrong factor 2 that the symmetry allows, and not the complex
    potential of one atom. Of the tests of this file only a comparison with direct.py can see it."""
    old = energy.structure
    monkeypatch.setattr(energy, "structure", lambda name: old(name) / 2)
    assert off(data) > 1e-3


def test_every_image_and_another_origin(data):
    """direct.py against itself: S and M at the image of one point of each wedge, with the frame moved along, and at two other origins, one of them an
    atom. All 48 operations for the first wedge, every seventh for the two others."""
    t = [float(x) for x in POINT]
    for wedge in range(3):
        s0, m0 = direct.scalars(data, wedge, t)
        others = [{"operation": i} for i in range(0, 48, 1 if wedge == 0 else 7)] + [{"origin": direct.ATOMS[0]}, {"origin": (0.3, -0.2, 0.7)}]
        for other in others:
            s, m = direct.scalars(data, wedge, t, **other)
            assert abs(s - s0).max() < 1e-13 and abs(m - m0).max() < 1e-13, other


def test_an_image_without_the_translation(data, monkeypatch):
    """The check above can fail: with the operations of the lattice alone, about the middle of a bond and without the signs, M changes."""
    monkeypatch.setattr(direct.Case, "translation", lambda *_: np.zeros(3))
    t = [float(x) for x in POINT]
    _, m0 = direct.scalars(data, 0, t)
    assert max(abs(direct.scalars(data, 0, t, i)[1] - m0).max() for i in range(48)) > 1e-3


# --- exact quadrature ------------------------------------------------------------------------------------------------------------------------------

def test_a_gauss_point_fewer(data, run):
    """R of a wedge with a point fewer on the first axis: a ball that is disjoint from the right one. With a point more it is not."""
    trial = energy.read(data)
    pot, tab = energy.potential(trial.density), columns.table(energy.CR, D, REACH)
    op = engine.Operator(energy.SYSTEM, core.grams(energy.CR, pot, trial.g, trial.n, trial.u, False),
                         columns.overlaps(energy.CR, pot, trial.g, trial.n, trial.u, tab), arb(NU), D)
    right, x = run[1]["integrals", "wedge0"][2], run[1]["frame_bounds", "wedge0"][3]

    def residual(fewer):
        return engine.integrals(op, energy.CR.wedges[0], core.Frame(trial.frames[0]), x, engine.Store(None, ""), "wedge0", fewer)[2]
    assert not residual((1, 0, 0)).overlaps(right) and residual((-1, 0, 0)).overlaps(right)


# --- planted errors after the long part --------------------------------------------------------------------------------------------------------------

def test_the_replay_changes_nothing(data, run, replay):
    assert go(data)["exact"] == run[0]["exact"]


def test_planted_factor_for_spin(data, run, plain, replay):
    """It moves B0, and the interval is then another one: only the float sum sees it, since the program has no second way to the trace."""
    out = go(data, wrong=["spin"])
    assert agree(out, plain) == [False, True, True, True] and out["test_high"] - float(Fr(run[0]["upper"])) > 1


@pytest.mark.parametrize("name, key", [("no e", "e"), ("no tau", "tau")])
def test_planted_e_or_tau_zero(data, run, replay, name, key):
    """Both ends move inwards by 8 e or 8 tau and by nothing like it in the float sum; the bounds from below (above) are larger than 0."""
    out, least = go(data, wrong=[name]), direct.below(data, D, REACH)[key == "tau"]
    lo, hi = float(Fr(run[0]["lower"])), float(Fr(run[0]["upper"]))
    assert hi - out["test_high"] > 8 * least and out["test_low"] - lo > 7 * least
    assert least > 0.5


def test_planted_one_end_without_e(data, run, replay):
    out, e = go(data, wrong=["one end"]), mid(run[0], "e")
    assert float(Fr(run[0]["upper"])) - out["test_high"] == pytest.approx(8 * e) and out["test_low"] == float(Fr(run[0]["lower"]))


def without_signs(pot):
    return dataclasses.replace(pot, chi=[dataclasses.replace(op, w=op.w * 0) for op in pot.chi])


def density_of(run):
    """The mean of c (2 - S) c* over the zone, from the parts of the three wedges."""
    parts = [run[1]["integrals", f"wedge{i}"][3] for i in range(3)]
    density = [sum((energy.ball(s) * x for s, x in zip(core.shares(energy.CR), column, strict=True)), arb(0)) for column in zip(*map(entries, parts), strict=True)]
    return type(parts[0])(parts[0].nrows(), parts[0].ncols(), density)


def test_planted_no_sign_in_the_density(data, run, plain, monkeypatch):
    """chi = 1 in the mean over the group. The program refuses; with that test taken out the distance is not the one of the float sum."""
    trial, density = energy.read(data), density_of(run)
    right = energy.potential(trial.density)

    def distance(pot):
        return float(energy.density_distance(pot, trial.g, trial.n, trial.u, density, arb(2))[0].mid())**2
    assert distance(right) == pytest.approx(plain[4], rel=1e-9)
    with pytest.raises(energy.FAULTS, match="the mean of the density over the group has not the signs"):
        distance(without_signs(right))
    monkeypatch.setattr(energy, "need", lambda *_: None)
    assert abs(distance(without_signs(right)) / plain[4] - 1) > 1e-3


def entries(matrix):
    return matrix.entries()


# --- three faults that the blind reading found unseen ----------------------------------------------------------------------------------------------------

def half_c_k(f):
    """Planted: c_K halved where density_distance returns it."""
    return lambda *args: (lambda a, c_k: (a, c_k / 2))(*f(*args))


@pytest.mark.parametrize("plant", [None, half_c_k])
def test_c_k_against_the_sum_over_the_shells(data, run, monkeypatch, plant):
    """c_K^2 >= the sum of 8 pi / (Omega |G|^2) over 0 < |G| <= 2K, added up here over the lattice of direct.py, and is no more than that but for rounding."""
    if plant:
        monkeypatch.setattr(energy, "density_distance", plant(energy.density_distance))
    trial = energy.read(data)
    c_k = float(energy.density_distance(energy.potential(trial.density), trial.g, trial.n, trial.u, density_of(run), arb(2))[1].mid())
    n = (direct.lattice(4 * direct.CASE["nk"])[1:]**2).sum(1)
    own = math.sqrt(math.fsum(8 * np.pi / direct.OMEGA / (direct.UNIT**2 * n)))
    assert (abs(c_k / own - 1) < 1e-12) == (plant is None)
    if not plant:
        assert mid(run[0], "c_K") == pytest.approx(own, rel=1e-12)


def no_outside_in_chunks(gram):
    """Planted: a sum over the rows outside the sphere that needs more than one chunk is left out."""
    def wrong(columns, rng):
        out = gram(columns, rng)
        return out * 0 if len(out) == direct.CASE["r"] and columns[1] > core.CHUNK else out
    return wrong


def first_chunk_outside(gram):
    """Planted: of the rows outside the sphere only the first chunk is added."""
    return lambda columns, rng: gram((columns[0], min(columns[1], core.CHUNK)) if len(columns[0](slice(0, 1))) == direct.CASE["r"] else columns, rng)


@pytest.mark.parametrize("chunk, plant, seen", [
    (8192, None, False), (16, None, False), (16, no_outside_in_chunks, True), (16, first_chunk_outside, True), (8192, no_outside_in_chunks, False)])
def test_the_square_of_the_local_part_in_chunks(data, monkeypatch, chunk, plant, seen):
    """Tr of |(V + |G|^2) u|^2 for each pair of columns, the rows outside the sphere of u included, against the dense matrix of direct.py. There are 51 rows
    inside and several hundred outside: with the chunk of the program each sum is one chunk, with 16 each is several. The last line of the list
    shows why no other test of this case can see the first planted fault."""
    monkeypatch.setattr(core, "CHUNK", chunk)
    if plant:
        monkeypatch.setattr(core, "gram", plant(core.gram))
    trial = energy.read(data)
    pp = core.grams(energy.CR, energy.potential(trial.density), trial.g, trial.n, trial.u, False).pp
    value = np.array([[float(pp[i, j].mid()) for j in range(pp.ncols())] for i in range(pp.nrows())])
    case, rows = direct.Case(data), direct.lattice(46)                                    # 46 > (sqrt(11) + sqrt(12))^2
    v = case.potential((rows[:, None] - case.m[None]).reshape(-1, 3)).reshape(len(rows), -1)
    assert np.array_equal(rows[:len(case.m)], case.m) and len(rows) > 51 + 2 * 16
    v[:len(case.m)] += np.diag(direct.UNIT**2 * (case.m**2).sum(1))
    own = v @ case.u
    assert (abs(value - (own.conj().T @ own)).max() > 1e-11 * abs(value).max()) == seen


def own_coefficient(alpha, m, sine):
    """A coefficient of the table in balls of 200 bits from the definition: amplitude, cosine or sine of G.tau, and for each coordinate the derivative
    of exp(-(t y)^2 / 2) at y = m_i + (1/2, 1/4, 0)_i, over alpha_i!, by the explicit sum of the Hermite polynomial. t = R 2 pi / a."""
    a, rad = arb("3.566810") / arb("0.529177210903"), arb("0.30455321")
    t, turn = rad * 2 * arb.pi() / a, arb(sum(m)) / 4
    out = (2 * 4 / a**3).sqrt() * arb(8).sqrt() * arb.pi()**arb("0.75") * rad**arb("1.5") * (turn.sin_pi() if sine else turn.cos_pi())
    for n, x, centre in zip(alpha, m, ("0.5", "0.25", "0"), strict=True):
        y = t * (arb(x) + arb(centre))
        hermite = sum(((-1)**j * y**(n - 2 * j) / (math.factorial(j) * math.factorial(n - 2 * j) * 2**j) for j in range(n // 2 + 1)), arb(0))
        out *= (-t)**n * hermite * (-y * y / 2).exp()
    return out


HIGH = [(8, 0, 0), (0, 8, 0), (0, 0, 8), (3, 3, 2), (4, 1, 3), (1, 6, 1), (2, 0, 6), (1, 2, 4), (5, 2, 0)]


@pytest.mark.parametrize("zero", [None, *HIGH[:7]])
def test_coefficients_of_high_degree(data, zero):
    """Cosine and sine coefficients of total degree 7 and 8 of the table with degree 8, on 12 rows, against the formula of the derivatives. `zero`: the
    sine coefficient of that monomial is planted as 0 on all rows, which `symmetry` passes, since a zero has every symmetry."""
    tab = columns.table(energy.CR, 8, 14)
    if zero:
        tab.q[1, tab.alpha.index(zero)] = 0
        energy.symmetry(energy.potential(energy.read(data).density), tab)
    wrong = set()
    with ctx.workprec(200):
        for row in [*range(1, 9), 40, 200, 1000, len(tab.g) - 1]:
            m = [int(x) for x in tab.g[row] @ columns.RECIPROCAL]
            for alpha, sine in itertools.product(HIGH, (False, True)):
                own = own_coefficient(alpha, m, sine)
                bound = abs(own) * 32 * arb(2)**-53 + arb(2)**-(columns.Q_BITS + 1) + arb(2)**-140
                if not abs(arb(int(tab.q[int(sine), tab.alpha.index(alpha), row])) * arb(2)**-columns.Q_BITS - own) <= bound:
                    wrong.add((alpha, sine))
    assert wrong == ({(zero, True)} if zero else set())


# --- the symmetry of the data ------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("edit, match", [
    (lambda p, t: (without_signs(p), t), "v or s does not go to itself with the sign of the two atoms"),
    (lambda p, t: (dataclasses.replace(p, chi=[dataclasses.replace(o, delta=1) for o in p.chi]), t), "the projectors do not go to themselves with the sign of v"),
    (lambda p, t: (dataclasses.replace(p, chi=p.chi[:-1] + p.chi[:1]), t), "not 48 operations"),
    (lambda p, t: (p, dataclasses.replace(t, h=-t.h)), "h is not a positive multiple"),
    (lambda p, t: (p, dataclasses.replace(t, q=t.q[:1])), "h is not a positive multiple"),
], ids=["no sign", "no sign of the sine", "an operation twice", "h < 0", "one column"])
def test_planted_in_the_symmetry(data, monkeypatch, edit, match):
    """`check` refuses before the long part. The fifth is the sine column dropped."""
    old = energy.symmetry
    monkeypatch.setattr(energy, "symmetry", lambda p, t: old(*edit(p, t)))
    with pytest.raises(energy.FAULTS, match=match):
        go(data)


def test_planted_no_sign_for_the_projectors_alone(data, monkeypatch):
    """chi = 1 on the rows of the projectors while v and s keep their signs."""
    pot, tab = energy.potential(energy.read(data).density), columns.table(energy.CR, D, REACH)
    energy.symmetry(pot, tab)
    old, rows = energy.Operation.chi, len(tab.g)
    monkeypatch.setattr(energy.Operation, "chi", lambda self, m: old(self, m) if len(m) != rows else np.ones(rows, np.int64))
    with pytest.raises(energy.FAULTS, match="the projectors do not go to themselves with the sign of v"):
        energy.symmetry(pot, tab)


def test_the_signs_against_positions():
    """chi and delta of each operation against exp(i G.t), t from the positions of the atoms in direct.py."""
    m = direct.lattice(24)
    place = np.exp(1j * direct.UNIT * m @ direct.ATOMS.T)                                           # exp(i G.r) at the two atoms
    with OURS:
        ops = energy.operations(energy.CR)
    assert len(ops) == 48
    for op in ops:
        turn = np.rint(np.linalg.solve(columns.RECIPROCAL.astype(float), op.t @ columns.RECIPROCAL)).astype(int)
        image = np.exp(1j * direct.UNIT * m @ turn @ direct.ATOMS.T)
        chi = op.chi(m)
        assert np.allclose(image.real, chi[:, None] * place.real) and np.allclose(image.imag[:, 0], op.delta * chi * place.imag[:, 0])


# --- the two columns and e -------------------------------------------------------------------------------------------------------------------------

def test_the_table_against_complex_exponentials():
    """C C* + S S* = P P* with P of direct.py, at the centre and at a corner of the region."""
    tab = columns.table(energy.CR, D, REACH)
    m = tab.g @ columns.RECIPROCAL
    monomials = np.array(tab.alpha)
    for k in (direct.CENTRE, direct.UNIT * direct.X):
        x = (k - direct.CENTRE) / direct.UNIT                                                      # the table is in units of 2 pi / a
        value = np.einsum("j,cjg->gc", np.prod(x**monomials, 1), tab.q.astype(float) * 2.0**-columns.Q_BITS)
        p = direct.projectors(m, k, direct.ATOMS, D)
        assert abs(value @ value.T - p @ p.conj().T).max() < 1e-12


def test_e_at_the_degrees_of_the_runs():
    """The values of PROOFS.md, section 2, here with eta = 2^-44 = 5.7e-14. The tables of the runs give more, 1.12e-13 and 1.13e-13. That changes e by
    about 1e-12 and not the digits compared here."""
    e = {d: columns.operator_error(d, 36, arb(2)**-44)[0] for d in (8, 9)}
    assert arb("1.7e-9") < e[8] < arb("1.9e-9") and arb("9e-11") < e[9] < arb("1.1e-10")


def test_refusals(data):
    for change, match in (({"gap": Fr(23)}, "beta = beta' - e - nu"), ({"nu": Fr(1)}, r"\(H3\)"), ({"nu": 3}, "fractions")):
        with pytest.raises(energy.FAULTS, match=match):
            go(data, **change)
    for name, value in itertools.chain((("columns", np.int64(0)),), (("crystal", np.array("silicon")),)):
        with pytest.raises(energy.FAULTS):
            go(data | {name: value})
