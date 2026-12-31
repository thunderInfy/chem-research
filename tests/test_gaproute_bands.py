"""The energy checker for n bands and projectors (experiments/gaproute_bands): against the helium checker of main, against a direct integration
in floats, and with errors made on purpose. The cases are crude and their intervals useless; what is tested is that every number is the right one.
Larger runs are commands in experiments/gaproute_bands/README.md."""
import json
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest
from flint import arb, arb_mat, ctx
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parent.parent
OURS = PlainImports(ROOT / "experiments" / "gaproute_bands", ROOT / "experiments" / "gaproute")
with OURS:
    import check as helium
    import core
    import direct
    import energy
    import make_argon as mk
    import taylor

shared = pytest.mark.xdist_group("gaproute_bands")                                    # the tests that share run() and floats()
D, REACH, NU, STEPS = 2, 9, Fr(3), 16


@pytest.fixture(autouse=True)
def precision():
    keep, ctx.prec = ctx.prec, energy.PREC
    yield
    ctx.prec = keep


def number(text):
    """Midpoint of a printed ball."""
    return float(text.strip("[]").split(" +/-")[0])


@lru_cache
def cut(name):
    """The small helium certificate of main with frames of lower degree. The columns and the density stay."""
    data = dict(helium.load(ROOT / f"tests/data/gaproute-{name}-small.xz")[0])
    for k in [k for k in data if k[0] == "c" and k[1:].isdigit()]:
        data[k] = data[k][:3, :3, :2]
    return data


@lru_cache
def argon():
    return mk.small(**direct.CASE)


def go(data=None, **k):
    """The case with projectors. e is 31 Ry at this degree and reach, so beta' only has to be large enough for the program to go on."""
    return energy.check(data or argon(), **(dict(gap=NU + 60, nu=NU, degree=D, reach=REACH, steps=STEPS) | k))


@lru_cache
def run(*wrong):
    return go(wrong=wrong)


@lru_cache
def floats():
    return direct.integrate(argon(), float(NU), D, REACH)


@pytest.mark.parametrize("name", ["fcc", "hcp"])
def test_helium_as_on_main(name):
    """n = 1 and 2 without projectors at nu = 0: B0, R, q and the ends of main. At another level both intervals hold the energy, so they meet."""
    old, new = helium.check(cut(name), skip_gap=True), energy.check(cut(name), wrong=("no gap",))
    for k in ("R", "q", "eps", "mu"):
        assert number(old[k]) == pytest.approx(number(new[k]), rel=2e-3), k
    assert abs(number(old["B0"]) - number(new["B0"])) < 1e-13
    assert new["test_high"] == pytest.approx(old["test_high"], abs=1e-9)
    assert new["test_low"] == pytest.approx(old["test_low"], rel=1e-6)
    other = energy.check(cut(name), nu=Fr(1, 50), wrong=("no gap",))
    assert other["B0"] != new["B0"]
    assert max(other["test_low"], new["test_low"]) < min(other["test_high"], new["test_high"])


def away(out):
    """How far B0, R and q are from the direct integration, in units of what may be expected of floats and of the printed digits."""
    b0, r, q, *_ = floats()
    return max(abs(number(out["B0"]) - b0) / 1e-12, abs(number(out["R"]) - r) / 1e-5, abs(number(out["q"]) - q) / 1e-5)


@shared
def test_projectors_against_direct_integration():
    out = run()
    assert away(out) < 1
    *_, top, dist = floats()
    assert top <= -number(out["mu"]) + 1e-4                                            # M_nu <= -mu at the Gauss points
    assert abs(number(out["a"]) - dist**0.5) < 1e-3
    assert out["assumed"].startswith("ASSUMED, not proved here: lambda_5(H(k)) >= beta'")


@shared
@pytest.mark.parametrize("wrong", ["2 atoms for 2 n", "h", "wedge"])
def test_a_wrong_program_is_seen_by_the_direct_integration(wrong):
    out = run(wrong)
    assert away(out) > 1, wrong
    assert "lower" not in out and "upper" not in out


def missing(out, low, high):
    """How much is missing at each end against the formula of the README, from the printed terms."""
    b0, (residual, frame, density, theta, loss) = number(out["B0"]), map(number, out["terms"].values())
    return low - (b0 - residual - frame - theta - loss), b0 + frame + density + theta + loss - high


@shared
def test_e_is_charged_at_each_end():
    good, bad = run(), run("one end")
    assert number(good["terms"]["projectors 2 n e, each end"]) == pytest.approx(8 * number(good["e"]), rel=1e-3)
    assert max(map(abs, missing(good, float(Fr(good["lower"])), float(Fr(good["upper"]))))) < .1
    assert missing(bad, bad["test_low"], bad["test_high"])[1] > 200


@shared
def test_a_changed_frame_widens_the_interval():
    """One coefficient of the frame changed by 0.1: a wider interval that meets the other one. Changed by 1 more: refused."""
    data = dict(argon())
    data["c1"] = data["c1"].copy()
    data["c1"][0, 0, 0, 2, 3] += .1
    out = go(data)
    assert number(out["q"]) > number(run()["q"]) and out["width"] > run()["width"]
    assert Fr(out["lower"]) < Fr(run()["upper"]) and Fr(run()["lower"]) < Fr(out["upper"])
    data["c1"][0, 0, 0, 2, 3] += 1
    with pytest.raises(core.Bad, match="H2|H3"):
        go(data)


# --- degrees ---------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["ar", "hcp"])
@pytest.mark.parametrize("d", [0, 2, 9])
def test_one_gauss_point_fewer_is_not_enough(name, d):
    """With N points polynomials of degree 2N - 1 are integrated exactly. With N - 1 points the square of the node polynomial, of degree
    2N - 2, gets 0 instead of its positive integral; that degree is within those of the integrand."""
    cr = energy.SYSTEMS[name].crystal
    for shape in ((9, 7, 5), (13, 9, 7), (2, 2, 2), (1, 4, 3)):
        for size, jac, k in zip(shape, energy.rise(cr), energy.gauss_orders(cr, shape, d), strict=True):
            top = energy.degrees(size - 1, d)["integrand"] + jac
            assert 2 * (k - 1) <= top <= 2 * k - 1
            x, w = np.polynomial.legendre.leggauss(k)
            nodes = np.polynomial.legendre.leggauss(k - 1)[0]
            assert (w * np.prod(2 * (x[:, None] - nodes), axis=1)**2).sum() > .1


@lru_cache
def rough():
    """An operator with projectors and a frame with large coefficients in every degree: neither smooth nor near orthonormal, so that a missing
    point is far above the rounding."""
    trial = energy.read(argon())
    pot = energy.potential(energy.AR, energy.ARGON, trial.nq, trial.stars)
    op = energy.Operator(trial.system, core.grams(energy.AR, pot, trial.g, trial.n, trial.u, False),
                         taylor.overlaps(energy.AR, pot, trial.g, trial.n, trial.u, taylor.table(energy.AR, D, REACH)), arb(3), D)
    frame = core.Frame(np.random.default_rng(5).normal(size=trial.frames[0].shape))
    return op, energy.AR.wedges[0], frame, [energy.degrees(size - 1, D)["M"] + 1 for size in trial.frames[0].shape[:3]]


@pytest.mark.xdist_group("gaproute_bands_rough")
def test_the_gauss_points_of_the_program():
    """In balls: one point more in each coordinate gives the same integrals, one point fewer in any coordinate gives another one."""
    op, wedge, frame, _ = rough()
    store = energy.Store(None, "")
    coefficients = energy.frame_bounds(op, wedge, frame, store, "rough", 2)[3]

    def means(*fewer):
        return energy.integrals(op, wedge, frame, coefficients, store, "rough", fewer)[:3]
    want = means(-1, -1, -1)
    assert all(x.overlaps(y) for x, y in zip(means(0, 0, 0), want, strict=True))
    for fewer in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        assert not all(x.overlaps(y) for x, y in zip(means(*fewer), want, strict=True)), fewer


@pytest.mark.xdist_group("gaproute_bands_rough")
def test_the_degree_of_m():
    """In balls: M_nu is reproduced between its Chebyshev points, and not with one point fewer in any coordinate."""
    op, wedge, frame, full = rough()

    def values(axes):
        """The entry (0, 0) of M_nu on a grid."""
        return np.array([energy.at_points(op, wedge, bands, [(axes[0][i], y, z) for y in axes[1] for z in axes[2]], False)[2][0, 0]
                         for i, bands in enumerate(frame.slices(axes))], dtype=object).reshape([len(ax) for ax in axes])
    where = [arb("0.3"), arb("-0.55"), arb("0.8")]
    want = values([[x] for x in where]).item()
    for less in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
        nodes = [[(arb.pi() * j / (a - b - 1)).cos() for j in range(a - b)] for a, b in zip(full, less, strict=True)]
        f = values(nodes)
        for x, y in zip(nodes, where, strict=True):
            f = sum(np.prod([(y - b) / (a - b) for b in x if b is not a]) * f[i] for i, a in enumerate(x))
        assert f.overlaps(want) == (less == (0, 0, 0)), (less, f, want)


# --- parts --------------------------------------------------------------------------------------------------------------------------------------

def test_the_projector_error_against_samples():
    """|V_nl - P^ h P^*| at corners of the wedges, from the float projectors of ../rhfnonlocal on |G| <= 24, is below e. The bound is
    crude here, mostly in its tail: 32 times the largest sample at degree 2 and reach 9, 75 times at degree 4 and reach 18; a hundredth of e
    must be there, so that the test compares something. The stored coefficients are the Taylor polynomial of direct.py."""
    tab = taylor.table(energy.AR, D, REACH)
    e = float(taylor.operator_error(D, REACH, tab.eta)[0].mid())
    g, _, cart = mk.waves(int((24 / mk.UNIT)**2))
    rows, worst = len(tab.g), 0
    h = np.array([[float(x) for x in row] for row in tab.h])
    for wedge in energy.AR.wedges:
        for t in mk.fl.cube((0., 1.), (0., 1.), (0., 1.)):
            k = mk.place(wedge, t)
            x = (k - direct.CENTRE) / mk.UNIT
            rough = np.zeros((len(g), 5))
            rough[:rows] = np.einsum("a,car->rc", np.prod(x**np.array(tab.alpha), axis=1), np.ldexp(tab.q.astype(float), -taylor.Q_BITS))
            assert abs(rough[:rows] - direct.polynomial(cart[:rows], k, D)).max() < 1e-13
            both = np.concatenate((mk.projectors(cart + k)[0], rough), axis=1)
            middle = np.block([[h, 0 * h], [0 * h, -h]])
            worst = max(worst, abs(np.linalg.eigvals(middle @ (both.T @ both))).max())
    assert .01 * e < worst < e


@pytest.mark.parametrize("n", [1, 2, 4, 6])
def test_the_proved_top_eigenvalue(n):
    x = np.random.default_rng(n).normal(size=(n, n))
    x += x.T
    a = [[arb(float(y)) for y in row] for row in x]
    top = np.linalg.eigvalsh(x)[-1]
    assert -1e-13 < float(energy.top_level(a).mid()) - top < 1e-8
    if n > 1:
        with pytest.raises(core.Bad, match="no bound of the largest eigenvalue"):
            energy.top_level([[y + arb(0, .1) for y in row] for row in a])


def test_the_copied_density_distance():
    """The same numbers as the function of main where that one works, and a number where its integers were too narrow: argon."""
    trial = energy.read(cut("hcp"))
    pot, r = core.potential(core.HCP, trial.nq, trial.stars), len(trial.u)
    x = np.random.default_rng(2).normal(size=(r, 3)) / r**.5
    args = core.HCP, pot, trial.g, trial.n, trial.u, arb_mat(r, r, [arb(float(y)) for y in (x @ x.T).ravel()]), arb(2)
    for old, new in zip(helium.density_distance(*args), energy.density_distance(*args), strict=True):
        assert old.str(30) == new.str(30)
    trial = energy.read(argon())
    pot, r = energy.potential(energy.AR, energy.ARGON, trial.nq, trial.stars), len(trial.u)
    args = energy.AR, pot, trial.g, trial.n, trial.u, helium.identity(r), arb(2)
    with pytest.raises(core.Bad, match="too large for its integers"):
        helium.density_distance(*args)
    energy.density_distance(*args)


@pytest.mark.parametrize("name", ["fcc", "hcp"])
def test_the_copied_potential(name):
    """potential() with the ion of helium is core.potential, but for the tail, whose bound is another one."""
    trial, cr = energy.read(cut(name)), core.CRYSTALS[name]
    a, b = core.potential(cr, trial.nq, trial.stars), energy.potential(cr, energy.HELIUM, trial.nq, trial.stars)
    assert np.array_equal(a.v, b.v) and np.array_equal(a.s, b.s) and [c for _, c in a.chi] == [c for _, c in b.chi]
    assert a.s_norm2.str(20) == b.s_norm2.str(20)
    assert float(b.tau.mid()) == pytest.approx(float(a.tau.mid()), rel=1e-6)


def test_each_coefficient_of_v_is_within_one_unit(monkeypatch):
    """As the gap check assumes. A ball of V_G that is two units wide would still give a bound tau of the sum, but it is refused."""
    trial, radial = energy.read(argon()), energy.radial
    args = energy.AR, energy.ARGON, trial.nq, trial.stars
    with monkeypatch.context() as m:
        m.setattr(energy, "radial", lambda *a: radial(*a) + arb(0, 2.0**-(core.V_BITS - 1)))
        with pytest.raises(core.Bad, match="more than one unit from V"):
            energy.potential(*args)
        m.setattr(energy, "radial", lambda *a: radial(*a) + arb(0, 2.0**-(core.V_BITS + 2)))
        assert float(energy.potential(*args).rounding.mid()) * 2**core.V_BITS < .75 + 1e-9
    pot = energy.potential(*args)
    assert .1 < float(pot.rounding.mid()) * 2**core.V_BITS < .5 + 1e-9
    assert float(run()["largest_rounding_of_v"].split()[0].strip("[")) <= .5 + 1e-4


def test_the_tail_refuses_other_ions():
    """With Z = -1 and this C1 the two terms of V_G nearly cancel on the sphere where the shells begin and not outside it: the bound was 3e-14 Ry
    and the wave (20, 2, 0) alone has more than 4e-9 Ry. With r_loc <= 0 V_G does not fall like a Gaussian."""
    ion = energy.Ion(-1, Fr("0.4"), Fr("0.0795807055"), Fr(0))
    assert 2 * abs(float(energy.radial(energy.AR, ion, 404).mid())) > 4e-9
    for bad in (ion, energy.Ion(8, Fr(0), Fr("-7.1"), Fr(0)), energy.Ion(8, Fr("-0.4"), Fr("-7.1"), Fr(0))):
        with pytest.raises(core.Bad, match="the tail of V needs"):
            energy.tail(energy.AR, bad, 400, 400)


def test_the_sum_of_squares_with_underflow():
    """The float square of 2^-600 is 0, so no factor makes a bound from it. The additive term does."""
    x = np.full(1000, 2.0**-600)
    assert (x**2).sum() == 0
    assert taylor.root_of_squares((x**2).sum(), 2000) > arb(2)**-600 * arb(1000).sqrt()
    y = np.random.default_rng(3).normal(size=1000)
    exact = sum(Fr(float(z))**2 for z in y)
    assert core.ball(exact).sqrt() < taylor.root_of_squares((y**2).sum(), 2000) < core.ball(exact).sqrt() * arb("1.0051")
    with pytest.raises(core.Bad, match="too many operations"):
        taylor.root_of_squares(1., 10**13)


def test_the_tail_against_a_sum_in_floats():
    """The bound for the ion of argon is above the sum of |V_G| over 21 < |G| <= 40, and not by more than a thousandth."""
    unit2 = float(4 * np.pi**2 / energy.A**2)
    n = core.lattice(energy.AR, int(40**2 / unit2))[1]
    q2 = unit2 * n[n > int(21**2 / unit2)]
    v = 2 / mk.OMEGA * np.exp(-q2 * .16 / 2) * (-32 * np.pi / q2 - 7.1 * (2 * np.pi)**1.5 * .4**3)
    bound = float(energy.tail(energy.AR, energy.ARGON, int(21**2 / unit2), int(40**2 / unit2)).mid())
    assert np.abs(v).sum() * (1 - 1e-12) < bound < np.abs(v).sum() * 1.001


def test_refusals():
    """Each with the name of what failed."""
    for match, k in (("beta' is missing", dict(gap=None)), ("beta = beta' - e - nu .* is not positive", dict(gap=NU + 30)),
                     ("H3", dict(nu=Fr(0), gap=Fr(60))), ("not those of trial data", dict(data=argon() | dict(beta1024=np.array(51)))),
                     ("c0: shape", dict(data=argon() | dict(c0=argon()["c0"][:, :, :, :3])))):
        with pytest.raises(core.Bad, match=match):
            go(**k)
    with pytest.raises(core.Bad, match="gap of helium is proved, not given"):
        energy.check(cut("fcc"), gap=Fr(1, 2))


def test_the_symmetry_test_of_the_projectors():
    h = [[Fr(x) for x in row] for row in ((3, 1, 0, 0, 0), (1, 2, 0, 0, 0), (0, 0, 5, 0, 0), (0, 0, 0, 5, 0), (0, 0, 0, 0, 5))]
    chi = [(t, 1) for t in core.group(energy.AR)]
    energy.nonlocal_symmetry(energy.AR, h, chi)
    with pytest.raises(core.Bad, match="one atom"):
        energy.nonlocal_symmetry(core.HCP, h, chi)
    with pytest.raises(core.Bad, match="character"):
        energy.nonlocal_symmetry(energy.AR, h, [(chi[0][0], 2), *chi[1:]])
    h[2][2] = Fr(6)
    with pytest.raises(core.Bad, match="p channel"):
        energy.nonlocal_symmetry(energy.AR, h, chi)


@shared
def test_stored_parts(tmp_path):
    """A stored ball holds the one that was computed, and a second run from the files gives the same interval."""
    x = arb(1) / 3 + arb(0, 1e-20)
    y = energy.unpack(energy.pack(x))
    assert y.contains(x) and float(y.rad()) < 1.01e-20
    first = go(state=tmp_path)
    files = set(tmp_path.rglob("*.json"))
    again = go(state=tmp_path)
    assert files == set(tmp_path.rglob("*.json")) and len(files) == 3 * (7 + 1 + 7)
    names = [f"wedge{w}-{part}" for w in range(3) for part in (*(f"grid{i}" for i in range(7)), "x", *(f"gauss{i}" for i in range(7)))]
    assert first["parts_read_from_state"] == run()["parts_read_from_state"] == [] and again["parts_read_from_state"] == names
    assert same(first, again) and same(first, run())


def same(a, b):
    """The same output to the last bit of the ends, but for the list of the parts that were read."""
    return a | {"parts_read_from_state": 0} == b | {"parts_read_from_state": 0}


@shared
def test_an_interrupted_run_goes_on_with_the_same_x(tmp_path, monkeypatch):
    """Stopped after six of seven integrals on the second wedge. The run goes on with the stored X, bit for bit, and gives the result of a run in
    one piece. If the stored X is missing or has one other last bit, the integrals made with it are refused."""
    def stop(*text):
        if "wedge1: slice 6 of" in str(text[0]):
            raise KeyboardInterrupt
    with monkeypatch.context() as m, pytest.raises(KeyboardInterrupt):
        m.setattr(energy, "log", stop)
        go(state=tmp_path)
    assert len(list(tmp_path.rglob("wedge1-gauss*.json"))) == 6 and not list(tmp_path.rglob("wedge2*"))
    chosen, choose = [], energy.choose_x
    with monkeypatch.context() as m:
        m.setattr(energy, "choose_x", lambda *a: chosen.append(choose(*a)) or chosen[-1])
        file, = tmp_path.rglob("wedge1-x.json")
        stored = file.read_text()
        out = go(state=tmp_path)
        assert len(chosen) == 1                                                        # for the third wedge only
        assert file.read_text() == stored and same(out, run())
        assert {"wedge1-x", "wedge1-gauss5"} <= set(out["parts_read_from_state"]) and "wedge1-gauss6" not in out["parts_read_from_state"]
        go()
    assert json.loads(stored) == [[*p, [x.hex() for x in row]] for p, row in chosen[2].items()]
    other = json.loads(stored)
    other[0][2][0] = float(np.nextafter(float.fromhex(other[0][2][0]), 9)).hex()
    file.write_text(json.dumps(other))
    with pytest.raises(core.Bad, match="wedge1-gauss0 was computed with another X"):
        go(state=tmp_path)
    file.unlink()
    with pytest.raises(core.Bad, match="the stored X of wedge1 is missing"):
        go(state=tmp_path)


def test_the_directory_depends_on_shape_and_type(tmp_path, monkeypatch):
    """Two frames with the same bytes and different shapes are different polynomials: two directories."""
    def stop(*_):
        raise KeyboardInterrupt
    monkeypatch.setattr(energy, "frame_bounds", stop)
    c = argon()["c0"]
    other = argon() | {"c0": c.reshape(1, c.shape[0] * c.shape[1], *c.shape[2:])}
    assert other["c0"].tobytes() == c.tobytes()
    for data in (argon(), other):
        with pytest.raises(KeyboardInterrupt):
            go(data, state=tmp_path)
    assert len(list(tmp_path.iterdir())) == 2
    x = np.arange(4)
    keys = [{"a": x}, {"a": x.view(np.uint64)}, {"a": x.view(np.float64)}, {"a": x.reshape(2, 2)}, {"b": x}]
    assert len({energy.run_key(k) for k in keys}) == 5 and energy.run_key({"a": x}) == energy.run_key({"a": x.copy()})


@pytest.mark.parametrize("name", ["hcp", "hcp-nu", "ar-coarse"])
def test_the_records(name):
    """Each record comes from the programs as they are now. The two of helium meet the interval of main, and at nu = 0 the ends are main's."""
    new = json.loads((ROOT / f"experiments/gaproute_bands/results/{name}.json").read_text())
    assert new["program_sha256"] == energy.programs()
    low, high = Fr(new["lower"]), Fr(new["upper"])
    assert low < high
    if name == "ar-coarse":
        assert "ASSUMED, not proved here" in new["assumed"]
        return
    old = json.loads((ROOT / "experiments/gaproute/results/hcp.json").read_text())
    assert low < Fr(old["upper"]) and Fr(old["lower"]) < high
    if name == "hcp":
        assert abs(low - Fr(old["lower"])) < Fr("1e-13") and abs(high - Fr(old["upper"])) < Fr("1e-13")
