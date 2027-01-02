"""experiments/lda_certificate/join.py and ratio.py: the formulas against floats written out again here, every refusal, and M on a small frame against a scan.

The numbers in X are typed in by hand for the tests. They are close to those of the records, but the tests prove nothing about them."""

import copy
import dataclasses
import functools
import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx
from plain_imports import PlainImports

HERE = Path(__file__).resolve().parents[1] / "experiments"
LDA = HERE / "lda_certificate"
PROGRAMS = PlainImports(*[HERE / x for x in ("lda_certificate", "gaproute", "gaproute_bands")])
with PROGRAMS:
    import check
    import core
    import cuberoot
    import frame_make as fm
    import join
    import ratio
    import residual_bound as rb

X = {"kappa": Fr("0.2969"), "kappa_P": Fr("0.0742"), "beta": Fr("15.8113"), "j": Fr("15.8113"), "omega": Fr("0.0000732"), "zeta": Fr("0.00634"), "M": Fr("10.5"),
     "rho_min": Fr("0.000268"), "R": Fr("1.307"), "E": (Fr("-1.4832425236"), Fr("-1.483242523")), "nu": Fr(-3, 8), "eps": Fr("0.000056"),
     "frame": "", "density": "", "files": {}}
DROP = Fr(1, 20000)
BALL = (Fr(7, 5000000), Fr(3))


@pytest.fixture(scope="module", autouse=True)
def programs():
    with PROGRAMS, ctx.workprec(128):
        yield


@pytest.fixture(scope="module")
def geo():
    return join.geometry(core.FCC)


# --- the lattice --------------------------------------------------------------------------------------------------------------------------------

@functools.cache
def reciprocal(reach):
    """|G|^2 of the reciprocal lattice of fcc, a = 7.4, for all G in a large enough box: bcc points (2 pi/a)(h, k, l), all even or all odd."""
    i = np.arange(-reach, reach + 1)
    h = np.stack(np.meshgrid(i, i, i, indexing="ij"), -1).reshape(-1, 3)
    h = h[(h % 2 == h[:, :1] % 2).all(axis=1)]
    n = (h * h).sum(axis=1)
    return (2 * np.pi / 7.4)**2 * n[n <= reach**2]


def test_lattice_sums_against_a_larger_sum(geo):
    """The bound is above a sum over more waves with the integral of the rest added, and not much above it; the partial sum is below."""
    g2, outer = reciprocal(60), 1000
    cell, listed = 7.4**3 / 4, join.shells(core.FCC, outer)
    assert float(geo["omega_cell"]) == pytest.approx(cell)
    assert float(geo["g"]) == pytest.approx(np.sqrt(np.sort(g2)[1]))
    for alpha in (Fr(1), Fr(3), Fr(10)):
        part, bound = (float(x.mid()) for x in join.lattice_sum(core.FCC, alpha, outer, listed))
        larger = ((float(alpha)**2 + g2)**-2.0).sum()
        assert part < larger < bound
        rest = cell / (2 * np.pi**2 * 2 * np.pi / 7.4 * np.sqrt(outer))         # the integral of |G|^-4 outside
        assert bound - part < 2.5 * rest
        assert part < float(geo["S"][alpha].mid()) < bound                    # geometry() has more shells


# --- the formulas -----------------------------------------------------------------------------------------------------------------------------

def floats(x, n0, alpha, s):
    """(2), (4) and Theorem 3 of the note in floats, N = 1. s: a function, S_alpha/Omega, which has its own test above."""
    k, kp, beta, j, om, zeta, m, low, r = (float(x[i]) for i in ("kappa", "kappa_P", "beta", "j", "omega", "zeta", "M", "rho_min", "R"))
    n0, al, cell = float(n0), float(alpha), 7.4**3 / 4
    c, g = 0.75 * (3 / np.pi)**(1 / 3), 2 * np.pi / 7.4 * np.sqrt(3)
    lieb = lambda kap, bet, f: 2**(2 / 3) * s(1)**(1 / 3) * (2 * kap)**(-1 / 3) * (f * (2 + (1 + 2 * bet) / kap))**(2 / 3)     # noqa: E731
    e, eta = 8 / 9 * c * r, np.sqrt(m * n0)
    b = k * (1 - c * lieb(k, beta, 1) * n0**(1 / 3)) + min(0, kp - e * (2 * eta + eta**2))
    n1 = 4 * om**2 / b**2
    a1, v = m * n1, np.sqrt(4 * np.pi * n1 * b) / g
    f = low**(-1 / 6) * np.sqrt(2 * n1) + a1 * cell**(1 / 6) * 2**(1 / 3)
    w = np.sqrt(s(al)) * (v + 4 / 3 * c * f)
    wp = m / 2 * (r**1.5 * np.sqrt(2) * v + 4 / 3 * c * r * (2 * np.sqrt(n1) + 2 * a1))
    gap = (1 - 2 * w) * k - w * (al**2 + 2 * beta) + kp - wp
    theta = 2 * (zeta + np.sqrt(m / 2) * (r**1.5 * v + 4 / 3 * c * r * (np.sqrt(2 * n1) + a1 * np.sqrt(2)))) / gap
    w2 = np.sqrt(s(al)) * (v + 3 * c * f)
    y = w2 * (al**2 + 2 * beta)
    k2 = (1 - 2 * w2) * (k * (1 - theta**2 / 4) - theta * (zeta + e) - theta**2 * j / 4) - y - e * theta
    k3 = kp - wp - e * (theta + theta**2) - (y + 2 * w2 * wp) / (1 - 2 * w2)
    last = k2 * (1 - c * lieb(k2, beta + y + e * theta, 1 / (1 - 2 * w2)) * (4 * n1)**(1 / 3)) + k3
    return {"b": b, "n1": n1, "drop": 2 * om**2 / b, "D": n1 * b, "gap": gap, "theta": theta, "kappa_2": k2, "kappa_3": k3, "bracket": last}


def sums(geo):
    return lambda a: float(geo["S"][Fr(a)].mid()) / (7.4**3 / 4)


@pytest.mark.parametrize("change", [{}, {"M": Fr("6.16"), "rho_min": Fr("0.0003"), "R": Fr("1.2"), "j": Fr(1)}, {"omega": Fr("0.0000366")}])
@pytest.mark.parametrize("ball", [BALL, (Fr(3, 1000000), Fr(5, 2))])
def test_formulas_against_floats(geo, change, ball):
    t = join.theorems(X | change, geo, *ball)
    for name, value in floats(X | change, *ball, sums(geo)).items():
        assert float(t[name].mid()) == pytest.approx(value, rel=1e-9), name
    assert t["holds"] == {1: True, 2: True, 3: True}


def test_record(geo):
    """The report: bounds on the safe side of the floats, in Ry, and every test with its slack."""
    out = join.join(X, geo)
    assert set(out["verdict"].values()) == {"VERIFIED"}
    assert "LOCAL" in out["statement"]
    small = out["small ball"]
    want = floats(X, Fr(small["n0"]), Fr(small["alpha"]), sums(geo))
    low, high = map(float, small["E(gamma*)_Ry"])
    assert low <= 2 * (float(X["E"][0]) - want["drop"]) and high >= 2 * float(X["E"][1])
    assert high - low == pytest.approx(2 * (want["drop"] + float(X["E"][1] - X["E"][0])), rel=1e-3)
    for key, value in (("n1_at_most", want["n1"]), ("|gamma*-P|^2_at_most", 2 * want["n1"]), ("D(rho*-rho,rho*-rho)_Ry_at_most", 2 * want["D"])):
        assert value * (1 - 1e-3) < float(small[key]) < value * (1 + 1e-3), key
    for key, value in (("b_Ry_at_least", want["b"]), ("gap_g*_Ry_at_least", want["gap"]), ("last_bracket_Ry_at_least", want["bracket"])):
        assert float(small[key]) == pytest.approx(2 * value, rel=1e-3), key
    rows = small["tests, in Hartree and bohr"]
    assert all(r["holds"] and float(r["slack_at_least"]) >= 0 for r in rows) and {r["theorem"] for r in rows} == {1, 2, 3}
    assert Fr(small["n0"]) < Fr(out["large ball"]["n0"])
    json.dumps(out)


@pytest.mark.parametrize("change, verdict", [
    ({"omega": Fr("0.01")}, (False, False, False)),
    ({"rho_min": Fr(0)}, (False, False, False)),
    ({"kappa": Fr(0)}, (False, False, False)),
    ({"eps": Fr(1)}, (False, False, False)),
    ({"E": (Fr(-1), Fr(-2))}, (False, False, False)),
    ({"rho_min": Fr(1, 10**16)}, (True, False, False)),                         # only w and w' have rho_min
    ({"zeta": Fr(1, 20)}, (True, True, False)),                                 # only theta and kappa_2 have zeta
    ({"j": Fr(10**4)}, (True, True, False)),
    ({"M": Fr(30)}, (True, True, False)),
])
def test_one_worse_input(geo, monkeypatch, change, verdict):
    """Each theorem becomes UNKNOWN by the one input it depends on, and the report names a test that failed."""
    monkeypatch.setattr(join, "BALLS", join.BALLS[::6])                        # a coarser search is enough
    monkeypatch.setattr(join, "ALPHAS", join.ALPHAS[1:8:2])
    out = join.join(X | change, geo)
    for k, good in enumerate(verdict, 1):
        said = out["verdict"][f"Theorem {k}"]
        assert said == "VERIFIED" if good else said.startswith("UNKNOWN: ") and len(said) > 12
    small = out["small ball"]
    assert ("E(gamma*)_Ry" in small, "gap_g*_Ry_at_least" in small, "last_bracket_Ry_at_least" in small) == verdict


def test_what_balls_cannot_decide():
    test = join.Tests()
    assert not test(2, "touching", arb(0, 1), arb(1))
    assert not test(3, "not a number", 0, arb("nan"))
    assert test.holds == {1: True, 2: False, 3: False}


def test_rounding_of_the_output():
    assert (join.fixed(Fr(-1, 3), 3, -1), join.fixed(Fr(-1, 3), 3, 1), join.fixed(Fr(2, 3), 3, 1), join.fixed(Fr(-1, 3000), 3, 1)) == ("-0.334", "-0.333", "0.667", "0.000")
    for x, way in itertools.product((Fr(-1, 3), Fr(2, 7)), (1, -1)):
        assert way * (Fr(join.signed(core.ball(x), 4, way)) - x) > 0


# --- the records --------------------------------------------------------------------------------------------------------------------------------

def belong(records):
    """Pairs as read() gives them, with the links of omega set to the other records."""
    m, r, w, q = (copy.deepcopy(records[k]) for k in ("margin", "residual", "omega", "ratio"))
    return (m, {"name": "m", "sha256": "1" * 64}), (r, {"name": "r", "sha256": "2" * 64}), (w, {"name": "w", "sha256": "3" * 64}), (q, {"name": "q", "sha256": "4" * 64})


@pytest.fixture(scope="module")
def records():
    """The records of the repository, with what the next runs will write: the flag of margin.py and the links of omega. The ratio record is made up."""
    m, r, w = (json.loads((LDA / f"{x}.json").read_text()) for x in ("margin-he-fcc-exchange", "residual-he-fcc-exchange-q30", "omega-he-fcc-exchange"))
    m["proved"] = True
    for data in (m, r):                                                         # the files of today, also when the records are older
        for name in data["program_sha256"]:
            if Path(name).name in join.SHARED:
                data["program_sha256"][name] = ratio.code()[Path(name).name]
    kappa, _, beta = rb.from_margin(m, m["frame_sha256"])
    w |= {"condition": rb.CONDITION.format(kappa, beta), "margin_record": {"name": "m", "sha256": "1" * 64}, "residual_record": {"name": "r", "sha256": "2" * 64}}
    q = {"program": "experiments/lda_certificate/ratio.py", "units": "bohr", "frame_sha256": m["frame_sha256"], "density_sha256": m["density_sha256"],
         "p_sha256": r["p_sha256"], "proved": True, "conditional_on": ["|F| <= 1/10000"], "eps_assumed": "1/10000", "program_sha256": ratio.code(),
         "bounds": {"M_upper": "10.5", "rho_min_lower": "0.000268", "R_upper": "1.307"}}
    return {"margin": m, "residual": r, "omega": w, "ratio": q}


def test_inputs(records):
    """Ry to Hartree once; M, rho_min and R stay."""
    x = join.inputs(*belong(records))
    said = records["margin"]["proved_Ry"]
    assert [2 * x[k] for k in ("kappa", "kappa_P", "beta", "nu")] == [Fr(said[k]) for k in ("kappa_lower", "kappa_P_lower", "beta_upper", "nu")]
    assert x["j"] == x["beta"] and (x["M"], x["rho_min"], x["R"]) == (Fr("10.5"), Fr("0.000268"), Fr("1.307"))
    assert 2 * x["E"][0] == Fr(records["residual"]["energy"]["lower_exact"]) and 2 * x["zeta"] == Fr(records["residual"]["sup_QHP"]["exact"])
    assert 2 * x["omega"] == Fr(records["omega"]["omega_exact"])
    assert x["files"]["ratio"]["sha256"] == "4" * 64


FAULTS = [
    ("margin", ("proved",), False, "does not say that its numbers are proved"),
    ("margin", ("proved",), None, "no margin record"),
    ("margin", ("conditional_on",), ["a level"], "conditional"),
    ("margin", ("frame_sha256",), "0", "different frames"),
    ("margin", ("density_sha256",), "0", "different densities"),
    ("margin", ("proved_Ry", "kappa_lower"), 0.59, "not text"),
    ("margin", ("proved_Ry", "kappa_lower"), "0.6", "condition of omega"),
    ("margin", ("proved_Ry", "kappa_P_lower"), "0.2", "nu or kappa_P"),
    ("margin", ("proved_Ry", "nu"), "-1/2", "nu or kappa_P"),
    ("margin", ("parts_Ry", "eps_upper"), "0.0002", "does not discharge"),
    ("residual", ("energy", "conditional"), True, "conditional"),
    ("residual", ("sup_QHP", "conditional"), True, "conditional"),
    ("residual", ("proved",), False, "not proved"),
    ("residual", ("for_omega",), None, "a run that ended"),
    ("residual", ("parts_read_from_state",), ["bands"], "earlier one"),
    ("residual", ("frame_sha256",), "0", "different frames"),
    ("residual", ("p_sha256",), "0", "different polynomials"),
    ("residual", ("energy", "lower_exact"), -2.9, "not text"),
    ("omega", ("margin_record", "sha256"), "0", "another margin record"),
    ("omega", ("residual_record", "sha256"), "0", "another residual record"),
    ("omega", ("condition",), "none", "condition of omega"),
    ("omega", ("frame_sha256",), "0", "different frames"),
    ("omega", ("program",), "other", "program or units"),
    ("omega", ("omega_exact",), "-1/10", "wrong sign"),
    ("ratio", ("proved",), False, "does not say that its numbers are proved"),
    ("ratio", ("proved",), None, "form of its program"),
    ("ratio", ("conditional_on",), ["|F| <= 1/10000", "more"], "condition that is not known"),
    ("ratio", ("frame_sha256",), "0", "different frames"),
    ("ratio", ("bounds", "M_upper"), 10.5, "not text"),
    ("ratio", ("bounds", "M_upper"), "x", "form of its program"),
    ("ratio", ("program_sha256", "core.py"), "0", "different versions"),
]


@pytest.mark.parametrize("which, keys, value, text", FAULTS, ids=[f"{w}-{k[-1]}-{i}" for i, (w, k, _, _) in enumerate(FAULTS)])
def test_refusals(records, which, keys, value, text):
    """None: the field is taken out."""
    bad = copy.deepcopy(records)
    at = functools.reduce(dict.__getitem__, keys[:-1], bad[which])
    if value is None:
        del at[keys[-1]]
    else:
        at[keys[-1]] = value
    with pytest.raises(core.Bad, match=text):
        join.inputs(*belong(bad))


def test_read(tmp_path):
    """The hash is that of the parsed bytes. NaN does not pass as a number."""
    path = tmp_path / "x.json"
    path.write_text('{"a": NaN}')
    data, file = join.read(path)
    assert data == {"a": None} and len(file["sha256"]) == 64
    for text in ("[1]", "{"):
        path.write_text(text)
        with pytest.raises(core.Bad):
            join.read(path)


# --- M on a small frame. Its p is too crude for its own density (|p^3 - rho~| is not below the least rho~), so the density here is p^3 - DROP, through the hook for tests.
# The density of the frame itself goes in only in the full run ------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def small(tmp_path_factory):
    """(frame, file of p): waves up to 10/bohr, 8 columns; p up to 14/bohr."""
    folder = tmp_path_factory.mktemp("ratio")
    with pytest.MonkeyPatch.context() as m:
        m.setattr(fm, "CACHE", folder)
        m.setattr(fm, "save", functools.partial(fm.save, cutoff=392**0.5))
        fm.produce(10.0, 2, 8, (3, 3, 3), folder / "small.xz")
    (folder / "p.json").write_text(json.dumps(rb.propose(check.load(folder / "small.xz")[0], 14)))
    return folder / "small.xz", folder / "p.json"


@pytest.fixture(scope="module")
def density(small):
    cr, nq, *_ = check.read(check.load(small[0])[0])
    gp, _, a = rb.polynomial(cr, json.loads(small[1].read_text()), nq)
    _, (g, n) = cuberoot.powers(cr, gp, a)
    unit = Fr(1, 2**(3 * cuberoot.P_BITS))
    n = [x - (round(DROP / unit) if not v.any() else 0) for x, v in zip(n, g, strict=True)]
    return cuberoot.Density(cr, 1, g, n, unit, Fr(0)), "made up"


@pytest.fixture(scope="module")
def found(small, density):
    return ratio.prove(*small, m=96, rho=density)


def scan(small, rng):
    """(largest 2 P_k(x,x)/rho(x), least rho, largest rho) in floats, rho = p^3 - DROP: k at corners and centres and at random in every wedge, x likewise."""
    data, _ = check.load(small[0])
    cr, nq, _, g, _, u, _, frames = check.read(data)
    gp, _, a = rb.polynomial(cr, json.loads(small[1].read_text()), nq)
    u = u * 2.0**-core.U_BITS
    i = np.arange(12) / 12                                                      # the special points of the cell, where the extremes sit, and random ones
    x = np.concatenate([np.stack(np.meshgrid(i, i, i, indexing="ij"), -1).reshape(-1, 3), rng.random((1500, 3))])
    rho = (np.cos(2 * np.pi * x @ gp.T) @ (a * 2.0**-cuberoot.P_BITS))**3 - float(DROP)
    phi, overlap, best = np.exp(2j * np.pi * x @ g.T) @ u.T, u @ u.T, 0.0
    for f in frames:
        t = np.concatenate([np.array(list(itertools.product((-1, 0, 1), repeat=3))), 2 * rng.random((300, 3)) - 1])
        tables = [np.polynomial.chebyshev.chebvander(t[:, k], f.shape[k] - 1) for k in range(3)]
        c = np.einsum("pi,pj,pk,ijkr->pr", *tables, f[:, :, :, 0, :])
        norm = np.einsum("pi,ij,pj->p", c, overlap, c)
        best = max(best, float((2 * np.abs(phi @ c.T)**2 / norm / (7.4**3 / 4) / rho[:, None]).max()))
    return best, float(rho.min()), float(rho.max())


def test_ratio_against_a_scan(small, found):
    """M, rho_min and R on the safe side of a scan, and M within a factor of it: the grid here is coarse."""
    most, low, high = scan(small, np.random.default_rng(1))
    bound, root = float(found["M"].upper()), float(found["root"].upper())
    assert most < bound < 2.5 * most
    assert low * 0.5 < float(found["rho_low"].lower()) < low
    assert high**(1 / 3) < root < 1.05 * high**(1 / 3)
    assert found["M"].is_finite() and not found["proved"]
    assert most * 0.8 < ratio.sample(*small, m=12, steps=(5, 4, 3)) <= most     # with p^3 > rho below
    assert found["float_M"] >= most * 0.8                                       # the same; the Bernstein coefficients are above the polynomial


def test_ratio_uses_eps_and_the_difference(small, density, found):
    """A larger eps and a larger |p^3 - rho~| give worse bounds; a difference above the least density is refused."""
    worse = ratio.prove(*small, m=96, rho=density, eps=Fr(1, 10))
    assert float((worse["M"] / found["M"]).mid()) == pytest.approx((1 - 1e-4) / 0.9)
    rho, name = density
    with pytest.raises(core.Bad, match="rho > 0"):
        ratio.prove(*small, m=96, rho=(dataclasses.replace(rho, sup=Fr(1, 1000)), name))


def test_record_of_the_ratio(found):
    """A result of the hook gives no record. With the flag set by hand: text, rounded to the safe side."""
    with pytest.raises(core.Bad, match="proves nothing"):
        ratio.record(found, 5.0)
    out = ratio.record(found | {"proved": True}, 5.0)
    assert out["conditional_on"] == ["|F| <= 1/10000"]
    said = {k: Fr(v) for k, v in out["bounds"].items()}
    assert all(isinstance(v, str) for v in out["bounds"].values())
    for key, name, way in (("M_upper", "M", 1), ("rho_min_lower", "rho_low", -1), ("R_upper", "root", 1)):
        assert way * (said[key] - Fr(float(found[name].mid()))) > 0 and float(said[key]) == pytest.approx(float(found[name].mid()), rel=1e-3)


def test_bernstein():
    """The coefficients of T_n give T_n back, and the last one is T_n(1) = 1."""
    from math import comb
    d, s = 6, np.linspace(0, 1, 9)
    b = np.array(ratio.bernstein(d), dtype=float)
    basis = np.array([comb(d, k) * s**k * (1 - s)**(d - k) for k in range(d + 1)]).T
    assert np.allclose(basis @ b, np.polynomial.chebyshev.chebvander(2 * s - 1, d))
    assert np.allclose(b[-1], 1)


def test_waves_on_the_grid():
    """The three products against the sum written out; the rounding bound is above the difference."""
    rng = np.random.default_rng(2)
    g, a, m = np.array(list(itertools.product((-3, 0, 2), (-1, 1), (0, 4)))), rng.normal(size=12), 8
    waves = ratio.Waves(g, m)
    re, im = waves(a)
    j = np.stack(np.meshgrid(np.arange(5), np.arange(8), np.arange(8), indexing="ij"), -1)
    want = np.exp(2j * np.pi * (j @ g.T) / m) @ a
    assert np.abs(re + 1j * im - want).max() < 1e-13
    assert 0 < float(ratio.rounding(Fr(100), waves.steps).mid()) < 1e-11
    with pytest.raises(core.Bad):
        ratio.Waves(g, 7)
