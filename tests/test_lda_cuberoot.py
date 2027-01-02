"""Tests of experiments/lda_certificate/cuberoot.py: values at random points, a density with a known cube root, and faults that must be refused."""
import hashlib
import json
import random
import subprocess
import sys
from collections import defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from flint import arb, fmpq

from plain_imports import PlainImports

HERE = Path(__file__).resolve().parent.parent / "experiments" / "lda_certificate"
with PlainImports(HERE):
    import cuberoot as cb
FCC, ONE = cb.CRYSTALS["fcc"], 1 << cb.P_BITS


def cube_by_hand(g, a):
    """p^3 as a dictionary, by the definition."""
    p = [(tuple(x), v) for x, v in zip(g.tolist(), a.tolist(), strict=True) if v]

    def times(f):
        out = defaultdict(int)
        for x, v in f.items():
            for y, u in p:
                out[x[0] + y[0], x[1] + y[1], x[2] + y[2]] += v * u
        return out
    return times(times(dict(p)))


def value(g, c, x):
    """sum c_g cos(2 pi g.x) at a rational point, in balls, one cosine for each wave."""
    total = arb(0)
    for v, k in zip(g.tolist(), c, strict=True):
        t = 2 * sum(a * b for a, b in zip(v, x, strict=True))
        total += cb.ball(k) * arb.cos_pi_fmpq(fmpq(t.numerator, t.denominator))
    return total


def small(bump=0):
    """A positive p0 of few waves, and rho = p0^3 + bump (1/2^20) cos-star of |G|^2 ~ 8: p0, its places, the density."""
    g, n = cb.lattice(FCC, 11)
    a = np.array([{0: ONE // 2, 3: ONE // 32, 4: -ONE // 64, 8: ONE // 128, 11: ONE // 256}[x] for x in n.tolist()], dtype=np.int64)
    c = cube_by_hand(g, a)
    for v, k in zip(g.tolist(), n.tolist(), strict=True):
        if k == 8:
            c[tuple(v)] += bump * 2**(3 * cb.P_BITS - 20)
    places = np.array(sorted(c), dtype=np.int64)
    return g, a, cb.Density(FCC, 1, places, [c[tuple(x)] for x in places.tolist()], Fr(1, 2**(3 * cb.P_BITS)), Fr(0))


@pytest.fixture(scope="module")
def bumped():
    g, _, rho = small(bump=40)
    a = cb.propose(rho, g, 48)
    return rho, g, a, cb.prove(rho, g, a, 48, limit=Fr(1))


def test_density_with_known_cube_root():
    g, a, rho = small()
    assert np.array_equal(cb.propose(rho, g, 48), a)
    b = cb.prove(rho, g, a, 48)
    assert b.d_max == 0 and b.d_square == 0 and b.residual == 0 and b.energy == 0
    assert all(alone == 0 for alone, _ in b.lists(Fr(1, 1000)).values())
    # 2^-132 off in one pair of waves is seen
    k = rho.g.tolist().index([1, 0, 0])
    rho.n[k] += 1
    rho.n[rho.g.tolist().index([-1, 0, 0])] += 1
    assert cb.prove(rho, g, a, 48).d_max == arb(2)**(1 - 3 * cb.P_BITS)


def test_bounds_at_random_points(bumped):
    rho, g, a, b = bumped
    draw = random.Random(7)
    w, t = cb.weight(g, a)
    coefficients = [Fr(x, ONE) for x in a.tolist()]
    density = [x * rho.unit for x in rho.n]
    points = [tuple(Fr(draw.randrange(10**6), 10**6) for _ in range(3)) for _ in range(40)]
    worst = 0.0
    for x in [(Fr(0),) * 3, (Fr(1, 2),) * 3, *points]:
        p, r = value(g, coefficients, x), value(rho.g, density, x)
        d = p**3 - r
        assert b.p_min < p < b.p_max and b.rho_low < r and abs(d) < b.d_max
        assert p * value(g, [Fr(k, 2**cb.W_BITS) for k in w.tolist()], x) > cb.ball(t)
        worst = max(worst, float(abs(d)))
    assert worst > 0.3 * float(b.d_max)


def grids(rho, g, a, m=40):
    """p and rho on a grid by plain matrix products in floats, no FFT."""
    def values(h, c):
        wave = [np.exp(2j * np.pi * np.outer(np.arange(m), h[:, i]) / m) for i in range(3)]
        return np.einsum("ag,bg,cg,g->abc", *wave, np.array(c, dtype=float), optimize=True).real
    return values(g, [x / ONE for x in a.tolist()]), values(rho.g, [float(x * rho.unit) for x in rho.n])


def test_integrals_and_lists(bumped):
    """The three lists against densities rho = (1 + eps^2 u) rho~ with 0 <= u <= 1, where everything can be computed directly."""
    rho, g, a, b = bumped
    p, r0 = grids(rho, g, a)
    d, vol, c = p**3 - r0, float(FCC.omega), 0.75 * (3 / np.pi)**(1 / 3)
    assert float(b.d_square) == pytest.approx(vol * np.mean(d**2), rel=1e-9)
    exact = vol * np.mean(r0 * d**2 / p**4)
    # loose here by 3.4, and that is no fault: with 5 shells p w >= t loses 1.6, and the waves of d~ beyond 2 q enter by their absolute sum.
    # For helium the two are within 10%: test_committed_density_and_record
    assert exact <= float(b.residual) <= 4 * exact
    assert float(b.residual) < float(b.residual_flat) < float(b.residual_crude)
    assert vol * np.mean(d**2 / p**2) <= float(b.energy)
    assert vol * np.mean(p**4) == pytest.approx(float(b.p4), rel=1e-9) and vol * np.mean(p**6) == pytest.approx(float(b.p6), rel=1e-9)
    m = p.shape[0]
    k = np.stack(np.meshgrid(*[np.rint(np.fft.fftfreq(m) * m)] * 3, indexing="ij"), -1)
    g2 = np.einsum("...i,ij,...j->...", k, FCC.m, k) * float(FCC.kappa.mid())
    g2[0, 0, 0] = np.inf
    pairs = vol * r0.mean() / 2                                            # the list is used with its own N; this rho is not 2 N
    b = cb.Bounds(**{**vars(b), "pairs": int(np.ceil(pairs))})
    for eps in (Fr(0), Fr(1, 100), Fr(1, 10)):
        lists = {name: float(x[1]) for name, x in b.lists(eps).items()}
        for shape in (1.0, (r0 / r0.max()), np.random.default_rng(1).random(r0.shape)):
            r = r0 * (1 + float(eps)**2 * shape)
            hartree = np.fft.ifftn(4 * np.pi / g2 * np.fft.fftn(r - r0)).real
            x = -4 * c / 3 * (np.cbrt(r) - p) + hartree
            assert np.sqrt(vol * np.mean(r * x**2) / 2) <= lists["residual"] + 1e-15
            assert np.max(20 / 9 * c * abs(p - np.cbrt(r)) + abs(hartree)) <= lists["operator"] + 1e-15
            gap = c * vol * np.mean(r**(4 / 3) - p**4 - 4 / 3 * p * (r0 - p**3))
            # the 8/3 term of the list allows int (rho - rho~) up to 2 N eps^2
            assert -1e-14 <= gap <= lists["energy"] + 1e-14


@pytest.mark.parametrize("pairs", [1, 3])
def test_lists_term_by_term(bumped, pairs):
    """The lists against the formulas of section 5 of the note, typed again in floats. The comparison above is too loose to miss a term."""
    b = cb.Bounds(**{**vars(bumped[3]), "pairs": pairs})
    v = {k: float(x) for k, x in vars(b).items() if k not in ("cr", "pairs")}
    c, omega, e2 = 0.75 * (3 / np.pi)**(1 / 3), float(FCC.omega), 0.01         # eps = 1/10
    g2 = 3 * (2 * np.pi)**2 / (4 * omega)**(2 / 3)                         # the shortest wave, (1,1,1) of the cubic cell of volume 4 Omega
    most = (1 + v["eta"]) / (1 - e2)                                         # rho <= most p^3
    cube = (v["p_max"]**3 + v["d_max"]) / (1 - e2)                           # R^3
    rho3_p4 = most**3 * np.sqrt(v["p4"] * v["p6"])                           # int rho^3/p^4 <= most^3 int p^5
    assert v["residual_flat"] == pytest.approx((1 + v["eta"]) / v["p_min"] * v["d_square"], rel=1e-9)
    assert v["rho_low"] == pytest.approx(v["p_min"]**3 - v["d_max"], rel=1e-9) and v["eta"] == pytest.approx(v["d_max"] / v["p_min"]**3, rel=1e-9)
    assert v["energy"] * (1 + v["eta"]) * v["p_min"] == pytest.approx(v["residual"], rel=1e-9)   # both come from int d~^2/p
    want = {
        "residual": 4 / 3 * c * (np.sqrt(v["residual"] / (1 - e2) / 2) + e2 * np.sqrt(rho3_p4 / 2)) + 4 * np.pi / g2 * np.sqrt(pairs) * cube * e2,
        "operator": 20 / 9 * c * (v["d_max"] + e2 * cube) / v["p_min"]**2 + 4 * np.pi * np.sqrt(v["s0"] / omega) * e2 * np.sqrt(cube * 2 * pairs),
        "energy": c * ((np.sqrt(v["energy"]) + e2 * most * np.sqrt(v["p4"]))**2 / 3 + 8 / 3 * v["p_max"] * pairs * e2)}
    assert {k: float(x[1]) for k, x in b.lists(Fr(1, 10)).items()} == pytest.approx(want, rel=1e-9)


def waves(directions):
    """a + mean of cos(2 pi x_i) over the directions, with its value a - 1 at x_i = 1/2."""
    g, _ = cb.lattice(FCC, 3)
    places = g.tolist()

    def p(low):
        a = np.zeros(len(g), dtype=np.int64)
        a[places.index([0, 0, 0])] = ONE + int(low * ONE)
        for i in directions:
            for s in (1, -1):
                v = [0, 0, 0]
                v[i] = s
                a[places.index(v)] = ONE // (2 * len(directions))
        return a
    return g, p


@pytest.mark.parametrize("directions", [(0,), (1,), (2,), (0, 1)])
def test_dip_between_grid_points(directions, monkeypatch):
    """p < 0 only at points that an odd grid misses by half a step: there the allowance of bend is reached up to 4th order, so no factor of it
    can be missing. With 1% less, the same p passes, so this test sees such a fault."""
    g, p = waves(directions)
    a, m = p(-1e-6), 65
    half = [Fr(1, 2) if i in directions else Fr(0) for i in range(3)]
    assert value(g, [Fr(x, ONE) for x in a.tolist()], half) < 0
    assert cb.grid_range(g, a, m)[0] > 0
    with pytest.raises(cb.Bad, match="not proved"):
        cb.bounds_of_p(g, a, m)
    low, high, _ = cb.bounds_of_p(g, p(1e-3), m)                           # a positive one passes, with a bound below its minimum 1e-3
    assert 0.998e-3 < float(low) < 1e-3 and 2.001 < float(high) < 2.003
    whole = cb.bend
    monkeypatch.setattr(cb, "bend", lambda *x: whole(*x) * 99 / 100)
    assert cb.bounds_of_p(g, a, m)[0] > 0


def test_dip_refused_by_the_whole_program():
    g, p = waves((0,))
    a = p(-0.01)
    c = cube_by_hand(g, a)
    places = np.array(sorted(c), dtype=np.int64)
    rho = cb.Density(FCC, 1, places, [c[tuple(x)] for x in places.tolist()], Fr(1, 2**(3 * cb.P_BITS)), Fr(0))
    with pytest.raises(cb.Bad, match="not proved"):
        cb.prove(rho, g, a, 9)


def test_wrong_coefficient_of_p():
    g, a, rho = small()
    one, two = g.tolist().index([1, 0, 0]), g.tolist().index([-1, 0, 0])
    bad = a.copy()
    bad[one] += 1
    with pytest.raises(cb.Bad, match="not even"):
        cb.prove(rho, g, bad, 48)
    bad[one] += ONE // 2**12
    bad[two] = bad[one]
    with pytest.raises(cb.Bad, match="over the limit"):
        cb.prove(rho, g, bad, 48)


@pytest.mark.parametrize("which", [0, 1])
def test_dropped_shell_of_a_power(which, monkeypatch):
    g, a, rho = small()
    whole = cb.powers

    def fault(*x):
        out = list(whole(*x))
        h, c = out[which]
        n = np.einsum("ij,jk,ik->i", h, FCC.m, h)
        last = max(k for k, v in zip(n.tolist(), c, strict=True) if v)
        out[which] = (h, [0 if k == last else v for k, v in zip(n.tolist(), c, strict=True)])
        return out
    monkeypatch.setattr(cb, "powers", fault)
    with pytest.raises(cb.Bad, match="is wrong"):
        cb.prove(rho, g, a, 48)


def test_error_of_the_input_is_counted(bumped):
    rho, g, a, b = bumped
    sup = Fr(1, 10**4)
    c = cb.prove(cb.Density(rho.cr, 1, rho.g, rho.n, rho.unit, sup), g, a, 48, limit=Fr(1))
    assert float(c.d_max - b.d_max) == pytest.approx(1e-4, rel=1e-9) and float(b.rho_low - c.rho_low) == pytest.approx(1e-4, rel=1e-9)
    p, r0 = grids(rho, g, a)
    for s in (1e-4, -1e-4):
        d = p**3 - r0 - s
        assert float(FCC.omega) * np.mean((r0 + s) * d**2 / p**4) <= float(c.residual)
        assert float(FCC.omega) * np.mean(d**2 / p**2) <= float(c.energy)
    with pytest.raises(cb.Bad, match="rho~ > 0"):
        cb.prove(cb.Density(rho.cr, 1, rho.g, rho.n, rho.unit, Fr(1, 4)), g, a, 48, limit=Fr(1))


def test_sum_of_inverse_fourth_powers():
    _, n = cb.lattice(FCC, 20000)
    part = float(np.sum(1 / (float(FCC.kappa.mid()) * n[1:])**2))
    for outer in (1000, 3000):
        assert part < float(cb.inverse_fourth(FCC, outer)) < 1.25 * part


def test_committed_density_and_record():
    """The stored helium density with a short p, against floats; and the record belongs to this density."""
    path = HERE / "density-he-fcc-lda-80.json"
    record = json.loads((HERE / "cuberoot-he-fcc.json").read_text())
    assert record["input"]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert record["proved"]["r2_ry2"] <= 1e-9 and 0 < record["proved"]["p_min_lower"] < record["float"]["p_min"]
    assert 1 < record["proved"]["int_rho_d2_over_p4"]["weight_w"] / record["float"]["int_rho_d2_over_p4"] < 1.1
    rho, _ = cb.load(path)
    assert float(rho.n[0] * rho.unit * FCC.omega) == pytest.approx(2, abs=1e-12)
    g, _ = cb.lattice(FCC, int(14**2 / float(FCC.kappa.mid())))
    a = cb.propose(rho, g)
    low, high, _ = cb.bounds_of_p(g, a, 96)
    f = cb.floats(rho, g, a)
    assert 0.8 * f["p_min"] < float(low) < f["p_min"] and f["p_max"] < float(high) < 1.02 * f["p_max"]


def test_output_makes_no_claim(tmp_path):
    """The command on a small density: it says what the bounds are for, prints the assumptions, and a target that is missed ends it."""
    g, n = cb.lattice(FCC, 11)
    stars = [2**55 // 4, 2**55 // 64, 0, 0, 0]
    path = tmp_path / "rho.json"
    data = {"crystal": "fcc", "pairs": 1, "bound": 11, "unit": str(Fr(1, 2**55)), "sup_error": "0", "source": "a test"}
    path.write_text(json.dumps({**data, "stars": stars}))
    run = [sys.executable, str(HERE / "cuberoot.py"), str(path)]
    good = subprocess.run([*run, "9", "-m", "48"], capture_output=True, text=True)
    assert good.returncode == 0, good.stderr
    assert "bounds for the declared rho~. Assumptions:" in good.stdout and "VERIFIED" not in good.stdout and "certified" not in good.stdout
    bad = subprocess.run([*run, "2", "-m", "48"], capture_output=True, text=True)
    assert bad.returncode != 0 and "over the limit" in bad.stderr
