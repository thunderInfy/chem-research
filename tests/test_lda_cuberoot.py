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
from flint import arb, ctx, fmpq

from plain_imports import PlainImports

HERE = Path(__file__).resolve().parent.parent / "experiments" / "lda_certificate"
PROGRAMS = PlainImports(HERE, HERE.parent / "gaproute")
with PROGRAMS:
    import check
    import core
    import cuberoot as cb
    import cuberoot_input as ci
FCC, ONE = cb.CRYSTALS["fcc"], 1 << cb.P_BITS
CONSTANT = {"crystal": "fcc", "pairs": 1, "bound": 0, "unit": "1", "sup_error": "0", "source": "constant", "stars": [1]}


def command(folder, data, *words):
    """cuberoot.py on a density, given as a dictionary or as text: the process and the record, or None."""
    path, out = folder / "in.json", folder / "out.json"
    path.write_text(data if isinstance(data, str) else json.dumps(data))
    out.unlink(missing_ok=True)
    run = subprocess.run([sys.executable, str(HERE / "cuberoot.py"), str(path), *words, "-o", str(out)], capture_output=True, text=True)
    return run, json.loads(out.read_text()) if out.exists() else None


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
        "energy": c * ((np.sqrt(v["energy"]) + e2 * most * np.sqrt(v["p4"]))**2 / 3 + 8 / 3 * v["p_max"] * pairs * e2),
        "energy_square": c * (np.sqrt(v["energy"]) + e2 * most * np.sqrt(v["p4"]))**2 / 3}                      # for (7): no linear term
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
    assert 1 < Fr(record["proved"]["int_rho_d2_over_p4"]["weight_w"]) / Fr(record["float"]["int_rho_d2_over_p4"]) < Fr(11, 10)
    rho, _ = cb.load(path)
    assert float(rho.n[0] * rho.unit * FCC.omega) == pytest.approx(2, abs=1e-12)
    g, _ = cb.lattice(FCC, int(14**2 / float(FCC.kappa.mid())))
    a = cb.propose(rho, g)
    low, high, _ = cb.bounds_of_p(g, a, 96)
    f = cb.floats(rho, g, a)
    assert 0.8 * f["p_min"] < float(low) < f["p_min"] and f["p_max"] < float(high) < 1.02 * f["p_max"]


@pytest.mark.parametrize("name", ["cuberoot-he-fcc.json", "cuberoot-he-fcc-frame-q24.json", "cuberoot-he-fcc-frame-q30.json"])
def test_stored_bounds_are_text(name):
    record = json.loads((HERE / name).read_text())
    proved, floats = record["proved"], record["float"]
    flat = {**proved, **proved["int_rho_d2_over_p4"]}
    del flat["int_rho_d2_over_p4"]
    assert all(type(x) is str and Fr(x) > 0 for x in flat.values()) and Fr(proved["r2_ry2"]) <= Fr(1, 10**9)
    assert all(type(v) is str for e in record["lists_hartree"].values() for x in e.values() for v in x.values())
    assert type(record["input"]["sup_error"]) is str and Fr(record["input"]["sup_error"]) >= 0
    for name in ("p_max", "d_max", "int_d2", "r2_ry2", "operator", "energy"):
        assert Fr(flat[name + "_upper" * (name == "p_max")]) >= Fr(floats[name]) * Fr(999, 1000)     # the floats are rounded to four digits
    assert Fr(flat["p_min_lower"]) < floats["p_min"] and Fr(flat["rho_min_lower"]) < floats["rho_min"]


def test_bounds_keep_their_direction_in_text(tmp_path):
    """p = 1 and rho~ = 1 - 10^-400, where binary64 gives 0; and 10^-6, where the nearest binary64 number is too small."""
    run, record = command(tmp_path, {**CONSTANT, "unit": "0." + "9" * 400}, "0", "-m", "4")
    assert run.returncode == 0, run.stderr
    d, vol = Fr(1, 10**400), FCC.omega
    proved = record["proved"]
    assert d <= Fr(proved["d_max"]) < d * Fr(101, 100)
    for x in (proved["int_d2"], *proved["int_rho_d2_over_p4"].values()):
        assert d * d * vol <= Fr(x) < d * d * vol * Fr(101, 100)
    shown = next(line for line in run.stdout.splitlines() if line.startswith("max |d~|")).split()[-2]
    assert Fr(shown) >= d
    assert Fr(1e-6) < Fr(1, 10**6) <= Fr(cb.up(cb.ball(Fr(1, 10**6))))
    draw = random.Random(3)
    for _ in range(200):
        x = Fr(draw.randrange(1, 10**9), 3**draw.randrange(1, 900))
        low, high = Fr(cb.down(cb.ball(x))), Fr(cb.up(cb.ball(x)))
        assert low < x < high < low * Fr(1002, 1000)
        assert Fr(cb.exact(x)) == x
    assert cb.up(arb(0)) == "0" and cb.exact(Fr(9999999, 10**7)) == "0.9999999" and cb.exact(Fr(24)) == "24" and cb.exact(Fr(1, 3)) == "1/3"


def test_error_of_the_input_is_stored_exactly(tmp_path):
    sup = Fr(1, 3 * 2**70)
    run, record = command(tmp_path, {**CONSTANT, "sup_error": str(sup), "frame_defect": "1/1000"}, "0", "-m", "4")
    assert run.returncode == 0, run.stderr
    assert record["input"]["sup_error"] == str(sup) and Fr(record["input"]["frame_defect"]) == Fr(1, 1000) and record["q"] == "0"


def test_repeated_waves_are_refused():
    """p with each wave twice: the product of the packed p is that of half of it, and the check modulo a prime had a place where the two agree."""
    a, b, e = 34469578591, -89207169, [1, 0, 0]
    g = np.array([[0, 0, 0], e, [-1, 0, 0]] * 2)
    places = np.array([[k, 0, 0] for k in (0, 1, -1, 2, -2, 3, -3)])
    cube = [a**3 + 6 * a * b * b] + [x for x in (3 * b * (a * a + b * b), 3 * a * b * b, b**3) for _ in range(2)]
    rho = cb.Density(FCC, 1, places, cube, Fr(1, 2**(3 * cb.P_BITS)), Fr(0))
    with pytest.raises(cb.Bad, match="twice"):
        cb.prove(rho, g, np.array([a, b, b] * 2, dtype=np.int64), 16)


def test_wave_without_its_negative_is_refused():
    one = cb.Density(FCC, 1, np.zeros((1, 3), dtype=np.int64), [1], Fr(1), Fr(0))
    with pytest.raises(cb.Bad, match="without its negative"):
        cb.prove(one, np.array([[1, 0, 0], [0, 0, 0]]), np.array([1, ONE]), 4)


def test_form_of_both_polynomials():
    """Every fault is put into p and into rho~."""
    g, a, rho = small()

    def refused(words, p=(g, a), r=(rho.g, rho.n)):
        with pytest.raises(cb.Bad, match=words):
            cb.prove(cb.Density(FCC, 1, *r, rho.unit, rho.sup), *p, 48)
    r, n = rho.g, rho.n
    far = np.array([[1 << 62, 0, 0], [-(1 << 62), 0, 0]])
    refused("twice", r=(np.concatenate([r, r[:1]]), [*n, n[0]]))
    refused("without its negative", r=(r[1:], n[1:]))
    refused("without its negative", p=(g[:-1], a[:-1]))
    refused("not even", r=(r, [n[0] + 1, *n[1:]]))
    refused("one coefficient", r=(r, n[:-1]))
    refused("one coefficient", p=(g, a[:-1]))
    refused("out of range", r=(np.concatenate([r, far]), [*n, 1, 1]))
    refused("out of range", p=(np.concatenate([g, far]), np.concatenate([a, [1, 1]])))
    refused("int64", p=(g.astype(float), a))
    refused("int64", p=(g, a.astype(float)))
    refused("int64", r=(r.astype(np.int32), n))
    refused("not integers", r=(r, [float(x) for x in n]))


RAW = json.dumps(CONSTANT)


@pytest.mark.parametrize("data, words", [
    ({**CONSTANT, "unit": f"{2**60 - 1}/{2**60}", "sup_error": f"-3/{2**62}"}, "sup_error is negative"),
    ({**CONSTANT, "stars": [1.5]}, "stars"), ({**CONSTANT, "stars": [True]}, "stars"), ({**CONSTANT, "pairs": 1.5}, "pairs"), ({**CONSTANT, "pairs": 0}, "pairs"),
    ({**CONSTANT, "pairs": True}, "pairs"), ({**CONSTANT, "bound": 0.5}, "bound"), ({**CONSTANT, "unit": 1.0}, "unit"), ({**CONSTANT, "unit": "1/0"}, "unit"),
    ({**CONSTANT, "sup_error": "nan"}, "sup_error"), ({**CONSTANT, "more": 1}, "fields"),
    (RAW.replace('"sup_error": "0"', '"sup_error": 1e-400'), "sup_error"), (RAW[:-1] + ', "sup_error": "0"}', "twice"), (RAW[:-1], "cannot be read")])
def test_input_file_is_refused(tmp_path, data, words):
    """-3/2^62 would make the bound of |d~| four times too small; 1e-400 as a JSON number is read as 0."""
    path = tmp_path / "in.json"
    path.write_text(data if isinstance(data, str) else json.dumps(data))
    with pytest.raises(cb.Bad, match=words):
        cb.load(path)


def test_negative_error_is_refused_by_prove():
    rho = cb.Density(FCC, 1, np.zeros((1, 3), dtype=np.int64), [1], Fr(2**60 - 1, 2**60), Fr(-3, 2**62))
    with pytest.raises(cb.Bad, match="negative"):
        cb.prove(rho, np.zeros((1, 3), dtype=np.int64), np.array([ONE]), 4)


@pytest.mark.parametrize("words", [("0", "-m", "0"), ("0", "-m=-4"), ("-1", "-m", "4"), ("nan", "-m", "4"), ("inf", "-m", "4"), ("0", "-m", "4", "-e=-1/1000"),
                                   ("0", "-m", "4", "-e", "nan")])
def test_arguments_are_refused(tmp_path, words):
    run, record = command(tmp_path, CONSTANT, *words)
    assert run.returncode == 1 and run.stderr.startswith("no bounds: ") and record is None


def test_cut_off_and_labels(tmp_path):
    """q just below the shell N = 19 leaves it out, which q^2 in binary64 did not; eps near 1 keeps its digits."""
    q = "3.7010499726399164"
    assert Fr(q)**2 < 19 * FCC.kappa_pi2 * Fr(98696044010893586188, 10**19)     # a lower bound of pi^2
    below, upto = (len(cb.lattice(FCC, n)[0]) for n in (18, 19))
    run, record = command(tmp_path, CONSTANT, q, "-m", "9", "-e", "0.9999999")
    assert run.returncode == 0, run.stderr
    assert record["waves_of_p"] == below < upto and record["q"] == q
    assert "0.9999999" in record["lists_hartree"] and any(x.startswith("0.9999999 ") for x in run.stdout.splitlines())
    assert len(cb.waves_within(FCC, Fr("3.70104997263992"))) == upto and len(cb.waves_within(FCC, Fr(0))) == 1


def test_largest_eps_is_of_a_stated_set(tmp_path):
    """Here no eps of the set is small enough, and the output says that this is all that None means."""
    run, record = command(tmp_path, {**CONSTANT, "unit": "1000000", "pairs": 50653000}, "0", "-m", "4")
    assert run.returncode == 0, run.stderr
    largest = record["largest_eps"]
    assert largest["whole omega"] is None and "10 <= j <= 99" in largest["searched"] and largest["null"] == "none in this set"
    assert "whole omega: none in this set" in run.stdout and largest["searched"] in run.stdout


def test_frame_defect_is_rounded_up(tmp_path, capsys):
    """One plane wave with the constant coefficient 1023/1024: F = (1023/1024)^2 - 1 exactly. Its four nearest digits, 0.001952, are too small."""
    true = Fr(2047, 2**20)
    with PROGRAMS, ctx.workprec(128):
        g, n = core.lattice(FCC, 1)
        gr = core.grams(FCC, core.potential(FCC, 3, np.zeros(1, dtype=np.int64)), g, n, np.array([[1 << core.U_BITS]]))
        eps = check.frame_bounds(FCC, FCC.wedges[0], gr, core.Frame(np.full((1,) * 5, 1023 / 1024)))[0]
        text, exact = ci.frame_defect(eps)
        ci.write(tmp_path / "rho.json", 0, np.array([1]), Fr(1), Fr(1, 10**6), text, frame_defect=exact)
    assert Fr("0.001952") < true <= Fr(exact) <= Fr(text.split()[-1]) < true + Fr(1, 10**6)
    assert Fr(capsys.readouterr().out.split()[-1]) >= Fr(1, 10**6)
    assert cb.load(tmp_path / "rho.json")[0].defect == Fr(exact)


@pytest.mark.parametrize("average", [False, True])
def test_error_of_the_density_of_a_frame(average):
    """The writer of the frame mode on nine waves and two columns, against fractions: the error of each coefficient stays below eta, and at each
    point below sup. Without the average over the symmetry one error is more than 0.3 of eta, so no factor of 3 is missing in it."""
    with PROGRAMS, ctx.workprec(128):
        g, n = core.lattice(FCC, 3)
        u = np.zeros((2, len(g)), dtype=np.int64)
        u[0] = [1 << 34, 37, 21, -23, 41, 24, 19, -17, 13]
        u[1, 1] = 1 << 34
        v, r = [Fr(1), Fr(1, 8)], range(2)
        cols = [{tuple(x): Fr(k, 2**34) for x, k in zip(g.tolist(), row, strict=True)} for row in u.tolist()]
        s = [[sum(cols[i][x] * cols[j][x] for x in cols[0]) for j in r] for i in r]
        keep = 2 - sum(v[i] * s[i][j] * v[j] for i in r for j in r)                # 1 - F
        c = [[v[i] * keep * v[j] for j in r] for i in r]
        gram = core.arb_mat([[core.ball(x) for x in row] for row in s])
        norm = core.upper(check.frobenius(gram - check.identity(2)) + 1).sqrt()
        ops = core.group(FCC) if average else [np.eye(3, dtype=np.int64)]
        mean, unit, sup, eta = ci.coefficients(FCC, ops, core.arb_mat([[core.ball(x) for x in row] for row in c]), u, g, n, norm)
        eta = check.fraction(eta)
    places, _ = core.lattice(FCC, 4 * int(n.max()))
    plain = defaultdict(Fr)
    for x in cols[0]:
        for y in cols[0]:
            plain[x[0] - y[0], x[1] - y[1], x[2] - y[2]] += 2 * sum(c[i][j] * cols[i][x] * cols[j][y] for i in r for j in r) / FCC.omega
    true = [sum(plain.get(tuple(x), Fr(0)) for x in (np.array(ops).transpose(0, 2, 1) @ q).tolist()) / len(ops) for q in places]
    assert len(mean) == len(places) and sum(map(bool, plain.values())) == 35 and set(plain) <= {tuple(x) for x in places.tolist()}
    error = [int(k) * unit - x for k, x in zip(mean, true, strict=True)]
    worst = max(map(abs, error)) * FCC.omega / eta
    assert (0 if average else 0.3) < worst < 1
    draw = random.Random(5)
    for _ in range(20):
        x = tuple(Fr(draw.randrange(1000), 1000) for _ in range(3))
        assert abs(value(places, error, x)) < cb.ball(sup)
    assert sum(map(abs, error)) < sup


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
