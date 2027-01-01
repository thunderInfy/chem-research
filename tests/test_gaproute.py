"""The gap route (experiments/gaproute): the checker on small certificates, against a second evaluation, and with errors made on purpose.

The small certificates have too few plane waves for a useful lower bound; what is tested is that every number is the right one.
experiments/onestate/evaluator.py was written from the definition of the functional and shares no code with the checker."""
import io
import json
import lzma
import sys
import warnings
import zipfile
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent.parent
# Plain names, used by other experiments too (rhf3k, for one, has a check.py as well): ours are imported here, then
# sys.modules and sys.path are put back. difference.py is among them, so that difference.check is the module `check` of this file.
OURS = "check", "core", "evaluator", "difference", "ion_balls"
theirs = {name: sys.modules.pop(name) for name in OURS if name in sys.modules}
before = list(sys.path)
sys.path[:0] = [str(ROOT / "experiments" / "gaproute"), str(ROOT / "experiments" / "onestate")]
try:
    import check
    import core
    import difference
    import evaluator
finally:
    sys.path[:] = before
    for name in OURS:
        sys.modules.pop(name, None)
    sys.modules.update(theirs)

pytestmark = pytest.mark.xdist_group("gaproute")
SMALL = [c for c in ("fcc", "hcp") if (ROOT / f"tests/data/gaproute-{c}-small.xz").exists()]
# Certified before by another route (notes/theorems.md, T7 and T8), Ry per primitive cell, rounded outward
KNOWN = {"fcc": (-1.4058228752, -1.40580999), "hcp": (-2.81189987, -2.81185459)}


@pytest.fixture(autouse=True)
def the_bits_of_the_checker():
    """Many tests here call parts of core.py, which sets its precision only at import; check.check sets it at every call."""
    ctx.prec = 128


@lru_cache
def small(name):
    return check.load(ROOT / f"tests/data/gaproute-{name}-small.xz")[0]


@lru_cache
def good(name):
    """A test run without the gap: its output has test_low and test_high, no proved end."""
    return check.check(small(name), skip_gap=True)


def number(text):
    """Midpoint of a printed ball."""
    return float(text.strip("[]").split(" +/-")[0])


def state(data, points):
    """Weights, reduced k, and orthonormal vectors on the plane waves of the certificate at Gauss points of the wedges, in floats."""
    cr, _, _, g, _, u, _, frames = check.read(data)
    x, w = np.polynomial.legendre.leggauss(points)
    u = np.ldexp(u.astype(float), -core.U_BITS)
    for wedge, share, c in zip(cr.wedges, core.shares(cr), frames, strict=True):
        p = np.array([[float(q) for q in v] for v in wedge])
        for (i, a), (j, b), (k, d) in ((s, t, r) for s in enumerate((1 + x) / 2) for t in enumerate((1 + x) / 2) for r in enumerate((1 + x) / 2)):
            if cr.top is None:
                xi, jac = a * ((1 - b) * p[1] + b * ((1 - d) * p[2] + d * p[3])), 6 * a * a * b
            else:
                xi, jac = a * ((1 - b) * p[1] + b * p[2]) + d * np.array([float(q) for q in cr.top]), 2 * a
            t = [np.cos(np.arange(m) * np.arccos(2 * y - 1)) for m, y in zip(c.shape, (a, b, d), strict=False)]
            psi = np.einsum("i,j,k,ijkab->ab", *t, c, optimize=True) @ u
            yield float(share) * w[i] * w[j] * w[k] / 8 * jac, xi, g, np.linalg.qr(psi.T)[0]


@pytest.mark.parametrize("name", SMALL)
def test_energy_against_the_evaluator(name):
    """B0 + |sigma - s|^2/2 is the energy of the trial state. A Hartree term twice too large is refused by the checker: its bound for
    (H3) fails (that alone does not say where the bands are). One half as large passes the checker; it is seen here, by about 1 Ry per atom."""
    data, crystal = small(name), getattr(evaluator, name)()
    blocks = [(w, xi @ crystal.b, g, c) for w, xi, g, c in state(data, 5)]
    assert abs(sum(b[0] for b in blocks) - 1) < 1e-12
    energy = evaluator.energy(crystal, blocks)[0]["total"]
    out = good(name)
    inside = number(out["B0"]) + number(out["a"])**2 / 2
    assert abs(energy - inside) < 2e-5                                                 # frame not orthonormal, 5 Gauss points
    assert energy < out["test_high"]
    with pytest.raises(core.Bad, match="H3"):
        check.check(data, skip_gap=True, hartree=2)
    wrong = check.check(data, skip_gap=True, hartree=arb("0.5"))
    assert abs(energy - number(wrong["B0"]) - number(wrong["a"])**2 / 2) > 1


@pytest.mark.parametrize("name", SMALL)
def test_residual_against_a_direct_product(name):
    """Tr U*H^2 U at single k, with H applied in the program below. The part of v*u outside the sphere is most of it: without it (inside=True)
    the checker itself notices nothing and gives an interval that is too narrow; this comparison sees it."""
    data = small(name)
    cr, nq, stars, g, n, u, _, frames = check.read(data)
    crystal = getattr(evaluator, name)()
    pot = core.potential(cr, nq, stars)
    s = np.ldexp(pot.s.astype(float), -core.V_BITS)
    v = crystal.V(pot.g).real + crystal.W(pot.g, s).real
    assert abs(v - np.ldexp(pot.v.astype(float), -core.V_BITS)).max() < 1e-13
    shape = tuple(2 * (abs(g).max(0) + abs(pot.g).max(0)) + 1)
    field = np.zeros(shape)
    field[tuple(pot.g.T)] = v
    field = np.fft.ifftn(field) * field.size
    everywhere = evaluator.box(shape)
    gr, cut = core.grams(cr, pot, g, n, u), core.grams(cr, pot, g, n, u, inside=True)
    f, wedge = core.Frame(frames[0]), cr.wedges[0]
    t = [arb("0.3"), arb("-0.4"), arb("0.7")]
    bands = next(f.slices([[x] for x in t]))
    xi = core.wedge_point(cr, wedge, t)
    z = [core.momenta(cr, xi)]
    _, sm, mm = core.small_forms(cr, gr, bands, z)
    exact, inner = check.squares(gr, bands, z, sm, mm)[0], check.squares(cut, bands, z, sm, mm)[0]
    k = np.array([float(x.mid()) for x in xi]) @ crystal.b
    direct = 0
    for i, b in enumerate(bands):
        psi = np.zeros(shape, complex)
        psi[tuple(g.T)] = np.array([float(x.mid()) for x in b.entries()]) @ np.ldexp(u.astype(float), -core.U_BITS)
        h = np.fft.fftn(np.fft.ifftn(psi) * field) + ((k + everywhere @ crystal.b)**2).sum(1).reshape(shape) * psi
        assert abs(np.vdot(psi, h).real - float(mm[i, i][0].mid())) < 1e-11
        direct += np.vdot(h, h).real
    assert abs(direct - float(exact.mid())) < 1e-9
    assert direct - float(inner.mid()) > .1


@pytest.mark.parametrize("name", SMALL)
def test_a_changed_certificate_stays_valid(name):
    """A wrong coefficient of the frame, or s times 1.01 (a wrong charge), gives another true statement. s_0 is not in the certificate at all."""
    cr, _, stars, *_ = check.read(small(name))
    data = dict(small(name))
    data["c0"] = data["c0"].copy()
    data["c0"][1, 0, 0, 0, 2] += 0.03
    out = check.check(data, skip_gap=True)
    assert KNOWN[name][0] < out["test_high"]
    assert number(out["q"]) > number(good(name)["q"])
    assert out["test_high"] != good(name)["test_high"]
    scaled = {**small(name), "s": check.shuffle(np.rint(stars * 1.01).astype(np.int64))}
    out = check.check(scaled, skip_gap=True)
    assert KNOWN[name][0] < out["test_high"]
    assert number(out["a"]) > number(good(name)["a"])


@pytest.mark.parametrize("name", SMALL)
def test_gap(name):
    """The gap is proved for beta of the certificate and refused for beta = 1 Ry, above the level n+1: the second
    for fcc, the third for hcp."""
    cr, nq, stars, *_, beta, _ = check.read(small(name))
    pot = core.potential(cr, nq, stars)
    check.gap(cr, pot, beta)
    with pytest.raises(core.Bad, match="no gap above beta|middle block"):
        check.gap(cr, pot, Fr(1))


def test_the_volume_test_of_the_wedges():
    """A wedge left out, or all of them, is noticed. A wedge in the wrong place with the right volume is not: Lemmas 4 and 5 are the proof."""
    for wedges in (core.FCC.wedges[:2], []):
        with pytest.raises(core.Bad, match="do not fill"):
            core.shares(core.FCC, wedges)
    a, b, c = core.FCC.wedges
    volumes = [abs(core.det3(w[1:])) for w in (a, b, c)]
    double = [(a, b, c)[i] for i in ((0, 0, 2) if volumes[0] == volumes[1] else (0, 1, 1) if volumes[1] == volumes[2] else (0, 1, 0))]
    core.shares(core.FCC, double)


@pytest.mark.parametrize("switch", [{"skip_gap": True}, {"skip_gap": True, "inside": True}, {"skip_gap": True, "hartree": arb(1)}])
def test_a_test_run_gives_nothing_that_reads_like_a_result(switch, capsys):
    out = check.check(small("fcc"), **switch)
    assert out["test_only"] == "nothing is proved" and not [k for k in out if "lower" in k or "upper" in k]
    text = capsys.readouterr().out
    assert "TEST RUN" in text and "PROVED" not in text


@pytest.mark.parametrize("name", ["fcc", "hcp"])
def test_symmetry_is_tested(name):
    """One coefficient of v changed by one unit is refused; for hcp the sign (-1)^g3 is needed for half of the operations."""
    cr = core.CRYSTALS[name]
    g, _ = core.lattice(cr, 400)
    g = g[1:]
    v = np.rint(getattr(evaluator, name)().V(g).real * 2**40).astype(np.int64)
    box = core.Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    first = np.min([place[box.index(g @ t)] for t in core.group(cr)], axis=0)
    v = np.abs(v[first]) * np.sign(v)                                                  # the same size on a whole star
    chi = [c for _, c in core.characters(cr, g, v)]
    assert len(chi) == {"fcc": 48, "hcp": 24}[name] and chi.count(2) == {"fcc": 0, "hcp": 12}[name]
    v[np.flatnonzero(v)[5]] += 1
    with pytest.raises(core.Bad, match="symmetry"):
        core.characters(cr, g, v)


def odd_star(cr, bound):
    """The lattice without 0, the first g of each star, the sign of each g on its star (0 where s must be 0), and a star with
    both signs (None for fcc, where all signs are 1)."""
    g = core.lattice(cr, bound)[0][1:]
    box = core.Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    first = np.min([place[box.index(g @ t)] for t in core.group(cr)], axis=0)
    signs = np.zeros(len(g), dtype=np.int64)
    for t in core.group(cr):
        hit = place[box.index(g @ t)] == first
        signs[hit] += np.where(core.glide(cr, t) & (g[hit, 2] % 2 == 1), -1, 1)
    order = len(core.group(cr)) // np.bincount(first, minlength=len(g))[first]
    size = np.array([abs(float(x.mid())) for x in core.structure(cr)])[(g @ np.array(cr.twelfths)) % 12]
    signs = np.where((abs(signs) == order) & (size > .5), np.sign(signs), 0)
    star = next((i for i in np.unique(first) if set(signs[first == i]) == {-1, 1}), None)
    return g, first, signs, star


def test_the_star_of_the_smallest_integer():
    """-(-2^63) = -2^63 in int64, so a star with this value kept one sign everywhere, and a test that repeats the product saw nothing. The old
    checker accepted a certificate made this way and printed an upper end below the energy (experiments/gaproute/attack.md)."""
    cr, low = core.HCP, -(1 << 63)
    g, first, signs, star = odd_star(cr, 1000)
    reps = np.unique(first)
    stars = np.where(reps == star, low, abs(signs[reps]) << 50)
    with pytest.raises(core.Bad, match="s is too large"):
        core.potential(cr, 1000, stars)
    v = np.where(first == star, low, 0)                                                # one sign on the whole star: not the symmetry of hcp
    with pytest.raises(core.Bad, match="too large"):
        core.characters(cr, g, v)
    rep = np.where(np.arange(len(g)) == star, low, 0)
    with pytest.raises(core.Bad, match="not its star"):
        core.same_as_star(g, first, signs, rep, rep[first] * signs, "s")
    core.potential(cr, 1000, abs(signs[reps]) << 50)                                    # an ordinary value on every star passes


def test_a_sign_or_a_zero_that_is_wrong_on_a_star():
    """An ordinary value with one wrong sign (together with -g), one missing zero, or a coefficient that differs at -g."""
    g, first, signs, star = odd_star(core.HCP, 1000)
    rep = np.where(first == np.arange(len(g)), 3 * 2**40 + np.arange(len(g)), 0)
    x = rep[first] * signs
    core.same_as_star(g, first, signs, rep, x, "v")
    core.characters(core.HCP, g, x)
    member = np.flatnonzero(first == star)[1]
    pair = (g == g[member]).all(1) | (g == -g[member]).all(1)
    assert pair.sum() == 2
    zero = g == g[np.flatnonzero(signs == 0)[0]]
    for wrong in (np.where(pair, -x, x), np.where(zero.all(1), 1, x), np.where(np.arange(len(g)) == member, -x, x)):
        with pytest.raises(core.Bad, match="not its star"):
            core.same_as_star(g, first, signs, rep, wrong, "v")
        with pytest.raises(core.Bad, match="symmetry"):
            core.characters(core.HCP, g, wrong)
    lone = np.arange(len(g))                                                           # every g its own star: only the test of -g is left
    with pytest.raises(core.Bad, match="not even"):
        core.same_as_star(g, lone, np.ones(len(g), dtype=np.int64), lone, lone, "v")


def test_the_table_of_the_structure_factor():
    """The integer pairs a + b sqrt 3 are the balls 2 cos(pi j / 6), and different pairs are different numbers."""
    for cr in core.CRYSTALS.values():
        table = [int(a) + int(b) * arb(3).sqrt() for a, b in core.exact_structure(cr)]
        assert all(x.overlaps(y) for x, y in zip(table, core.structure(cr), strict=True))
        assert max(float(core.upper(x - y)) for x, y in zip(table, core.structure(cr), strict=True)) < 1e-30


@lru_cache
def tiny():
    """A certificate of fcc with the right form and a few plane waves. It proves nothing; read() takes it."""
    g = core.lattice(core.FCC, 30)[0]
    u = np.random.default_rng(1).integers(-2**20, 2**20, (2, len(g)))
    frame = np.zeros((2, 2, 2, 1, 2))
    return {"crystal": np.array("fcc"), "nk": np.array(30), "nq": np.array(40), "columns": np.array(2), "beta1024": np.array(51),
            "s": check.shuffle(np.arange(5)), "shift": np.array([0, 5]), "u": check.shuffle(u), "c0": frame, "c1": frame, "c2": frame}


def replaced(key, value):
    data = dict(tiny())
    if value is None:
        del data[key]
    else:
        data[key] = value(data[key]) if callable(value) else value
    return data


def with_entry(x, index, value):
    x = x.copy()
    x[index] = value
    return x


def first_u(value):
    """The bytes of u with this integer at the first place."""
    return lambda b: check.shuffle(with_entry(check.unshuffle(b, (2, -1)), (0, 0), value))


MALFORMED = {
    "s from -2^63 is left to potential()": ("s", check.shuffle(np.array([-2**63])), None),
    "u = -2^63": ("u", first_u(-2**63), "column is too large"),
    "u = 2^62, gone after the shift": ("u", lambda b: check.shuffle(with_entry(check.unshuffle(b, (2, -1)), (1, 0), 2**62)), "column is too large"),
    "u just above the range": ("u", first_u(2**35 + 1), "column is too large"),
    "u at the end of the range": ("u", first_u(-2**35), None),
    "u of another length": ("u", lambda b: b[:, :-1], "u: shape"),
    "u of another type": ("u", lambda b: b.astype(np.int64), "u: type"),
    "s with 7 planes": ("s", np.zeros((7, 5), dtype=np.uint8), "s: shape"),
    "s empty": ("s", np.zeros((8, 0), dtype=np.uint8), "s: shape"),
    "shift negative": ("shift", np.array([0, -1]), "shift"),
    "shift of 64": ("shift", np.array([0, 64]), "shift"),
    "shift that wraps to 0": ("shift", np.array([0, 2**64 - 2**32], dtype=np.uint64), "shift: type"),
    "shift in floats": ("shift", np.array([0.0, 5.5]), "shift: type"),
    "one shift": ("shift", np.array([0]), "shift: shape"),
    "nk in floats": ("nk", np.array(30.7), "nk: type"),
    "nk a list": ("nk", np.array([30]), "nk: type"),
    "nk negative": ("nk", np.array(-1), "sizes"),
    "no columns": ("columns", np.array(0), "sizes"),
    "beta 0": ("beta1024", np.array(0), "beta"),
    "beta huge": ("beta1024", np.array(2**40), "beta"),
    "another crystal": ("crystal", np.array("bcc"), "crystal"),
    "crystal a number": ("crystal", np.array(1), "crystal"),
    "frame with an empty axis": ("c1", np.zeros((0, 2, 2, 1, 2)), "c1: shape"),
    "frame of a huge degree": ("c1", np.zeros((65, 1, 1, 1, 2)), "c1: shape"),
    "frame for two atoms": ("c1", np.zeros((2, 2, 2, 2, 2)), "c1: shape"),
    "frame in single precision": ("c1", np.zeros((2, 2, 2, 1, 2), dtype=np.float32), "c1: type"),
    "frame with a nan": ("c1", with_entry(np.zeros((2, 2, 2, 1, 2)), (0, 0, 0, 0, 0), np.nan), "not finite"),
    "no frame": ("c2", None, "not those of a certificate"),
    "no nk": ("nk", None, "missing"),
    "a field too many": ("weights", np.zeros(3), "not those of a certificate"),
}


@pytest.mark.parametrize("case", MALFORMED)
def test_malformed_fields(case):
    key, value, message = MALFORMED[case]
    data = replaced(key, value)
    if message is None:
        check.read(data)
    else:
        with pytest.raises(core.Bad, match=message):
            check.read(data)


def test_no_vector_of_the_potential():
    """fcc with nq = 1: the ball holds G = 0 only, and s has one entry. A refusal, and no error of the program."""
    data = {**tiny(), "nq": np.array(1), "s": check.shuffle(np.array([0]))}
    check.read(data)
    with pytest.raises(core.Bad, match="no nonzero vector of the potential"):
        check.check(data)


@pytest.mark.parametrize("name", ["beta1024.npy", "beta1024"])
def test_two_entries_of_one_name(name, tmp_path):
    """numpy lists beta1024.npy and beta1024 under one name and would read the last one without a word."""
    path = tmp_path / "twice.xz"
    check.save(path, tiny())
    assert set(check.load(path)[0]) == set(tiny())
    archive, entry = io.BytesIO(lzma.decompress(path.read_bytes())), io.BytesIO()
    np.save(entry, np.array(52))
    with warnings.catch_warnings(), zipfile.ZipFile(archive, "a") as z:
        warnings.simplefilter("ignore")                                                # zipfile warns when it writes a name twice
        z.writestr(name, entry.getvalue())
    path.write_bytes(lzma.compress(archive.getvalue()))
    with pytest.raises(core.Bad, match="two entries of one name"):
        check.load(path)


def test_files_that_are_not_certificates(tmp_path, monkeypatch, capsys):
    """Exit code 1 and NOT PROVED for a file that cannot be read or does not pass, 2 for no file, and a program error stays a traceback."""
    def run(path):
        monkeypatch.setattr(sys, "argv", ["check.py", str(path)])
        return check.main()
    buffer = io.BytesIO()
    np.save(buffer, np.arange(3))
    whole = (ROOT / "tests/data/gaproute-fcc-small.xz").read_bytes()
    packed = lzma.compress(lzma.decompress(whole)[:5000])
    for i, raw in enumerate([b"", b"text", whole[:1000], packed, lzma.compress(b"text"), lzma.compress(b""), lzma.compress(buffer.getvalue())]):
        path = tmp_path / f"{i}.xz"
        path.write_bytes(raw)
        assert run(path) == 1
        assert "NOT PROVED" in capsys.readouterr().out
    check.save(tmp_path / "field.xz", replaced("c0", None))
    assert run(tmp_path / "field.xz") == 1
    with pytest.raises(SystemExit) as end:
        run(tmp_path / "nothing.xz")
    assert end.value.code == 2

    def broken(data):
        raise ValueError("an error of the program")
    monkeypatch.setattr(check, "read", broken)
    with pytest.raises(ValueError, match="an error of the program"):
        run(ROOT / "tests/data/gaproute-fcc-small.xz")


def test_the_measured_error_of_the_density_product():
    """residual_square against Python integers, at the ends of the ranges too, and it sees one unit in one entry."""
    rng = np.random.default_rng(5)
    u, z = rng.integers(-2**35, 2**35, (6, 40), endpoint=True), rng.integers(-2**63 + 1, 2**63 - 1, (6, 5))
    u[:, 0], z[:, 0] = -2**35, -2**63 + 1
    exact = u.astype(object).T @ z.astype(object)
    b = np.array([[int(x) >> 52 for x in row] for row in exact], dtype=np.int64)
    for shift in (0, 1):
        c = b + shift * (np.arange(b.size).reshape(b.shape) == 7)
        want = sum((int(x) * 2**52 - int(y))**2 for x, y in zip(c.ravel(), exact.ravel(), strict=True))
        assert check.residual_square(c, u, z, 52, rows=7) == want


def heavy_density(columns=4):
    """Arguments of density_distance for orbitals so large that the sum over columns and operations passes 2^63, though each product fits."""
    cr = core.HCP
    pot = core.potential(cr, 200, np.zeros(len(np.unique(odd_star(cr, 200)[1])), dtype=np.int64))
    g, n = core.lattice(cr, 50)
    u = np.zeros((columns, len(g)), dtype=np.int64)
    u[:, 1:3] = 2**35
    return cr, pot, g, n, u, 3.6 * check.identity(columns), arb(2 * columns)


def test_sums_of_the_density_that_would_wrap():
    with pytest.raises(core.Bad, match="too large for its integers"):
        check.density_distance(*heavy_density())


def direct_sum(a, b):
    """The coefficients of the product of two arrays, term by term in Python integers."""
    out = np.zeros(np.add(a.shape, b.shape) - 1, dtype=object)
    for i in np.ndindex(a.shape):
        for j in np.ndindex(b.shape):
            out[tuple(np.add(i, j))] += int(a[i]) * int(b[j])
    return out.ravel()


def test_convolutions_against_direct_sums():
    """Random shapes and signs, then entries of one sign with the largest coefficient near the bound at which the convolver refuses."""
    rng = np.random.default_rng(12345)
    cases = [(rng.integers(-2**58, 2**58, rng.integers(1, 6, 3)), rng.integers(-2**29, 2**29, rng.integers(1, 6, 3))) for _ in range(6)]
    cases.append((np.full((4, 4, 4), 2**58), np.full((4, 4, 4), -2**29)))
    for a, b in cases:
        conv, want = core.Convolver(a, b.shape), direct_sum(a, b)
        assert list(conv.exact(b, np.arange(want.size))) == list(want)
        assert all(abs(2**32 * int(x) - y) <= 2**31 for x, y in zip(conv.rounded(b), want, strict=True))
    with pytest.raises(core.Bad, match="may not fit"):
        conv.rounded(4 * b)


TOP = 2**62 - 1


@pytest.mark.parametrize("rows", [None, [TOP] * 3, [-TOP] * 3, [-(2**20) * (1 + 2**21) - 2**61] * 3], ids=["random", "max", "-max", "largest digits"])
def test_gram_against_python_integers(rows):
    """9000 columns, more than one chunk; entries at the ends of the range, and digits of size 2^20, for which the partial sums reach 2^53."""
    x = np.random.default_rng(3).integers(-TOP, TOP, (5, 9000)) if rows is None else np.repeat(np.array(rows)[:, None], 9000, axis=1)
    y = x.astype(object)
    assert np.array_equal(core.gram((lambda s: x[:, s], 9000), np.random.default_rng(4)), y @ y.T)


@pytest.mark.parametrize("name", ["fcc", "hcp"])
def test_tail_against_a_sum_in_floats(name):
    """The bound of the tail is above the sum of |V_G| out to |G| = 60, and the shells of its proof at least halve from r = 45 on."""
    cr = core.CRYSTALS[name]
    k, rl = float(cr.kappa.mid()), 0.2
    inner = int(400 / k)
    bound = float(core.tail(cr, inner, int(Fr(56**2) / (cr.kappa_pi2 * 10)) + 1))
    g, n = core.lattice(cr, int(60**2 / k))
    g, q2 = g[n > inner], k * n[n > inner]
    v = 2 / float(cr.omega) * np.exp(-q2 * rl**2 / 2) * (-8 * np.pi / q2 + (2 * np.pi)**1.5 * rl**3 * (-9.1120234 + 1.69836797 * (3 - q2 * rl**2)))
    s = 1 if cr.atoms == 1 else 2 * np.cos(2 * np.pi * (g @ np.array(cr.twelfths)) / 12)
    assert 0 < np.abs(v * s).sum() < bound
    side = sum(float((cr.kappa * cr.metric[i][i]).sqrt().mid()) for i in range(3))
    r = np.linspace(45, 120, 2000)

    def shell(r):
        return (r + 1 + side)**3 * np.exp(-(r * rl)**2 / 2) * (8 * np.pi / r**2 + (2 * np.pi)**1.5 * rl**3 * (9.112 + 1.698 * (3 + ((r + 1) * rl)**2)))
    assert (shell(r + 1) / shell(r)).max() < .5


@pytest.mark.parametrize("name", ["fcc", "hcp"])
@pytest.mark.parametrize("with_s", [False, True], ids=["s = 0", "random s"])
def test_grams_against_dense_matrices(name, with_s):
    """Every inner product of core.grams for four random columns, against matrices written out in long floats. The random s has the symmetry
    of the crystal, and v - V is h s. inside=True (v*u cut at the sphere of u) must not agree."""
    cr, rng, bound = core.CRYSTALS[name], np.random.default_rng(7), 300
    gv, first, signs, _ = odd_star(cr, bound)
    reps = np.unique(first)
    stars = rng.integers(-2**55, 2**55, len(reps)) * abs(signs[reps]) * with_s
    pot = core.potential(cr, bound, stars)
    if with_s:
        plain = core.potential(cr, bound, 0 * stars)
        h = np.array([float(core.coulomb(cr, k).mid()) for k in pot.n])
        assert np.count_nonzero(pot.s) > 100 and set(np.sign(pot.s)) >= {-1, 1}
        assert np.allclose(np.ldexp((pot.v - plain.v).astype(float), -56), h * np.ldexp(pot.s.astype(float), -56), rtol=0, atol=1e-15)
        assert abs(np.ldexp((pot.v - plain.v).astype(float), -56)).max() > .01
    g, n = core.lattice(cr, 100)
    u = rng.integers(-2**30, 2**30, (4, len(g)))                                       # columns of norm about 1, as in a certificate
    gw, _ = core.lattice(cr, int((10 + np.sqrt(bound))**2) + 2)
    assert np.array_equal(gw[:len(g)], g)
    diff = gw[:, None, :] - g[None, :, :]
    half = np.maximum(abs(diff).max((0, 1)), abs(pot.g).max(0))
    cube = np.zeros(2 * half + 1, dtype=np.int64)
    cube[tuple((pot.g + half).T)] = pot.v
    dense = cube[tuple(np.moveaxis(diff + half, 2, 0))].astype(np.longdouble) * np.longdouble(2)**-56
    columns = u.T.astype(np.longdouble) * np.longdouble(2)**-34
    p = dense @ columns                                                                # P u = v*u + kappa N u, on all plane waves it reaches
    p[:len(g)] += np.longdouble(float(cr.kappa.mid())) * n[:, None] * columns
    a, near = [g[:, i, None] * columns for i in range(3)], p[:len(g)]

    def distance(m, d):
        return max(abs(float(m[i, j].mid()) - float(d[i, j])) for i in range(4) for j in range(4)) / float(abs(d).max())
    gr = core.grams(cr, pot, g, n, u)
    want = [(gr.s, columns.T @ columns), (gr.k0, columns.T @ near), (gr.pp, p.T @ p)]
    want += [(gr.a[i], columns.T @ a[i]) for i in range(3)] + [(gr.pg[i], near.T @ a[i]) for i in range(3)]
    want += [(gr.gg[i, j], a[i].T @ a[j]) for i in range(3) for j in range(i, 3)]
    assert max(distance(m, d) for m, d in want) < 1e-14
    assert distance(core.grams(cr, pot, g, n, u, inside=True).pp, p.T @ p) > 1e-6


def test_shuffle_and_ends():
    x = np.array([[0, 1, -1], [2**60, -2**60, 7]])
    assert (check.unshuffle(check.shuffle(x), x.shape) == x).all()
    assert check.decimal(Fr(-1, 3), 3, True) == "-0.333" and check.decimal(Fr(-1, 3), 3, False) == "-0.334"
    assert check.ends(arb(1, 2**-20)) != (1, 1)


RECORDS = [ROOT / f"experiments/gaproute/results/{c}.json" for c in ("fcc", "hcp")]


def test_the_records_and_the_difference(capsys):
    """The records belong to the certificates and to the programs as they are now, and every interval meets the older ones. The proofs
    themselves are not repeated here: they take minutes (experiments/gaproute/difference.py --rerun)."""
    e = {c: difference.read(path, c) for c, path in zip(("fcc", "hcp"), RECORDS, strict=True)}
    assert difference.main(RECORDS) == 0
    text = capsys.readouterr().out
    assert "hcp is lower" in text and "trusted, not proved" in text
    for name, (lo, hi) in e.items():
        assert KNOWN[name][0] <= lo <= hi <= KNOWN[name][1]
        assert (hi - lo) / difference.ATOMS[name] < Fr("1e-7")
    lo, hi = difference.difference(e, difference.ion_balls.enclose())
    assert 0 < lo < hi and hi - lo < Fr("1e-7")


@pytest.mark.parametrize("case,message", [
    ("programs", "does not name the programs"), ("one program", "does not name the programs"), ("digest", "check.py has changed"),
    ("certificate", "another certificate"), ("crystal", "not of fcc"), ("order", "wrong order"), ("end", "decimals"), ("decimal", "decimals")])
def test_an_edited_record_is_refused(case, message, tmp_path):
    r = json.loads(RECORDS[0].read_text())
    edits = {"programs": {"program_sha256": {}}, "one program": {"program_sha256": {"core.py": r["program_sha256"]["core.py"]}},
             "digest": {"program_sha256": {**r["program_sha256"], "check.py": "0" * 64}}, "certificate": {"certificate_sha256": "0" * 64},
             "crystal": json.loads(RECORDS[1].read_text()), "order": {"lower": r["upper"], "upper": r["lower"]},
             "end": {"lower": str(Fr(r["lower"]) + Fr("1e-9"))}, "decimal": {"upper_decimal": r["lower_decimal"]}}
    path = tmp_path / "fcc.json"
    path.write_text(json.dumps(r | edits[case]))
    with pytest.raises(ValueError, match=message):
        difference.read(path, "fcc")


def test_the_rerun_is_compared_with_the_record(monkeypatch, capsys):
    """With the runs of the checker replaced: equal ends pass, an end that differs by 2^-200 does not."""
    e = {c: difference.read(path, c) for c, path in zip(("fcc", "hcp"), RECORDS, strict=True)}
    monkeypatch.setattr(difference, "rerun", e.get)
    assert difference.main(RECORDS, again=True) == 0
    monkeypatch.setattr(difference, "rerun", lambda c: (e[c][0] - Fr(1, 2**200), e[c][1]))
    assert difference.main(RECORDS, again=True) == 1
    assert "OTHER ENDS" in capsys.readouterr().out
