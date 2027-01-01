"""The program that joins the gap check and the energy checker of argon (experiments/gaproute_bands/join.py): a small case to the end, and errors
made on purpose in one half only, each refused. The small case is too crude for a true beta' (e is 31 Ry), so the cells of its gap half are
replaced by a stub: these tests are about the join, not about the two halves, which have their own."""
import dataclasses
import json
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import ctx
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parents[1]
OURS = PlainImports(ROOT / "experiments" / "gaproute_bands", ROOT / "experiments" / "gaproute")
with OURS:
    import direct
    import join
    import make_argon as mk
energy, gap, gm, taylor = join.energy, join.gap, join.gm, join.taylor
pytestmark = pytest.mark.xdist_group("gaproute_join")
BETA, NU = Fr(63), Fr(3)
CELL = gap.Argon.cell                                                  # the real one; `stub` replaces it in every test
SMALL = {"m": 1, "degree": 2, "reach": 9, "steps": 16, "log": lambda *_: None}


@pytest.fixture(autouse=True)
def precision():
    with OURS, ctx.workprec(energy.PREC):
        yield


@pytest.fixture(autouse=True)
def stub(monkeypatch):
    """Every cell passes."""
    monkeypatch.setattr(gap.Argon, "cell", lambda *_: {"waves": 1, "J": 1, "vertices": [{"r": 0.0}], "margin": 1.0, "c": 1.0})


@pytest.fixture(scope="module")
def path(tmp_path_factory):
    out = tmp_path_factory.mktemp("join") / "small.xz"
    with OURS:
        energy.helium.save(out, mk.small(**direct.CASE))
    return out


class LongPart(Exception):
    """The long part of the energy half was reached: no early test refused."""


@pytest.fixture
def short(monkeypatch):
    """Stop where the long part begins."""
    def stop(*_):
        raise LongPart
    monkeypatch.setattr(taylor, "overlaps", stop)


def go(path, **change):
    return join.join(path, **({"beta": BETA, "nu": NU} | SMALL | change))


def refused(path, match, **change):
    with pytest.raises(join.FAULTS, match=match):
        go(path, **change)


def test_to_the_end(path, tmp_path, capsys):
    """The command, its record, and the same numbers as the energy checker alone."""
    words = [str(path), "--beta", "63", "--nu", "3", "--m", "1", "--degree", "2", "--reach", "9", "--steps", "16"]
    record = tmp_path / "record.json"
    assert join.main([*words, "--record", str(record), "--state", str(tmp_path / "state")]) == 0
    text, out = capsys.readouterr().out, json.loads(record.read_text())
    last = text.splitlines()[-1]
    assert last.startswith("PROVED: ") and out["verdict"] == last and "if the parts" not in last
    alone = energy.check(energy.helium.load(path)[0], gap=BETA, nu=NU, degree=2, reach=9, steps=16)
    for end in ("lower", "upper"):                     # LAPACK makes the guesses; its last places may depend on the load
        assert abs(Fr(out[end]) - Fr(alone[end])) < Fr(1, 10**9) * abs(Fr(alone[end]))
    assert "assumed" in alone and "assumed" not in out and "ASSUMED" not in text
    assert set(out["tests"]) == {"density", "operator", "projectors", "class (W)", "account"}
    assert [y["cell"] for y in out["gap"]["rows"]] == list(range(out["gap"]["cells"]))
    for words_of_it in ("without exchange and without correlation", "Ewald", "beta' = 63 Ry", out["trial_density_sha256"],
                        "Arithmetic assumed: (A1)-(A5)", "not computed in this run: none", "H(k) = |G + k|^2 + v + P(k) h P(k)*", "<= 12 (2 pi/a)^2",
                        "rounded to multiples of 2^-56", "not that of a self-consistent minimiser"):
        assert words_of_it in text, words_of_it
    assert "not proved" not in text and "outside reader" not in text
    low, high = Fr(out["lower"]), Fr(out["upper"])
    assert high - low <= Fr(last.split("width at most ")[1].split(" Ry")[0]) <= (high - low) * Fr(1002, 1000)
    # the fourth level, from the numbers in the record
    x = {k: Fr(out["exact"][k][end]) for k, end in (("mu", 0), ("eps", 1), ("e", 1), ("tau", 1))}
    top = NU - x["mu"] / (1 + x["eps"]) + x["e"]
    for name, more in (("v", 0), ("w0", x["tau"])):
        y = out["trial_gap"][name]
        assert Fr(y["lambda_4_at_most"]) == top + more and Fr(y["gap_at_least"]) == BETA - top - more and Fr(y["lambda_5_at_least"]) == BETA
        assert 0 <= Fr(y["lambda_4_decimal"]) - top - more < Fr(1, 10**7) and 0 <= BETA - top - more - Fr(y["gap_decimal"]) < Fr(1, 10**7)
        assert y["lambda_4_decimal"] in text and y["gap_decimal"] in text
    # the same state directory again: the parts that were read are named, in the last line too
    assert join.main([*words, "--state", str(tmp_path / "state")]) == 0
    text = capsys.readouterr().out
    assert "if the parts read from the state directory are right" in text.splitlines()[-1] and "not computed in this run: wedge0" in text


def test_nothing_is_refused_before_the_long_part(path, short):
    """The reference of the tests below: without an error they would all end here."""
    with pytest.raises(LongPart):
        go(path)


def changed(f, edit):
    """f with its result changed: `edit` returns another one, or changes this one and returns None."""
    def g(*args, **more):
        out = f(*args, **more)
        new = edit(out)
        return out if new is None else new
    return g


def bump(x, i, by=1):
    x[i] += by


@pytest.mark.parametrize("where", ["energy, all of it", "energy, after the reading", "energy, one vector", "gap"])
def test_one_integer_of_the_density(path, short, monkeypatch, where):
    if where == "energy, all of it":
        monkeypatch.setattr(energy, "read", changed(energy.read, lambda t: bump(t.stars, 2)))
    elif where == "energy, after the reading":
        old = energy.potential
        monkeypatch.setattr(energy, "potential", lambda cr, ion, nq, stars: old(cr, ion, nq, stars + np.eye(len(stars), dtype=np.int64)[2]))
    elif where == "energy, one vector":
        monkeypatch.setattr(energy, "potential", changed(energy.potential, lambda p: bump(p.s, 5)))
    else:
        old_density = join.density

        def other(*args):
            t = old_density(*args)
            return gm.Trial(t.nq, t.s + np.eye(len(t.s), dtype=np.int64)[2], t.sha)
        monkeypatch.setattr(join, "density", other)
    refused(path, "densities differ|integers s_G differ")


@pytest.mark.parametrize("what", ["the integers", "the cutoff"])
def test_an_argument_changed_and_not_the_result(path, short, monkeypatch, what):
    """energy.potential is called with other integers, or another cutoff, and returns the right potential all the same."""
    old, by = energy.potential, 1 if what == "the integers" else 0

    def called(cr, ion, nq, stars):
        return old(cr, ion, nq - 1 + by, stars - np.eye(len(stars), dtype=np.int64)[2] * by)
    monkeypatch.setattr(energy, "potential", called)
    check = energy.check

    def other(*args, **more):
        watched = energy.potential                     # as the join wraps it; the arguments change before the join sees them
        with monkeypatch.context() as patch:
            patch.setattr(energy, "potential", lambda cr, ion, nq, stars: watched(cr, ion, nq + 1 - by, stars + np.eye(len(stars), dtype=np.int64)[2] * by))
            return check(*args, **more)
    monkeypatch.setattr(energy, "check", other)
    refused(path, "the densities differ" if by else "cutoffs nq differ")


def test_another_cutoff(path, short, monkeypatch):
    """No vector lies between 12 and 13, so the integers, the vectors and v stay as they were. It is refused all the same."""
    old = join.density
    assert int(gm.check.load(path)[0]["nq"]) == 12 and len(gm.lattice(13)) == len(gm.lattice(12))
    monkeypatch.setattr(join, "density", lambda *a: gm.Trial(13, old(*a).s, ""))
    refused(path, "cutoffs nq differ")


def other_system(monkeypatch, **change):
    """The energy half with another ion or crystal."""
    system = energy.SYSTEMS["ar"]
    monkeypatch.setitem(energy.SYSTEMS, "ar", dataclasses.replace(system, **change))


@pytest.mark.parametrize("field, value", [("charge", 7), ("radius", Fr("0.4") + Fr(1, 10**12)), ("c1", Fr("-7.2")), ("c2", Fr(1, 10**9))])
def test_another_local_part(path, short, monkeypatch, field, value):
    other_system(monkeypatch, ion=dataclasses.replace(energy.ARGON, **{field: value}))
    refused(path, "local parts differ")


def test_another_lattice_constant(path, short, monkeypatch):
    """In the gap half: its module has its own copy of the constants."""
    monkeypatch.setattr(gm.bounds, "A", gm.bounds.A + Fr(1, 10**12))
    refused(path, "lattice constants differ")


def test_another_lattice_constant_in_the_energy_half(path, short, monkeypatch):
    a = Fr("10.05")
    monkeypatch.setattr(taylor.bounds, "A", a)
    other_system(monkeypatch, crystal=dataclasses.replace(energy.AR, omega=a**3 / 4, kappa_pi2=4 / a**2))
    refused(path, "lattice constants differ")


def other_channels(r=Fr(0), h=Fr(0)):
    s, (l, radius, ((h33,),)) = taylor.bounds.CHANNELS
    return s, (l, radius + r, ((h33 + h,),))


@pytest.mark.parametrize("half", ["gap", "energy"])
@pytest.mark.parametrize("change", [{"r": Fr(1, 10**9)}, {"h": Fr(1, 10**9)}])
def test_another_projector(path, short, monkeypatch, half, change):
    monkeypatch.setattr({"gap": gm, "energy": taylor}[half].bounds, "CHANNELS", other_channels(**change))
    refused(path, "projectors or the tables h differ")


def test_another_h_behind_an_equal_table(path, short, monkeypatch):
    """The matrix that the energy half multiplies with, and the root that the gap half multiplies with."""
    def off_diagonal(tab):
        tab.h[0][1] = tab.h[1][0] = -tab.h[0][1]
    with monkeypatch.context() as patch:
        patch.setattr(taylor, "table", changed(taylor.table, off_diagonal))
        refused(path, "matrices h differ")
    monkeypatch.setattr(gm, "root_of_h", changed(gm.root_of_h, lambda c: c * 2))
    refused(path, "gap half used another h")


def test_other_columns(path, short, monkeypatch):
    monkeypatch.setattr(taylor, "table", changed(taylor.table, lambda t: bump(t.q, (3, 0, 7), 1 << 20)))
    refused(path, "differ at k = W/2")


def test_another_number_of_bands(path, short, monkeypatch):
    monkeypatch.setattr(gm, "BANDS", 3)
    refused(path, "number of bands")


def pair(pot, at):
    """The vectors of the star of number `at` (counted along the list), and the one opposite to it."""
    return at, int(np.flatnonzero((pot.g == -pot.g[at]).all(1))[0])


@pytest.mark.parametrize("edit, match", [
    (lambda p: bump(p.v, list(pair(p, 9)), 2), r"\(W\): v is .* units"),                         # two units, still v_-G = v_G
    (lambda p: bump(p.v, 9, 2), r"v_-G = v_G"),
    (lambda p: dataclasses.replace(p, g=np.r_[p.g, [[0, 0, 0]]], s=np.r_[p.s, 0], v=np.r_[p.v, 1]), "vectors of the two halves|G = 0"),
    (lambda p: dataclasses.replace(p, g=p.g[:-1], s=p.s[:-1], v=p.v[:-1]), "vectors of the two halves"),
    (lambda p: dataclasses.replace(p, v=p.v * (1 + 0j)), "one integer for each vector"),
    (lambda p: dataclasses.replace(p, tau=p.tau / 1024), "tau of the energy half"),
], ids=["two units", "not even", "a zero vector", "a vector less", "complex", "tau too small"])
def test_outside_the_class(path, short, monkeypatch, edit, match):
    monkeypatch.setattr(energy, "potential", changed(energy.potential, edit))
    refused(path, match)


def test_a_vector_twice_and_another_one_missing(path, short, monkeypatch):
    """(1, 1, 1) in the place of (-1, 1, 1): the number of vectors, s and v stay as they were, and so does v_-G = v_G for each vector that is there.
    `lookup` refuses it by either of its two tests."""
    def twice(p):
        m = (p.g @ np.array(gm.RECIPROCAL)).tolist()
        g = p.g.copy()
        g[m.index([-1, 1, 1])] = p.g[m.index([1, 1, 1])]
        return dataclasses.replace(p, g=g)
    monkeypatch.setattr(energy, "potential", changed(energy.potential, twice))
    refused(path, "vectors of the two halves are not the same")


def least_tau(path):
    """The sum that tau of the energy half has to cover, made here: |v_G - w0_G| over |G|^2 <= nq, and |V_G| over nq < |G|^2 <= 2 nq."""
    trial = half_of(path, 1).trial
    nq = trial.nq
    cr, system = energy.AR, energy.SYSTEMS["ar"]
    with ctx.workprec(energy.PREC):
        pot = energy.potential(cr, system.ion, nq, trial.s)
        total, unit = join.arb(0), join.arb(2)**-56
        squares = ((pot.g @ np.array(gm.RECIPROCAL))**2).sum(1)
        for n, s, v in zip(squares.tolist(), pot.s.tolist(), pot.v.tolist(), strict=True):
            total += abs(gm.local(n) + 8 * join.arb.pi() / (gm.bounds.omega() * gm.bounds.unit()**2 * n) * s * unit - v * unit)
        far = (gm.lattice(2 * nq)**2).sum(1)
        for n in far[far > nq].tolist():
            total += abs(gm.local(n))
        return energy.helium.fraction(gm.upper(total))


@pytest.mark.parametrize("side", [-1, 1])
def test_tau_next_to_the_sum_it_has_to_cover(path, short, monkeypatch, side):
    """A part in 10^12 below the sum it is refused, a part in 10^12 above it is not."""
    tau = join.ball(least_tau(path) * (1 + side * Fr(1, 10**12)))
    monkeypatch.setattr(energy, "potential", changed(energy.potential, lambda p: dataclasses.replace(p, tau=tau)))
    if side < 0:
        refused(path, "tau of the energy half is below")
    else:
        with pytest.raises(LongPart):
            go(path)


def test_the_conditions_of_the_class_alone(path, short, monkeypatch):
    """`member` without the tests before it: a coefficient at G = 0, and one beyond nq in place of one below."""
    monkeypatch.setattr(join, "same_density", lambda *_: "")
    first = energy.potential

    def at_zero(p):
        return dataclasses.replace(p, g=np.r_[p.g, [[0, 0, 0]]], s=np.r_[p.s, 0], v=np.r_[p.v, 1])

    def beyond(p):
        g = p.g.copy()
        g[0] = (4, 0, 0)
        return dataclasses.replace(p, g=g)
    for edit, match in ((at_zero, "w_0 = 0"), (beyond, "beyond nq")):
        monkeypatch.setattr(energy, "potential", changed(first, edit))
        refused(path, match)


def test_the_potential_in_the_cells(path, short, monkeypatch):
    """The gap half with a right density and a wrong potential."""
    old = gm.potential

    def other(*args):
        p = old(*args)
        return dataclasses.replace(p, v=p.v + (1 << 46) * p.m.any(1))  # tau is large here: nq = 12 cuts much of w
    monkeypatch.setattr(gm, "potential", other)
    refused(path, "further apart than tau")


def test_a_gap_half_that_is_no_proof(path, monkeypatch):
    """PART, UNKNOWN, a cell that failed or is missing: the energy half does not begin."""
    monkeypatch.setattr(energy, "check", lambda *_, **__: pytest.fail("the energy half began"))
    old = join.gap_half
    for verdict in ("PART: 2 of 3 cells passed", "UNKNOWN: a reason", ""):
        monkeypatch.setattr(join, "gap_half", changed(old, lambda h, v=verdict: dataclasses.replace(h, verdict=v)))
        refused(path, "not a proof")
    monkeypatch.setattr(join, "gap_half", changed(old, lambda h: dataclasses.replace(h, rows=h.rows[1:])))
    refused(path, "every cell")
    monkeypatch.setattr(join, "gap_half", changed(old, lambda h: dataclasses.replace(h, rows=[{**y, "margin": float("nan")} for y in h.rows])))
    refused(path, "no margin")
    monkeypatch.setattr(join, "gap_half", old)
    cell = {"waves": 1, "J": 1, "vertices": [], "c": 1.0}
    for margin in (0.0, -1.0, float("inf"), float("nan")):
        monkeypatch.setattr(gap.Argon, "cell", lambda *_, x=margin: {**cell, "margin": x})
        refused(path, "UNKNOWN: margin|cannot convert|not a proof|nan|inf")

    def fails(*_):
        raise gap.Bad("no proof in this cell")
    monkeypatch.setattr(gap.Argon, "cell", fails)
    refused(path, "no proof in this cell")


@pytest.fixture
def real_cell(monkeypatch):
    """The real `Argon.cell` with its waves, its four corners and its one T. Only Lemma 7 itself is replaced, for which the small case is too crude:
    a form is its diagonal, and each corner passes with a margin of its own. Returns what reached `vertex`, and the margins."""
    seen, margins, corner = [], [4.0, 3.0, 2.0, 1.0], [0]
    monkeypatch.setattr(gap.Argon, "cell", CELL)
    monkeypatch.setattr(gap.lemma, "form", lambda diagonal, J, *_: SimpleNamespace(c=1.0, low=float(diagonal.M.diagonal()[:J].min())))

    def frame(f, n):
        corner[0] = 0                                                  # a new cell begins
        return np.full((3, n), f.low)

    def vertex(f, T, n):
        seen.append((f.low, T, n))
        i, corner[0] = corner[0], corner[0] + 1
        x = margins[i]
        if x is None:
            raise gap.Bad(f"no proof at corner {i}")
        return {"margin": x, "guess": x, "a >=": 1.0}
    monkeypatch.setattr(gap.lemma, "frame", frame)
    monkeypatch.setattr(gap.lemma, "vertex", vertex)
    return seen, margins


def test_every_corner_of_a_cell(path, real_cell):
    """`vertex` gets the four corners of each cell, in order, all with one T made at the corner nearest to Gamma. The smallest margin counts, and it
    is that of the fourth corner here."""
    seen, _ = real_cell
    half = half_of(path, 1)
    join.proved(half)
    u2, cells = float(half.argon.u2.mid()), list(REGION.values())
    assert len(seen) == 4 * len(cells) and [y["margin"] for y in half.rows] == [1.0] * len(cells)
    for i, corners in enumerate(cells):
        squares = [float(sum(x * x for x in k)) * u2 for k in corners]          # of the wave G = 0, the lowest one: |k| <= |G + k| in the zone
        lows, frames, bands = zip(*seen[4 * i:4 * i + 4], strict=True)
        assert np.allclose(np.subtract(lows, lows[0]), np.subtract(squares, squares[0]), atol=1e-9)
        assert all(T is frames[0] for T in frames) and (frames[0] == min(lows)).all() and set(bands) == {4}


@pytest.mark.parametrize("corner", range(4))
def test_one_corner_that_fails(path, real_cell, monkeypatch, corner):
    """The other three pass. The energy half does not begin."""
    monkeypatch.setattr(energy, "check", lambda *_, **__: pytest.fail("the energy half began"))
    seen, margins = real_cell
    margins[corner] = None
    refused(path, f"no proof at corner {corner}", m=1)
    assert len(seen) == corner + 1


def red(t):
    """The eight cells of a simplex halved once, from its corners and the midpoints of its edges, written out by hand."""
    def x(i, j=None):
        return t[i] if j is None else tuple((a + b) / 2 for a, b in zip(t[i], t[j], strict=True))
    return [(x(0), x(0, 1), x(0, 2), x(0, 3)), (x(0, 1), x(1), x(1, 2), x(1, 3)), (x(0, 1), x(0, 2), x(1, 2), x(1, 3)), (x(0, 1), x(0, 2), x(0, 3), x(1, 3)),
            (x(0, 2), x(1, 2), x(2), x(2, 3)), (x(0, 2), x(1, 2), x(1, 3), x(2, 3)), (x(0, 2), x(0, 3), x(1, 3), x(2, 3)),
            (x(0, 3), x(1, 3), x(2, 3), x(3))]


CORNERS = {"O": (0, 0, 0), "L": ("1/2", "1/2", "1/2"), "X": (1, 0, 0), "W": (1, "1/2", 0), "K": ("3/4", "3/4", 0), "U": (1, "1/4", "1/4")}
REGION = {name: tuple(tuple(map(Fr, CORNERS[c])) for c in name) for name in ("OLKW", "OLUW", "OXUW")}


def half_of(path, m=2):
    data, sha = energy.helium.load(path)
    return join.gap_half(data, sha, BETA, m, lambda *_: None)


@pytest.mark.parametrize("m", [1, 2])
def test_every_call_of_a_cell(path, monkeypatch, m):
    """What reaches argon.cell, in order, against a mesh that is made here: another subdivision, other corners, L = 3/8 of the largest edge^2."""
    calls, stub = [], gap.Argon.cell
    monkeypatch.setattr(gap.Argon, "cell", lambda self, *args: calls.append(args) or stub(self, *args))
    mine = [(name, t) for name, corners in REGION.items() for t in (red(corners) if m == 2 else [corners])]
    half = half_of(path, m)
    assert [c[0] for c in calls] == [t for _, t in mine]
    assert all(c[1:] == (Fr(15, 32) / m**2, BETA, Fr("0.03"), 15.0, 62.0) for c in calls) and len(calls) == 3 * m**3
    assert [(y["cell"], y["wedge"]) for y in half.rows] == list(enumerate(name for name, _ in mine))
    join.proved(half)


def test_a_mesh_that_is_not_the_region(path, monkeypatch):
    """A shorter mesh with a count, calls, rows and a verdict that agree with each other; then calls and rows of the right number with a cell
    twice, two cells exchanged, another cell, another L."""
    half = half_of(path)
    join.proved(half)

    def no(match, **change):
        with pytest.raises(join.Bad, match=match):
            join.proved(dataclasses.replace(half, **change))
    calls, rows = half.calls, half.rows
    no("every cell", calls=calls[:-1], rows=rows[:-1], count=23)
    twice, swapped = [*range(23), 22], [1, 0, *range(2, 24)]
    for order in (twice, swapped):
        no("handed to the gap proof", calls=[calls[i] for i in order])
        no("once and in order", rows=[rows[i] for i in order])
        no("once and in order", rows=[rows[i] | {"cell": n} for n, i in enumerate(order)])               # numbered as if nothing had happened
    name, t, L = calls[5]
    no("handed to the gap proof", calls=[*calls[:5], (name, calls[6][1], L), *calls[6:]])
    no("handed to the gap proof", calls=[*calls[:5], (name, t, L / 2), *calls[6:]])
    no("no margin", rows=[*rows[:-1], rows[-1] | {"margin": float("inf")}])
    no("no margin", rows=[*rows[:-1], rows[-1] | {"failed": "a reason"}])
    # the mesh itself is short everywhere, and the proof that it covers the region is gone: the count of its cells is left
    full, L = join.gap_cells.mesh, half.calls[0][2]
    monkeypatch.setattr(join.gap_cells, "mesh", lambda m: {name: parts[:-1] for name, parts in full(m).items()})
    monkeypatch.setattr(join.gap_cells, "check", lambda _: L)
    with pytest.raises(join.Bad, match="every cell"):
        join.proved(half_of(path))


def test_no_interval_and_exit_code_1(path, tmp_path, monkeypatch, capsys):
    def fails(*_):
        raise gap.Bad("no proof in this cell")
    monkeypatch.setattr(gap.Argon, "cell", fails)
    record = tmp_path / "record.json"
    assert join.main([str(path), "--beta", "63", "--nu", "3", "--m", "1", "--record", str(record)]) == 1
    text = capsys.readouterr().out
    assert text.splitlines()[-1] == "UNKNOWN: no proof in this cell" and "<= E <=" not in text
    assert json.loads(record.read_text()) == {"verdict": "UNKNOWN: no proof in this cell"}


def test_a_record_that_cannot_be_kept(path, tmp_path, monkeypatch, capsys):
    """The trial file as the record, also through a link, and a path that cannot be written: refused before any computation, nothing is lost."""
    for module, name in ((join, "join"), (energy, "check")):
        monkeypatch.setattr(module, name, lambda *_, **__: pytest.fail("the computation began"))
    trial = tmp_path / "trial.xz"
    before = path.read_bytes()
    trial.write_bytes(before)
    (tmp_path / "soft").symlink_to(trial)
    (tmp_path / "hard").hardlink_to(trial)
    (tmp_path / "folder").mkdir()
    for record, reason in ((trial, "overwrite the trial"), (tmp_path / "folder" / ".." / "trial.xz", "overwrite the trial"), (tmp_path / "soft", "overwrite the trial"),
                           (tmp_path / "hard", "overwrite the trial"), (tmp_path / "folder", "cannot be written"),
                           (tmp_path / "none" / "record.json", "cannot be written")):
        with pytest.raises(SystemExit) as end:
            join.main([str(trial), "--beta", "63", "--nu", "3", "--record", str(record)])
        assert end.value.code == 2 and reason in capsys.readouterr().err, record
        monkeypatch.setattr("sys.argv", ["energy.py", str(trial), "--gap", "63", "--nu", "3", "--record", str(record)])
        with pytest.raises(SystemExit) as end:
            energy.main()
        assert end.value.code == 2 and reason in capsys.readouterr().err, record
        assert trial.read_bytes() == before


@pytest.mark.parametrize("word", ["--cells", "--wrong", "--c2", "--gap", "--assume"])
def test_no_option_that_weakens_the_gap_half(path, word, capsys):
    with pytest.raises(SystemExit):
        join.main([str(path), "--beta", "63", "--nu", "3", word, "1"])
    assert "unrecognized arguments" in capsys.readouterr().err


@lru_cache
def finished(path):
    """A finished run with what it used."""
    kept = {}
    old = join.account
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(join, "account", lambda *a: kept.update(args=a) or old(*a))
        go(path)
    return kept["args"]


def refused_accounts(half, seen, nu, out):
    """The account accepts `out`, and none of the errors below: each is what the energy half would give with one charge missing or too large."""
    assert "once in each end" in join.account(half, seen, nu, out)
    exact, lower, upper, decimal = out["exact"], Fr(out["lower"]), Fr(out["upper"]), energy.helium.decimal
    e, tau = Fr(exact["e"][1]), Fr(exact["tau"][1])
    residual, frame, density, theta, loss = join.TERMS

    def put(name, factor, **more):
        return {"exact": exact | {name: [str(factor * Fr(x)) for x in exact[name]]}} | more

    def ends(low, high):
        """Both ends moved, with their decimals: only the rational comparison can see it."""
        return {"lower": str(low), "upper": str(high), "lower_decimal": decimal(low, 14, False), "upper_decimal": decimal(high, 14, True)}
    larger = {"exact": exact | {"delta": [str(Fr(x) + e) for x in exact["delta"]]}}
    errors = [
        ({"beta_prime": str(half.beta - 1)}, "beta' differs"), ({"beta_prime": str(half.beta + Fr(1, 10**30))}, "beta' differs"),
        ({"nu": str(nu - 1)}, "nu differs"), ({"bands": 3}, "terms of the interval"),
        (larger, "delta is not"),                                                                        # e not taken from beta'
        (put("e", 2), "e or tau"), (put("tau", 2), "e or tau"),
        (put(loss, 0), "what its parts give: projectors"), (put(loss, 2), "what its parts give: projectors"),
        (put(theta, 0), "what its parts give: potential"), (put(theta, 2), "what its parts give: potential"),
        (put(residual, Fr(1, 2)), "parts give: residual"), (put(frame, Fr(1, 2)), "parts give: frame"), (put(density, Fr(1, 2)), "parts give: density"),
        (ends(lower + 8 * e, upper), "lower end"), (ends(lower, upper - 8 * e), "upper end"),            # 2 n e dropped from one end
        (ends(lower + 8 * tau, upper), "lower end"), (ends(lower, upper - 8 * tau), "upper end"),        # 2 n tau dropped from one end
        (ends(lower - 8 * tau, upper), "lower end"), (ends(lower, upper + 8 * tau), "upper end"),        # 2 n tau twice
        ({"lower_decimal": decimal(lower, 14, True)}, "decimal"), ({"upper_decimal": decimal(upper, 14, False)}, "decimal"),
        ({"lower_decimal": decimal(lower - Fr(1, 10**13), 14, False)}, "decimal"), ({"upper_decimal": decimal(lower, 14, True)}, "decimal"),
    ]
    for change, match in errors:
        with pytest.raises(join.Bad, match=match):
            join.account(half, seen, nu, out | change)


def test_the_account(path):
    refused_accounts(*finished(path))


def test_the_arguments_of_e(path):
    """e itself is right, but it was asked for with another degree, reach or rounding than that of the table of projectors."""
    half, seen, nu, out = finished(path)
    args, result = seen["operator_error"][0]
    for i in range(3):
        other = (*args[:i], args[i] + 1, *args[i + 1:])
        with pytest.raises(join.Bad, match="projectors used"):
            join.account(half, seen | {"operator_error": [(other, result)]}, nu, out)


def coarse_run():
    """What `account` gets, with the numbers of the record of the coarse run, the balls e and tau made again from their exact ends."""
    out = json.loads((ROOT / "experiments" / "gaproute_bands" / "results" / "ar-coarse-join.json").read_text())

    def again(name):
        low, high = map(Fr, out["exact"][name])
        with ctx.workprec(512):                                      # e was made with more bits than the 128 of the join
            x = join.ball((low + high) / 2) + join.arb(0, float((high - low) / 2))
        assert energy.exact(x) == out["exact"][name]
        return x
    half = SimpleNamespace(beta=Fr(out["beta_prime"]))
    tab, pot = SimpleNamespace(d=9, reach=28, eta=join.arb(0)), SimpleNamespace(tau=again("tau"))
    seen = {"potential": [((), pot)], "operator_error": [((9, 28, tab.eta), (again("e"), {}))], "table": [((), tab)]}
    return half, seen, Fr(out["nu"]), out


def test_the_account_with_the_numbers_of_the_coarse_run():
    """The charges are far smaller there, e = 2.6e-11 Ry and tau = 1.8e-13 Ry, and each has to be missed all the same."""
    half, seen, nu, out = coarse_run()
    assert 0 < 8 * Fr(out["exact"]["tau"][1]) < Fr(1, 10**11)
    refused_accounts(half, seen, nu, out)


def test_a_move_by_less_than_the_slack():
    """delta, a term or an end that is wrong by half the slack only. The sum and the slack are made here. The slack is for the safe side: across the
    sum nothing is allowed, and a move within it on the safe side is accepted."""
    half, seen, nu, out = coarse_run()
    low, high = ({k: Fr(x[i]) for k, x in out["exact"].items()} for i in (0, 1))
    lost, beta = 1 - high["eps"], half.beta - high["e"] - nu
    delta = beta + low["mu"] / (1 + high["eps"])
    terms = [2 * high["R"] / delta / lost, 2 * high["mbar"] * high["q"] / lost, (high["a"] + 2 * high["c_K"] * high["q"])**2 / 2, 8 * high["tau"], 8 * high["e"]]
    slack = (high["B0"] - low["B0"]) / 2**20 + (1 + abs(high["B0"]) + delta + sum(terms)) / 2**90
    residual, frame, density, theta, loss = terms
    lower, upper = low["B0"] - residual - frame - theta - loss, high["B0"] + frame + density + theta + loss
    assert lower - slack < Fr(out["lower"]) < lower and upper < Fr(out["upper"]) < upper + slack and slack < Fr(1, 10**19)
    decimal = energy.helium.decimal

    def moved(name, by):
        """`name` put at its sum plus `by`, its decimal with it."""
        if name == "lower":
            return {"lower": str(lower + by), "lower_decimal": decimal(lower + by, 14, False)}
        if name == "upper":
            return {"upper": str(upper + by), "upper_decimal": decimal(upper + by, 14, True)}
        if name == "delta":
            x = delta + by
            return {"exact": out["exact"] | {"delta": [str(x), str(max(x, high["delta"]))]}}
        x = terms[join.TERMS.index(name)] + by
        return {"exact": out["exact"] | {name: [str(min(x, low[name])), str(x)]}}
    safe = {"lower": -1, "delta": -1}
    for name, match in (("lower", "lower end"), ("upper", "upper end"), ("delta", "delta is not"), *((t, "what its parts give") for t in join.TERMS)):
        sign = safe.get(name, 1)
        assert join.account(half, seen, nu, out | moved(name, sign * slack / 2)), name
        for by in (-sign * slack / 2, sign * slack * 2):
            with pytest.raises(join.Bad, match=match):
                join.account(half, seen, nu, out | moved(name, by))
    # the limit that PROOFS.md names: the saved end lies a little outside the sum, and inside this padding a move inwards is not seen
    inwards = (Fr(out["lower"]) + lower) / 2
    assert join.account(half, seen, nu, out | {"lower": str(inwards), "lower_decimal": decimal(inwards, 14, False)})


def test_rounded_up():
    for x in (Fr(1, 3), Fr(2, 3), Fr(1), Fr(1000001, 10**6), Fr(9999, 1000), Fr(1, 3 * 10**40), Fr(10**9 + 1)):
        for digits in (2, 3, 4):
            assert x <= Fr(join.upward(x, digits)) <= x * (1 + Fr(10, 10**digits))
    assert Fr(join.upward(Fr(0))) == 0


def test_another_hypothesis_or_digest_after_the_energy_half(path, monkeypatch):
    """The energy half names another hypothesis, or another density, in its result only: the last tests of the join see it."""
    half, seen, nu, out = finished(path)
    monkeypatch.setattr(join, "compare", lambda *_: {})
    monkeypatch.setattr(join, "account", lambda *_: "")
    right = f"ASSUMED, not proved here: lambda_5(H(k)) >= beta' = {BETA} for all k"
    digest = out["trial_density_sha256"]
    change = {"assumed": right}
    monkeypatch.setattr(energy, "check", lambda *_, **__: out | change)
    assert "assumed" not in go(path)
    for wrong in ({"assumed": right.replace("lambda_5", "lambda_4")}, {"assumed": right.replace("= 63", "= 62")}, {"assumed": right + " but one"},
                  {"assumed": ""}):
        change = wrong
        refused(path, "hypothesis of the energy half")
    for wrong in ({"trial_density_sha256": digest[::-1]}, {"trial_density_sha256": half.trial.sha}, {"crystal": "hcp"}):
        change = {"assumed": right} | wrong
        refused(path, "digests differ")


def test_another_beta_in_the_energy_half(path, monkeypatch):
    old = energy.check
    monkeypatch.setattr(energy, "check", lambda data, gap, **more: old(data, gap=gap - Fr(1, 10**20), **more))
    refused(path, "beta' differs")


def test_an_array_changed_during_the_run(path, monkeypatch):
    """The comparison is made again after the long part."""
    def late(cr, pot, *rest):
        out = old(cr, pot, *rest)
        pot.v[list(pair(pot, 9))] += 2
        return out
    old = energy.density_distance
    monkeypatch.setattr(energy, "density_distance", late)
    refused(path, r"\(W\): v is")


def test_the_functions_are_put_back(path, short):
    before = [getattr(module, name) for name, module in join.WATCHED.items()]
    with pytest.raises(LongPart):
        go(path)
    assert [getattr(module, name) for name, module in join.WATCHED.items()] == before


@pytest.mark.parametrize("name, width", [("coarse", "1.41275143e-6"), ("fine", "9.93345e-9")])
def test_the_width_of_the_decimals(name, width):
    """The program prints the width of the exact ends. In both records that of the two decimals is below the printed width too, and the README gives it."""
    folder = ROOT / "experiments" / "gaproute_bands"
    out = json.loads((folder / "results" / f"ar-{name}-join.json").read_text())
    printed = Fr(out["verdict"].split("width at most ")[1].split(" Ry")[0])
    between = Fr(out["upper_decimal"]) - Fr(out["lower_decimal"])
    assert Fr(out["upper"]) - Fr(out["lower"]) < between == Fr(width) < printed
    assert f"{width} Ry apart (exactly)" in (folder / "README.md").read_text()


def test_the_record():
    """The record of the coarse run comes from the programs as they are now, computed everything, and has the interval of energy.py alone."""
    folder = ROOT / "experiments" / "gaproute_bands" / "results"
    new, old = (json.loads((folder / f"{x}.json").read_text()) for x in ("ar-coarse-join", "ar-coarse"))
    assert new["program_sha256"] == join.PROGRAMS
    assert new["verdict"].startswith("PROVED: ") and new["verdict"] == join.statement(new)[-1] and "assumed" not in new
    assert new["parts_read_from_state"] == [] and "ASSUMED" not in json.dumps(new)
    assert [y["cell"] for y in new["gap"]["rows"]] == list(range(24)) and min(y["margin"] for y in new["gap"]["rows"]) > 0
    for name in ("beta_prime", "nu", "trial_sha256", "trial_density_sha256", "lower", "upper", "lower_decimal", "upper_decimal", "terms",
                 "exact"):
        assert new[name] == old[name]                  # the exact ends too: the same code, file and machine
    assert Fr("0.13") < Fr(new["trial_gap"]["w0"]["gap_at_least"]) < Fr(new["trial_gap"]["v"]["gap_at_least"]) < Fr("0.131")
    assert "not proved" not in json.dumps(new)


def test_the_fine_record():
    """The fine run: the programs as they are now, every part and every cell computed, the same density and β' as the coarse run, and an
    interval inside the coarse one."""
    folder = ROOT / "experiments" / "gaproute_bands" / "results"
    fine, coarse = (json.loads((folder / f"ar-{x}-join.json").read_text()) for x in ("fine", "coarse"))
    assert fine["program_sha256"] == join.PROGRAMS
    assert fine["verdict"].startswith("PROVED: ") and fine["verdict"] == join.statement(fine)[-1]
    assert "assumed" not in fine and "ASSUMED" not in json.dumps(fine) and "not proved" not in json.dumps(fine)
    assert fine["parts_read_from_state"] == []
    assert [y["cell"] for y in fine["gap"]["rows"]] == list(range(24)) and min(y["margin"] for y in fine["gap"]["rows"]) > 0
    for name in ("crystal", "bands", "beta_prime", "nu", "degree", "reach", "nq", "trial_density_sha256"):
        assert fine[name] == coarse[name]
    assert fine["trial_sha256"] == "c74d8c36f756eadfe622d8869307542b61831c9b42035edfbf8e38f5cb3d3d71" != coarse["trial_sha256"]
    assert (fine["columns"], fine["plane_waves"]) == (130, 39597)
    assert Fr(coarse["lower"]) <= Fr(fine["lower"]) < Fr(fine["upper"]) <= Fr(coarse["upper"])
