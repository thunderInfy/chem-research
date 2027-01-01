"""The program that joins the gap check and the energy checker of argon (experiments/gaproute_bands/join.py): a small case to the end, and errors
made on purpose in one half only, each refused. The small case is too crude for a true beta' (e is 31 Ry), so the cells of its gap half are
replaced by a stub: these tests are about the join, not about the two halves, which have their own."""
import dataclasses
import json
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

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
    for words_of_it in ("without exchange and without correlation", "Ewald", "beta' = 63 Ry", out["trial_density_sha256"], "No outside reader",
                        "Arithmetic assumed", "not computed in this run: none"):
        assert words_of_it in text, words_of_it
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


def test_no_interval_and_exit_code_1(path, tmp_path, monkeypatch, capsys):
    def fails(*_):
        raise gap.Bad("no proof in this cell")
    monkeypatch.setattr(gap.Argon, "cell", fails)
    record = tmp_path / "record.json"
    assert join.main([str(path), "--beta", "63", "--nu", "3", "--m", "1", "--record", str(record)]) == 1
    text = capsys.readouterr().out
    assert text.splitlines()[-1] == "UNKNOWN: no proof in this cell" and "<= E <=" not in text
    assert json.loads(record.read_text()) == {"verdict": "UNKNOWN: no proof in this cell"}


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


def test_the_account(path):
    half, seen, nu, out = finished(path)
    assert "once in each end" in join.account(half, seen, nu, out)
    e = seen["operator_error"][0][1][0]
    pot = seen["potential"][0][1]
    terms, lower, upper = out["terms"], Fr(out["lower"]), Fr(out["upper"])
    loss, theta = "projectors 2 n e, each end", "potential 2 n tau, each end"
    errors = [
        ({"beta_prime": "62"}, "beta' differs"), ({"beta_prime": str(BETA + Fr(1, 10**30))}, "beta' differs"), ({"nu": "2"}, "nu differs"),
        ({"delta": (join.arb(out["delta"]) + e).str(8)}, "delta is not"),                   # e not taken from beta'
        ({"terms": terms | {loss: (16 * e).str(8)}}, "2 n e"), ({"terms": terms | {theta: "0"}}, "2 n tau"),
        ({"terms": terms | {theta: (16 * pot.tau).str(8)}}, "2 n tau"),
        ({"lower": str(lower + 1)}, "lower end"), ({"upper": str(upper - 1)}, "upper end"),
    ]
    for change, match in errors:
        with pytest.raises(join.Bad, match=match):
            join.account(half, seen, nu, out | change)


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


def test_the_record():
    """The record of the coarse run comes from the programs as they are now, computed everything, and has the interval of energy.py alone."""
    folder = ROOT / "experiments" / "gaproute_bands" / "results"
    new, old = (json.loads((folder / f"{x}.json").read_text()) for x in ("ar-coarse-join", "ar-coarse"))
    assert new["program_sha256"] == join.PROGRAMS
    assert new["verdict"].startswith("PROVED: ") and new["verdict"] == join.statement(new)[-1] and "assumed" not in new
    assert new["parts_read_from_state"] == [] and "ASSUMED" not in json.dumps(new)
    assert [y["cell"] for y in new["gap"]["rows"]] == list(range(24)) and min(y["margin"] for y in new["gap"]["rows"]) > 0
    for name in ("beta_prime", "nu", "trial_sha256", "trial_density_sha256", "lower", "upper", "lower_decimal", "upper_decimal", "terms"):
        assert new[name] == old[name]                  # the exact ends too: the same code, file and machine
