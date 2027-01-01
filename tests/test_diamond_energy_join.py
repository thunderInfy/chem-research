"""The join of the two halves for diamond (experiments/diamond_energy/join.py) on the case with 51 waves of direct.py. The cells of the gap half are
replaced by a stub that always passes: with so crude a case no beta' is proved, and the cells have tests of their own. Planted differences between the
halves have to be refused, those before the long part by `compare` and those after it by `account`."""
import dataclasses
import json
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
    import join  # isort: skip
    import make_trial  # isort: skip
dg, dm = join.dg, join.dm
pytestmark = pytest.mark.xdist_group("diamond_energy_join")

BETA, NU = Fr(5000), Fr(direct.NU)                                 # beta' above nu + e + tau, which is 1347 Ry here
SMALL = {"m": 1, "degree": direct.DEGREE, "reach": direct.REACH, "steps": 8, "log": lambda *_: None}


@pytest.fixture(autouse=True)
def precision():
    with OURS, ctx.workprec(energy.PREC):
        yield


@pytest.fixture(autouse=True)
def stub(monkeypatch):
    monkeypatch.setattr(dg.Diamond, "cell", lambda *_: {"waves": 1, "J": 1, "margin": 1.0})


@pytest.fixture(scope="module")
def path(tmp_path_factory):
    out = tmp_path_factory.mktemp("diamond") / "small.xz"
    with OURS:
        dm.check.save(out, make_trial.small(**direct.CASE))
    return out


class LongPart(Exception):
    """The tests before the long part have passed."""


@pytest.fixture
def short(monkeypatch):
    def stop(*_, **__):
        raise LongPart
    monkeypatch.setattr(columns, "overlaps", stop)


def go(path, **change):
    return join.join(path, **({"beta": BETA, "nu": NU} | SMALL | change))


def refused(path, match, **change):
    with pytest.raises(join.FAULTS, match=match):
        go(path, **change)


def changed(f, edit):
    """f with its result edited."""
    return lambda *args, **more: edit(f(*args, **more))


def bumped(x, i, by=1):
    y = x.copy()
    y[i] += by
    return y


def test_to_the_end(path, tmp_path, capsys):
    """One run with record and state, and a second one from the state. The interval is that of energy.check alone, and it holds the float energy."""
    words = [str(path), "--beta", str(BETA), "--nu", str(NU), "--m", "1", "--degree", "2", "--reach", "9", "--steps", "8", "--state", str(tmp_path / "state")]
    assert join.main([*words, "--record", str(tmp_path / "a.json")]) == 0
    first = capsys.readouterr().out.splitlines()
    a = json.loads((tmp_path / "a.json").read_text())
    assert first[-1] == a["verdict"] and first[-1].startswith(f"PROVED: {a['lower_decimal']} <= E <= {a['upper_decimal']} Ry per primitive cell; width")
    assert "assumed" not in a and set(a["tests"]) == {"density", "operator", "projectors", "class (W)", "account"} and a["gap"]["cells"] == 3
    assert {"diamond_energy/join.py", "diamond_energy/energy.py", "diamond_gap/diamond_model.py"} <= set(a["program_sha256"])
    assert join.main([*words, "--record", str(tmp_path / "b.json")]) == 0
    b = json.loads((tmp_path / "b.json").read_text())
    assert b["exact"] == a["exact"] and b["lower"] == a["lower"] and b["parts_read_from_state"]
    assert "if the parts read from the state directory are right" in b["verdict"]
    data, sha = energy.helium.load(path)
    alone = energy.check(data, gap=BETA, nu=NU, degree=2, reach=9, steps=8, state=str(tmp_path / "state"), sha=sha)
    assert (alone["lower"], alone["upper"]) == (a["lower"], a["upper"])
    assert "ASSUMED" in alone["assumed"].upper()                       # without a gap half the output says so


def test_the_halves_agree(path, short):
    with pytest.raises(LongPart):
        go(path)


# --- another density or operator in one half ----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("edit, match", [
    (lambda t: dataclasses.replace(t, s=bumped(t.s, 0)), "the densities differ: 1 integers"),
    (lambda t: dataclasses.replace(t, s=bumped(t.s, -1, 1 << 30)), "the densities differ: 1 integers"),
    (lambda t: dataclasses.replace(t, nq=t.nq - 1, stars=t.stars[(t.stars**2).sum(1) < t.nq], s=t.s[(t.stars**2).sum(1) < t.nq]), "the cutoffs nq differ"),
], ids=["one unit", "a large change", "a smaller sphere"])
def test_planted_another_density_in_the_gap_half(path, short, monkeypatch, edit, match):
    monkeypatch.setattr(join, "density", changed(join.density, edit))
    refused(path, match)


def other_v(edit):
    return lambda p: dataclasses.replace(p, v=edit(p))


def one_atom(p):
    """The local part of the ions halved; the part h_G s_G of the electrons stays. That is the weight of one atom and not the potential of one atom,
    which is not real here."""
    m = p.g @ columns.RECIPROCAL
    v = p.v.copy()
    for i, x in enumerate(m.tolist()):
        v[i] -= round(float(dm.local(sum(y * y for y in x)).mid()) * float(dm.eighths(sum(x))[0].mid()) * 2**56)
    return v


@pytest.mark.parametrize("edit, match", [
    (other_v(one_atom), "units from V_G"),
    (other_v(lambda p: bumped(p.v, 0)), "v_-G = v_G does not hold"),
    (other_v(lambda p: p.v + 2 * (np.arange(len(p.v)) < 8) * dm.sign(p.g @ columns.RECIPROCAL)), "units from V_G"),
    (other_v(lambda p: abs(p.v)), "v is not one number for each star"),
], ids=["half of the local part", "one vector", "one star", "no signs"])
def test_planted_in_v(path, short, monkeypatch, edit, match):
    """The test of symmetry of energy.check is taken out, so that the join alone has to see it."""
    monkeypatch.setattr(energy, "symmetry", lambda *_: None)
    monkeypatch.setattr(energy, "potential", changed(energy.potential, edit))
    refused(path, match)


def test_planted_c2_left_out_of_the_energy_half(path, short, monkeypatch):
    def without(trial, old=energy.potential):
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(dm, "C2LOC", Fr(0))
            return old(trial)
    monkeypatch.setattr(energy, "potential", without)
    refused(path, "units from V_G")


def test_planted_c2_left_out_of_both(path, short, monkeypatch):
    """Both halves with the same wrong constant: the numbers of MODEL, which the statement names, do not agree with it."""
    monkeypatch.setattr(dm, "C2LOC", Fr(0))
    refused(path, "the local parts differ")


def test_planted_in_the_potential_of_the_cells(path, short, monkeypatch):
    def moved(half):
        pot = half.diamond.pot
        pot.v = pot.v + (1 << dm.V_BITS + 12) * pot.m.any(1)
        return half
    monkeypatch.setattr(join, "gap_half", changed(join.gap_half, moved))
    refused(path, "further apart than tau")


@pytest.mark.parametrize("edit, match", [
    (lambda t: dataclasses.replace(t, h=t.h / 2), "the numbers h differ"),
    (lambda t: dataclasses.replace(t, h=t.h * 2), "the numbers h differ"),
    (lambda t: dataclasses.replace(t, q=t.q * np.array([1, 0])[:, None, None]), "the projectors of the two halves differ at k = W/2"),
    (lambda t: dataclasses.replace(t, q=t.q[::-1]), "the projectors of the two halves differ at k = W/2"),
    (lambda t: dataclasses.replace(t, q=t.q[:1]), "the number of projectors"),
], ids=["half of h", "twice h", "sine column zero", "columns exchanged", "one column"])
def test_planted_in_the_projectors(path, short, monkeypatch, edit, match):
    monkeypatch.setattr(energy, "symmetry", lambda *_: None)
    monkeypatch.setattr(columns, "table", changed(columns.table, edit))
    refused(path, match)


def test_planted_tail_zero_in_the_potential(path, short, monkeypatch):
    """tau set to 0 at its source. In the account it is refused too, below."""
    monkeypatch.setattr(energy, "potential", changed(energy.potential, lambda p: dataclasses.replace(p, tau=arb(0))))
    refused(path, "tau of the energy half is below")


# --- the gap half is not a proof ----------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("edit, match", [
    (lambda h: dataclasses.replace(h, verdict="UNKNOWN: a cell"), "the gap half is not a proof"),
    (lambda h: dataclasses.replace(h, rows=h.rows[:-1]), "every cell once and in order"),
    (lambda h: dataclasses.replace(h, count=2), "has not computed every cell"),
    (lambda h: dataclasses.replace(h, rows=[y | {"margin": 0.0} for y in h.rows]), "no margin > 0"),
    (lambda h: dataclasses.replace(h, calls=h.calls[::-1]), "are not those of the mesh"),
])
def test_a_gap_half_that_is_not_a_proof(path, short, monkeypatch, edit, match):
    monkeypatch.setattr(join, "gap_half", changed(join.gap_half, edit))
    refused(path, match)


def test_a_failed_cell(path, short, monkeypatch):
    monkeypatch.setattr(dg.Diamond, "cell", lambda *_: {"waves": 1, "J": 1, "margin": -1.0})
    refused(path, "the gap half is not a proof")


# --- the account of the interval ------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def parts(path, tmp_path_factory):
    """(half, seen, out) of one run, as `join` has them."""
    data, sha = energy.helium.load(path)
    with OURS, ctx.workprec(energy.PREC), pytest.MonkeyPatch.context() as patch:
        patch.setattr(dg.Diamond, "cell", lambda *_: {"waves": 1, "J": 1, "margin": 1.0})
        half = join.gap_half(data, sha, BETA, 1, lambda *_: None)
        with join.watch(lambda _: None) as seen:
            out = energy.check(data, gap=BETA, nu=NU, degree=2, reach=9, steps=8, sha=sha)
    return half, seen, out


def account(parts, **change):
    half, seen, out = parts
    return join.account(half, seen, NU, out | change)


def test_the_account(parts):
    assert "8 e and 8 tau once in each end" in account(parts)


@pytest.mark.parametrize("key", ["e", "tau"])
def test_planted_e_or_tau_zero(parts, key):
    with pytest.raises(join.FAULTS, match="e or tau is not that of the objects used"):
        account(parts, exact=parts[2]["exact"] | {key: ["0", "0"]})


@pytest.mark.parametrize("end, sign", [("lower", 1), ("upper", -1)])
@pytest.mark.parametrize("key", ["e", "tau", "R", "q"])
def test_planted_term_missing_at_one_end(parts, end, sign, key):
    """One term taken out of one end, and the same term charged twice."""
    out = parts[2]
    term = {"R": 0, "q": 1, "tau": 3, "e": 4}[key]
    if (key, end) == ("R", "upper"):
        term = 2                                                       # the upper end has the distance of the densities in the place of R
    size = Fr(float(arb(out["terms"][energy.TERMS[term]]).mid()))
    for by in (size, -size):
        with pytest.raises(join.FAULTS, match=f"the {end} end is not B0"):
            account(parts, **{end: str(Fr(out[end]) + sign * by)})


def test_planted_another_beta(parts):
    with pytest.raises(join.FAULTS, match="beta' differs"):
        account(parts, beta_prime=str(BETA + 1))
