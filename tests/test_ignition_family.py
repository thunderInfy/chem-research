"""One ignition interval for a family of mechanisms (notes/ignition-family.md): the rates of the directions, members of the family against
the certified bounds, delta = 0 against the old checker, and certificates that have to be refused."""
import copy
import difflib
import inspect
import json
import random
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest
from flint import arb, arb_poly
from made_up import FORGED, mechanism_text, one_verdict, run_and_count, sources, thermo_text, with_forged_names
from plain_imports import PlainImports
from scipy.integrate import solve_ivp

from chemcert.check import Rejected
from chemcert.source import Source

ROOT = Path(__file__).resolve().parents[1]
with PlainImports(ROOT / "experiments" / "vign1"):
    import check as old
    import check_family as new
    import search
    from family import columns, directions
    from search_family import Search

needs_h2 = pytest.mark.skipif(not all(p.exists() for p in search.H2_FILES), reason="mechanism not downloaded")
CHEAP = dict(tolerance=1e-9, degree=12, bits=60, order=8, growth_step=0.4, kelvin_step=8.0, beyond=10.0)
H2_DELTA, SMALL_DELTA = "1e-7", "1e-4"


def write(folder, factors=(1, 1, 1)):
    """A + B = B + B with a REV line and A + B => C + B, the three pre-exponential factors multiplied by exact numbers."""
    a = [f"{float(F(v) * F(x)):.12E}" for v, x in zip(("1e13", "2e13", "2.5e12"), factors)]
    folder.mkdir()
    files = folder / "mech.txt", folder / "therm.txt"
    files[0].write_text(mechanism_text(f"A+B=B+B {a[0]} 0 3000\nREV/ {a[1]} 0 4000/\nA+B=>C+B {a[2]} 0 3000"))
    files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)))
    return files


def small_problem(files):
    return search.problem_of(sources(files), 1100, 101325, {"A": "1", "B": "0.000001"}, ["A", "C"])


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    files = write(tmp_path_factory.mktemp("family") / "printed")
    return Search(small_problem(files), sources(files), growth_step=0.05, order=12, beyond=5.0), files


@pytest.fixture(scope="module")
def h2():
    files = [Source.read(path) for path in search.H2_FILES]
    return Search(search.hydrogen(files), files, **CHEAP), files


def signed_sum_is_f(reactor, x):
    at = reactor.at(float)
    f, rows = np.array(at.f(x)), np.array(columns(at, x))
    assert rows.shape == (len(directions(at, x)), len(x))
    assert (np.abs(rows.sum(0) - f) <= 1e-12 * np.abs(rows).sum(0)).all()
    assert np.abs(rows).sum() > 0


def test_directions_add_up_to_f(small):
    signed_sum_is_f(small[0].model.reactor, [1200.0, 1e-6])
    lines = directions(small[0].model.reactor.at(float), [1200.0, 1e-6])
    assert [backward for _, backward, *_ in lines] == [False, True, False]


@needs_h2
def test_directions_add_up_to_f_hydrogen(h2):
    model = h2[0].model
    for piece in h2[0].chain[20::20]:  # with radicals of a real state, and falloff
        x = [float(arb((row[0], -e)).mid()) for row, e in zip(piece["p"], piece["e"])]
        signed_sum_is_f(model.reactor, x)


def test_delta_0_is_the_old_checker(small):
    family, files = small
    certificate, _ = Search(family.problem, sources(files), family.chain, **CHEAP).certificate("0")
    assert new.check(certificate, *sources(files)) == old.check(certificate, *sources(files))
    from test_vign1 import tampered
    for name, other, _ in tampered(certificate)[:11]:
        said = []
        for module in (old, new):
            with pytest.raises(Rejected) as error:
                module.check(other, *sources(files))
            said.append(str(error.value))
        assert said[0] == said[1], name


@needs_h2
def test_delta_0_is_the_old_checker_hydrogen(h2):
    certificate, _ = h2[0].certificate("0")
    assert new.check(certificate, *h2[1]) == old.check(certificate, *h2[1])


def test_the_copy_of_the_old_loop():
    """What differs between the two loops: the name of the program in the test of the form, the reading of delta, the model with gross rates, and delta G in the defect."""
    texts = [inspect.getsource(module._check).splitlines() for module in (old, new)]
    changes = [line for line in difflib.ndiff(*texts) if line[0] in "+-"]
    assert [" ".join(line.split()) for line in changes] == [
        '- check_form(certificate, "check.py")',
        '+ check_form(certificate, "check_family.py")',
        '+ delta = size_of_family(certificate)',
        '- model = Model(reactor_of(problem, mechanism, thermo))',
        '+ model = FamilyModel(reactor_of(problem, mechanism, thermo))',
        '+ if delta > 0:',
        '+ defect = [(d + ball(delta) * g).upper() for d, g in zip(defect, model.gross(values, widest))]']


def test_members_have_certified_delays_inside(small, tmp_path):
    """The members are written as mechanism files of their own and go through the old search and the old checker."""
    family, files = small
    certificate, _ = family.certificate(SMALL_DELTA)
    a, b = new.check(certificate, *sources(files))
    up, down = 1 + F(SMALL_DELTA), 1 - F(SMALL_DELTA)
    found = []
    for k, factors in enumerate([(up, up, up), (down, down, down), (up, down, up), (up, down, down), (1, 1, 1)]):
        member = write(tmp_path / str(k), factors)
        inner = old.check(search.search(small_problem(member), *sources(member), tolerance=1e-12, growth_step=0.4, kelvin_step=8.0), *sources(member))
        assert a < inner[0] <= inner[1] < b
        found.append(float(inner[0]))
    assert abs(found[0] * float(up) / found[-1] - 1) < 1e-9  # one factor for all rates only rescales the time
    assert abs(found[1] * float(down) / found[-1] - 1) < 1e-9
    assert (max(found) - min(found)) / float(b - a) > 0.3  # the interval is not wide for nothing


@needs_h2
def test_members_of_hydrogen_stay_inside(h2):
    """In floats: T and all concentrations of each member stay within the bounds w on the way, and the delay is in [a, b]."""
    family, files = h2
    certificate, _ = family.certificate(H2_DELTA)
    a, b = map(float, new.check(certificate, *files))
    delta, at = float(H2_DELTA), family.model.reactor.at(float)
    start = np.array([float(v) for v in family.model.start])
    backward = np.array([back for _, back, *_ in directions(at, list(start))])
    picked = random.Random(1)
    members = {"all up": np.full(len(backward), 1.0), "all down": np.full(len(backward), -1.0),
               "forward up, backward down": np.where(backward, -1.0, 1.0),
               "random": np.array([picked.choice((-1.0, 1.0)) for _ in backward]), "printed": np.zeros(len(backward))}
    times, middle, bound = ends(certificate)
    delays = {}
    for name, signs in members.items():
        theta = 1 + delta * signs

        def event(t, x):
            return x[0] - start[0] - 400
        path = solve_ivp(lambda t, x: theta @ np.array(columns(at, x)), (0, times[-1]), start, method="Radau", events=event,
                         jac=lambda t, x: np.array(at.f(x, True)[1]), t_eval=times, rtol=1e-9, atol=[1e-8, *[1e-22] * (len(start) - 1)],
                         first_step=1e-13)
        assert (np.abs(path.y.T - middle) < bound).all(), name
        delays[name] = path.t_events[0][0]
        assert a < delays[name] < b, name
    for name, sign in (("all up", 1), ("all down", -1)):
        assert abs(delays[name] * (1 + sign * delta) / delays["printed"] - 1) < 0.1 * delta


def ends(certificate):
    """The end of each piece from the middle of the run on (before, the bounds are below what floats can tell), p there and w there."""
    now, rows = 0, []
    for number, piece in enumerate(certificate["pieces"]):
        now += piece["length"]
        if number > len(certificate["pieces"]) // 2:
            p = [float(arb_poly([arb((c, -e)) for c in row])(arb(1)).mid()) for row, e in zip(piece["p"], piece["e"])]
            rows.append((now / 2**certificate["tick"], p, [v / 2.0**(e + old.GUARD) for v, e in zip(piece["w"][-1][1], piece["e"])]))
    return [np.array(v) for v in zip(*rows)]


def with_other_gross(family, delta, change):
    """A certificate whose maker believes in other gross rates."""
    kept = family.model.gross
    family.model.gross = lambda values, w: change(kept, values, w)
    try:
        return family.certificate(delta)[0]
    finally:
        family.model.gross = kept


def half(gross, values, w):
    return [v / 2 for v in gross(values, w)]


def test_gross_rates_too_small_are_refused(small):
    family, files = small
    certificate = with_other_gross(family, SMALL_DELTA, half)
    with pytest.raises(Rejected, match="too slowly"):
        new.check(certificate, *sources(files))
    new.check({**certificate, "delta": str(float(SMALL_DELTA) / 2)}, *sources(files))  # it is right for half the family


@needs_h2
def test_net_rates_are_refused(h2):
    """Forward minus backward in place of the sum: what a member with forward up and backward down would escape."""
    family, files = h2

    def net(gross, values, w):
        return [abs(v).upper() for v in family.model.at.f(values)]
    for change in (half, net):
        with pytest.raises(Rejected, match="too slowly"):
            new.check(with_other_gross(family, H2_DELTA, change), *files)


def test_another_delta_is_refused(small):
    family, files = small
    certificate, _ = family.certificate(SMALL_DELTA)
    for delta, message in (("1.1e-4", "too slowly"), ("1", "delta"), ("-1e-4", "delta"), (1e-4, "string"), ("1/0", "delta|Zero"), ("nan", "delta")):
        with pytest.raises(Rejected, match=message):
            new.check({**certificate, "delta": delta}, *sources(files))
    without = {key: value for key, value in certificate.items() if key != "delta"}
    with pytest.raises(Rejected, match="delta"):
        new.check(without, *sources(files))
    assert new.check({**certificate, "delta": "1e-5"}, *sources(files)) == new.check(certificate, *sources(files))
    assert old.check(certificate, *sources(files)) == new.check(certificate, *sources(files))  # true for the printed member too


def test_program(small, tmp_path):
    family, files = small
    certificate, _ = family.certificate(SMALL_DELTA)
    path = tmp_path / "certificate.json"
    path.write_text(json.dumps(certificate))
    code, text = run_and_count(ROOT / "experiments" / "vign1" / "check_family.py", path, *files)[:2]
    assert code == 0 and text.startswith("VERIFIED") and "delta = 1e-4 (exactly 1/10000)" in text
    assert "] s, which lies in\n" in text and "s, width at most " in text and ", relative at most " in text
    other = copy.deepcopy(certificate)
    other["delta"] = "2e-4"
    path.write_text(json.dumps(other))
    code, text = run_and_count(ROOT / "experiments" / "vign1" / "check_family.py", path, *files)[:2]
    assert code == 1 and text.startswith("UNKNOWN") and "VERIFIED" not in text


def test_a_file_name_cannot_add_a_verdict(small, tmp_path, monkeypatch, capsys):
    (certificate, _), files = small[0].certificate(SMALL_DELTA), small[1]
    paths = with_forged_names(tmp_path, json.dumps(certificate), *(path.read_text() for path in files))
    monkeypatch.setattr(sys, "argv", ["check_family.py", *map(str, paths)])
    assert new.main() == 0
    out = capsys.readouterr().out
    assert out.startswith("VERIFIED: from 1100 K") and one_verdict(out, 3), out
    certificate = {**certificate, "problem": {**certificate["problem"], "moles": {FORGED: "none"}}}  # a text in the reason of a refusal
    paths[0].write_text(json.dumps(certificate))
    assert new.main() == 1
    out = capsys.readouterr().out
    assert out.startswith("UNKNOWN: rejected") and one_verdict(out, 1), out


def test_the_change_of_r_in_section_5():
    """R with ten digits: the bounds of section 5 of the note, in fractions. 2 * 1.8e-11 would be too small."""
    eps = F("8.314462618") / F("8.31446261815324") - 1
    factor = 1 / (1 + eps)  # of all initial concentrations
    assert F("-1.84306e-11") < eps < F("-1.84305e-11")
    assert F("3.6e-11") < F("3.68610e-11") < factor**2 - 1 < F("3.68611e-11") < F("3.7e-11")
    assert max(abs(factor ** (order - 1) - 1) for order in (1, 2, 3)) == factor**2 - 1
    for largest, bound in (("54.4", "1.1e-9"), ("42.5", "7.9e-10")):  # E/(RT); |exp(-x) - 1| < x for x = E/(RT) * |eps|/(1 + eps) > 0
        assert F(largest) * abs(eps) * factor < F(bound)
    note = (ROOT / "notes" / "ignition-family.md").read_text()
    assert all(text in note for text in ("at most 1.1e-9 and 7.9e-10", "3.7e-11 away from 1", "λ² − 1 = 3.68610…e-11"))
