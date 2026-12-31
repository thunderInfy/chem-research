"""Section 6 of notes/reduction-error.md: the cases without nitrogen chemistry, and the option of reduction_run.py that runs only them.
No delay is computed here."""
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments" / "vign1"
NAMES = ("check", "reactor", "search", "growth", "scaling")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import check
    import reduction_error
    import reduction_run
    import scaling
    import search
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import thermo_of  # noqa: E402
from chemcert.source import Source  # noqa: E402

needs_gri = pytest.mark.skipif(not all(p.exists() for p in scaling.GRI30), reason="mechanism not downloaded")
PAIRS = {"gri30-no-n": "gri30-c2", "gri30-no-n-10atm": "gri30-c2-10atm", "gri30-no-n-1800K": "gri30-c2-1800K"}
GROUP = json.loads((HERE / "left_out.json").read_text())["groups"]["N"]


def test_the_new_cases_differ_from_the_old_ones_in_the_rule_only():
    for new, old in PAIRS.items():
        assert scaling.CASES[new] == scaling.CASES[old]
        assert scaling.LEAVE_OUT[new] == {"N": 1} and scaling.LEAVE_OUT[old] == {"N": 1, "C": 3}
    assert set(scaling.LEAVE_OUT) == {*PAIRS, *PAIRS.values()}


@needs_gri
@pytest.mark.parametrize("case", PAIRS)
def test_219_reactions_stay_and_the_base_is_right(case):
    files, t0, pressure, moles, base = scaling.CASES[case]
    sources = [Source.read(file) for file in files]
    mechanism, thermo = read_mechanism(sources[0].columns), thermo_of(sources[1])
    stay = {r.line for r in check.kept({"leave_out": {"N": 1}}, mechanism, thermo)}
    assert [k for k, r in enumerate(mechanism.reactions, 1) if r.line not in stay] == sorted(GROUP["left out"]) and len(stay) == 219
    ours = scaling.case_reactor(case)
    theirs = check.reactor_of(search.problem_of(sources, t0, pressure, moles, base, leave_out=scaling.LEAVE_OUT[case]), *sources)
    assert vars(ours) == vars(theirs) and len(ours.reactions) == 219
    changed = {s for r in mechanism.reactions if r.line in stay for s in {*r.left, *r.right}
               if r.left.get(s, 0) != r.right.get(s, 0)}
    old = set(scaling.case_reactor(PAIRS[case]).free)
    assert changed == {*ours.free, *base} and set(ours.free) - old == {"C3H7", "C3H8"} and old < set(ours.free)
    assert not any("N" in s for s in changed) and "N2" in ours.names  # C, H and O react, so three species and one more are the base


def steps(monkeypatch, folder, *options):
    """The commands that the script would run, if every step gave a result."""
    asked = []

    def step(name, command, made=None):
        asked.append((name, [str(c).replace(str(folder), "out") for c in command]))
        (folder / f"{name}.log").write_text("")
        if made:
            made.write_text("")
        return "delay (not proven) 1.5e-3 s"
    monkeypatch.setattr(reduction_run, "OUT", folder)
    monkeypatch.setattr(reduction_run, "state", lambda: None)
    monkeypatch.setattr(reduction_run, "step", step)
    monkeypatch.chdir(ROOT)
    reduction_run.main(options)
    return asked


def expected(cases, known, full):
    here, gri = "experiments/vign1", ["cache/grimech30.dat", "cache/thermo30.dat"]
    yield from ((f"float-{c}", [f"{here}/collocation.py", c, "--degree", "20", "--tolerance", "1e-26"]) for c in cases)
    yield from ((f"cantera-{c}", [f"{here}/compare.py", c, d]) for c, d in {**known, **dict.fromkeys(cases, "1.5e-3")}.items())
    for c in cases:
        yield f"certify-{c}", [f"{here}/certify.py", c, f"out/{c}.json.tmp"]
        yield f"check-{c}", [f"{here}/check_frame.py", f"out/{c}.json", *gri]
    yield from ((f"d-{c}", [f"{here}/reduction_error.py", f"out/check-{c}.log", log]) for c, log in full.items())


def test_the_default_run_is_unchanged(monkeypatch, tmp_path):
    records = "experiments/vign1/records"
    known = {"gri30": "1.10020155838986887224866e-03", "gri30-10atm": "1.72156346870215747409084e-04"}
    full = {"gri30-c2": f"{records}/methane-1atm.log", "gri30-c2-10atm": f"{records}/methane-10atm.log",
            "gri30-c2-1800K": "out/check-gri30-1800K.log"}
    assert steps(monkeypatch, tmp_path) == list(expected([*full, "gri30-1800K"], known, full))


def test_the_option_runs_the_new_cases_only(monkeypatch, tmp_path):
    full = {case: f"experiments/vign1/records/{log}.log" for case, log in zip(PAIRS, ("methane-1atm", "methane-10atm", "methane-1800K"))}
    wanted = list(expected([*full], {}, full))
    assert steps(monkeypatch, tmp_path, "--rule", "N") == wanted
    assert steps(monkeypatch, tmp_path, "--rule", "N", "--floats") == wanted[:6]


def test_the_recorded_full_delays_belong_to_the_new_cases():
    for case, log in reduction_run.NO_N.items():
        text = (HERE / "records" / f"{log}.log").read_text()
        _, t0, pressure, moles, _ = scaling.CASES[case]
        assert not reduction_error.read(text).left_out
        assert re.match(rf"VERIFIED: from {t0} K, {pressure} Pa, {re.escape(str(moles))}, T first reaches T0 \+ 400 K in\n", text)
