"""The pressure is part of a case: the old cases state the same problem as before, and gri30-10atm differs from gri30 in it alone.
The cases with fewer reactions say so in the entry leave_out; the others do not have it."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose", "collocation", "closing", "certify",
         "compare")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import certify
    import closing
    import collocation
    import compare
    import scaling
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

METHANE = {"CH4": "1", "O2": "2", "N2": "7.52"}
FULL, SMALL = ["CH4", "O2", "H2O", "N2", "CO2"], ["CH4", "O2", "H2O", "CO2"]
RULE = {"N": 1, "C": 3}
STATED = {  # written out, not computed: what the certificates of the old cases say
    "h2": dict(t0="1100", pressure="101325", moles={"h2": "2", "o2": "1", "n2": "3.76"}, base=["h2", "o2", "h2o"], rise="400"),
    "gri30-c2": dict(t0="1500", pressure="101325", moles=METHANE, base=SMALL, rise="400", leave_out=RULE),
    "gri30-c2-10atm": dict(t0="1500", pressure="1013250", moles=METHANE, base=SMALL, rise="400", leave_out=RULE),
    "gri30-c2-1800K": dict(t0="1800", pressure="101325", moles=METHANE, base=SMALL, rise="400", leave_out=RULE),
    "gri30-1800K": dict(t0="1800", pressure="101325", moles=METHANE, base=FULL, rise="400"),
    "gri30": dict(t0="1500", pressure="101325", moles=METHANE, base=FULL, rise="400"),
    "gri30-10atm": dict(t0="1500", pressure="1013250", moles=METHANE, base=FULL, rise="400"),
}
needs_gri = pytest.mark.skipif(not all(p.exists() for p in scaling.GRI30), reason="mechanism not downloaded")


class Path1(list):
    """A path of no use, for the code around it."""
    e, pieces = 0, []

    def part(self, *_):
        return np.ones((1, 1))


@pytest.mark.parametrize("case", scaling.CASES)
def test_problem_in_the_certificate(case, monkeypatch):
    """`certificate` on an empty path, so that only the statement of the problem is made."""
    monkeypatch.setattr(certify, "Source", SimpleNamespace(read=lambda file: SimpleNamespace(sha256=file.name)))
    monkeypatch.setattr(certify, "pack", lambda nodes: "")

    class Empty(list):
        setting, path, where, size, floor = SimpleNamespace(case=case), Path1(), [], [], []
        data = SimpleNamespace(frames=dict(fixed=np.zeros((1, 1, 1))))
    mechanism, thermo = (p.name for p in scaling.CASES[case][0])
    found = certify.certificate(Empty(), [], (0, 1), 36, 1e-26)["problem"]
    assert found == dict(mechanism=mechanism, thermo=thermo, **STATED[case])


@needs_gri
def test_ten_times_the_concentrations():
    one, ten = (scaling.case_reactor(case) for case in ("gri30", "gri30-10atm"))
    assert len(one.reactions) == len(ten.reactions) == 325
    assert one.t0 == ten.t0 and one.free == ten.free and any(one.start.values())
    assert {k: 10 * v for k, v in one.start.items()} == ten.start


def test_no_cache_is_shared(tmp_path, monkeypatch):
    """Two cases that differ in the pressure only, even under one name: neither the path nor the frame of one is used for the other."""
    keys = []

    class Asked(Exception):
        pass

    def kept(name, sources, make):
        keys.append(repr(sources))
        raise Asked
    monkeypatch.setitem(sys.modules, "collocation", collocation)  # inspect.getsource looks a class up there
    monkeypatch.setattr(collocation, "OUT", tmp_path)
    monkeypatch.setattr(collocation, "solve", lambda *args, keep, **rest: keep(dict(length=1)))
    monkeypatch.setattr(closing.frames, "kept", kept)
    files = [tmp_path / "mechanism", tmp_path / "thermo"]
    for file in files:
        file.write_text("the same")
    for pressure in (101325, 1013250):
        monkeypatch.setitem(scaling.CASES, "same", (files, 1500, pressure, METHANE, FULL))
        setting = collocation.Setting.__new__(collocation.Setting)
        setting.case, setting.reactor, setting.size, setting.floor = "same", SimpleNamespace(at=lambda kind: None), np.ones(1), np.ones(1)
        setting.model, setting.floats, setting.target = SimpleNamespace(at=SimpleNamespace(f=None), start=None), None, None
        setting.path(20, 1e-26)
        with pytest.raises(Asked):
            closing.OnPath(setting, Path1([0]), 0.1, 32)
    assert len(list(tmp_path.glob("path-same-*.jsonl"))) == 2
    assert len(keys) == 2 and keys[0] != keys[1]


@needs_gri
def test_cantera_gets_the_pressure_and_all_reactions(monkeypatch, capsys):
    asked, counts = [], {}
    monkeypatch.setattr(compare, "TOLERANCES", compare.TOLERANCES[:1])
    monkeypatch.setattr(compare, "delay", lambda gas, problem, *_: asked.append(problem["pressure"]) or 1.0)
    for case in ("gri30", "gri30-10atm", "gri30-1800K", "gri30-c2", "gri30-c2-10atm", "gri30-c2-1800K"):
        compare.methane(case, 1.0)
        counts[case] = int(capsys.readouterr().out.split(": ")[1].split()[0])
    assert asked == [101325, 1013250, 101325] * 2
    assert list(counts.values()) == [325] * 3 + [205] * 3
