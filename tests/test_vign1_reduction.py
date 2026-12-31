"""The entry leave_out of an ignition problem: which reactions stay, what the checker prints, and that a certificate for the reduced
mechanism is no certificate for the full one, nor the other way round. Without the entry a problem is read as it was before."""
import copy
import dataclasses
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import pytest
from made_up import FORGED, mechanism_text, one_verdict, sources, thermo_text, with_forged_names

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose", "collocation", "closing", "certify")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import certify
    import check
    import check_frame
    import scaling
    import search
    ours = {name: sys.modules[name] for name in NAMES}
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

from chemcert.check import Rejected  # noqa: E402
from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import thermo_of  # noqa: E402
from chemcert.source import Source  # noqa: E402

needs_gri = pytest.mark.skipif(not all(p.exists() for p in scaling.GRI30), reason="mechanism not downloaded")
RULE = {"N": 1, "C": 3}
METHANE = {"CH4": "1", "O2": "2", "N2": "7.52"}
SHA = ("a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763", "8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc")


def stated(pressure="101325", **more):
    """A problem of methane, written out and not made by the search."""
    return dict(mechanism=SHA[0], thermo=SHA[1], t0="1500", pressure=pressure, moles=METHANE,
                base=["CH4", "O2", "H2O", *([] if more else ["N2"]), "CO2"], rise="400", **more)


@pytest.fixture(scope="module")
def gri():
    return sources(scaling.GRI30)


# --- GRI-Mech 3.0 ---

@needs_gri
@pytest.mark.parametrize("pressure", ["101325", "1013250"])
def test_the_two_old_methane_problems_are_read_as_before(gri, pressure):
    """The reactor is the one that reactor_of made before it knew leave_out: from everything that the readers give."""
    now, moles = check.reactor_of(stated(pressure), *gri), {n: Fraction(v) for n, v in METHANE.items()}
    before = check.Reactor(read_mechanism(gri[0].columns), thermo_of(gri[1]), Fraction(1500), Fraction(pressure), moles, stated()["base"])
    assert len(now.reactions) == 325 and vars(now) == vars(before)


@needs_gri
def test_which_reactions_stay(gri):
    """Against the text of the file: the names of GRI-Mech show the atoms, and only C3 species have more than two C."""
    small, full = check.reactor_of(stated(leave_out=RULE), *gri), read_mechanism(gri[0].columns).reactions
    assert len(full) == 325 and len(small.reactions) == 205
    out = {r.line for r in full} - {r.line for r in check.kept(dict(leave_out=RULE), read_mechanism(gri[0].columns), thermo_of(gri[1]))}
    lines, by_name = gri[0].columns.splitlines(), set()
    for r in full:
        left, right = (re.sub(r"\(\+M\)", "", side).split("+") for side in re.split("<=>|=>", lines[r.line - 1].split()[0]))
        for name in {n.lstrip("0123456789") for n in left + right}:
            count = [sum(int(re.match(r"(\d*)", n)[1] or 1) for n in side if n.lstrip("0123456789") == name) for side in (left, right)]
            if ("N" in name or name.startswith("C3")) and count[0] != count[1]:
                by_name.add(r.line)
    assert out == by_name and len(out) == 120
    kept_lines = [lines[r.line - 1].split()[0] for r in full if r.line not in out]
    assert "H+O2+N2<=>HO2+N2" in kept_lines and "CH2(S)+N2<=>CH2+N2" in kept_lines
    assert "N2" in small.names  # it stays in the heat capacity


@needs_gri
@pytest.mark.parametrize("case", ["gri30-c2", "gri30-c2-10atm", "gri30-c2-1800K"])
def test_search_and_checker_have_the_same_reduced_reactor(gri, case):
    files, t0, pressure, moles, base = scaling.CASES[case]
    problem = search.problem_of(gri, t0, pressure, moles, base, leave_out=scaling.LEAVE_OUT.get(case))
    assert problem["leave_out"] == RULE
    ours, theirs = scaling.case_reactor(case), check.reactor_of(problem, *gri)
    assert len(ours.reactions) == 205 and vars(ours) == vars(theirs) and len(theirs.variables) == 29


@needs_gri
def test_the_rule_and_the_lines_are_printed(gri):
    def printed(problem):
        certificate = SimpleNamespace(text=json.dumps(dict(problem=problem)), name="c.json", sha256="0")
        return check.describe_inputs(certificate, *gri)
    text = printed(stated(leave_out=RULE))
    assert text.startswith("  NOT THE WHOLE MECHANISM: 120 reactions are left out and 205 stay.") and "at least 1 N or 3 C atoms" in text
    lines = re.search(r"by line of the mechanism: ([\d ]+)\n", text)[1].split()
    assert len(lines) == 120 and "62" not in lines and "426" in lines
    assert "NOT THE WHOLE" not in printed(stated()) and "325 reactions" in printed(stated())


@needs_gri
@pytest.mark.parametrize("rule", [None, {}, [], "N", {"N": 0}, {"N": -1}, {"N": True}, {"N": "1"}, {"N": 1.0}, {"n": 1}, {"N": 1, "X": 1}])
def test_a_malformed_rule_is_refused(gri, rule):
    with pytest.raises(Rejected, match="leave_out"):
        check.reactor_of(stated(leave_out=rule), *gri)


# --- Certificates for one mechanism offered for the other, on a small made-up mechanism ---

@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    """Files and certificates: 2A=D2 and 3A=C heat the gas; the rule {"H": 3} leaves out the second."""
    folder = tmp_path_factory.mktemp("toy")
    files = folder / "mechanism", folder / "thermo"
    files[0].write_text(mechanism_text("2A=>D2 1E10 0 0\n3A=>C 1E15 0 0"))
    files[1].write_text(thermo_text(D2=("H   2", -20000, 0), C=("H   3", -30000, 0)))
    certificates = {}
    with pytest.MonkeyPatch.context() as patch:
        for name, module in ours.items():  # for inspect.getsource and for the process pools
            patch.setitem(sys.modules, name, module)
        for name in ("collocation", "frames"):
            patch.setattr(ours[name], "OUT", folder / "out")
        for name, rule in (("full", None), ("reduced", {"H": 3})):
            patch.setitem(scaling.CASES, name, (files, 1100, 101325, {"A": "1"}, ["A", "D2"]))
            if rule:
                patch.setitem(scaling.LEAVE_OUT, name, rule)
            out = folder / f"{name}.json"
            patch.setattr(sys, "argv", ["certify", name, str(out)])
            assert certify.main() == 0
            certificates[name] = out
    return files, certificates


def test_both_toy_certificates_are_accepted_and_the_delays_differ(toy):
    files, certificates = toy
    delays = {}
    for name, path in certificates.items():
        run = subprocess.run([sys.executable, HERE / "check_frame.py", path, *files], capture_output=True, text=True)
        assert run.returncode == 0 and run.stdout.startswith("VERIFIED"), run.stdout + run.stderr
        assert ("NOT THE WHOLE MECHANISM: 1 reactions are left out and 1 stay" in run.stdout) == (name == "reduced")
        delays[name] = check_frame.check(json.loads(path.read_text()), *sources(files))[:2]
    assert delays["full"][1] < delays["reduced"][0]  # a reaction less that heats


@pytest.mark.parametrize("name", ["full", "reduced"])
def test_a_certificate_for_one_mechanism_is_refused_for_the_other(toy, name):
    files, certificates = toy
    certificate = json.loads(certificates[name].read_text())
    other = copy.deepcopy(certificate)
    if name == "full":
        other["problem"]["leave_out"] = {"H": 3}
    else:
        del other["problem"]["leave_out"]
    check_frame.check(certificate, *sources(files))
    with pytest.raises(Rejected):
        check_frame.check(other, *sources(files))


def test_a_rule_that_leaves_out_nothing_changes_nothing(toy):
    files, _ = toy
    mechanism, thermo = read_mechanism(Source.read(files[0]).columns), thermo_of(Source.read(files[1]))
    assert check.kept({"leave_out": {"H": 4}}, mechanism, thermo) == mechanism.reactions == check.kept({}, mechanism, thermo)
    assert dataclasses.replace(mechanism, reactions=mechanism.reactions) == mechanism


def test_a_file_name_cannot_add_a_verdict(toy, tmp_path, monkeypatch, capsys):
    files, certificates = toy
    certificate = json.loads(certificates["reduced"].read_text())
    paths = with_forged_names(tmp_path, json.dumps(certificate), *(path.read_text() for path in files))
    monkeypatch.setattr(sys, "argv", ["check_frame.py", *map(str, paths)])
    assert check_frame.main() == 0
    out = capsys.readouterr().out
    assert out.startswith("VERIFIED: from 1100 K") and one_verdict(out, 3), out
    certificate = {**certificate, "problem": {**certificate["problem"], "moles": {FORGED: "none"}}}  # a text in the reason of a refusal
    paths[0].write_text(json.dumps(certificate))
    assert check_frame.main() == 1
    out = capsys.readouterr().out
    assert out.startswith("UNKNOWN: rejected") and one_verdict(out, 1), out
