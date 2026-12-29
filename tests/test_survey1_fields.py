"""experiments/survey1/compare_fields.py on made-up files: it agrees with ck2yaml on every form, and it can fail."""
import json
import sys
from pathlib import Path

import pytest
from cantera import ck2yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "experiments" / "survey1")]
import compare_fields as fields  # noqa: E402
from made_up import SPECIES, mechanism_text, thermo_text  # noqa: E402

from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import read_chemkin  # noqa: E402

REACTIONS = """
A+B(+M)<=>D2(+M) 1.1E12 0.5 100
LOW/1.2E18 -1.1 200/
TROE/0.6 103 1000 5000/
A/2.5/ B/0/ C/1/
A+B(+C)=>D2(+C) 1.3E12 0 0
LOW/1.4E18 0 0/
SRI/0.5 100 1000/
A+C(+M)<=>D2(+M) 1.5E12 0 0
LOW/1.6E18 0 0/
SRI/0.5 100 1000 1.5 0.1/
B+C(+M)<=>A+C(+M) 1.7E12 0 0
HIGH/1.8E8 0.2 300/
TROE/0.5 100 1000 0/
A+B+M=>D2+M 1.9E15 -1 0
C/3/
D2<=>A+C 2.1E13 0 40000
REV/2.2E12 0.1 50/
B<=>C 2.3E10 0 0
DUPLICATE
B<=>C 2.4E10 0 900
DUPLICATE
B<=>A 1 0 0
PLOG/0.1 2.5E9 0.3 10/
PLOG/10 2.6E10 0.4 20/
C+M<=>A+M 1 0 0
PLOG/0.1 2.7E9 0 0/
PLOG/10 2.8E10 0 0/
A+C=>D2 2.9E12 0 0
FORD/A 0.5/
D2+C=>A+B+C 3.1E12 0 0
"""
TWO_RANGES = {name: (composition, [2.5, 1e-3, 0, 0, 0, -10, 4], [3.5, 0, 0, 0, 0, -11, 3])
              for name, (composition, *_) in SPECIES.items() if name != "E"}
# (which text, printed, changed, the one field that must be reported, where)
CHANGES = [("reactions", "A/2.5/", "A/2.6/", "efficiencies", "A"),
           ("reactions", " C/1/", "", "efficiencies", "C"),
           ("reactions", "LOW/1.2E18", "LOW/1.21E18", "LOW A", ""),
           ("reactions", "TROE/0.6 103", "TROE/0.6 104", "TROE", "T***"),
           ("reactions", "2.4E10 0 900\nDUPLICATE", "2.4E10 0 900\n!", "DUPLICATE", ""),
           ("reactions", "0 40000", "0 40001", "Ea", ""),
           ("reactions", "REV/2.2E12 0.1", "REV/2.2E12 0.2", "REV b", ""),
           ("reactions", "2.6E10 0.4 20", "2.6E10 0.4 21", "PLOG Ea", "row 2"),
           ("thermo", " 1.00000000E-03", " 1.00000001E-03", "NASA high range", "a2")]


def texts(change=None):
    found = {"reactions": mechanism_text(REACTIONS, "CAL/MOLE"), "thermo": thermo_text(**TWO_RANGES)}
    if change:
        which, printed, new, *_ = change
        assert printed in found[which]
        found[which] = found[which].replace(printed, new, 1)
    return found


def compared(ours, theirs, folder):
    paths = [folder / "mechanism.inp", folder / "thermo.dat"]
    for path, text in zip(paths, theirs.values()):
        path.write_text(text)
    ck2yaml.convert(*map(str, paths), out_name=str(folder / "made-up.yaml"), quiet=True, permissive=True)
    return fields.compare_fields(read_mechanism(ours["reactions"]), read_chemkin(ours["thermo"]), folder / "made-up.yaml")


def reported(result):
    return [[name, *d] for name, entry in result["fields"].items() for d in entry["differences"]]


def test_every_form_agrees_or_has_a_cause(tmp_path):
    result = compared(texts(), texts(), tmp_path)
    assert result["unexplained"] == 0 and not result["differences in the count"], reported(result)
    assert [(name, cause) for name, *_, cause in reported(result)] == [
        ("TROE, how many numbers", fields.T2_ZERO), ("third body", fields.PLOG_BODY), ("NASA Tmid", fields.ONE_RANGE)]
    assert result["same rate law in another form"] == {fields.BOTH_SIDES: 1}
    counts = {name: entry["compared"] for name, entry in result["fields"].items()}
    assert {name for name, n in counts.items() if not n} == {"Chebyshev", "other keywords"}
    assert (counts["LOW A"], counts["HIGH A"], counts["REV A"], counts["PLOG A"], counts["TROE"], counts["SRI"]) == (3, 1, 1, 4, 7, 10)
    assert counts["NASA high range"] == counts["NASA low range"] == 7 * len(SPECIES)


@pytest.mark.parametrize("ours_changed", [True, False], ids=["our side", "Cantera's side"])
@pytest.mark.parametrize("change", CHANGES, ids=[f"{c[3]} {c[4]}".strip() for c in CHANGES])
def test_one_change_on_one_side_is_reported_in_its_field_only(change, ours_changed, tmp_path):
    known = reported(compared(texts(), texts(), tmp_path))
    result = compared(*(texts(change), texts())[::1 if ours_changed else -1], tmp_path)
    everything = reported(result)
    [(name, where, ours, theirs, cause)] = [d for d in everything if d not in known]
    assert len(everything) == len(known) + 1 and result["unexplained"] == 1
    assert (name, cause) == (change[3], fields.UNEXPLAINED) and where.endswith(change[4]) and ours != theirs


def test_a_reaction_too_many_in_cantera_is_unexplained(tmp_path):
    result = compared(texts(("reactions", "D2+C=>A+B+C 3.1E12 0 0\n", "")), texts(), tmp_path)
    assert result["differences in the count"] == ["Cantera has 1 more reactions"] and result["unexplained"] == 1


def test_stored_results():
    """All 13 files are there, nothing is unexplained, and every hand-made change of GRI-Mech 3.0 was found."""
    stored = json.loads(fields.RESULTS.read_text(encoding="utf-8"))
    assert list(stored["files"]) == list(fields.MECHANISMS)
    for key, result in stored["files"].items():
        assert result["converted"] and result["unexplained"] == 0 and list(result["fields"]) == list(fields.FIELDS), key
    changed = stored["changed copies of GRI-Mech 3.0"]
    assert len(changed) == len(fields.CHANGES) == 6 and all(c["exactly this field, once"] for c in changed)
