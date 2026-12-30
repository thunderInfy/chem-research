"""experiments/survey1/not_tested.py and raw_lines.py: the directions and lines not compared with k_lim, and counts in the raw text."""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

SURVEY = str(Path(__file__).resolve().parents[1] / "experiments" / "survey1")
sys.path.insert(0, SURVEY)
import not_tested  # noqa: E402
import raw_lines  # noqa: E402
import table  # noqa: E402

sys.path.remove(SURVEY)

STORED = json.loads(not_tested.STORED.read_text(encoding="utf-8"))
RAW = json.loads(raw_lines.STORED.read_text(encoding="utf-8"))
DIRECTIONS = {"llnl-h2": 10, "galway-h2": 22, "galway-nox": 63, "ffcm1": 68, "gri30": 86, "sandiego": 93, "ethanol": 122, "dlr": 178,
              "jetsurf": 1179, "aramco": 1598, "heptane": 1830, "isooctane": 2398, "creck": 16777}
NO_REVERSE = "irreversible: no reverse rate"


def survey(key):
    return json.loads((table.RESULTS / f"{key}.json").read_text(encoding="utf-8"))["collision"][not_tested.RANGE]


def problem(*excluded, lines=9):
    return SimpleNamespace(excluded=[(*x[:2], "A=B", x[2]) for x in excluded], mechanism=SimpleNamespace(reactions=[None] * lines))


def test_the_directions_are_those_we_counted_apart_and_those_of_the_survey():
    assert {key: found["directions"] for key, found in STORED.items()} == DIRECTIONS
    assert STORED["creck"]["reasons"][NO_REVERSE] == {"directions": 13007, "lines": 13007}
    assert {key: not_tested.differences(found, survey(key)) for key, found in STORED.items()} == dict.fromkeys(DIRECTIONS, [])


def test_the_counts_of_each_mechanism_fit_together():
    for found in STORED.values():
        assert found["directions"] == found["lines"] + found["lines with neither direction"] == sum(r["directions"] for r in found["reasons"].values())
        assert found["lines"] <= sum(r["lines"] for r in found["reasons"].values()) and found["lines"] <= found["reaction lines"]


def test_the_note_has_the_table_of_the_stored_file():
    text = table.NOTE.read_text(encoding="utf-8")
    assert not_tested.filled(text, STORED) == text


def test_a_line_with_two_reasons_counts_once_and_a_line_twice_there_is_refused():
    found = not_tested.facts(problem((4, "f", "x"), (4, "r", "y"), (5, "f", "x"), (5, "r", "x"), (6, "r", "y")))
    assert found == {"reaction lines": 9, "directions": 5, "lines": 3, "lines with neither direction": 2,
                     "reasons": {"x": {"directions": 3, "lines": 2}, "y": {"directions": 2, "lines": 2}}}
    with pytest.raises(ValueError, match="twice"):
        not_tested.facts(problem((4, "f", "x"), (4, "f", "y")))


def test_another_count_than_in_the_survey_is_noticed():
    found = not_tested.facts(problem((4, "f", "x"), (5, "r", "y")))
    assert not_tested.differences(found, {"not tested": {"x": 1, "y": 1}, "lines": 9}) == []
    assert not_tested.differences(found, {"not tested": {"x": 2, "z": 1}, "lines": 8}) == ["x", "y", "z", "lines"]


def test_a_reason_without_a_heading_is_refused():
    with pytest.raises(ValueError, match="no heading"):
        not_tested.markdown({"gri30": not_tested.facts(problem((4, "f", "a new reason")))})


# --- The raw text ---

def test_the_counts_in_the_raw_text():
    assert set(RAW) == set(DIRECTIONS)
    assert {key: found["(+HV)"] for key, found in RAW.items() if found["(+HV)"]} == {}
    assert {key: found["HV"] for key, found in RAW.items() if found["HV"]} == {"galway-h2": ["h2_co_nuig_chem.inp:190"]}
    assert {key: found["1 after &"] for key, found in RAW.items() if found["1 after &"]} == {}
    assert not any(found["ends in &"] for found in RAW.values()) and all(found["1 in column 80"] >= 10 for found in RAW.values())


@pytest.mark.parametrize("key", list(DIRECTIONS))
def test_the_raw_files_have_the_stored_counts(key):
    if missing := [path.name for path in raw_lines.paths(key) if not path.is_file()]:
        pytest.skip(f"cache/ lacks {', '.join(missing)}")
    assert raw_lines.compute(key) == RAW[key]


def test_each_form_is_found_and_a_comment_is_not():
    card = "A".ljust(79) + "1"
    found = raw_lines.count("\n".join(["A(+HV)=B", "a ( + hv ) = b", "A=B+HV", "OHV=HVO ! HV (+HV)", card + "&", card, "x &", " " + card, "! &", card]))
    assert found == {"(+HV)": [1, 2], "HV": [1, 2, 3], "1 after &": [6], "ends in &": [5, 7], "1 in column 80": [5, 6, 10]}
