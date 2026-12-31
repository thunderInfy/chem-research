"""Nine more H2 vectors computed without our values (experiments/h2_vectors_blind_2) against our enclosures, from stored numbers.

`rerun/values` and `rerun/levels` are what its programs printed when we ran them, `ours.json` what our checkers print for the same
certificates, written by `compare.py --ours`. No integral is computed here."""
import copy
import hashlib
import importlib.util
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

from plain_imports import PlainImports
from test_h2_depth_check import FOLDER, PROVEN

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
DIR = EXPERIMENTS / "h2_vectors_blind_2"
spec = importlib.util.spec_from_file_location("h2_vectors_blind_2_compare", DIR / "compare.py")
compare = importlib.util.module_from_spec(spec)
with PlainImports():  # it imports compare.py of h2_vectors_blind
    spec.loader.exec_module(compare)
OURS = json.loads((DIR / "ours.json").read_text())
BLIND = compare.blind_values((DIR / "rerun/values").read_text(), (DIR / "rerun/levels").read_text())
TABLE = compare.table_values((DIR / "reading.md").read_text())
EMPTY = {R: {} for R in compare.DISTANCES}
UNCHANGED = {
    "main.py": "3b22f229699786c054fdc5c0bf37c0401fd571058d273ee73205a92eab23c405",
    "levels.py": "ae0eb96c93851f925c455b88448486de93713decdeba781ba2c1bc505289e980",
    "points.py": "659b4f0dd0ff5fe369df557212e0f2434ecd39d852ce20453296592ae05d5b18",
    "second.py": "0bee3f8e2d086f0829c40ff7e2fd9ca3340afe0e629e0a13f635957246f3320e",
    "results.py": "02be755819f901f77d178fffb31d513611dfc570a8873eb73a0daeabeb89dd5d"}


def moved(R, name, shift):
    wrong = copy.deepcopy(BLIND)
    wrong[R][name] += shift
    return compare.mismatches(wrong, OURS, EMPTY)


def test_programs_are_unchanged():
    assert {name: hashlib.sha256((DIR / name).read_bytes()).hexdigest() for name in UNCHANGED} == UNCHANGED


def test_our_values_belong_to_the_certificates():
    assert set(OURS) == set(compare.DISTANCES)
    for R, row in OURS.items():
        data = (FOLDER / f"h2-depth-R{R}.json").read_bytes()
        assert hashlib.sha256(data).hexdigest() == row["sha256"] and row["L"] == PROVEN[f"h2-depth-R{R}.json"][0]
        assert F(json.loads(data).get("s", 1)) == compare.S[R]


def test_blind_values_lie_inside_our_enclosures():
    assert all(set(BLIND[R]) == {*compare.NAMES, "L"} == set(TABLE[R]) for R in compare.DISTANCES)
    assert compare.mismatches(BLIND, OURS, TABLE) == []


def test_a_wrong_value_is_noticed():
    """Each value moved by a little more than the width of our enclosure of it, or L by that of the interval for L."""
    for R in compare.DISTANCES:
        own = compare.enclosures(OURS[R])
        for name, (low, high) in {**own, "L": compare.bound_interval(R, own)}.items():
            for shift in (high - low) * F(11, 10), (low - high) * F(11, 10):
                found = moved(R, name, shift)
                assert len(found) == 1 and found[0].startswith(f"R = {R}: {name} ")


def test_a_small_error_in_tau_is_noticed_except_at_one_distance():
    """Our enclosure of tau is 8e-7 wide at R = 0.9. The note says that an error of 3e-7 there would pass."""
    for R in compare.DISTANCES:
        for shift in F(3, 10**7), F(-3, 10**7):
            assert bool(moved(R, "tau", shift)) == (R != "0.9")


def test_a_wrong_bound_or_table_is_noticed():
    for R in compare.DISTANCES:
        for shift in F(1, 10**8), F(-1, 10**8):
            ours = copy.deepcopy(OURS)
            ours[R]["L"] = str(Decimal(OURS[R]["L"]) + Decimal(shift.numerator) / shift.denominator)
            assert [text.startswith(f"R = {R}: our bound ") for text in compare.mismatches(BLIND, ours, EMPTY)] == [True]
        for name, number in TABLE[R].items():
            table = copy.deepcopy(TABLE)
            table[R][name] = str(Decimal(number) + Decimal(1).scaleb(Decimal(number).as_tuple().exponent))
            assert compare.mismatches(BLIND, OURS, table) == [f"R = {R}: {name} in the table of reading.md is not the rounded value"]


def test_the_interval_for_the_bound_holds_all_corners():
    """L at every combination of ends of E, tau, g and o."""
    for R in compare.DISTANCES:
        own = compare.enclosures(OURS[R])
        low, high = compare.bound_interval(R, own)
        corners = [compare.bound(R, E, tau, g, o) for E in own["E"] for tau in own["tau"] for g in own["g"] for o in own["o"]]
        assert low <= min(corners) and max(corners) <= high


def test_note_has_these_values():
    lines = (EXPERIMENTS.parent / "notes/h2-well-depth.md").read_text().replace("−", "-").splitlines()
    for R, row in TABLE.items():
        cells = [R, str(compare.S[R]), row["N"], row["E"], str(Decimal(row["tau"]).scaleb(6)), row["g"], row["o"], row["L"], OURS[R]["L"]]
        assert "| " + " | ".join(cells) + " |" in lines
