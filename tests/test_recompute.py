"""experiments/survey1/compare_recompute.py: the author table against the numbers of another model, and that a wrong number is noticed.
Also that the files of all three runs in recompute/ are those in their records."""
import copy
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

import pytest
from plain_imports import PlainImports

SURVEY = PlainImports(Path(__file__).resolve().parents[1] / "experiments" / "survey1")
with SURVEY:
    import author_table as table
    import compare_recompute as second


@pytest.fixture(autouse=True)
def survey_modules():
    """The programs import some of their modules only when they are called."""
    with SURVEY:
        yield


STORED = json.loads(table.STORED.read_text(encoding="utf-8"))
MANIFEST = json.loads(second.MANIFEST.read_text(encoding="utf-8"))
RUNS = "recompute", "recompute2", "recompute3"
BUILT = table.build(STORED, {})
KEY = "dlr", "498", "r"  # stored 27.2999 to 27.3 at 1000 K, printed >= 27.29, recomputed 27.3000


def changed(key=KEY, **values):
    """The verdicts for one row after a change of the numbers that came back for it."""
    others = second.blind()
    others[key] = {**others[key], **values}
    return second.compare(BUILT, others)[key]


def test_every_row_above_ten_agrees_at_both_temperatures():
    found = second.compare(BUILT, second.blind())
    assert len(found) == 55 and sum(r["above"] == second.F for r in BUILT) == 56  # the other one was in the third run
    assert {check: second.failing(found, check) for check in second.CHECKS} == {"witness": [], "answer": [], "pair": []}


def test_the_one_value_that_rounds_to_another_cell_is_named_in_the_note():
    assert second.failing(second.compare(BUILT, second.blind()), "cell") == [KEY]
    text = " ".join(table.NOTE.read_text(encoding="utf-8").split())
    assert "it equals the cell in 54 of 55; not in DLR C1-C4 with chemiluminescence (Kathrotia et al.) 498r (2.73000e+01 against 27.2999 to 27.3, printed >= 27.29)." in text


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def differing(folder, run):
    """What is not as in the record of a run: names of its files, and "raw" if its raw files are not those of the author table."""
    record = json.loads((folder / f"{run}.csv.clean.json").read_text(encoding="utf-8"))
    rows = folder / f"{run}_rows.csv"
    raw = {Path(f["path"]).name: f["sha256"] for f in record["files"]}
    recorded = {rows.name: raw.pop(rows.name), f"{run}.csv": record["output_sha256"], f"brief_{run}.md": record["brief_sha256"]}
    key_of = {files[1]: key for key, files in second.MECHANISMS.items()}
    keys = {key_of[row["reactions"]] for row in second.table(rows)}
    same = set(raw.values()) == {x for key in keys for x in STORED["mechanisms"][key]["sha256"]}
    return [name for name, value in recorded.items() if sha256(folder / name) != value] + ([] if same else ["raw"])


@pytest.mark.parametrize("run", RUNS)
def test_the_files_are_those_of_the_run_and_the_raw_files_those_of_the_table(run):
    assert differing(second.FOLDER, run) == []


@pytest.mark.parametrize("run", RUNS)
def test_one_changed_byte_or_another_raw_file_is_noticed(run, tmp_path):
    names = f"{run}_rows.csv", f"{run}.csv", f"brief_{run}.md"
    record = f"{run}.csv.clean.json"
    for name in (*names, record):
        (tmp_path / name).write_bytes((second.FOLDER / name).read_bytes())
    assert differing(tmp_path, run) == []
    for name in names:
        good = (tmp_path / name).read_bytes()
        (tmp_path / name).write_bytes(bytes([good[0] ^ 1]) + good[1:])
        assert differing(tmp_path, run) == [name]
        (tmp_path / name).write_bytes(good)
    changed_record = json.loads((tmp_path / record).read_text(encoding="utf-8"))
    entry = next(f for f in changed_record["files"] if Path(f["path"]).name != names[0])
    entry["sha256"] = "0" * 64
    (tmp_path / record).write_text(json.dumps(changed_record), encoding="utf-8")
    assert differing(tmp_path, run) == ["raw"]


def test_the_readme_lists_every_file_with_its_sha256():
    readme = (second.FOLDER / "README.md").read_text(encoding="utf-8")
    for path in second.FOLDER.glob("*"):
        if path.is_file() and path not in (second.MANIFEST, second.FOLDER / "README.md"):
            assert f"| `{path.name}` | `{sha256(path)}` |" in readme


def test_a_last_digit_at_the_witness_counts():
    row = next(r for r in BUILT if (r["key"], table.lines_of(r), table.ways_of(r)) == KEY)
    printed = F(table.below(row["value"], ".4g"))
    unit = second.half_unit(table.below(row["value"], ".3e")) * 2
    for value, same in ((printed, True), (printed + unit - 1, True), (printed + unit, False), (printed - 1, False)):
        assert changed(ratio_T1=str(value))["witness"] is same


@pytest.mark.parametrize("value, pair", [("2.73000e+01", True), ("2.72999e+01", True), ("2.73001e+01", False), ("2.72997e+01", False)])
def test_at_1000_k_one_unit_of_the_last_digit_outside_the_pair_counts(value, pair):
    found = changed(ratio_T2=value)
    assert found["pair"] is pair and found["answer"] and found["witness"]


def test_another_answer_at_1000_k_is_noticed():
    assert changed(ratio_T2="1.00001e+01")["answer"] and not changed(ratio_T2="1.00000e+01")["answer"]


def test_half_a_unit_of_the_last_printed_digit():
    assert [second.half_unit(x) for x in ("2.73000e+01", "1.5", "7e3")] == [F(1, 20000), F(1, 20), F(500)]


def test_rows_are_joined_by_mechanism_line_and_direction():
    others = second.blind()
    assert second.compare(BUILT[::-1], dict(reversed(others.items()))).keys() == others.keys()
    with pytest.raises(ValueError, match="only on one side"):
        second.compare(BUILT, {key: row for key, row in others.items() if key != KEY})
    with pytest.raises(ValueError, match="only on one side"):
        second.compare([r for r in BUILT if r["key"] != "sandiego"], others)


@pytest.mark.parametrize("values", [{"T1": "501"}, {"T2": "999"}, {"P atm": "1"}, {"quantity": "kinf"}])
def test_numbers_for_another_condition_are_refused(values):
    with pytest.raises(ValueError, match="not the condition"):
        changed(**values)


def test_the_programs_give_the_committed_file_again():
    names = [Path(f["path"]).name for f in MANIFEST["files"]]
    if missing := [n for n in names if n != second.ROWS.name and not (second.CACHE / n).is_file()]:
        pytest.skip(f"cache/ lacks {', '.join(missing)}")
    assert second.rerun() == second.RESULT.read_bytes()


# --- The two later runs: transport entries that differ ---

COLLISION = json.loads((table.RESULTS / "creck.json").read_text(encoding="utf-8"))["collision"]
SEVEN = {"2770r", "3125r", "3147r", "3149r", "16572r", "27250r", "27284r"}


def test_the_smallest_ratios_of_the_second_run_meet_the_certified_bounds():
    found = second.compare_entries(COLLISION, second.later("recompute2"))
    assert {(name, t) for name, t in found} == {(name, t) for name in SEVEN for t in (300, 500)} and all(v["agrees"] for v in found.values())
    assert {name for (name, t), v in found.items() if t == 300 and v["listed"]} == SEVEN
    assert {name for (name, t), v in found.items() if t == 500 and v["listed"]} == {"2770r", "3147r", "3149r", "27284r"}


def test_the_seven_rows_are_all_above_ten_and_the_only_ones():
    listed = COLLISION["300-2500"]["transport entries differ"]["exceeding"]
    assert {"+".join(x["channels"]) for x in listed if x["above 10 k_lim"]} == SEVEN


def test_a_direction_that_is_not_refuted_at_500_k_has_a_bound_there_that_meets_the_blind_value():
    """The results do not store the bound of such a direction, so it is computed again from the files, with the functions of the checker."""
    from survey import sources  # noqa: PLC0415
    if missing := [f for f in second.MECHANISMS["creck"][1:4] if not (second.CACHE / f).is_file()]:
        pytest.skip(f"cache/ lacks {', '.join(missing)}")
    problem = table.check.load(*sources("creck"), F(500), F(2000), **table.options("creck"))
    others = second.later("recompute2")
    for name in ("3125r", "16572r", "27250r"):
        low, high = table.at_temperature(problem.one_sided[name], problem, F(500))
        assert second.meets(others[name, 500]["ratio_min"], low) and second.meets(others[name, 500]["ratio_max"], high, upper=True) and F(low) < 1


def test_the_third_run_agrees_with_both_ends_and_with_the_second():
    found = second.compare_ends(BUILT, second.later("recompute3"), second.later("recompute2"))
    assert len(found) == 7 and all(agrees for agrees, _ in found.values()), found


@pytest.mark.parametrize("text, bound, upper, same", [  # "0.99" is 0.985 to 0.995; a unit of the bound is 0.001
    ("0.99", "0.995", False, True), ("0.99", "0.996", False, False), ("0.99", "0.984", False, True), ("0.99", "0.983", False, False),
    ("0.99", "0.985", True, True), ("0.99", "0.984", True, False), ("0.99", "0.996", True, True), ("0.99", "0.997", True, False),
    ("1.0005", "1.000", False, True), ("1.0016", "1.000", False, False), ("0.9994", "1.000", False, False), ("0.9994", "1.000", True, True)])
def test_a_value_meets_a_bound_within_its_rounding_and_one_unit(text, bound, upper, same):
    assert second.meets(text, bound, upper) is same


def moved(others, name, t, column, bound, units):
    """The numbers of a later run with one of them moved by so many units of the last digit, of its own or of the bound that it is compared
    with, whichever is larger. One unit of the bound is allowed, so two are the least that must always be noticed."""
    row = others[name, F(t)]
    value = F(row[column]) + units * 2 * max(map(second.half_unit, (row[column], bound)))
    return {**others, (name, F(t)): {**row, column: f"{float(value):.7e}"}}


def stored(name, t):
    listed = COLLISION[second.LATER_RANGES[t]]["transport entries differ"]["exceeding"]
    return next(x["low"] for x in listed if "+".join(x["channels"]) == name)


@pytest.mark.parametrize("name, t", [(name, 300) for name in sorted(SEVEN)] + [("2770r", 500), ("3147r", 500), ("3149r", 500), ("27284r", 500)])
@pytest.mark.parametrize("units", [-2, 2])
def test_two_units_of_the_last_digit_in_the_second_run_are_noticed(name, t, units):
    found = second.compare_entries(COLLISION, moved(second.later("recompute2"), name, t, "ratio_min", stored(name, t), units))
    assert [key for key, v in found.items() if not v["agrees"]] == [(name, t)]


def test_a_blind_ratio_above_one_that_we_do_not_refute_is_noticed():
    others = second.later("recompute2")
    others["3125r", F(500)] = {**others["3125r", F(500)], "ratio_min": "1.0000001e+00"}
    assert [key for key, v in second.compare_entries(COLLISION, others).items() if not v["agrees"]] == [("3125r", 500)]


def test_a_direction_missing_from_the_list_of_the_results_or_at_another_t_is_refused():
    less, other = copy.deepcopy(COLLISION), copy.deepcopy(COLLISION)
    less["500-2000"]["transport entries differ"]["exceeding"].pop()
    other["300-2500"]["transport entries differ"]["exceeding"][0]["T"] = "301"
    with pytest.raises(ValueError, match="refuted"):
        second.compare_entries(less, second.later("recompute2"))
    with pytest.raises(ValueError, match="the witness is at 301 K"):
        second.compare_entries(other, second.later("recompute2"))


@pytest.mark.parametrize("t", [500, 1000])
@pytest.mark.parametrize("column", ["ratio_min", "ratio_max"])
@pytest.mark.parametrize("units", [-2, 2])
def test_another_end_in_the_third_run_is_noticed(t, column, units):
    row = next(r for r in BUILT if r["above"] == second.F and "entries" in r)
    bound = row["at the witness" if t == 500 else "hot"][column == "ratio_max"]
    others = moved(second.later("recompute3"), "2770r", t, column, bound, units)
    found = second.compare_ends(BUILT, others, second.later("recompute2"))
    end = "lower" if column == "ratio_min" else "upper"
    assert f"2770r at {t} K, {end} end" in [what for what, (agrees, _) in found.items() if not agrees]


def test_the_third_run_has_exactly_the_rows_of_the_table_with_several_entries():
    with pytest.raises(ValueError, match="not the same rows"):
        second.compare_ends([r for r in BUILT if "entries" not in r], second.later("recompute3"), second.later("recompute2"))
    with pytest.raises(ValueError, match="not the same rows"):
        second.compare_ends(BUILT, second.later("recompute2"), second.later("recompute2"))
