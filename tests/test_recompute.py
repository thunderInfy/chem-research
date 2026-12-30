"""experiments/survey1/compare_recompute.py: the author table against the numbers of another model, and that a wrong number is noticed.
Also that the files of all three runs in recompute/ are those in their records."""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest

SURVEY = str(Path(__file__).resolve().parents[1] / "experiments" / "survey1")
sys.path.insert(0, SURVEY)
import author_table as table  # noqa: E402
import compare_recompute as second  # noqa: E402

sys.path.remove(SURVEY)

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
    assert len(found) == 55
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
