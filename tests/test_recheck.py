"""tools/recheck.py on made-up results, and that its published values are the ones in the notes. No real case runs here."""
import importlib.util
import json
import re
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest
from plain_imports import PlainImports

from chemcert.check import require

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("recheck", ROOT / "tools" / "recheck.py")
recheck = importlib.util.module_from_spec(spec)
with PlainImports():  # it imports modules of experiments/survey1
    spec.loader.exec_module(recheck)
PUBLISHED = json.loads(recheck.PUBLISHED.read_text(encoding="utf-8"))

MADE_UP = [{"source": "a table", "values": {"forward": "1/1/0/0 of 273", "table": ["a | 1", "b | 2"]}},
           {"source": "a table", "round": "down", "values": {"47r, low": "2.47"}},
           {"source": "a table", "round": "up", "values": {"47r, high": "2.51"}},
           {"source": "a text", "round": "nearest", "values": {"size": "30.021"}}]
NOW = {"forward": "1/1/0/0 of 273", "table": ["a | 1", "b | 2"], "47r, low": Fraction("2.4775"),
       "47r, high": Fraction("2.5023"), "size": [Fraction("30.0211"), Fraction("30.0214")], "not published": 1}


def outcome(tmp_path, function, published=MADE_UP, files=()):
    return recheck.recheck("made-up", recheck.Case(function, (), tuple(files)), published, tmp_path / "made-up")


def exit_code(*results):
    return recheck.report(("made-up", *result) for result in results)


@pytest.mark.parametrize("value, text, mode, answer", [
    ("2.4775", "2.47", "down", True), ("2.4775", "2.48", "down", False), ("2.4775", "2.48", "nearest", True),
    ("2.4775", "2.47", "nearest", False), ("2.4775", "2.48", "up", True), ("2.48", "2.48", "up", True),
    ("2.48", "2.48", "down", True), ("-7.264e-6", "-7.26e-6", "nearest", True), ("-7.266e-6", "-7.26e-6", "nearest", False),
    ("5610", "5.6e3", "down", True), ("5710", "5.6e3", "down", False), ("1.05996", "1.060", "nearest", True),
    ("1.0594", "1.060", "nearest", False), ("0.125", "0.12", "nearest", True), ("0.125", "0.13", "nearest", True)])
def test_rounding(value, text, mode, answer):
    assert recheck.rounds_to(Fraction(value), text, mode) is answer


def test_same(tmp_path, capsys):
    result = outcome(tmp_path, lambda out: NOW)
    assert result[0] == recheck.SAME
    assert exit_code(result) == 0
    assert "made-up" in capsys.readouterr().out


@pytest.mark.parametrize("change, message", [
    ({"forward": "2/1/0/0 of 273"}, "forward: published 1/1/0/0 of 273, now 2/1/0/0 of 273"),
    ({"47r, low": Fraction("2.4699")}, "47r, low: published 2.47 (rounded down), now 2.4699"),
    ({"47r, high": Fraction("2.5101")}, "47r, high: published 2.51 (rounded up), now 2.5101"),
    ({"size": [Fraction("30.0211"), Fraction("30.0216")]}, "size: published 30.021 (rounded nearest), now [30.0211, 30.0216]"),
    ({"table": ["a | 1", "b | 3"]}, "table, row 2: published b | 2, now b | 3"),
    ({"table": ["a | 1"]}, "table, row 2: published b | 2, now None"),
    ({"47r, low": None}, "47r, low: published 2.47, now nothing")])
def test_a_changed_value_is_reported(tmp_path, capsys, change, message):
    result = outcome(tmp_path, lambda out: NOW | change)
    assert result == (recheck.DIFFERENT, [message])
    assert exit_code((recheck.SAME, []), result) == 1
    assert message in capsys.readouterr().out


def test_a_rejected_certificate_fails(tmp_path, capsys):
    def rejected(out):
        recheck.accepted_only([("a claim", "VERIFIED")], ["another claim: wrong enclosure"])
        return NOW

    result = outcome(tmp_path, rejected)
    assert result[0] == recheck.FAILED and "another claim: wrong enclosure" in result[1][0]
    assert exit_code((recheck.SAME, []), result) == 1
    assert "FAILED" in capsys.readouterr().out


def test_no_certificate_fails(tmp_path):
    assert outcome(tmp_path, lambda out: recheck.accepted_only([], []))[0] == recheck.FAILED


def test_a_failed_command_fails(tmp_path):
    result = outcome(tmp_path, lambda out: recheck.run("chemcert", tmp_path / "no-such-file"))
    assert result[0] == recheck.FAILED and "CalledProcessError" in result[1][0]
    assert "no-such-file" in (tmp_path / "made-up" / "log.txt").read_text(encoding="utf-8")


def test_a_case_without_its_input_did_not_run(tmp_path, capsys):
    result = outcome(tmp_path, lambda out: pytest.fail("ran"), files=[tmp_path / "mechanism.txt"])
    assert result[0] == recheck.NOT_RUN and "mechanism.txt" in result[1][0]
    assert exit_code((recheck.SAME, []), result) == 1
    assert "NOT RUN" in capsys.readouterr().out


def test_only_an_unchanged_case_that_was_the_same_is_skipped(tmp_path, monkeypatch):
    source, runs = tmp_path / "mechanism.txt", []
    source.write_text("A", encoding="utf-8")

    def case(now=NOW, published=MADE_UP):
        before = len(runs)
        result = outcome(tmp_path, lambda out: runs.append(1) or now, published, [source])
        return result[0], len(runs) - before

    assert case(NOW | {"forward": "0 of 273"}) == (recheck.DIFFERENT, 1)
    assert case() == (recheck.SAME, 1)  # a difference is not remembered
    assert case() == (recheck.SAME, 0)
    source.write_text("B", encoding="utf-8")
    assert case() == (recheck.SAME, 1)
    assert case(published=MADE_UP[:1]) == (recheck.SAME, 1)
    assert case(published=MADE_UP[:1]) == (recheck.SAME, 0)
    # Another version of src/chemcert
    package = tmp_path / "src" / "chemcert"
    package.mkdir(parents=True)
    (package / "check.py").write_text("changed", encoding="utf-8")
    (tmp_path / "uv.lock").write_text("", encoding="utf-8")
    monkeypatch.setattr(recheck, "ROOT", tmp_path)
    assert case(published=MADE_UP[:1]) == (recheck.SAME, 1)
    assert case(published=MADE_UP[:1]) == (recheck.SAME, 0)


def test_every_case_has_published_values():
    assert set(PUBLISHED) == set(recheck.cases())
    assert all(any(group["values"] for group in groups) for groups in PUBLISHED.values())


@pytest.mark.parametrize("name", recheck.RANGES)
@pytest.mark.parametrize("case", [case for case in PUBLISHED if case.startswith("survey-")])
def test_a_changed_refuted_extends_is_reported(case, name):
    """For every sum that is published as not certified for the total, and for one that is."""
    key = f"{name}, sums, REFUTED, not for the total"
    [published] = [group["values"][key] for group in PUBLISHED[case] if key in group["values"]]
    listed = [] if published == "none" else published.split(", ")
    assert all(pair in NOTES["survey.md"] for pair in listed)
    total = recheck.collision_total_check

    def item(pair, extends, verdict="REFUTED", kind=total.INCOMPLETE):
        return {"direction": pair.replace("+", " + "), "class": kind, "verdicts": {"1": verdict, "2": "VERIFIED"},
                "refuted_extends": extends}

    def found(items):
        return recheck.differences([{"values": {key: published}}], {key: recheck.not_for_the_total(items)})

    items = [*(item(pair, False) for pair in listed), item("A+B", True), item("A+C", False, "VERIFIED"),
             item("A+D", False, kind=total.AT_HIGH_PRESSURE)]
    assert found(items) == []
    for i in range(len(listed) + 1):
        changed = [*items[:i], items[i] | {"refuted_extends": not items[i]["refuted_extends"]}, *items[i + 1:]]
        [message] = found(changed)
        assert message.startswith(f"{key}: published {published}, now ")


def test_without_arguments_the_cases_are_listed(capsys):
    assert recheck.main([]) == 0
    assert [line.split()[0] for line in capsys.readouterr().out.splitlines()] == list(recheck.cases())


NOTES = {path.name: path.read_text(encoding="utf-8") for path in (ROOT / "notes").glob("*.md")}


@pytest.mark.parametrize("case", PUBLISHED)
def test_published_values_are_in_their_note(case):
    """A slip when the file was filled, or a note edited later, shows here."""
    for group in PUBLISHED[case]:
        note = NOTES[group["source"].removeprefix("notes/").split(",")[0]]
        numbers = {Decimal(x) for x in re.findall(r"\d+(?:\.\d+)?(?:e-?\d+)?", note)}
        for name, value in group["values"].items():
            if isinstance(value, list):
                assert all(f" | {row} |\n" in note for row in value), name
            elif "round" in group:
                assert abs(Decimal(value)) in numbers, name
            else:
                missing = {x for x in re.findall(r"\d+(?:\.\d+)?", value) if Decimal(x) not in numbers}
                assert not missing, (name, missing)
