"""The blind energy of the argon model (experiments/argon_blind): the rule, its failures, and that the files are as they came.

Its numbers are floats with an empirical allowance: this checks agreement and bookkeeping, and proves nothing about E."""
import copy
import hashlib
import importlib.util
import json
import re
from fractions import Fraction as F
from pathlib import Path

import pytest

DIR = Path(__file__).resolve().parents[1] / "experiments/argon_blind"


def load(path):
    spec = importlib.util.spec_from_file_location("argon_blind_" + path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


compare = load(DIR / "compare.py")
TEXT, LOG = (DIR / "reading.md").read_text(), (DIR / "rerun/log").read_text()
ITS, OURS = compare.blind(TEXT), compare.ours(json.loads(compare.RECORD.read_text()))
MANIFEST = json.loads((DIR / "reading.md.clean.json").read_text())


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def appendix(text):
    """The programs in the report, by the rule of its awk line."""
    out, name, inside = {}, "", False
    for line in text.splitlines():
        if line.startswith("### File "):
            name = line.split()[2]
        elif line.startswith("```") and name:
            if inside:
                name = ""
            inside = not inside
        elif inside:
            out[name] = out.get(name, "") + line + "\n"
    return out


def test_report_question_and_programs_are_as_they_came():
    assert sha256(DIR / "reading.md") == MANIFEST["output_sha256"] == "b957b2d502f299682af74133b46023512b11ae884ad8d3f4fad7977aaea7a6cc"
    assert sha256(DIR / "prompt.md") == MANIFEST["brief_sha256"]
    assert {p.name: p.read_text() for p in (DIR / "programs").iterdir() if p.is_file()} == appendix(TEXT)


def test_it_agrees_by_the_rule():
    assert ITS["E"] == (F("-6.146605295"), F("2e-9")) and ITS["fifth"][0] == F("0.77430477")
    assert compare.misses(ITS, OURS) == []


@pytest.mark.parametrize("shift", ["1e-7", "-1e-7", "3e-9", "-1.2e-8"])
def test_a_shifted_energy_is_a_miss(shift):
    wrong = {**ITS, "E": (ITS["E"][0] + F(shift), ITS["E"][1])}
    bad = compare.misses(wrong, OURS)
    assert len(bad) == 1 and bad[0].startswith("MISS")


def test_our_interval_shifted_is_a_miss():
    for shift in (F("1e-7"), F("-1e-7")):
        assert compare.misses(ITS, {**OURS, "E": tuple(x + shift for x in OURS["E"])})[0].startswith("MISS")


def test_a_wide_uncertainty_is_weak_and_a_low_fifth_level_is_told():
    assert [b[:4] for b in compare.misses({**ITS, "E": (ITS["E"][0], F("1.1e-6"))}, OURS)] == ["WEAK"]
    assert "fifth" in compare.misses({**ITS, "fifth": (F("0.6423"), F("5e-8"))}, OURS)[0]


def test_the_program_exits_1_on_a_shifted_report(tmp_path, monkeypatch, capsys):
    (tmp_path / "reading.md").write_text(TEXT.replace("**−6.146605295**", "**−6.146605195**"))
    monkeypatch.setattr(compare.sys, "argv", ["compare.py"])
    assert compare.main() == 0
    monkeypatch.setattr(compare, "HERE", tmp_path)
    assert compare.main() == 1 and "MISS" in capsys.readouterr().out


def test_rerun_gives_the_energies_of_the_report_and_a_change_is_noticed():
    rows = compare.rerun(LOG, TEXT)
    assert len(rows) == 53 and all(row[4] for row in rows)
    changed = LOG.replace("-6.14660527223294 ", "-6.14660527323294 ")          # grid 10 at 380 Ry, by 1e-9 Ry
    assert changed != LOG
    assert [row[0] for row in compare.rerun(changed, TEXT) if not row[4]] == ["380 Ry, grid 10"]
    changed = LOG.replace(" 0.774304770302 4.4", " 0.774304770402 4.4")                          # fifth level at 380 Ry, by 1e-10 Ry
    assert changed != LOG
    assert [row[0] for row in compare.rerun(changed, TEXT) if not row[4]] == ["fifth at Gamma, 380 Ry"]


def test_rerun_gives_the_one_sided_intervals_and_a_change_is_noticed():
    again = compare.one_sided(LOG)
    for key, (low, high) in again.items():
        step = compare.STEP[key]
        assert compare.rounded_outward(ITS[key], (low, high), step)
        for wrong in ((low - step[0], high), (low + step[0], high), (low, high - step[1]), (low, high + step[1])):
            assert not compare.rounded_outward(ITS[key], wrong, step)


def test_public_manifest():
    module = load(DIR / "public_manifest.py")
    for name in ("reading.md.clean.json", "audit.txt", "rerun/log"):
        assert not re.search(r"/home/|/Users/|/root/", (DIR / name).read_text()), name
    assert not {"owner", "prompt"} & set(MANIFEST)
    assert (MANIFEST["engine"], MANIFEST["model"], MANIFEST["effort"]) == ("codex", "gpt-6.3-astra", "high")
    raw = {"owner": "x", "prompt": "y", "session_log": "/home/u/logs/c1.jsonl", "sandbox": ["/home/u/room/c1/work", "/home/u/bin"],
           "files": [{"from": "/home/u/desk/pkgs", "path": "/work/pkgs/b-1.2.dist-info/M", "sha256": "22"},
                     {"from": "/home/u/desk/pkgs", "path": "/work/pkgs/b/a.py", "sha256": "11"},
                     {"from": "/home/u/desk/q.md", "path": "/work/q.md", "sha256": "33"}]}
    out = module.public(copy.deepcopy(raw), "/home/u/room", "/home/u")
    assert out["session_log"] == "c1.jsonl" and out["sandbox"] == ["<clean-room>/c1/work", "~/bin"]
    own, packed = out["files"]
    assert own == {"from": "local:q.md", "path": "/work/q.md", "sha256": "33"}
    assert packed["packages"] == {"b": "1.2"} and packed["number_of_files"] == 2
    assert packed["sha256_of_list"] == hashlib.sha256(b"22  /work/pkgs/b-1.2.dist-info/M\n11  /work/pkgs/b/a.py\n").hexdigest()
    assert "/home" not in json.dumps(out)
