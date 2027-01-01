"""experiments/vign1/recheck_methane.py with a stub in place of the checkers: which runs it takes, when it skips one, and what is no result.
No certificate is checked here."""
import hashlib
import json
import re
from pathlib import Path

import pytest
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments" / "vign1"
with PlainImports(HERE):
    import recheck_methane as recheck
    import reduction_run

LOG = """VERIFIED: from 1 K, 1 Pa, {}, T first reaches T0 + 400 K in
  [1/8, 1/4] s, that is
  [1.25e-01, 2.5e-01] s, width 1.25e-01 s
  Certificate out/old.json, SHA-256 0
  the rest, 3.1 s, 3 CPU s
"""


def sha(content):
    return hashlib.sha256(content).hexdigest()


def test_the_runs_are_the_nine_of_methane_and_the_four_of_hydrogen():
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(ROOT)
        methane, hydrogen = recheck.cases(False), recheck.cases(True)
    assert len(methane) == 9 and all(name.startswith("methane-") for name in methane)
    assert len(hydrogen) == 4 and all(name.startswith("hydrogen-family-") for name in hydrogen)
    for runs, program in ((methane, "check_frame.py"), (hydrogen, "check_family.py")):
        for run in runs.values():
            *_, mechanism, thermo = run["files"]
            assert [file for file in recheck.CHECKERS if file in run["files"]] == [f"experiments/vign1/{program}"]
            assert run["command"].split()[1] == f"experiments/vign1/{program}" and run["command"].split()[3:5] == [mechanism, thermo]


class Place:
    """A small repository with two recorded runs, and a checker that prints what `answer` says."""

    def __init__(self, folder, monkeypatch):
        self.folder, self.asked, self.answer, self.during = folder, [], LOG, lambda: None
        program = f"{recheck.HERE}/check_frame.py"
        self.files = ["core.py", program, "cache/m.dat", "cache/t.dat"]  # the checker is not the first, as in the methane runs
        self.loaded = self.files[:2]  # what the checker loads now; the record names what it loaded then
        for file in self.files:
            (folder / file).parent.mkdir(parents=True, exist_ok=True)
            (folder / file).write_text(file)
        (folder / "records").mkdir()
        (folder / "certificates" / "below").mkdir(parents=True)
        runs = {}
        for name in ("one", "two"):
            content = f"certificate {name}".encode()
            (folder / "certificates" / "below" / f"any-{name}.json").write_bytes(content)
            (folder / "records" / f"{name}.log").write_text(LOG)
            runs[name] = {"certificate": {"sha256": sha(content), "bytes": len(content)}, "files": {f: sha(f.encode()) for f in self.files}}
        runs["d"] = {"command": "reduction_error.py"}
        (folder / "records" / "records.json").write_text(json.dumps(runs))
        monkeypatch.chdir(folder)
        monkeypatch.setattr(recheck, "RECORDS", folder / "records")
        monkeypatch.setattr(reduction_run, "OUT", reduction_run.OUT)  # main sets it; this puts it back
        monkeypatch.setattr(recheck, "step", self.step)
        monkeypatch.setattr(recheck, "trusted", lambda _: self.loaded)

    def step(self, name, command, made=None):
        self.asked.append((name, [str(x) for x in command]))
        self.during()
        if self.answer is None:
            return None
        (reduction_run.OUT / f"{name}.log").write_text(self.answer)
        return self.answer

    def run(self, *options):
        """The exit code, and the names of the runs that were checked."""
        self.asked = []
        return recheck.main(["certificates", *options]), [name for name, _ in self.asked]


@pytest.fixture
def place(tmp_path, monkeypatch):
    return Place(tmp_path, monkeypatch)


def test_certificates_are_found_by_their_hash_and_a_second_start_skips(place):
    assert place.run("--jobs", "2") == (0, ["one", "two"])
    _, program, mechanism, thermo = place.files
    assert place.asked[0][1] == [program, "certificates/below/any-one.json", mechanism, thermo, "--jobs", "2"]
    note = json.loads(Path("out/recheck/one.json").read_text())
    assert note["files"] == {f: sha(f.encode()) for f in place.files} and note["exit"] == 0
    assert note["log_sha256"] == sha(Path("out/recheck/one.log").read_bytes())
    assert place.run() == (0, [])


@pytest.mark.parametrize("damage", ["no note", "no log", "cut log", "traceback", "other log"])
def test_an_output_that_is_not_complete_is_made_again(place, damage):
    place.run()
    log, note = Path("out/recheck/one.log"), Path("out/recheck/one.json")
    if damage == "no note":  # the script was stopped during the check
        note.unlink()
    elif damage == "no log":
        log.unlink()
    else:
        log.write_text({"cut log": "", "traceback": "Traceback (most recent call last):\n", "other log": LOG.replace("1/8", "1/9")}[damage])
    assert place.run() == (0, ["one"])
    assert log.read_text() == LOG and place.run() == (0, [])


def test_another_version_of_a_trusted_file_means_a_new_check(place):
    place.run()
    Path("core.py").write_text("new")
    assert place.run() == (0, ["one", "two"])
    assert Path("out/recheck/one.log.old").read_text() == LOG
    assert json.loads(Path("out/recheck/one.json").read_text())["files"]["core.py"] == sha(b"new")


def test_a_trusted_file_that_the_record_does_not_name_is_hashed_too(place, capsys):
    Path("added.py").write_text("first")
    place.loaded = ["added.py", *place.loaded]
    assert place.run() == (0, ["one", "two"])
    assert f"sha256 {sha(b'first')} added.py, not named in the recorded run\n" in capsys.readouterr().out
    assert json.loads(Path("out/recheck/one.json").read_text())["files"] == {"added.py": sha(b"first")} | {f: sha(f.encode()) for f in place.files}
    assert place.run() == (0, [])
    Path("added.py").write_text("second")
    assert place.run() == (0, ["one", "two"])
    place.during = lambda: Path("added.py").write_text("third")
    Path("core.py").write_text("new")
    assert place.run() == (1, ["one", "two"]) and not Path("out/recheck/one.json").exists()


CHAIN = {f"src/chemcert/{name}.py" for name in ("__init__", "balance_check", "check", "mechanism", "outward", "precision", "reader", "source", "yaml_reader")}


@pytest.mark.parametrize("program, own", [("check", {"reactor"}), ("check_frame", {"check", "reactor"}), ("check_family", {"check", "family", "reactor"})])
def test_the_list_of_trusted_files_is_complete(program, own, monkeypatch):
    """The list against one written by hand, and against notes/claims.md, which tests/test_claims.py compares with a tracer of its own."""
    monkeypatch.chdir(ROOT)
    program = f"experiments/vign1/{program}.py"
    found = recheck.trusted(program)
    assert set(found) == CHAIN | {program} | {f"experiments/vign1/{name}.py" for name in own} and len(found) == len(set(found))
    assert program != f"{recheck.HERE}/check_frame.py" or set(found) == set(reduction_run.TRUSTED)
    (block,) = [b for b in (ROOT / "notes" / "claims.md").read_text().split("\n### ") if f"- **Program:** `{program}`" in b]
    (named,) = re.findall(r"^- \*\*Our files:\*\* (.*)$", block, re.M)
    assert set(found) == set(re.findall(r"`([^`]+)`", named))


def test_a_file_loaded_only_inside_a_function_is_in_the_list(tmp_path, monkeypatch):
    folder = tmp_path / "experiments"
    folder.mkdir()
    (folder / "first.py").write_text("import json\nimport second\n")
    (folder / "second.py").write_text("def later():\n    from third import x\n")
    (folder / "third.py").write_text("x = 1\n")
    (folder / "fourth.py").write_text("")
    monkeypatch.chdir(tmp_path)
    assert recheck.trusted("experiments/first.py") == [f"experiments/{name}.py" for name in ("first", "second", "third")]


@pytest.mark.parametrize("file", ["core.py", "certificates/below/any-one.json"])
def test_a_file_that_changes_during_the_check_means_no_result(place, file):
    place.during = lambda: Path(file).write_text("changed") if place.asked[-1][0] == "one" else None
    assert place.run() == (1, ["one", "two"])
    assert not Path("out/recheck/one.log").exists() and not Path("out/recheck/one.json").exists()
    assert Path("out/recheck/one.log.old").exists() and Path("out/recheck/two.json").exists()


@pytest.mark.parametrize("answer", [LOG.replace("1/8", "3/8"), LOG.replace("2.5e-01", "2.6e-01"), LOG.replace("VERIFIED", "UNKNOWN"),
                                    "UNKNOWN: rejected, ValueError: x\n", None])
def test_another_result_is_an_error(place, capsys, answer):
    place.answer = answer
    assert place.run()[0] == 1
    said = capsys.readouterr().out
    assert "0 of 2 have the recorded result" in said and said.count("NOT THE RECORDED RESULT") == (2 if answer else 0)


def test_another_line_is_shown_and_times_are_not(place, capsys):
    place.answer = LOG.replace("out/old.json", "new.json").replace("3.1 s, 3 CPU s", "9 s, 8 CPU s")
    assert place.run()[0] == 0 and "differ" not in capsys.readouterr().out
    place.answer += "  one more\n"
    Path("core.py").write_text("new")
    assert place.run()[0] == 0 and "+   one more" in capsys.readouterr().out


def test_a_missing_certificate_is_named_and_the_others_are_checked(place, capsys):
    path = Path("certificates/below/any-one.json")
    path.write_bytes(path.read_bytes()[::-1])  # the size is right and the hash is not
    assert place.run() == (1, ["two"])
    assert "one: no file in the folder has the SHA-256" in capsys.readouterr().out
