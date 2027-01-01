"""tools/fetch.py must never leave a file with the wrong hash under its own name. No network is used."""
import hashlib
import http.client
import io
import runpy
import sys
from pathlib import Path

import pytest
from plain_imports import PlainImports

with PlainImports(Path(__file__).parent.parent / "tools"):
    import fetch

GOOD, WRONG = b"the pinned bytes", b"something else"


@pytest.fixture
def cache(tmp_path, monkeypatch):
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "inputs.toml").write_text(
        f'[[file]]\nname = "a.dat"\nurl = "http://example.invalid/a.dat"\n'
        f'sha256 = "{hashlib.sha256(GOOD).hexdigest()}"\n')
    monkeypatch.setattr(fetch, "ROOT", tmp_path)
    (tmp_path / "cache").mkdir()
    return tmp_path / "cache"


def serve(monkeypatch, answer):
    def urlopen(request, timeout):
        if isinstance(answer, Exception):
            raise answer
        return io.BytesIO(answer)
    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)


def names(cache):
    return sorted(p.name for p in cache.iterdir())


def test_good_download_replaces_a_wrong_cached_file(cache, monkeypatch):
    (cache / "a.dat").write_bytes(WRONG)
    serve(monkeypatch, GOOD)
    assert fetch.main() == 0
    assert (cache / "a.dat").read_bytes() == GOOD


@pytest.mark.parametrize("answer", [WRONG, OSError("down"), http.client.IncompleteRead(b"")])
@pytest.mark.parametrize("already_cached", [False, True])
def test_wrong_file_is_never_left_under_its_name(cache, monkeypatch, answer, already_cached):
    if already_cached:
        (cache / "a.dat").write_bytes(WRONG)
    serve(monkeypatch, answer)
    assert fetch.main() == 1
    assert names(cache) == (["a.dat.unverified"] if already_cached or answer == WRONG else [])


@pytest.fixture
def command(tmp_path, monkeypatch):
    """A copy of the program with two files in its list and no cache/: its cache folder, the list of the downloads it asks for, and
    `run(*arguments)`, which starts it as the command line does and gives the exit code."""
    for folder in ("tools", "data"):
        (tmp_path / folder).mkdir()
    program = tmp_path / "tools" / "fetch.py"
    program.write_bytes(Path(fetch.__file__).read_bytes())
    (tmp_path / "data" / "inputs.toml").write_text("".join(
        f'[[file]]\nname = "{name}"\nurl = "http://example.invalid/{name}"\nsha256 = "{hashlib.sha256(GOOD).hexdigest()}"\n'
        for name in ("a.dat", "b.dat")))
    asked = []

    def urlopen(request, timeout):
        asked.append(request.full_url.rpartition("/")[2])
        return io.BytesIO(GOOD)
    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)  # the copy uses the same urllib.request

    def run(*arguments):
        monkeypatch.setattr(sys, "argv", ["fetch.py", *arguments])
        with pytest.raises(SystemExit) as end:
            runpy.run_path(str(program), run_name="__main__")
        return end.value.code
    return tmp_path / "cache", asked, run


@pytest.mark.parametrize("arguments, code, said", [
    (["--help"], 0, "usage: fetch.py"), (["a.dat", "--help"], 0, "usage: fetch.py"),
    (["--force"], 2, "--force"), (["a.dat", "--force"], 2, "--force"),
    (["c.dat"], 2, "c.dat"), (["a.dat", "c.dat"], 2, "c.dat")])
def test_help_and_wrong_arguments_touch_nothing(command, capsys, arguments, code, said):
    cache, asked, run = command
    assert run(*arguments) == code
    printed = capsys.readouterr()
    assert said in (printed.err if code else printed.out)
    assert not cache.exists() and asked == []


@pytest.mark.parametrize("arguments, fetched", [([], ["a.dat", "b.dat"]), (["b.dat"], ["b.dat"]), (["b.dat", "a.dat"], ["a.dat", "b.dat"])])
def test_only_the_named_files_are_fetched(command, capsys, arguments, fetched):
    cache, asked, run = command
    assert run(*arguments) == 0
    assert asked == names(cache) == fetched
    assert capsys.readouterr().out == "".join(f"fetched  {name}\n" for name in fetched)


def test_main_does_not_read_the_arguments_of_pytest(cache, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["pytest", "--force"])
    serve(monkeypatch, GOOD)
    assert fetch.main() == 0
    assert names(cache) == ["a.dat"]
