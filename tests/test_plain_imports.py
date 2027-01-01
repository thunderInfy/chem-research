"""plain_imports.py, and the guard of conftest.py on made-up test files that leave something behind and on one that does not.
Also on made-up files: conftest.py restores the precision of flint."""
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from plain_imports import PlainImports, plain_modules

TESTS = Path(__file__).resolve().parent
START = "import sys\nfrom pathlib import Path\nfrom plain_imports import PlainImports\nFOLDER = Path(__file__).parents[1] / 'experiments' / 'one'\n"
PATH, MODULE = "sys.path.insert(0, str(FOLDER))", "import check; sys.path.remove(str(FOLDER))"
WHEN = {"import": "when it is imported", "test": "after its tests"}


def run(folder, body, *options, later=None):
    """pytest on tests/test_made_up.py with this body, in a folder with our conftest.py: exit code and output.
    later: the body of a second file, whose tests come after."""
    (folder / "tests").mkdir()
    (folder / "experiments" / "one").mkdir(parents=True)
    (folder / "experiments" / "one" / "check.py").write_text("NUMBER = 1\n")
    for name in ("conftest.py", "plain_imports.py"):
        shutil.copy(TESTS / name, folder / "tests")
    (folder / "tests" / "test_made_up.py").write_text(START + body)
    if later:
        (folder / "tests" / "test_made_up_later.py").write_text(later)
    done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *options, "tests"], cwd=folder, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def at(when, code):
    return f"{code}\ndef test_it(): pass\n" if when == "import" else f"def test_it():\n    {code}\n"


@pytest.mark.parametrize("options", [(), ("-n", "2")], ids=["one process", "two processes"])
@pytest.mark.parametrize("when", WHEN)
def test_a_folder_left_on_the_path_fails(tmp_path, when, options):
    code, out = run(tmp_path, at(when, PATH), *options)
    assert code and f"test_made_up.py leaves behind, {WHEN[when]}" in out and f"on sys.path: {tmp_path}/experiments/one" in out
    assert "in sys.modules" not in out


@pytest.mark.parametrize("options", [(), ("-n", "2")], ids=["one process", "two processes"])
@pytest.mark.parametrize("when", WHEN)
def test_a_module_left_behind_fails(tmp_path, when, options):
    code, out = run(tmp_path, at(when, f"{PATH}; {MODULE}"), *options)
    assert code and f"test_made_up.py leaves behind, {WHEN[when]}" in out
    assert f"in sys.modules: check from {tmp_path}/experiments/one/check.py" in out and "on sys.path" not in out


@pytest.mark.parametrize("when", WHEN)
def test_a_clean_file_passes(tmp_path, when):
    code, out = run(tmp_path, at(when, "with PlainImports(FOLDER): import check, json; assert check.NUMBER == 1"))
    assert code == 0 and "1 passed" in out and "leaves behind" not in out


PRECISION = """
import pytest
from flint import ctx
ctx.prec = 99
@pytest.fixture(scope="module")
def whole_file(): ctx.prec = 300
def test_sets_it():
    assert ctx.prec == 99
    ctx.prec = 200
def test_sets_it_and_fails():
    assert ctx.prec == 99
    ctx.prec = 200
    raise ValueError("made up")
def test_after_both(): assert ctx.prec == 99
def test_with_the_fixture(whole_file):
    assert ctx.prec == 300
    ctx.prec = 200
def test_after_the_fixture(): assert ctx.prec == 300
"""


def test_the_precision_is_restored_after_a_test_and_after_a_file(tmp_path):
    """What a test sets ends with the test, what a fixture for the whole file sets ends with the file."""
    code, out = run(tmp_path, PRECISION, later="from flint import ctx\ndef test_next_file(): assert ctx.prec == 99\n")
    assert code == 1 and "1 failed, 5 passed" in out and "ValueError: made up" in out, out


@pytest.fixture
def folders(tmp_path, monkeypatch):
    """Two folders with a check.py each, that count as ours."""
    monkeypatch.setattr("plain_imports.OURS", (f"{tmp_path}/",))
    for name in ("one", "two"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "check.py").write_text(f"import sys\nsys.path.insert(0, 'added by {name}')\nNAME = '{name}'\n")
    (tmp_path / "one" / "broken.py").write_text("import check\nraise ValueError\n")
    return tmp_path / "one", tmp_path / "two"


def test_each_folder_gives_its_own_module_and_the_same_one_later(folders):
    path, one, two = list(sys.path), *map(PlainImports, folders)
    with one:
        import check as first
        with two:
            import check as second
        assert sys.modules["check"] is first
    assert (first.NAME, second.NAME) == ("one", "two") and sys.path == path and "check" not in plain_modules()
    with one:
        import check as again
    assert again is first and sys.path == path and "check" not in plain_modules()


def test_what_was_there_is_put_back_when_an_import_fails(folders):
    path, one, two = list(sys.path), *map(PlainImports, folders)
    with two:
        import check as before
        inside = list(sys.path)
        with pytest.raises(ValueError), one:
            import broken  # noqa: F401
        assert sys.modules["check"] is before and "broken" not in sys.modules and sys.path == inside
    assert sys.path == path
