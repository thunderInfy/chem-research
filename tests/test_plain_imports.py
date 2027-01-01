"""plain_imports.py, and the guard of conftest.py on made-up test files that leave something behind and on one that does not.
Also on made-up files: the precisions that conftest.py sets and restores."""
import os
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


def run(folder, body, *options, later=None, precision=None, mpmath="class mp: dps = 15"):
    """pytest on tests/test_made_up.py with this body, in a folder with our conftest.py: exit code and output.
    later: the body of a second file, whose tests come after. precision: TEST_PRECISION for this run.
    mpmath: the text of a made-up mpmath, because the real one is not among our packages."""
    (folder / "tests").mkdir()
    (folder / "experiments" / "one").mkdir(parents=True)
    (folder / "experiments" / "one" / "check.py").write_text("NUMBER = 1\n")
    for name in ("conftest.py", "plain_imports.py"):
        shutil.copy(TESTS / name, folder / "tests")
    (folder / "tests" / "test_made_up.py").write_text(START + body)
    (folder / "tests" / "mpmath.py").write_text(mpmath)
    if later:
        (folder / "tests" / "test_made_up_later.py").write_text(later)
    env = {k: v for k, v in os.environ.items() if k != "TEST_PRECISION"} | ({} if precision is None else {"TEST_PRECISION": precision})
    done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *options, "tests"], cwd=folder, capture_output=True, text=True, env=env)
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
import decimal
import pytest
from flint import ctx
from mpmath import mp
def put(flint, digits): ctx.prec, decimal.getcontext().prec, mp.dps = flint, digits, digits
def now(): return ctx.prec, decimal.getcontext().prec, mp.dps
put(99, 98)
@pytest.fixture(scope="module")
def whole_file(): put(300, 301)
def test_sets_it():
    assert now() == (FLINT, DECIMAL, MPMATH)
    put(200, 201)
def test_sets_it_and_fails():
    assert now() == (FLINT, DECIMAL, MPMATH)
    put(200, 201)
    raise ValueError("made up")
def test_after_both(): assert now() == (FLINT, DECIMAL, MPMATH)
def test_with_the_fixture(whole_file):
    assert now() == (300, 301, 301)
    put(200, 201)
def test_after_the_fixture(): assert now() == (300, 301, 301)
"""
LATER = """
import decimal
from flint import ctx
from mpmath import mp
def test_next_file(): assert (ctx.prec, decimal.getcontext().prec, mp.dps) == (FLINT, DECIMAL, MPMATH)
"""
STARTS = {None: (53, 28, 15), "flint=512,decimal=200,mpmath=40": (512, 200, 40), " decimal=200": (53, 200, 15)}


@pytest.mark.parametrize("options", [(), ("-n", "2")], ids=["one process", "two processes"])
@pytest.mark.parametrize("precision", STARTS)
def test_every_file_starts_at_the_set_precisions(tmp_path, precision, options):
    """Whatever an import has set. What a test sets ends with the test, what a fixture for the whole file sets ends with the file."""
    body, later = PRECISION, LATER
    for name, value in zip(("FLINT", "DECIMAL", "MPMATH"), STARTS[precision]):
        body, later = body.replace(name, str(value)), later.replace(name, str(value))
    code, out = run(tmp_path, body, *options, *(["--dist", "loadfile"] if options else []), later=later, precision=precision)
    assert code == 1 and "1 failed, 5 passed" in out and "ValueError: made up" in out, out


def test_mpmath_may_be_missing(tmp_path):
    code, out = run(tmp_path, "def test_it(): pass\n", "-v", precision="mpmath=40", mpmath="raise ImportError")
    assert code == 0 and "starting precisions: flint 53, decimal 28, mpmath not installed" in out, out


@pytest.mark.parametrize("precision", ["", "512", "flint", "flint=", "flint=1", "flint=0", "flint=-53", "flint=5e2", "flint=512,", "Flint=512",
                                       "flint=53 bits", "flint=53,flint=512", "flint=53;decimal=28", "gmp=3", "decimal=1000000", "flint=٣٤"])
def test_a_precision_that_cannot_be_read_stops_pytest(tmp_path, precision):
    code, out = run(tmp_path, "def test_it(): pass\n", precision=precision)
    assert code == pytest.ExitCode.USAGE_ERROR and "TEST_PRECISION" in out and "cannot read" in out and "passed" not in out, out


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
