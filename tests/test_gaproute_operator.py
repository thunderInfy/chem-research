"""The operator of the gap route against the program written from the definition alone (experiments/gaproute_operator).

Here with the small certificates: cutoffs |G| <= 20 (fcc) and 18 (hcp) for v and s, and the tails and their vectors up to |G| about 56 as in
core.py. The comparison at the cutoffs of the full certificates is `compare.py` without arguments; its README records that run."""
import importlib.util
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
FILES = ["gaproute/core.py", "gaproute/check.py"] + [f"gaproute_operator/{x}" for x in (
    "compare.py", "operator_from_definition.py", "operator_from_definition.py.clean.json")]
pytestmark = pytest.mark.xdist_group("gaproute_operator")


def surroundings(folder):
    """What a test must leave as it found it. Third-party packages that a first use imports are not counted, our plain names are."""
    names = "check", "core", "compare", "operator_from_definition", "flint"
    files = sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file())
    return {k: id(sys.modules[k]) for k in names if k in sys.modules}, list(sys.path), sys.dont_write_bytecode, files


@pytest.fixture(scope="module")
def compare(tmp_path_factory):
    """compare.py, not entered in sys.modules. The programs are copied to a folder of this test and run there: other tests, in other
    processes, may write bytecode next to the originals, so only in a copy can we see that nothing is written here."""
    import flint  # noqa: F401  (loaded before the first look: compare.py puts back the module that was there)
    folder = tmp_path_factory.mktemp("operator")
    for name in FILES:
        (folder / name).parent.mkdir(exist_ok=True)
        shutil.copyfile(ROOT / "experiments" / name, folder / name)
    before, switch = surroundings(folder), sys.dont_write_bytecode
    assert before[-1] == sorted(FILES)
    spec = importlib.util.spec_from_file_location("gaproute_operator_compare", folder / "gaproute_operator/compare.py")
    module = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = switch
    module.look_around = lambda: surroundings(folder)
    yield module
    assert "gaproute_operator_compare" not in sys.modules
    assert surroundings(folder) == before


@pytest.mark.parametrize("kind", ["fcc", "hcp"])
def test_the_two_programs_agree(compare, kind):
    before = compare.look_around()
    c = compare.compare(kind, ROOT / f"tests/data/gaproute-{kind}-small.xz", say=lambda *_: None)
    assert c.bad == []
    assert compare.look_around() == before
    # The comparison was not empty: vectors, stored coefficients, and the zeros of the structure factor of hcp
    assert c.numbers["vectors with G != 0, V and h"][0] == {"fcc": 294716, "hcp": 589344}[kind]
    assert c.numbers["integers v compared"] > 10**4
    assert (c.numbers["vectors where V is exactly 0 in the second program"] > 0) == (kind == "hcp")


@pytest.mark.parametrize("kind", ["fcc", "hcp"])
def test_errors_made_on_purpose_are_reported(compare, kind):
    before, prec = compare.look_around(), sys.modules["flint"].ctx.prec
    assert compare.caught(kind, 200, lambda: (compare.core_program(), compare.blind_program())) == []
    cases = compare.faults(kind)
    assert len(cases) == {"fcc": 6, "hcp": 8}[kind]
    for name, make in cases.items():
        bad = compare.caught(kind, 200, make)
        assert bad, name
        start = {"C2": "V at", "si": "V at", "on": "vector (1, 1, 1)" if "less" in name else "h at"}[name[:2]]
        assert all(x.startswith(start) for x in bad), (name, bad)
    assert compare.look_around() == before and sys.modules["flint"].ctx.prec == prec


def test_a_wrong_tail_and_a_wrong_coefficient_are_reported(compare):
    """A tail that leaves out some shells, and one integer v off by one unit."""
    core, check = compare.core_program()
    c = compare.Comparison(core, compare.blind_program(), "fcc", lambda *_: None)
    with compare.precision(core):
        _, nq, stars, _ = compare.certificate(core, check, ROOT / "tests/data/gaproute-fcc-small.xz")
        c.vectors(nq, nq)
        pot = core.potential(c.cr, nq, stars)
        c.integers(pot)
        assert c.bad == []
        pot.v[1] += 1
        c.integers(pot)
        assert len(c.bad) == 1 and c.bad[0].startswith("v at")
        c.bad.clear()
        old, shell = core.tail, max(m for m, _ in c.their_v)
        core.tail = lambda cr, inner, outer: old(cr, inner + 60, outer)
        c.tails(shell, 4294, 5721)             # tail() refuses an outer cutoff that is too small
        assert any(x.startswith("the tail of core.py is below") for x in c.bad)


def test_a_changed_second_program_is_refused(compare, monkeypatch, tmp_path):
    copy = tmp_path / compare.BLIND.name
    copy.write_bytes(compare.BLIND.read_bytes() + b"\n")
    (tmp_path / (copy.name + ".clean.json")).write_bytes(compare.BLIND.with_name(copy.name + ".clean.json").read_bytes())
    monkeypatch.setattr(compare, "BLIND", copy)
    with pytest.raises(SystemExit, match="not the file of the manifest"):
        compare.blind_program()
