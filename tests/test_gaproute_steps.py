"""What check.py of the gap route does after the operator, against the program written from the definitions alone (experiments/gaproute_steps).

The same inputs, meshes and changed copies as `compare.py` and `compare.py --faults`; nothing is left out here. About a minute for each
crystal, so the two crystals are two groups and can run at the same time."""
import decimal
import importlib.util
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
FILES = ["gaproute/core.py", "gaproute/check.py"] + [f"gaproute_steps/{x}" for x in (
    "compare.py", "steps_from_definition.py", "steps_from_definition.py.clean.json")]
CRYSTALS = [pytest.param(k, marks=pytest.mark.xdist_group(f"gaproute_steps_{k}")) for k in ("fcc", "hcp")]


def surroundings(folder):
    """What a test must leave as it found it. Third-party packages that a first use imports are not counted, our plain names are."""
    names = "check", "core", "compare", "steps_from_definition", "flint", "mpmath"
    files = sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file())
    return {k: id(sys.modules[k]) for k in names if k in sys.modules}, list(sys.path), sys.dont_write_bytecode, files


@pytest.fixture(scope="module")
def compare(tmp_path_factory):
    """compare.py, not entered in sys.modules, run in a copy of the folders: there we see that it writes nothing next to the programs."""
    import flint  # noqa: F401  (loaded before the first look: compare.py puts back the module that was there)
    folder = tmp_path_factory.mktemp("steps")
    for name in FILES:
        (folder / name).parent.mkdir(exist_ok=True)
        shutil.copyfile(ROOT / "experiments" / name, folder / name)
    before, switch = surroundings(folder), sys.dont_write_bytecode
    assert before[-1] == sorted(FILES)
    spec = importlib.util.spec_from_file_location("gaproute_steps_compare", folder / "gaproute_steps/compare.py")
    module = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = switch
    module.look_around = lambda: (surroundings(folder), sys.modules["flint"].ctx.prec)
    yield module
    assert "gaproute_steps_compare" not in sys.modules
    assert surroundings(folder) == before


@pytest.mark.parametrize("kind", CRYSTALS)
def test_the_two_programs_agree(compare, kind):
    before = compare.look_around()
    c = compare.compare(kind, say=lambda *_: None)
    assert c.bad == []
    assert compare.look_around() == before
    # The comparison was not empty: every item has its numbers, for three inputs and for all wedges
    count = {name: row[0] for name, row in c.table.items()}
    wedges = {"fcc": 3, "hcp": 1}[kind]
    assert count["shares"] == count["Tr (1-F)M, wedge"] == count["|HU-UM|^2, wedge"] == 3 * wedges
    assert count["B0"] == count["a >= |sigma - s|"] == count["c_K"] == count["c_Q"] == 3
    assert count["operations with characters"] == 3 * {"fcc": 48, "hcp": 24}[kind]
    assert count["loss >= exact maximum"] == 4 * wedges
    assert min(count[x] for x in ("v*u", "H U", "sigma", "sets P, J, I", "E", "A", "B", "W + loss, below the exact W", "mesh points")) > 80
    # What is compared is not hidden in rounding: F, the residual and the distance of the densities are of order 0.01 to 1
    assert min(c.notes["zone mean of |F|^2"] + c.notes["zone mean of |HU-UM|^2"] + c.notes["|sigma - s|"]) > .01
    assert min(abs(x) for x in c.notes["Hartree term of B0"]) > .01
    # and the balls are narrow (the exceptions are integers of 2^-56, the lower bound W and the loss, which are not enclosures)
    loose = {"W + loss, below the exact W", "loss >= exact maximum", "levels (floats)"}
    assert max(float(row[2]) for name, row in c.table.items() if name not in loose) < 1e-11


@pytest.mark.parametrize("kind", CRYSTALS)
def test_errors_made_on_purpose_are_reported(compare, kind):
    before = compare.look_around()
    assert compare.caught(kind, compare.core_program) == ([], [])
    assert compare.caught(kind, compare.core_program, "sets") == ([], [])
    cases = compare.faults(kind)
    assert len(cases) == 14
    for name, (program, item) in cases.items():
        items, first = compare.caught(kind, program, item)
        assert item in items, (name, items, first)
    assert compare.look_around() == before


@pytest.mark.parametrize("kind", CRYSTALS)
def test_the_digits_of_the_caller_do_not_move_the_edge(compare, kind):
    """Other scripts of the repository set `decimal` to 80, 90 or 120 digits for the whole process. A vector exactly at the edge of P or J must
    stay outside all the same."""
    for seed in compare.SEEDS:
        sets = []
        for digits in 28, 90, 120:
            with decimal.localcontext() as context:
                context.prec = digits
                result = compare.Input(kind, seed).schur(compare.ZERO)
                sets.append((result["P"], result["J"]))
        assert sets[0] == sets[1] == sets[2] and len(sets[0][0]) > len(sets[0][1]) > 0


@pytest.mark.xdist_group("gaproute_steps_fcc")
def test_a_changed_second_program_is_refused(compare, monkeypatch, tmp_path):
    copy = tmp_path / compare.BLIND.name
    copy.write_bytes(compare.BLIND.read_bytes() + b"\n")
    (tmp_path / (copy.name + ".clean.json")).write_bytes(compare.BLIND.with_name(copy.name + ".clean.json").read_bytes())
    monkeypatch.setattr(compare, "BLIND", copy)
    with pytest.raises(SystemExit, match="not the file of the manifest"):
        compare.blind_program()
