"""One explicit state in the four crystal programs: experiments/onestate. Floating point: a test of the programs' formulas, not a proof."""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def mutations():
    """mutations.py with the compare.py and structure.py of its own folder. It puts that folder on sys.path only if it is not there yet, so
    another folder with a compare.py may come first: here its folder is put first. sys.path and sys.modules are put back at once."""
    folder, names = ROOT / "experiments/onestate", ("compare", "structure")
    theirs = {name: sys.modules.pop(name) for name in names if name in sys.modules}
    before = list(sys.path)
    sys.path.insert(0, str(folder))
    try:
        spec = importlib.util.spec_from_file_location("onestate_mutations", folder / "mutations.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        import structure
        module.structure = structure
    finally:
        sys.path[:] = before
        for name in names:
            sys.modules.pop(name, None)
        sys.modules.update(theirs)
    return module


def test_all_programs_give_the_energy_of_the_definition(mutations):
    cmp = mutations.cmp
    assert cmp.TOLERANCE == 1e-9
    rows = cmp.everything()
    assert [(r.crystal, r.program) for r in rows] == [("fcc", "fcclower")] * 6 + [("fcc", "explicit")] * 6 + [("hcp", "explicit")] * 6 + [("hcp", "rhfnband")] * 8
    assert max(r.off for r in rows) < cmp.TOLERANCE
    assert all(x < 2e-2 for x in mutations.inside().values())                 # micro-Ry per atom: V + W for any density, against 6.23
    energies = [r.ours for r in rows if r.quantity.startswith("combine: E")]
    assert energies == pytest.approx([.238739081140, .516915067878], abs=1e-10)


@pytest.mark.parametrize("name", ["Hartree 4 pi for 8 pi", "V in Ha, not Ry", "second atom: minus sign", "second atom off by c/1000"])
def test_a_wrong_factor_is_noticed_in_every_program_it_concerns(mutations, name):
    change, where = mutations.ERRORS[name]
    rows = mutations.cmp.everything(change)
    seen = mutations.noticed(rows)
    assert {(r.crystal, r.program) for r in seen} == {(r.crystal, r.program) for r in rows if r.crystal in where}
    assert max(r.off for r in seen) > 1e-4                                    # 100 micro-Ry per atom


def test_the_second_route_of_the_evaluator(mutations):
    for name, term in ("hcp", "local"), ("fcc", "Hartree"):                   # the other two: compare.py real
        (fourier, real), = mutations.cmp.real(name, (term,)).values()
        assert abs(fourier) > .3
        assert real == pytest.approx(fourier, abs=1e-9)


def test_one_function_in_two_stackings(mutations):
    rows = mutations.structure.stackings()
    assert len(rows) == 5
    for fcc, hcp in rows.values():
        assert fcc == pytest.approx(hcp, abs=1e-9)
        assert abs(fcc) > 1


def test_the_constant_is_the_same_per_atom_and_decide_leaves_it_out_of_both(mutations):
    found, ends = mutations.structure.constant()
    assert found["fcc"][0] == pytest.approx(found["hcp"][0], abs=1e-15)
    assert 1e6 * found["fcc"][0] == pytest.approx(-136.793344, abs=1e-5)
    assert ends["constant in both"] == pytest.approx(ends["as in decide.py"], abs=1e-9)
    assert ends["as in decide.py"] == pytest.approx([6.230374, 41.750602], abs=1e-5)
    assert ends["constant in fcc only"][1] < 0                                # left out of one crystal only, it would turn the sign
