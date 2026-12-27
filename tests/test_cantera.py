"""Our reading and our formulas against Cantera, as an independent reference (in floats, so to 1e-12)."""
from fractions import Fraction as F
from math import log
from pathlib import Path

import cantera as ct
import pytest
from cantera import ck2yaml

from chemcert.check import dot, jump_rows
from chemcert.reader import read_reactions, read_thermo

FILE = Path(__file__).parent / "data" / "synthetic.inp"
GRI30 = Path(ct.__file__).parent / "data" / "gri30.yaml"


def properties(species, side, t):
    """cp/R, h/(RT), s/R from the same rows that give the jumps."""
    a = [c.value for c in getattr(species, side)]
    cp, h, s = (dot(row[:7], a) for row in jump_rows(F(t)))
    return float(cp), float(h / F(t)), float(s) + float(a[0]) * log(t)


def compare_thermo(thermo, gas):
    assert set(gas.species_names) == set(thermo.species)
    for name, species in thermo.species.items():
        reference = gas.species(name).thermo
        for side, t in (("low", 300.0), ("low", 850.0), ("high", 1700.0), ("high", 2900.0)):
            expected = [x / ct.gas_constant for x in (reference.cp(t), reference.h(t) / t, reference.s(t))]
            assert properties(species, side, t) == pytest.approx(expected, rel=1e-12, abs=1e-12), (name, t)


def compare_stoichiometry(ours, theirs):
    assert len(ours) == len(theirs)
    for a, b in zip(ours, theirs):
        nu = {n: b.products.get(n, 0) - b.reactants.get(n, 0) for n in {**b.products, **b.reactants}}
        assert a.nu == {n: v for n, v in nu.items() if v}, a.equation


@pytest.mark.filterwarnings("ignore")  # DIP is discontinuous on purpose, and Cantera says so
def test_synthetic_file_converted_by_cantera(tmp_path):
    ck2yaml.convert(FILE, out_name=tmp_path / "synthetic.yaml", quiet=True, permissive=True)
    gas = ct.Solution(tmp_path / "synthetic.yaml")
    compare_thermo(read_thermo(FILE), gas)
    # Cantera splits the last reaction, which has REV, into two irreversible ones.
    ours, theirs = read_reactions(FILE.read_text())[:3], gas.reactions()
    assert len(theirs) == 5
    compare_stoichiometry(ours, theirs[:3])
    assert [r.reversible for r in ours] == [r.reversible for r in theirs[:3]]


def test_gri30_yaml():
    compare_thermo(read_thermo(GRI30), ct.Solution(str(GRI30)))
