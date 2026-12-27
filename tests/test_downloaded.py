"""Tests on third-party files from tools/fetch.py. Skipped, and reported as skipped, when they are not in cache/."""
import hashlib
import sys
import tomllib
from pathlib import Path

import cantera as ct
import pytest

from chemcert import check, search
from chemcert.reader import read_reactions, read_thermo
from test_cantera import GRI30, compare_stoichiometry, compare_thermo

ROOT = Path(__file__).parent.parent
PINNED = {e["name"]: e["sha256"] for e in tomllib.loads((ROOT / "data" / "inputs.toml").read_text())["file"]}
sys.path.insert(0, str(ROOT / "tools"))


def cached(name):
    path = ROOT / "cache" / name
    if not path.exists():
        mismatch = path.with_name(name + ".unverified").exists()
        pytest.skip(f"cache/{name} is not there; "
                    + ("a copy with the wrong sha256 was set aside" if mismatch else "run tools/fetch.py"))
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PINNED[name]
    return path


def test_gri30_equals_the_yaml_shipped_with_cantera():
    from compare_yaml import differences
    thermo = read_thermo(cached("thermo30.dat"))
    assert differences(thermo, read_thermo(GRI30)) == []
    compare_thermo(thermo, ct.Solution(str(GRI30)))


def test_gri30_stoichiometry_equals_cantera():
    reactions = read_reactions(cached("grimech30.dat").read_text("latin-1"))
    compare_stoichiometry(reactions, ct.Solution(str(GRI30)).reactions())


@pytest.mark.parametrize("thermo, reactions, total, continuity, printed, compatible", [
    ("thermo30.dat", "grimech30.dat", 266, (33, 20), (51, 2), (52, 1)),
    ("h2o2.inp", "h2o2.inp", 46, (9, 0), (8, 1), (9, 0))])
def test_recorded_verdicts(thermo, reactions, total, continuity, printed, compatible):
    """The counts in notes/gri30-thermo.md. certify() only returns a verdict that check.verify accepted."""
    data = read_thermo(cached(thermo))
    certificates = search.certify(data, read_reactions(cached(reactions).read_text("latin-1")))
    assert len(certificates) == total
    for claim, expected in ((check.CONTINUITY, continuity), (check.CP_POSITIVE, (len(data.species), 0)),
                            (check.CP_PRINTED, printed), (check.CP_COMPATIBLE, compatible)):
        verdicts = [c["verdict"] for c in certificates if c["claim"] == claim]
        assert [verdicts.count(v) for v in ("VERIFIED", "REFUTED", "UNKNOWN")] == [*expected, 0], claim
