"""Tests on third-party files from tools/fetch.py. Skipped, and reported as skipped, when they are not in cache/."""
import hashlib
import re
import sys
import tomllib
from collections import Counter
from fractions import Fraction as F
from math import log
from pathlib import Path

import cantera as ct
import pytest
from cantera import ck2yaml
from flint import fmpq, fmpq_mat
from made_up import compare_rates, ln_kc_differences

from chemcert import balance_check, balance_count_check, check, search
from chemcert.balance_check import AT, COMPATIBLE, EVERY, OWN, PRINTED, SOME
from chemcert.balance_count_search import certify_counts
from chemcert.balance_search import Search, certify
from chemcert.mechanism import FROM_THERMO, NO_REVERSE, PRESSURE, ZERO_REVERSE, imbalance
from chemcert.reader import ReadError, read_reactions, read_thermo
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


@pytest.fixture(scope="module")
def hydrogen():
    return balance_check.load(cached("h2_v1b_mech.txt"), cached("h2_v1a_therm.txt"))


def test_llnl_hydrogen_equals_cantera(hydrogen, tmp_path):
    out = tmp_path / "h2.yaml"
    ck2yaml.convert(cached("h2_v1b_mech.txt"), cached("h2_v1a_therm.txt"), out_name=out, quiet=True)
    compare_rates(hydrogen.mechanism, out)
    for t in (300, 1000, 1710, 3500):  # 1710 K is Tmid of oh
        assert ln_kc_differences(hydrogen, out, t) == pytest.approx([0] * 17, abs=1e-10)


def test_llnl_hydrogen_reactions(hydrogen):
    lines = hydrogen.mechanism.reactions
    assert len(lines) == 21 and sum(r.reverse is not None for r in lines) == 19
    assert not any(imbalance(r, hydrogen.thermo) for r in lines)
    assert [(line, reason) for line, _, reason in hydrogen.excluded] == [(40, PRESSURE), (59, PRESSURE)]
    assert [e.name.split(":")[0] for e in hydrogen.entries if e.members > 1] == ["53+56", "70+73"]
    # 8 species take part and 2 elements balance, so the rank is at most 6: at least 13 cycles among the 19 lines.
    assert hydrogen.species == ["h", "h2", "h2o", "h2o2", "ho2", "o", "o2", "oh"]
    matrix = fmpq_mat([[fmpq(int(e.nu.get(n, 0))) for n in hydrogen.species] for e in hydrogen.entries])
    assert matrix.rank() == 6


def test_llnl_hydrogen_sizes(hydrogen):
    """The numbers in notes/detailed-balance.md."""
    found = {}
    for c in certify(hydrogen, F(300), F(3500), F(2), 24):
        found.setdefault(balance_check.CLAIMS[c["claim"]], []).append(c)
    assert [len(found[kind, mode]) for kind in (AT, OWN, EVERY, SOME) for mode in (PRINTED, COMPATIBLE)] == [
        24, 24, 24, 24, 1, 1, 1, 1]
    assert {c["verdict"] for certificates in found.values() for c in certificates} == {"VERIFIED"}
    first, last = found[AT, PRINTED][0], found[AT, PRINTED][-1]
    assert [float(F(c["lower"])) for c in (first, last)] == pytest.approx([0.056445, 0.030376], abs=1e-6)
    assert all(F(c["upper"]) == 0 for kind in (AT, EVERY, SOME) for c in found[kind, COMPATIBLE])
    for mode in (PRINTED, COMPATIBLE):
        for best, own in zip(found[AT, mode], found[OWN, mode], strict=True):
            assert best["T"] == own["T"] and F(own["upper"]) >= F(best["lower"])
    largest = [max(float(F(c["lower"])) for c in found[OWN, mode]) for mode in (PRINTED, COMPATIBLE)]
    assert largest == pytest.approx([0.144244, 0.039000], abs=1e-6)

    # The cycle at 300 K again, from numbers copied out of the file by hand (cal/mol).
    def ln_k(a, n, e, t=300):
        return log(a) + n * log(t) - e * 4.184 / (8.31446261815324 * t)

    by_hand = {
        "31: o2+m=o+o+m": (-1, ln_k(4.515e17, -0.64, 118900) - ln_k(6.165e15, -0.5, 0)),
        "34: oh+m=o+h+m": (2, ln_k(9.88e17, -0.74, 102100) - ln_k(4.714e18, -1, 0)),
        "37: h2o+m=h+oh+m": (-1, ln_k(1.912e23, -1.83, 118500) - ln_k(4.5e22, -2, 0)),
        "47: ho2+h=oh+oh": (1, ln_k(7.079e13, 0, 295) - ln_k(2.027e10, 0.72, 36840)),
        "51: ho2+oh=h2o+o2": (-1, ln_k(2.89e13, 0, -497) - ln_k(5.861e13, 0.24, 69080))}
    assert {name: int(c) for name, c in first["witness"]["cycle"].items()} == {n: c for n, (c, _) in by_hand.items()}
    assert abs(sum(c * x for c, x in by_hand.values())) / 6 == pytest.approx(float(F(first["lower"])), abs=1e-10)


# Reading n-heptane takes several seconds, so the tests that share it stay in one process.
one_process = pytest.mark.xdist_group("heptane")
HEPTANE = "nc7_ver3.1_mech.txt", "n_heptane_v3.1_therm.dat.txt"


def test_llnl_hydrogen_has_no_inconsistent_entry(hydrogen):
    counted = certify_counts(hydrogen, [F(500), F(2000)], [F(2)])
    for c in counted:
        balance_count_check.verify(c, hydrogen)
    assert [(c["lower"], c["upper"]) for c in counted] == [(0, 0)] * 4


@pytest.fixture(scope="module")
def heptane():
    return balance_check.load(*map(cached, HEPTANE), duplicates="first", repair_columns=True)


def test_llnl_heptane_is_not_read_without_the_options():
    with pytest.raises(ReadError, match="already defined"):
        read_thermo(cached(HEPTANE[1]))
    with pytest.raises(ReadError) as error:
        read_thermo(cached(HEPTANE[1]), duplicates="first")
    assert (error.value.line, error.value.species) == (5806, "C6H5C2H2")


@one_process
def test_llnl_heptane_reactions(heptane):
    """The counts in notes/detailed-balance.md."""
    lines, repeated = heptane.mechanism.reactions, heptane.thermo.repeated
    assert (len(lines), len(heptane.excluded), len(heptane.entries), len(heptane.species)) == (2827, 808, 2014, 488)
    assert Counter(reason for _, _, reason in heptane.excluded) == {
        ZERO_REVERSE: 412, FROM_THERMO: 185, NO_REVERSE: 176, PRESSURE: 35}
    assert not any(imbalance(r, heptane.thermo) for r in lines)
    used = [name for name in heptane.mechanism.species if name in repeated]
    assert len(used) == 80 and {name for name in used if repeated[name]} == {
        "HOCHO", "OCHO", "HOCH2O", "CH2O2H", "CH3OCO", "IC4H10", "TC3H6OH"}
    assert len(re.findall("[(]line", next(r for r in heptane.thermo.remarks if "REPAIRED" in r))) == 9


@one_process
def test_llnl_heptane_size_at_1000_k(heptane):
    """Search and check at one temperature, and the worst cycle from numbers copied out of the file by hand."""
    search, t = Search(heptane), F(1000)
    for mode, expected in ((PRINTED, 25.610876), (COMPATIBLE, 25.569028)):
        cycle, g = search.solve(mode, t)
        lower, upper = search.lower(mode, cycle, t), search.upper(mode, g, t)
        assert float(lower) == pytest.approx(expected, abs=1e-6) and 0 <= upper - lower < 1e-9
        balance_check.check_cycle(heptane, mode, {n: str(c) for n, c in cycle.items()}, lower, t, t)
        balance_check.check_potentials(heptane, mode, [(t, g)], upper)
        ln_kc = [heptane.own_ln_kc(entry, t) for entry in heptane.entries]
        own = max(float(max((low.at(t) - x).mid(), (x - high.at(t)).mid()))
                  for x, (low, high) in zip(ln_kc, heptane.ends[mode]))
        assert own >= float(lower)
    # Several cycles are equally bad as printed. This is one of them.
    lower = search.lower(PRINTED, search.solve(PRINTED, t)[0], t)

    def ln_k(a, n, e):
        return log(a) + n * log(1000) - e * 4.184 / 8314.46261815324

    by_hand = {
        "2867: TC3H6CHO+O2<=>IC3H5CHO+HO2": (-1, ln_k(2.725e-19, 0, 7240) - ln_k(1.390e11, -0.2, 17310)),
        "2873: TC3H6CHO+CH3<=>IC3H5CHO+CH4": (1, ln_k(3.010e12, -0.32, -131) - ln_k(2.207e15, -0.85, 67900)),
        "5208: NC5H11CHO+O2<=>NC5H11CO+HO2": (1, ln_k(2e13, 0.5, 42200) - ln_k(1e7, 0, 40000)),
        "5218: NC5H11CHO+CH3<=>NC5H11CO+CH4": (-1, ln_k(1.7e12, 0, 8440) - ln_k(1.5e13, 0, 28000))}
    assert sum(c * x for c, x in by_hand.values()) / 4 == pytest.approx(float(lower), abs=1e-10)
    balance_check.check_cycle(heptane, PRINTED, {n: str(c) for n, (c, _) in by_hand.items()}, lower - F(1, 10**9), t, t)


def test_llnl_heptane_count_at_1000_k(heptane):
    """Only F = 1000, where the search is fast and the bounds meet; the rest is in notes/detailed-balance.md."""
    counted = certify_counts(heptane, [F(1000)], [F(1000)])
    for c in counted:
        balance_count_check.verify(c, heptane)
    assert [(c["lower"], c["upper"]) for c in counted] == [(11, 11)] * 2


@one_process
def test_llnl_heptane_equals_cantera(heptane, tmp_path):
    """ck2yaml rejects the original thermo file, because it skips cards without their card number. So it gets a copy
    with exactly the repairs that our reader reports, and --permissive for the repeated entries."""
    lines = cached(HEPTANE[1]).read_text("latin-1").splitlines()
    repaired = next(r for r in heptane.thermo.remarks if "REPAIRED" in r)
    for number, what in re.findall("[(]line ([0-9]+): ([^)]*)[)]", repaired):
        card = lines[int(number) - 1]
        lines[int(number) - 1] = card[:43] + " G" + card[45:] if "phase" in what else card[:60].ljust(79) + "4"
    thermo, out = tmp_path / "thermo.dat", tmp_path / "heptane.yaml"
    thermo.write_text("\n".join(lines), "latin-1")
    ck2yaml.convert(cached(HEPTANE[0]), thermo, out_name=out, quiet=True, permissive=True)
    compare_rates(heptane.mechanism, out)
    for t in (500, 1391, 2000):
        assert max(map(abs, ln_kc_differences(heptane, out, t))) < 1e-10
