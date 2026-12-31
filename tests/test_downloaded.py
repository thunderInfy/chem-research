"""Tests on third-party files from tools/fetch.py. Skipped, and reported as skipped, when they are not in cache/."""
import hashlib
import re
import tomllib
from collections import Counter
from fractions import Fraction as F
from math import exp, log
from pathlib import Path

import cantera as ct
import pytest
from cantera import ck2yaml
from flint import fmpq, fmpq_mat
from made_up import compare_rates, ln_kc_differences
from plain_imports import PlainImports

from chemcert import (balance_check, balance_count_check, check, collision_check, collision_total,
                      collision_total_check, search)
from chemcert.balance_check import AT, COMPATIBLE, EVERY, OWN, PRINTED, SOME
from chemcert.balance_count_search import certify_counts
from chemcert.balance_search import Search, certify
from chemcert.collision import missed
from chemcert.collision_search import certificate, certify as certify_ratio
from chemcert.mechanism import FROM_THERMO, NO_REVERSE, PRESSURE, ZERO_REVERSE, imbalance
from chemcert.reader import ReadError, read_reactions, read_thermo
from chemcert.transport import read_transport
from test_cantera import GRI30, compare_stoichiometry, compare_thermo

ROOT = Path(__file__).parent.parent
PINNED = {e["name"]: e["sha256"] for e in tomllib.loads((ROOT / "data" / "inputs.toml").read_text())["file"]}


def cached(name):
    path = ROOT / "cache" / name
    if not path.exists():
        mismatch = path.with_name(name + ".unverified").exists()
        pytest.skip(f"cache/{name} is not there; "
                    + ("a copy with the wrong sha256 was set aside" if mismatch else "run tools/fetch.py"))
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PINNED[name]
    return path


def test_gri30_equals_the_yaml_shipped_with_cantera():
    with PlainImports(ROOT / "tools"):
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


# --- The collision limit, notes/collision-limit.md ---

FACTORS = [F(1), F(2), F(10), F(100)]


def refuted(items):
    """{class: numbers of REFUTED directions at each F}. Nothing is UNKNOWN."""
    assert not any("UNKNOWN" in item["verdicts"].values() for item in items)
    return {kind: [sum(i["class"] == kind and i["verdicts"][str(f)] == "REFUTED" for i in items) for f in FACTORS]
            for kind in collision_check.CLASSES if any(i["class"] == kind for i in items)}


@pytest.fixture(scope="module")
def gri():
    return collision_check.load(cached("grimech30.dat"), cached("thermo30.dat"), cached("transport.dat"), F(500), F(2000))


def test_gri30_rate_constants_equal_cantera(gri):
    """k of every tested direction of every line, without k_lim, at five temperatures. Cantera counts in kmol and m3."""
    reactions = ct.Solution(str(GRI30)).reactions()
    gas, lines, compared = ct.Solution(str(GRI30)), [r.line for r in gri.mechanism.reactions], 0
    for t in (500, 800, 1000, 1400, 2000):  # 1000 K is Tmid of most species
        gas.TP = t, ct.one_atm
        kc = gas.equilibrium_constants
        for direction in gri.directions.values():
            terms = collision_check.Ratio(direction, gri).terms(F(t), F(t))
            for channel, term in zip(direction.channels, terms, strict=True):
                k = lines.index(int(channel.name[:-1]))
                rate = reactions[k].rate
                theirs = rate.high_rate(t) if hasattr(rate, "high_rate") else rate(t)
                if channel.name.endswith("r"):
                    theirs /= kc[k]
                ours = float(term.a) * exp(float(term.exponent(collision_check.ball(F(t)), collision_check.log_ball(F(t)))))
                assert ours == pytest.approx(theirs * 1000, rel=1e-9), (channel.name, t)  # m3/kmol = 1000 cm3/mol
                compared += 1
    assert compared == 5 * 564


def test_gri30_against_the_collision_limit(gri):
    items = certificate(gri, FACTORS)["items"]
    for item in items:
        collision_check.verify(item, gri.directions["+".join(item["channels"])], gri, FACTORS)
    assert len(items) == 558 and len(gri.excluded) == 86
    assert refuted(items) == {collision_check.FORWARD: [1, 1, 0, 0], collision_check.THERMAL: [1, 1, 0, 0],
                              collision_check.HIGH_PRESSURE: [1, 0, 0, 0]}
    # A test every 300 K leaves out 500 and 2000 K, where these two are largest
    assert missed(items, gri, [F(t) for t in range(600, 2000, 300)])["2"] == ["47r", "159f+161f"]
    assert missed(items, gri, [F(500), F(2000)]) == {}
    # OH+H2O2=HO2+H2O at 2000 K from the numbers in lines 159 and 161
    k = 2e12 * exp(-427 / 1.987204 / 2000) + 1.7e18 * exp(-29410 / 1.987204 / 2000)
    assert float(max(items, key=lambda i: F(i["low"]))["low"]) == pytest.approx(k / 2.5910e14, rel=1e-4)


@pytest.fixture(scope="module")
def gri_totals(gri):
    return collision_total_check.Totals(gri)


def test_gri30_totals_equal_cantera(gri, gri_totals):
    """Every main sum at three temperatures. Cantera's own reactions are grouped by reactants here, without our reader."""
    gas = ct.Solution(str(GRI30))
    ours = {tuple(p.label.split(" + ")): p for p in gri_totals.sums.values()
            if p.kind != collision_total_check.AT_HIGH_PRESSURE}
    for t in (500, 1100, 2000):
        gas.TP = t, ct.one_atm
        theirs = {}
        for reaction, kc in zip(gas.reactions(), gas.equilibrium_constants, strict=True):
            collider = reaction.third_body.name if reaction.third_body else None
            if collider == "M" or hasattr(reaction.rate, "high_rate"):
                continue
            k = reaction.rate(t) * 1000  # m3/kmol = 1000 cm3/mol
            for side, value in ((reaction.reactants, k), (reaction.products, k / kc if reaction.reversible else 0)):
                names = [name for name, count in side.items() for _ in range(int(count))]
                pair = tuple(sorted(names + [collider] * bool(collider)))  # Cantera takes AR out of H+O2+AR=HO2+AR
                if len(pair) == 2 and value:
                    theirs[pair] = theirs.get(pair, 0) + value
        assert theirs.keys() == ours.keys() and len(ours) == 333
        for pair, total in ours.items():
            terms = collision_check.Ratio(total, gri).terms(F(t), F(t))
            k = sum(float(x.a) * exp(float(x.exponent(collision_check.ball(F(t)), collision_check.log_ball(F(t)))))
                    for x in terms)
            assert k == pytest.approx(theirs[pair], rel=1e-9), (pair, t)


def test_gri30_totals_against_the_collision_limit(gri, gri_totals):
    items = collision_total.certificate(gri_totals, FACTORS)["items"]
    for item in items:
        collision_total_check.verify(item, gri_totals.sums["+".join(item["channels"])], gri, FACTORS)
    counts = {kind: [sum(i["class"] == kind and i["verdicts"][str(f)] == "REFUTED" for i in items) for f in FACTORS]
              for kind in collision_total_check.CLASSES}
    assert counts == {"complete": [2, 2, 0, 0], "complete for P -> 0": [0] * 4, "incomplete": [0] * 4,
                      "with high-pressure limits": [1, 0, 0, 0]}
    assert Counter(i["class"] for i in items) == {
        "complete": 297, "complete for P -> 0": 36, "with high-pressure limits": 28}
    assert not any(collision_total.only_in_total(items, gri, FACTORS).values())

    # CH+NO by hand: lines 352-354 have no temperature dependence, sigma and eps are in lines 37 and 105 of the transport
    # file. k_lim falls with T here, so the largest ratio is at 500 K.
    item = next(i for i in items if i["direction"] == "CH + NO")
    kb, na = 1.380649e-23, 6.02214076e23
    x, mu = 500 / (80 * 97.53)**0.5, 13.019 * 30.006 / (13.019 + 30.006) * 1e-3 / na
    omega = 1.16145 * x**-0.14874 + 0.52487 * exp(-0.7732 * x) + 2.16178 * exp(-2.43787 * x)
    limit = na * ((2.75 + 3.621) / 2 * 1e-10)**2 * (8 * 3.141592653589793 * kb * 500 / mu)**0.5 * omega * 1e6
    assert item["channels"] == ["352f", "353f", "354f"] and item["T"] == "500"
    assert float(item["low"]) == pytest.approx((4.1e13 + 1.62e13 + 2.46e13) / limit, rel=1e-4)


def test_llnl_hydrogen_against_the_collision_limit(hydrogen):
    transport = read_transport(cached("h2_v1a_tran.txt").read_text("latin-1"))
    p = collision_check.Problem(hydrogen.mechanism, hydrogen.thermo, transport, F(300), F(2500))
    items = certificate(p, FACTORS)["items"]
    assert len(items) == 28 and all(set(i["verdicts"].values()) == {"VERIFIED"} for i in items)


@one_process
def test_llnl_heptane_against_the_collision_limit(heptane):
    """Only the directions with the largest ratios."""
    transport = read_transport(cached("n_heptane_v3.1_transport.txt").read_text("latin-1"))
    p = collision_check.Problem(heptane.mechanism, heptane.thermo, transport, F(500), F(2000))
    assert (len(p.directions), len(p.excluded)) == (3814, 1830) and p.outside_fit() == []
    for name, t, low in (("247r", 500, 16.655), ("765f", 500, 176.5), ("4194r", 2000, 6.51), ("1589r", 500, 5610)):
        item = certify_ratio(p.directions[name], p, FACTORS)
        assert item["T"] == str(t) and float(item["low"]) == pytest.approx(low, rel=2e-3), name


def test_aramcomech_plog_total_against_the_collision_limit():
    """C4H71-3+CH3O2 has four channels, all PLOG (lines 4786, 4795, 4813, 4822). All numbers here are copied from the
    files: the rates printed for 0.1 atm, and sigma and eps from lines 25 and 300 of the transport file."""
    paths = [cached(name) for name in ("AramcoMech3.0.MECH", "ARAMCOMECH30.THERM", "AramcoMech3.0.TRAN")]
    p = collision_check.load(*paths, F(500), F(2000), duplicates="first")
    total = collision_total_check.Totals(p).sums["4786f+4795f+4813f+4822f"]
    item = collision_total.certify_total(total, p, FACTORS)
    collision_total_check.verify(item, total, p, FACTORS)
    assert (item["class"], item["T"], F(item["P"])) == ("complete", "500", F(1, 10))

    rates = (1.85e6, 0.08, -18331), (2.25e22, -3.18, 1760), (5.75e10, -1.16, -14831), (1.13e22, -3.10, 1516)
    k = [a * 500**n * exp(-e / (1.987204258640832 * 500)) for a, n, e in rates]
    kb, na = 1.380649e-23, 6.02214076e23
    x, mu = 500 / (357.1 * 481.8)**0.5, 55.100 * 47.033 / (55.100 + 47.033) * 1e-3 / na
    omega = 1.16145 * x**-0.14874 + 0.52487 * exp(-0.7732 * x) + 2.16178 * exp(-2.43787 * x)
    limit = na * ((4.72 + 3.626) / 2 * 1e-10)**2 * (8 * 3.141592653589793 * kb * 500 / mu)**0.5 * omega * 1e6
    assert float(item["low"]) == pytest.approx(sum(k) / limit, rel=1e-3)
    assert item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED", "10": "VERIFIED", "100": "VERIFIED"}
    single = certify_ratio(p.directions["4786f"], p, FACTORS)  # the largest channel, just above k_lim by itself
    assert float(single["low"]) == pytest.approx(k[0] / limit, rel=1e-3) and k[0] > limit
    assert not collision_total.only_in_total([item], p, FACTORS)["1"]


def test_jetsurf_2_pentyl():
    """HO2+SXC5H11=>NC5H12+O2 is far above the limit because of a6 of SXC5H11. All numbers here are copied from the
    files: line 2187 of the mechanism, and lines 27, 47, 627 and 635 of the thermo file."""
    paths = [cached(name) for name in ("Mech_JetSurF2.0.txt", "Thermdat.txt", "Trandat.txt")]
    p = collision_check.load(*paths, F(500), F(2000), duplicates="first", skip_unreadable=True)
    assert (len(p.directions), len(p.excluded)) == (3135, 1179) and p.outside_fit() == []
    item = certify_ratio(p.directions["2187r"], p, FACTORS)
    collision_check.verify(item, p.directions["2187r"], p, FACTORS)

    def g(a, t=500):
        return (a[0] * (1 - log(t)) - a[1] * t / 2 - a[2] * t**2 / 6 - a[3] * t**3 / 12 - a[4] * t**4 / 20 + a[5] / t
                - a[6])

    radical = [-.47920683, .57435397e-1, -.48409318e-4, .25387028e-7, -.61655381e-11, .18841402e5, 30.043011]
    pentane = [-.736766122, 6.07200973e-2, -3.57592761e-5, 1.04907042e-8, -1.21487315e-12, -1.98934934e4, 29.5358287]
    ho2 = [4.30179801, -4.74912051e-3, 2.11582891e-5, -2.42763894e-8, 9.29225124e-12, 294.80804, 3.71666245]
    o2 = [3.78245636, -2.99673416e-3, 9.84730201e-6, -9.68129509e-9, 3.24372837e-12, -1063.94356, 3.65767573]
    k = 8e13 * exp(-47590 / 1.987204 / 500 + g(radical) + g(ho2) - g(pentane) - g(o2))
    assert item["T"] == "500" and float(item["low"]) == pytest.approx(k / 2.90277e14, rel=1e-3)
    assert 1e12 < float(item["low"]) < 1.1e12
    # and with a6 of its isomer S2XC5H11 the ratio would be far below 1
    assert k / 2.90277e14 * exp((3407.02366 - .18841402e5) / 500) < 0.1

    # tC4H9+O is above the limit only as a sum: lines 1769 and 1770 have k = 1.8e14 each
    total = collision_total_check.Totals(p).sums["1769f+1770f"]
    item = collision_total.certify_total(total, p, FACTORS)
    collision_total_check.verify(item, total, p, FACTORS)
    assert (item["class"], item["left_out"], item["T"]) == ("complete", [], "500")
    assert float(item["low"]) == pytest.approx(3.6e14 / 2.85295e14, rel=1e-3)
    found = collision_total.only_in_total([item], p, FACTORS)
    assert [len(pairs) for pairs in found.values()] == [1, 0, 0, 0]


def test_dlr_activation_energies_are_in_kilojoules_per_mole():
    """Line 415 of the one file that holds everything: O2+H=OH+O, 2.065E+14 -0.097 62.853, under KJOULES/MOLE."""
    paths = [cached("DLR_Kathrotia2012_c1-c4.txt")] * 3
    p = collision_check.load(*paths, F(500), F(2000))
    direction = next(d for d in p.directions.values() if "415f" in [c.name for c in d.channels])
    (term,) = [x for c, x in zip(direction.channels, collision_check.Ratio(direction, p).terms(F(1000), F(1000)))
               if c.name == "415f"]
    ours = float(term.a) * exp(float(term.exponent(collision_check.ball(F(1000)), collision_check.log_ball(F(1000)))))
    assert ours == pytest.approx(2.065e14 * 1000**-.097 * exp(-62853 / (8.31446261815324 * 1000)), rel=1e-9)
    assert ours == pytest.approx(5.5e10, rel=.01)  # by hand: 2.065e14 * 0.5117 * exp(-7.5595)
