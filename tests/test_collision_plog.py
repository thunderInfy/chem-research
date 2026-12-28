"""The collision limit for PLOG rates, on the made-up species of test_collision.py.

Expected values come from k_lim as written out there and from the interpolation rule, by hand."""
import json
from fractions import Fraction as F
from math import exp, log

import cantera as ct
import pytest
from made_up import mechanism_text, thermo_text
from test_collision import FLAT, TRANSPORT, items, k_lim, problem, run

from chemcert import collision_check as check
from chemcert import mechanism
from chemcert.collision import missed

PEAK = k_lim(1000)
OWN = "9E30 0E0 0E0"  # the numbers on the reaction line itself, which PLOG replaces


def hump(peak):
    """k = peak k_lim at 1000 K, near the maximum of k/k_lim. n and E are the same for all, so rates add by their peaks."""
    return f"{peak * PEAK / (1000**-5 * exp(-5.5)):.12E} -5E0 5500E0"


def plog(equation, *entries, extra="", rate=hump):
    """A reaction with entries (pressure, peak)."""
    return f"{equation} {OWN}\n" + "".join(f"PLOG/{p} {rate(x)}/\n" for p, x in entries) + extra


def one(text, *factors, **more):
    (item,) = items(problem(text, **more), *factors).values()
    return item


def test_above_at_the_middle_pressure_only():
    item = one(plog("A+B=>D2", ("0.1", 0.5), ("1.0", 1.5), ("10.", 0.5)), 1, 2)
    assert (item["class"], item["P"], item["verdicts"]) == ("PLOG", "1.0", {"1": "REFUTED", "2": "VERIFIED"})
    assert 1.5 <= float(F(item["low"])) < 1.51 and 900 < float(F(item["T"])) < 1100
    assert list(item["nodes"]) == ["0.1", "1.0", "10."] and item["positive"] == item["not_positive"] == {}
    below = one(plog("A+B=>D2", ("0.1", 0.5), ("10.", 0.5)), 1)
    assert below["verdicts"] == {"1": "VERIFIED"}


def test_above_in_the_reverse_only():
    """h/RT of C is 1000/T above that of A and B, so kr = kf exp(2000/T), largest at 300 K. k_lim of C+C has the factor
    1/2."""
    text = plog("A+B=C+C", ("1", 0.1), ("10", 0.5), rate=lambda x: f"{x * PEAK:.12E} 0E0 0E0")
    warm = [2.5, 0, 0, 0, 0, 1000, 0]
    found = items(problem(text, C=("H   1", warm, warm)), 1)
    assert found["8f"]["verdicts"] == {"1": "VERIFIED"}
    assert found["8r"]["verdicts"] == {"1": "REFUTED"} and found["8r"]["P"] == "10" and found["8r"]["T"] == "300"
    assert float(F(found["8r"]["low"])) == pytest.approx(0.5 * PEAK * exp(2000 / 300) / (k_lim(300) / 2), rel=1e-5)


def test_two_duplicates_above_only_together():
    line = plog("A+B=>D2", ("1", 0.1), ("10", 0.7), extra="DUPLICATE\n")
    assert one(line, 1)["verdicts"] == {"1": "VERIFIED"}
    both = one(line + line, 1, 2)
    assert len(both["channels"]) == 2 and both["P"] == "10" and both["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"}
    assert 1.4 <= float(F(both["low"])) < 1.41


def test_merged_grid():
    """At 10 atm the first line, which prints 1 and 100 atm only, has sqrt(0.1 * 0.9) = 0.3. With 0.9 that makes 1.2; the
    sums at 1 and 100 atm are 0.2 and 0.95."""
    text = (plog("A+B=>D2", ("1", 0.1), ("100", 0.9), extra="DUPLICATE\n")
            + plog("A+B=>D2", ("1", 0.1), ("10", 0.9), ("1E2", 0.05), extra="DUPLICATE\n"))
    item = one(text, 1, 2)
    assert item["P"] == "10" and item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"}
    assert 1.2 <= float(F(item["low"])) < 1.21
    assert list(item["nodes"]) == ["1", "10", "100"]  # 100 and 1E2 are one pressure
    # The sum between two pressures of the merged grid stays below the larger end
    p = problem(text)
    (direction,) = p.directions.values()
    for k in range(41):
        pressure = F(1, 2) * F(3, 2)**k if k < 15 else F(k)
        at, exact = direction.at_pressure(pressure)
        assert exact and float(check.Ratio(at, p).at(F(item["T"]))) <= log(1.2001 * float(F(item["low"])) / 1.2)


def test_interpolation_against_cantera():
    """The rates of one line at, between and beyond its pressures, with different n and E."""
    lines = [("0.1", "2.0E12 0.3 1200.0"), ("1.0", "5.0E13 -0.2 2500.0"), ("20.", "3.0E15 -0.7 4100.0")]
    text = f"A+B=>D2 {OWN}\n" + "".join(f"PLOG/{p} {rate}/\n" for p, rate in lines)
    p = problem(text)
    (direction,) = p.directions.values()
    rates = [(float(pressure) * ct.one_atm, ct.ArrheniusRate(float(a) / 1e3, float(n), float(e) * ct.gas_constant))
             for pressure, (a, n, e) in ((x, y.split()) for x, y in lines)]
    theirs = ct.Reaction(equation="H + O => OH", rate=ct.PlogRate(rates))
    gas = ct.Solution(thermo="ideal-gas", kinetics="gas", reactions=[theirs],
                      species=[s for s in ct.Species.list_from_file("h2o2.yaml") if s.name in ("H", "O", "OH")])
    for t in (500, 1000, 2000):
        for pressure in ("0.01", "0.1", "0.3", "1", "7", "20", "100"):
            gas.TP = t, float(pressure) * ct.one_atm
            (term,) = check.Ratio(direction.at_pressure(F(pressure))[0], p).terms(F(t), F(t))
            ours = float(term.a * term.exponent(check.ball(F(t)), check.log_ball(F(t))).exp())
            assert ours == pytest.approx(gas.forward_rate_constants[0] * 1e3, rel=1e-11)


def test_entries_at_one_pressure_are_summed_first():
    """2 - 0.5 = 1.5 at 1 atm. The negative A leaves the sign open, so the item proves the sum positive."""
    item = one(plog("A+B=>D2", ("1", 2), ("1.0", -0.5), ("10", 0.5)), 1, 2)
    assert item["P"] == "1" and list(item["verdicts"].values()) == ["REFUTED", "VERIFIED"]
    assert 1.5 <= float(F(item["low"])) < 1.51 and list(item["positive"]) == ["8f 1"] and item["not_positive"] == {}


def test_a_sum_that_is_not_positive():
    """1 - 2 exp(-1000/T) is negative above 1000/ln 2 = 1442.7 K. No upper bound then holds between the pressures, but a
    printed rate above the limit is still one."""
    def rate(x):
        return x if isinstance(x, str) else f"{x * PEAK:.12E} 0E0 0E0"
    entries = ("10", 0.01), ("10", f"{-0.02 * PEAK:.12E} 0E0 1000E0")
    item = one(plog("A+B=>D2", ("1", 0.01), *entries, rate=rate), 1)
    assert item["verdicts"] == {"1": "UNKNOWN"} and item["high"] is None and item["nodes"] is None
    ((name, t),) = item["not_positive"].items()
    assert name == "8f 10" and F(t) > F("1442.6")
    item = one(plog("A+B=>D2", ("1", 3), *entries, rate=rate), 1, 100)
    assert item["P"] == "1" and item["verdicts"] == {"1": "REFUTED", "100": "UNKNOWN"}
    # Below 1442 K the same line is positive, and everything is bounded
    item = one(plog("A+B=>D2", ("1", 0.01), *entries, rate=rate), 1, last=1440)
    assert item["verdicts"] == {"1": "VERIFIED"} and list(item["positive"]) == ["8f 10"]


def test_sums_between_two_pressures_are_bounded_from_above_only():
    """The first line has 0.2 at 1 atm and 1.8 at 100 atm, as sums of two. At 10 atm that is 0.6, but the bound used is
    their mean, 1.0. With 0.9 from the second line the bound is 1.9, although the sum is 1.5."""
    text = (plog("A+B=>D2", ("1", 0.1), ("1", 0.1), ("100", 0.9), ("100", 0.9), extra="DUPLICATE\n")
            + plog("A+B=>D2", ("1", 0.01), ("10", 0.9), ("100", 0.01), extra="DUPLICATE\n"))
    item = one(text, 1, F("1.85"), 2)
    assert item["P"] == "100" and list(item["verdicts"].values()) == ["REFUTED", "UNKNOWN", "VERIFIED"]


def test_what_a_test_at_a_few_temperatures_misses():
    p = problem(plog("A+B=>D2", ("0.1", 0.5), ("1.0", 1.5), ("10.", 0.5)))
    found = list(items(p, 1).values())
    assert missed(found, p, [F(300), F(3000)]) == {"1": ["8f"]} and missed(found, p, [F(900)]) == {}


@pytest.mark.parametrize("entries, extra, reason", [
    ([("1", 1)], "", mechanism.PLOG_ONE),
    ([("1", 1), ("1.0", 1)], "", mechanism.PLOG_ONE),
    ([("10", 1), ("1", 1)], "", mechanism.PLOG_ORDER),
    ([("0", 1), ("1", 1)], "", mechanism.PLOG_UNREADABLE),
    ([("-1", 1), ("1", 1)], "", mechanism.PLOG_UNREADABLE),
    ([("1", 1), ("x", 1)], "", mechanism.PLOG_UNREADABLE),
    ([("1", 1)], "PLOG/2 1E0 0E0/\n", mechanism.PLOG_UNREADABLE),
    ([("1", 1)], "PLOG/2 1E0 0E0 0E0 0E0/\n", mechanism.PLOG_UNREADABLE),
    ([("1", 1), ("2", 1)], "REV/1E0 0E0 0E0/\n", check.PLOG_MIXED),
])
def test_what_is_not_tested(entries, extra, reason):
    p = problem(plog("A+B=C+C", *entries, extra=extra))
    assert not p.directions and {r for *_, r in p.excluded} == {reason}


# --- Certificates ---

@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """8f: above F = 1 at 1.0 atm only. 13f: a sum shown to be positive. 17f: one that is not."""
    folder = tmp_path_factory.mktemp("plog")
    text = (plog("A+B=>D2", ("0.1", 0.5), ("1.0", 1.5), ("10.", 0.5)) + plog("A+B=>C+C", ("1", 0.5), ("1", -0.1), ("10", 0.5))
            + plog("A+A=>D2", ("1", 0.1), ("1", -0.2), ("10", 0.1)))
    contents = {"mech.txt": mechanism_text(text), "therm.txt": thermo_text(C=("H   1", FLAT, FLAT)), "tran.txt": TRANSPORT}
    for name, content in contents.items():
        (folder / name).write_text(content)
    return [folder / name for name in contents]


@pytest.fixture(scope="module")
def written(files):
    out = files[0].with_name("certificate.json")
    done = run("chemcert", "collision", *files, "--range", 300, 3000, "--factor", 1, 2, "--out", out)
    assert done.returncode == 0, done.stderr
    assert "<= 0 at T" in done.stdout and "not every printed rate is shown to be positive" in done.stdout
    return out


def test_checker_accepts(files, written):
    accepted, problems, _ = check.check_file(written, *files)
    assert not problems and [i["channels"] for i in accepted] == [["8f"], ["12f"], ["16f"]]


TAMPERING = {
    "another printed pressure": (0, lambda i: i.update(P="0.1"), "does not reach the lower bound"),
    "a pressure that is not printed": (0, lambda i: i.update(P="2.0"), "not a printed pressure"),
    "k too large": (0, lambda i: i.update(low="16e-1", high="17e-1"), "does not reach the lower bound"),
    "high too small": (0, lambda i: i.update(low="1", high="14e-1"), "upper bound is not proved"),
    "a pressure left out": (0, lambda i: i["nodes"].pop("1.0"), "the pressures are not the printed ones"),
    "a pressure added": (0, lambda i: i["nodes"].update({"2.0": ["300", "3000"]}), "the pressures are not the printed ones"),
    "a gap at one pressure": (0, lambda i: i["nodes"]["10."].pop(), "the pieces miss the range"),
    "verdict without an upper bound": (0, lambda i: i.update(high=None, nodes=None), "do not follow"),
    "sign not shown": (1, lambda i: i["positive"].clear(), "not shown that every rate is positive"),
    "sign with a gap": (1, lambda i: i["positive"]["12f 1"].pop(), "the pieces miss the range"),
    "sign of a positive sum": (1, lambda i: i["not_positive"].update({"12f 1": "1000"}), "not shown to be <= 0"),
    "sign of a negative sum": (2, lambda i: i["positive"].update({"16f 1": ["300", "3000"]}), "positive sum is not proved"),
    "bound without the sign": (2, lambda i: i.update(high="1", nodes={p: ["300", "3000"] for p in ("1", "10")}),
                               "not shown that every rate is positive"),
    "class": (0, lambda i: i.update({"class": "forward"}), "wrong direction or class"),
    "no pressure": (0, lambda i: i.pop("P"), ""),
}


@pytest.mark.parametrize("name", TAMPERING)
def test_altered_certificates_are_rejected(name, files, written, tmp_path):
    number, alter, complaint = TAMPERING[name]
    cert = json.loads(written.read_text())
    alter(cert["items"][number])
    path = tmp_path / "altered.json"
    path.write_text(json.dumps(cert))
    _, problems, _ = check.check_file(path, *files)
    assert problems and any(complaint in text for text in problems), problems
