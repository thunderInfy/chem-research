"""PLOG lines in the sums over all reactions of A + B, on the made-up species of test_collision.py.

Every rate has the same n and E (hump), so rates add by their peaks in units of k_lim(1000 K), which test_collision.py
writes out. The expected values are sums of these peaks, and of interpolated ones, by hand."""
import json
from fractions import Fraction as F
from math import sqrt

import pytest
from made_up import mechanism_text, thermo_text
from test_collision import TRANSPORT, problem, run
from test_collision_plog import hump, plog
from test_collision_total import items

from chemcert import collision_total_check as check
from chemcert import mechanism
from chemcert.collision import missed
from chemcert.collision_total import only_in_total, shares

MAIN, HIGH = ("A + B", check.LOW_DENSITY), ("A + B", check.AT_HIGH_PRESSURE)


def totals(text, first=300, last=3000):
    return check.Totals(problem(text, first, last))


def one(sums, *factors):
    (item,) = items(sums, *factors).values()
    return item


def falloff(peak):
    return f"A+B(+M)=>D2(+M) {hump(peak)}\nLOW/1E16 0E0 0E0/\n"


def low(item):
    return float(F(item["low"]))


# --- Every pressure ---

INNER = plog("A+B=>D2", ("0.1", 0.1), ("1.0", 0.7), ("10.", 0.1)) + f"A+B=>C+C {hump(0.5)}\n"


def test_above_at_an_inner_pressure_only_and_only_as_a_sum():
    """0.7 + 0.5 = 1.2 at 1 atm; 0.6 at the ends; no channel above 0.7."""
    sums = totals(INNER)
    item = one(sums, 1, 2)
    assert (item["channels"], item["class"], item["P"]) == (["8f", "12f"], check.COMPLETE, "1.0")
    assert item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"} and 1.2 <= low(item) < 1.21
    assert list(item["nodes"]) == ["0.1", "1.0", "10."]
    ((total, singles),) = only_in_total([item], sums.problem, [F(1)])["1"]
    assert total is item and [s["verdicts"]["1"] for s in singles] == ["VERIFIED", "VERIFIED"]
    for pressure, first in (("0.1", 0.1), ("1.0", 0.7), ("10.", 0.1)):
        assert dict(shares(sums.sums["8f+12f"], sums.problem, F(1000), pressure)) == pytest.approx(
            {"8f": first, "12f": 0.5}, rel=1e-9)
    assert missed([item], sums.problem, [F(300), F(3000)], sums.sums) == {"1": ["8f+12f"]}
    ends = plog("A+B=>D2", ("0.1", 0.1), ("10.", 0.1)) + f"A+B=>C+C {hump(0.5)}\n"
    assert one(totals(ends), 1)["verdicts"] == {"1": "VERIFIED"}


def test_lines_with_different_pressures():
    """At 10 atm the first line has sqrt(0.1 * 0.9) = 0.3, and 0.3 + 0.9 = 1.2. The sums are 0.2 at 1 atm and 0.95 at 100."""
    sums = totals(plog("A+B=>D2", ("1", 0.1), ("100", 0.9)) + plog("A+B=>C+C", ("1", 0.1), ("10", 0.9), ("1E2", 0.05)))
    item = one(sums, 1, 2)
    assert item["P"] == "10" and item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"} and 1.2 <= low(item) < 1.21
    assert list(item["nodes"]) == ["1", "10", "100"]
    assert dict(shares(sums.sums["8f+11f"], sums.problem, F(1000), "10")) == pytest.approx(
        {"8f": sqrt(0.1 * 0.9), "11f": 0.9}, rel=1e-9)
    assert len(only_in_total([item], sums.problem, [F(1)])["1"]) == 1


def test_a_line_keeps_its_last_rate_beyond_its_pressures():
    """0.6 from 2 atm on, and 0.6 at 50 atm only: together 1.2 at 50 atm."""
    sums = totals(plog("A+B=>D2", ("1", 0.1), ("2", 0.6)) + plog("A+B=>C+C", ("5", 0.1), ("50", 0.6)))
    item = one(sums, 1)
    assert item["P"] == "50" and item["verdicts"] == {"1": "REFUTED"} and 1.2 <= low(item) < 1.21


def test_several_rates_at_one_pressure_count_as_one_share():
    sums = totals(plog("A+B=>D2", ("1", 0.1), ("10", 0.3), ("10", 0.4)) + f"A+B=>C+C {hump(0.5)}\n")
    assert one(sums, 1)["P"] == "10"
    assert dict(shares(sums.sums["8f+12f"], sums.problem, F(1000), "10")) == pytest.approx({"8f": 0.7, "12f": 0.5})


# --- What is left out ---

def test_refuted_at_a_high_pressure_only_says_nothing_about_low_density():
    """0.5 + 0.1 at the lowest pressure, where falloff vanishes; 0.5 + 0.7 at the highest."""
    plain = f"A+B=>C+C {hump(0.5)}\n"
    sums = totals(plog("A+B=>D2", ("1", 0.1), ("10", 0.7)) + plain + "A+B+M=>D2+M 1E16 0E0 0E0\n")
    item = one(sums, 1)
    assert (item["class"], item["P"], item["verdicts"]) == (check.LOW_DENSITY, "10", {"1": "REFUTED"})
    assert item["refuted_extends"] is True
    pair = sums.sums["8f+11f"]
    assert sum(x for _, x in shares(pair, sums.problem, F(1000), "1")) == pytest.approx(0.6)
    # The limit [M] -> 0 on its own: the PLOG line has its first rate
    limit = f"A+B=>D2 {hump(0.1)}\n" + plain
    assert one(totals(limit), 1)["verdicts"] == {"1": "VERIFIED"}
    meaning = check.MEANING[check.LOW_DENSITY]
    assert "nothing about the limit unless P is the lowest pressure" in meaning
    falling = plog("A+B=>D2", ("1", 0.7), ("10", 0.1)) + plain + "A+B+M=>D2+M 1E16 0E0 0E0\n"
    assert one(totals(falling), 1)["P"] == "1"


def test_high_pressure_limits_take_the_highest_pressure_only():
    """kinf has 0.5. The PLOG line has 0.9 at 1 atm and 0.1 at 10 atm: 0.6 with kinf and the last PLOG rate, and 1.4 is no state."""
    found = items(totals(plog("A+B=>C+C", ("1", 0.9), ("10", 0.1)) + falloff(0.5)), 1)
    high = found[HIGH]
    assert (high["P"], list(high["nodes"]), high["verdicts"]) == ("10", ["10"], {"1": "VERIFIED"})
    assert low(high) == pytest.approx(0.6, rel=0.02) and low(high) < 0.61
    assert found[MAIN]["P"] == "1" and found[MAIN]["verdicts"] == {"1": "VERIFIED"}
    found = items(totals(plog("A+B=>C+C", ("1", 0.1), ("10", 0.9)) + falloff(0.5)), 1)
    assert found[HIGH]["verdicts"] == {"1": "REFUTED"} and found[MAIN]["verdicts"] == {"1": "VERIFIED"}


def test_high_pressure_limits_with_two_pressure_lists():
    """The last rates are at 10 and at 100 atm: 0.4 + 0.3 + 0.5 = 1.2. At 10 atm the second line has more, 0.9."""
    text = plog("A+B=>C+C", ("1", 0.1), ("10", 0.4)) + plog("B+A=>C+C", ("10", 0.9), ("100", 0.3)) + falloff(0.5)
    high = items(totals(text), 1, F("1.5"))[HIGH]
    assert high["P"] == "100" and high["verdicts"] == {"1": "REFUTED", "3/2": "VERIFIED"} and 1.2 <= low(high) < 1.21


@pytest.mark.parametrize("a", [0.1, -0.1])
def test_a_plog_line_that_stays_left_out(a):
    """With one pressure the line has no defined rate at another one, so the refutation does not extend, whatever its sign."""
    sums = totals(INNER + plog("A+B=>D2", ("1", a)))
    item = one(sums, 1)
    assert (item["class"], item["P"], item["verdicts"]) == (check.INCOMPLETE, "1.0", {"1": "REFUTED"})
    assert item["left_out"] == [["13f", "A+B=>D2", mechanism.PLOG_ONE]] and item["refuted_extends"] is False


def test_a_pair_with_plog_lines_only_has_a_sum():
    sums = totals(plog("A+B=>D2", ("1", 0.1), ("10", 0.7)))
    assert sums.only_left_out == [] and one(sums, 1)["class"] == check.COMPLETE


# --- Negative A ---

def test_negative_plain_rates_do_not_disturb_the_bound():
    """0.9 - 0.4 is constant in P. With 0.7 at 10 atm the sum is 1.2, and nothing about signs has to be shown."""
    plain = f"A+B=>C+C {hump(0.9)}\nDUPLICATE\nA+B=>C+C {hump(-0.4)}\nDUPLICATE\n"
    sums = totals(plog("A+B=>D2", ("1", 0.1), ("10", 0.7)) + plain)
    item = one(sums, 1, 2)
    assert item["P"] == "10" and item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"} and 1.2 <= low(item) < 1.21
    assert item["positive"] == item["not_positive"] == {}
    pair, at_most = sums.sums["8f+11f+13f"], 1.2 * (1 + 1e-9)
    for k in range(1, 40):
        between, exact = pair.at_pressure(F(k, 4))
        k_over_limit = float(check.single.Ratio(between, sums.problem).at(F(1000)).exp())
        assert exact and k_over_limit <= at_most


def test_negative_plog_entry_in_a_positive_sum():
    """0.9 - 0.2 at 1 atm, with 0.5 from the other line."""
    item = one(totals(plog("A+B=>D2", ("1", 0.9), ("1", -0.2), ("10", 0.1)) + f"A+B=>C+C {hump(0.5)}\n"), 1, 2)
    assert item["P"] == "1" and item["verdicts"] == {"1": "REFUTED", "2": "VERIFIED"} and 1.2 <= low(item) < 1.21
    assert list(item["positive"]) == ["8f 1"] and item["not_positive"] == {}


NEGATIVE = plog("A+B=>D2", ("1", 0.1), ("1", -0.2), ("10", 0.1)) + f"A+B=>C+C {hump(0.5)}\n"


def test_negative_plog_sum_is_unknown():
    """The other line keeps every total positive, but the interpolation of the PLOG line has no meaning."""
    item = one(totals(NEGATIVE), 1)
    assert item["verdicts"] == {"1": "UNKNOWN"} and item["high"] is None and list(item["not_positive"]) == ["8f 1"]


def test_negative_plog_sum_does_not_matter_for_the_high_pressure_limit():
    """The negative sum is at 1 atm; at 10 atm, the last pressure, the rates are 0.1 + 0.5 + 0.3."""
    found = items(totals(NEGATIVE + falloff(0.3)), 1)
    high = found[HIGH]
    assert found[MAIN]["verdicts"] == {"1": "UNKNOWN"}
    assert high["verdicts"] == {"1": "VERIFIED"} and high["positive"] == high["not_positive"] == {}
    assert low(high) == pytest.approx(0.9, rel=0.02)


# --- REFUTED only in total ---

def test_a_direction_above_the_limit_at_another_pressure_counts():
    """The PLOG line alone is above at 1 atm. The sum with kinf is 0.6 + 0.6, with no direction above there, but
    "no single direction is REFUTED" would be false."""
    sums = totals(plog("A+B=>C+C", ("1", 1.5), ("10", 0.6)) + falloff(0.6))
    found = items(sums, 1)
    assert found[HIGH]["verdicts"] == {"1": "REFUTED"}
    assert only_in_total(list(found.values()), sums.problem, [F(1)]) == {"1": []}


# --- The command and its certificates ---

@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """A + B: INNER with a falloff line, so two sums. A + A: a PLOG sum that is not positive, so UNKNOWN."""
    folder = tmp_path_factory.mktemp("total_plog")
    text = INNER + falloff(0.1) + plog("A+A=>D2", ("1", 0.1), ("1", -0.2), ("10", 0.1))
    contents = {"mech.txt": mechanism_text(text), "therm.txt": thermo_text(), "tran.txt": TRANSPORT}
    for name, content in contents.items():
        (folder / name).write_text(content)
    return [folder / name for name in contents]


@pytest.fixture(scope="module")
def written(files):
    out = files[0].with_name("certificate.json")
    done = run("chemcert", "collision", *files, "--range", 300, 3000, "--factor", 1, 2, "--total", "--out", out)
    assert done.returncode == 0, done.stderr
    for text in ("A + B [complete for [M] -> 0]: at least 1.2", " K, 1.0 atm, within digits", "8f: A+B=>D2",
                 "UNKNOWN at F = 1: A + A [complete]: not every printed PLOG rate is shown to be positive"):
        assert text in done.stdout, text
    return out


def test_checker_accepts(files, written):
    accepted, problems, _ = check.check_file(written, *files)
    assert not problems and [(i["channels"], i["class"], i["P"]) for i in accepted] == [
        (["8f", "12f"], check.LOW_DENSITY, "1.0"), (["8f", "12f", "13f"], check.AT_HIGH_PRESSURE, "10."),
        (["15f"], check.COMPLETE, "10")]


TAMPERING = {
    "another printed pressure": (0, lambda i: i.update(P="10."), "does not reach the lower bound"),
    "a pressure that is not printed": (0, lambda i: i.update(P="2.0"), "not a printed pressure"),
    "a merged pressure dropped": (0, lambda i: i["nodes"].pop("1.0"), "the pressures are not the printed ones"),
    "the PLOG channel dropped": (0, lambda i: i.update(channels=["12f"]), "not a direction that is tested"),
    "the plain channel dropped": (0, lambda i: i.update(channels=["8f"]), "not a direction that is tested"),
    "high too small": (0, lambda i: i.update(low="1", high="11e-1"), "upper bound is not proved"),
    "no pressure": (0, lambda i: i.pop("P"), ""),
    "a lower pressure in a sum with kinf": (1, lambda i: i.update(P="1.0"), "not a printed pressure"),
    "all pressures in a sum with kinf": (1, lambda i: i["nodes"].update({"1.0": i["nodes"]["10."]}),
                                        "the pressures are not the printed ones"),
    "sign of a negative sum": (2, lambda i: i.update(high="1", not_positive={}, nodes={p: ["300", "3000"] for p in ("1", "10")}),
                               "not shown that every rate is positive")}


@pytest.mark.parametrize("name", TAMPERING)
def test_altered_certificates_are_rejected(name, files, written, tmp_path):
    number, alter, complaint = TAMPERING[name]
    cert = json.loads(written.read_text())
    alter(cert["items"][number])
    path = tmp_path / "altered.json"
    path.write_text(json.dumps(cert))
    _, problems, _ = check.check_file(path, *files)
    assert problems and any(complaint in text for text in problems), problems
