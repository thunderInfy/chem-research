"""experiments/priorart2: the rule of Yalamanchi et al. (2020) as we implemented it, on a hand-made mechanism."""
import json
import sys
from fractions import Fraction as F
from math import exp, pi, sqrt
from pathlib import Path

import pytest
from made_up import mechanism_text, thermo_text

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "priorart2"))
import their_method  # noqa: E402

from chemcert import collision, collision_check  # noqa: E402

TRANSPORT = "\n".join(f"{name} 1 100.0 3.0 0.0 0.0 1.0" for name in ("A", "B", "C", "D2"))


def limit_at(t):
    """k_lim of two H atoms with eps = 100 K and sigma = 3 Angstrom, written out again. No factor 1/2."""
    x = t / 100
    omega = 1.16145 * x**-0.14874 + 0.52487 * exp(-0.7732 * x) + 2.16178 * exp(-2.43787 * x)
    return 6.02214076e23 * 9e-20 * sqrt(8 * pi * 1.380649e-23 * t / (0.504e-3 / 6.02214076e23)) * omega * 1e6


@pytest.fixture
def made(tmp_path):
    """reactions -> (problem on 300-2500 K, their findings, comparison with the REFUTED directions of our own search)"""
    def make(reactions, **thermo):
        files = [tmp_path / name for name in ("mech", "therm", "tran")]
        for path, text in zip(files, (mechanism_text(reactions), thermo_text(**thermo), TRANSPORT)):
            path.write_text(text, encoding="utf-8")
        out = tmp_path / "certificate.json"
        assert not collision.main([*map(str, files), "--range", "300", "2500", "--factor", "1", "--out", str(out)])
        accepted, problems, problem = collision_check.check_file(out, *files)
        assert accepted and not problems, problems
        items = [i for i in json.loads(out.read_text(encoding="utf-8"))["items"] if i["verdicts"]["1"] == "REFUTED"]
        ways = their_method.directions(problem)
        theirs = their_method.screen(ways)
        return ways, theirs, their_method.compare(theirs, ways, items, problem)
    return make


def test_limit():
    assert their_method.limit(3.0, 100.0, 0.504, 700.0) == pytest.approx(limit_at(700.0), rel=1e-9)
    assert list(their_method.GRID)[::34] == [300, 2000] and len(their_method.GRID) == 35


def test_missing_half_changes_the_answer(made):
    """k is 0.7 of their limit at 300 K, where k/k_lim is largest. For A + A our limit is half of theirs."""
    a = 0.7 * limit_at(300.0)
    ways, theirs, rows = made(f"A+A=>D2 {a:.6E} 0 0\nA+B=>D2 {a:.6E} 0 0")
    assert ways["8f"].reactants == ["A", "A"] and ways["9f"].reactants == ["A", "B"]
    assert [ways[n].ratio(300.0) for n in ("8f", "9f")] == pytest.approx([0.7, 0.7], rel=1e-5)
    assert not theirs and not rows["both"] and not rows["only theirs"]
    (row,) = rows["only ours"]
    assert row["channels"] == ["8f"] and row["reason"] == their_method.HALF
    assert float(F(row["certified"])) == pytest.approx(1.4, rel=1e-4)


def test_other_reasons(made):
    """Duplicate lines are tested one by one, and nothing above 2000 K is seen. A plain excess is in both lists."""
    a = 0.7 * limit_at(300.0)
    hot = 0.98 * limit_at(2000.0) / 2000**2
    _, theirs, rows = made(f"A+B=>D2 {a:.6E} 0 0\nDUPLICATE\nA+B=>D2 {a:.6E} 0 0\nDUPLICATE\n"
                           f"A+C=>D2 {hot:.6E} 2 0\nB+C=>D2 {3 * a:.6E} 0 0")
    assert list(theirs) == ["13f"] and [row["channels"] for row in rows["both"]] == [["13f"]]
    assert theirs["13f"][300][0] == pytest.approx(2.1, rel=1e-5)
    assert {tuple(row["channels"]): row["reason"] for row in rows["only ours"]} == {
        ("8f", "10f"): their_method.SUM, ("12f",): their_method.OUTSIDE}
    assert not rows["only theirs"]


def test_reverse_falloff_and_plog(made):
    """The reverse is kf/Kc: D2 = A + B with kf = 1/s and G/RT = 2.5 (1 - ln T) for each species. (+M)
    has its high-pressure limit, a PLOG line its printed pressures. The reverse of an irreversible line and lines with a
    third body are not screened."""
    a = limit_at(300.0)
    ways, theirs, _ = made(f"D2=A+B 1.0 0 0\nA+B(+M)=>D2(+M) {2 * a:.6E} 0 0\nLOW / 1.0 0 0 /\n"
                           f"A+B+M=>D2+M {a:.6E} 0 0\n"
                           f"A+C=>D2 1.0 0 0\nPLOG / 0.1 {a / 2:.6E} 0 0 /\nPLOG / 10 {3 * a:.6E} 0 0 /")
    assert list(ways) == ["8r", "9f", "12f"]
    kc = 900**2.5 * exp(-2.5) * 101325 / (8.31446261815324 * 900) * 1e-6
    assert ways["8r"].ratio(900.0) == pytest.approx(1 / kc / limit_at(900.0), rel=1e-9)
    assert {n: x[300] for n, x in theirs.items()} == {
        "9f": (pytest.approx(2, rel=1e-5), None), "12f": (pytest.approx(3, rel=1e-5), 10.0)}


def test_stored_results():
    """Every difference has a reason, and the counts add up."""
    for key in ("aramco", "ffcm1"):
        stored = json.loads((their_method.RESULTS / f"{key}.json").read_text(encoding="utf-8"))
        certified = json.loads((their_method.CERTIFIED / f"{key}.json").read_text(encoding="utf-8"))["collision"]
        assert stored["the same list with a standard pressure of 1 bar"] is True
        for name in their_method.RANGES:
            rows = stored[name]
            refuted = [item for item in certified[name]["exceeding"] if item["verdicts"]["1"] == "REFUTED"]
            assert rows["certified"] == len(refuted) == len(rows["both"]) + len(rows["only ours"])
            listed = [n for side in ("both", "only theirs") for r in rows[side] for n in r["channels"]]
            assert sorted(listed) == sorted(n for r in stored["exceeding"] for n in r["channels"])
            assert not any("not explained" in r["reason"] for side in ("only theirs", "only ours") for r in rows[side])
