"""experiments/vign1/left_out.py: the 120 reactions in two groups, and section 5 of notes/reduction-error.md against left_out.json.
No delay is computed here."""
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments" / "vign1"
before = set(sys.modules)
hidden = {name: sys.modules.pop(name) for name in ("check", "reactor", "search", "growth", "scaling", "compare") if name in sys.modules}
sys.path.insert(0, str(HERE))
try:
    import left_out as program
finally:  # other experiments also have a module `check`
    sys.path.remove(str(HERE))
    for name in set(sys.modules) - before | set(hidden):
        if str(HERE) in str(getattr(sys.modules.get(name), "__file__", "")):
            del sys.modules[name]
    sys.modules.update(hidden)

RESULT = json.loads((HERE / "left_out.json").read_text())
NOTE = (ROOT / "notes" / "reduction-error.md").read_text()
SECTION = NOTE[NOTE.index("\n## 5. "):]
GROUPS = {e: set(g["left out"]) for e, g in RESULT["groups"].items()}
REACTIONS = {int(k): v for k, v in RESULT["reactions"].items()}


def cells(values):
    return " | ".join(f"{v:+.3e}" for v in values)


def test_the_two_groups():
    assert len(GROUPS["N"]) == 106 and len(GROUPS["C"]) == 14 and not GROUPS["N"] & GROUPS["C"]
    assert GROUPS["N"] | GROUPS["C"] == set(REACTIONS) and len(REACTIONS) == 120


@pytest.mark.skipif(not all(p.exists() for p in program.GRI30), reason="mechanism not downloaded")
def test_the_groups_and_rules_are_those_of_the_mechanism():
    """By the rule of the checker, and by the names: only species with N have an N in their name, and only two species have three C."""
    gas, left, most = program.read()
    assert {e: left({e: n}) for e, n in program.RULE.items()} == GROUPS and left(program.RULE) == set(REACTIONS)
    by_name = {"N": set(), "C": set()}
    for k, r in enumerate(gas.reactions(), 1):
        changed = {s for s in {*r.reactants, *r.products} if r.reactants.get(s, 0) != r.products.get(s, 0)}
        by_name["N"] |= {k} if any("N" in s for s in changed) else set()
        by_name["C"] |= {k} if changed & {"C3H7", "C3H8"} else set()
    assert by_name == GROUPS
    assert all(gas.reaction(k - 1).equation == r["equation"] for k, r in REACTIONS.items())
    found = program.rules(left, most, frozenset(REACTIONS))
    assert sorted(map(len, found)) == [x["left out"] for x in RESULT["rules"]]
    assert all(len(left(x["rule"])) == x["left out"] for x in RESULT["rules"])


def test_the_results_fit_together():
    for way in "left out of the full", "put back":
        for case, total in enumerate(RESULT["sum of single shifts"][way]):
            assert total == pytest.approx(sum(r[way][case] for r in REACTIONS.values()), abs=1e-15)
    (step,) = RESULT["repair"]
    assert step["put back"] == next(iter(REACTIONS)) == 312
    assert all(d + shift == pytest.approx(new, abs=1e-15) for d, shift, new in zip(RESULT["d"], REACTIONS[312]["put back"], step["d"]))
    assert max(map(abs, step["d"])) <= program.LIMIT < max(map(abs, RESULT["d"]))
    one_is_enough = [k for k, r in REACTIONS.items() if all(abs(d + s) <= program.LIMIT for d, s in zip(RESULT["d"], r["put back"]))]
    assert one_is_enough == [312]
    for ours, printed in zip(RESULT["d at the tightest tolerances"], re.findall(r"^\| \d \| \S+ \| (-\S+) \| (?:REFUTED|VERIFIED) \|$", NOTE, re.M), strict=True):
        assert abs(ours - float(printed)) < 1e-10


def rows():
    """The rows of the tables in section 5, from the results."""
    d, groups, sums = RESULT["d"], RESULT["groups"], RESULT["sum of single shifts"]
    yield f"| the 106 that change a species with N | {cells(groups['N']['d'])} |"
    yield f"| the 14 that change C3H7 or C3H8 | {cells(groups['C']['d'])} |"
    yield f"| sum of these two | {cells(a + b for a, b in zip(groups['N']['d'], groups['C']['d']))} |"
    yield f"| all 120, d | {cells(d)} |"
    yield f"| d minus the sum | {cells(x - a - b for x, a, b in zip(d, groups['N']['d'], groups['C']['d']))} |"
    for k in SHOWN:
        r = REACTIONS[k]
        yield f"| {k} | `{r['equation']}` | {cells(r['left out of the full'])} | {cells(r['put back'])} |"
    for way in "left out of the full", "put back":
        yield f"| {way} | {cells(sums[way])} | {cells(x - s if way != 'put back' else -x - s for x, s in zip(d, sums[way]))} |"
    yield f"| none | {cells(d)} |"
    yield f"| 312 | {cells(RESULT['repair'][0]['d'])} |"
    for x in RESULT["rules"]:
        yield f"| `{json.dumps(x['rule'])}` | {x['left out']} | {cells(x['d'])} | {'yes' if max(map(abs, x['d'])) <= program.LIMIT else 'no'} |"
    for case, runs in enumerate(zip(RESULT["progress"]["full"], RESULT["progress"]["reduced"])):
        full, reduced = ([run[mark]["budget"]["C2H5"]["largest"] for mark in ("0.5", "0.9")] for run in runs)
        more = [full[0][k] - reduced[0][k] for k in ("74", "175")]  # both consume C2H5, so the flows are negative
        shares = [runs[0][mark]["net"]["312"] / runs[0][mark]["budget"]["C2H5"]["made"] for mark in ("0.5", "0.9")]
        yield (f"| {case + 1} | {runs[0]['0.5']['net']['312']:.2e} | {more[0]:.2e} | {more[1]:.2e} | "
               f"{shares[0]:.2%} | {shares[1]:.2%} | {d[case]:+.3e} |").replace("%", " %")


SHOWN = [k for k, r in REACTIONS.items() if max(map(abs, (*r["left out of the full"], *r["put back"]))) > 5e-6]


def test_every_row_of_the_note():
    lines = SECTION.splitlines()
    for row in rows():
        assert row in lines, row
    numbers = [line for line in lines if line.startswith("| ") and re.search(r"\de[+-]\d", line)]
    assert sorted(numbers) == sorted(rows())


def test_the_numbers_in_the_text():
    noise = max(RESULT["noise"]["largest"])
    below = [sum(max(map(abs, r[way])) <= noise for r in REACTIONS.values()) for way in ("left out of the full", "put back")]
    others = max(abs(x) for k in GROUPS["N"] for way in ("left out of the full", "put back") for x in REACTIONS[k][way])
    warmer = max(abs(f["0.5"]["T"] - r["0.5"]["T"]) for f, r in zip(RESULT["progress"]["full"], RESULT["progress"]["reduced"]))
    ratios = [abs(REACTIONS[312]["left out of the full"][case] / d - 1) for case, d in enumerate(RESULT["d"])]
    assert all(REACTIONS[k]["put back"] == [0, 0, 0] for k in range(313, 318))
    assert max(ratios) < 0.005 and warmer < 0.02
    text = " ".join(SECTION.split())
    for phrase in (f"at most {noise:.1e}", f"{RESULT['noise']['shifts compared']} shifts", f"{below[0]} of the 120 left out of the full",
                   f"{below[1]} of the 120 put back", f"at most {others:.1e}"):
        assert phrase in text, phrase
