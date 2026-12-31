"""The branching certificates of experiments/count1: made-up networks against brute force over all subsets, and damaged certificates."""
import copy
import json
import subprocess
import sys
from fractions import Fraction as F
from itertools import combinations
from math import exp
from pathlib import Path

import numpy as np
import pytest
from made_up import mechanism_text, problem, thermo_text
from plain_imports import PlainImports
from scipy.optimize import linprog

from chemcert import balance_check, balance_count_check
from chemcert.balance_check import COMPATIBLE, PRINTED
from chemcert.balance_count_check import COUNT_CLAIMS
from chemcert.balance_count_search import Count
from chemcert.balance_search import Search
from chemcert.check import Rejected
from chemcert.source import Source

FOLDER = Path(__file__).parent.parent / "experiments" / "count1"
with PlainImports(FOLDER):
    import tree_check
    import tree_search
    from blocks import blocks


def text(*items):
    """(equation, L) pairs, with every reverse rate 1."""
    return "\n".join(f"{equation} {exp(value):.9E} 0E0 0E0\nREV/1.000000000E0 0E0 0E0/" for equation, value in items)


# ln Kc of A=B would have to be 0, 10 and 20: three cycles that pairwise share one entry. LP 1.5, N = 2.
THREE_WAYS = [("A=B", 0), ("A+A=B+B", 20), ("3A=3B", 60)]
# Five values for one ln Kc: ten cycles, LP 2.5, N = 4.
FIVE_WAYS = [("A=B", 0), ("A+A=B+B", 20), ("3A=3B", 60), ("4A=4B", 120), ("5A=5B", 200)]
NETWORKS = {
    "consistent": [("A=B", 1), ("B=C", 2), ("A=C", 3)],
    "one triangle": [("A=B", 5), ("B=C", 2), ("A=C", 3)],
    "three ways": THREE_WAYS,
    "five ways": FIVE_WAYS,
    "two parts": [*THREE_WAYS, ("B=C", 0), ("B+B=C+C", 20), ("3B=3C", 60)],
    "a triangle on top": [*THREE_WAYS, ("B=C", 0), ("A=C", 30), ("A+A=C+C", 7)],
}


def fits(count, keep):
    m = count.matrix[keep].toarray()
    return linprog(np.zeros(m.shape[1]), A_ub=np.vstack([m, -m]), b_ub=np.concatenate([count.hi[keep], -count.lo[keep]]),
                   bounds=(None, None)).status == 0


def brute_force(count):
    n = len(count.rows)
    return next(k for k in range(n + 1) for out in combinations(range(n), k)
                if k == n or fits(count, [i for i in range(n) if i not in out]))


@pytest.mark.parametrize("mode", [PRINTED, COMPATIBLE])
@pytest.mark.parametrize("name", NETWORKS)
def test_bounds_meet_at_the_count_of_brute_force(name, mode):
    p = problem(text(*NETWORKS[name]))
    certificate = tree_search.certify(p, mode, F(2), F(1000), seconds=20)
    tree_check.verify(certificate, p)
    assert certificate["lower"] == certificate["upper"] == brute_force(Count(Search(p), mode, F(2), F(1000)))


def test_a_gap_needs_the_tree():
    """One leaf gives 5/2, rounded up to 3."""
    p = problem(text(*FIVE_WAYS))
    certificate = tree_search.certify(p, PRINTED, F(2), F(1000), seconds=20)
    assert certificate["lower"] == 4 and set(certificate["witness"]["tree"]) == {"entry", "out", "kept"}


def test_without_a_tree_the_merged_checker_reads_it_too():
    p = problem(text(*FIVE_WAYS))
    packing = tree_search.certify(p, PRINTED, F(2), F(1000), seconds=0, tree_seconds=0)
    assert packing["lower"] in (2, 3) and packing["upper"] >= 4
    balance_count_check.verify(tree_search.flat(packing), p)
    assert tree_search.flat(tree_search.certify(p, PRINTED, F(2), F(1000), seconds=20)) is None


def test_blocks():
    def sizes(*items):
        return [len(b) for b in blocks(Search(problem(text(*items))).matrix.toarray())]
    assert sizes(("A=B", 0), ("A+A=B+B", 0), ("B=C", 0), ("3B=3C", 0)) == [2, 2]
    assert sizes(("A=B", 0), ("B=C", 0), ("A=C", 0)) == [3]
    assert sizes(("A=B", 0), ("B=C", 0)) == [1, 1]


# --- Damaged certificates. A tree by hand for THREE_WAYS: branch on the first entry. ---

@pytest.fixture(scope="module")
def good():
    p = problem(text(*THREE_WAYS))
    made = tree_search.certify(p, PRINTED, F(2), F(1000), seconds=20)
    one, two, three = (entry.name for entry in p.entries)
    cycles = [{one: "-2", two: "1"}, {one: "-3", three: "1"}, {two: "-3", three: "2"}]
    tree = {"entry": one, "out": {"weights": [[2, "1"]]}, "kept": {"weights": [[0, "1"], [1, "1"]]}}
    certificate = {**made, "lower": 2, "witness": {**made["witness"], "cycles": cycles, "tree": tree}}
    tree_check.verify(certificate, p)
    return p, certificate


def tree(c):
    return c["witness"]["tree"]


def deeper(c):
    tree(c)["out"] = {"entry": tree(c)["entry"], "out": {"weights": []}, "kept": {"weights": []}}


DAMAGE = {
    "a leaf missing": (lambda c: tree(c).pop("kept"), "neither a branching nor a leaf"),
    "an empty leaf": (lambda c: tree(c).update(kept={}), "neither a branching nor a leaf"),
    "a leaf that is null": (lambda c: tree(c).update(out=None), "neither a branching nor a leaf"),
    "a leaf without weights": (lambda c: tree(c).update(out={"weights": []}), "not the one of the tree"),
    "an entry overloaded beside the kept one": (lambda c: tree(c)["kept"]["weights"].append([2, "1/2"]), "more than 1"),
    "the children exchanged": (lambda c: tree(c).update(out=tree(c)["kept"], kept=tree(c)["out"]), "left out"),
    "a negative weight": (lambda c: tree(c)["out"]["weights"].append([1, "-1"]), "negative"),
    "a cycle through an entry left out": (lambda c: tree(c)["out"]["weights"].append([0, "0"]), "left out"),
    "a cycle with two weights": (lambda c: tree(c)["out"]["weights"].append([2, "0"]), "two weights"),
    "an unknown cycle": (lambda c: tree(c)["out"]["weights"].append([3, "0"]), "not given"),
    "a cycle counted from the end": (lambda c: tree(c)["out"]["weights"].append([-1, "0"]), "not given"),
    "true for 1": (lambda c: tree(c)["kept"]["weights"][1].__setitem__(0, True), "not given"),
    "a float weight": (lambda c: tree(c)["out"]["weights"][0].__setitem__(1, 1.0), "strings"),
    "an unknown entry": (lambda c: tree(c).update(entry="99: A=B"), "not tested"),
    "one entry twice on a path": (deeper, "twice"),
    "no branching": (lambda c: c["witness"].update(tree={"weights": [[0, "1/2"], [1, "1/2"], [2, "1/2"], [2, "1/2"]]}), "two weights"),
    "a larger bound": (lambda c: c.update(lower=3), "not the one of the tree"),
    "a smaller bound": (lambda c: c.update(lower=1), "not the one of the tree"),
    "an open cycle": (lambda c: c["witness"]["cycles"][2].popitem(), "does not close"),
    "a harmless cycle": (lambda c: c["witness"]["cycles"].__setitem__(
        2, {k: str(-F(v)) for k, v in c["witness"]["cycles"][2].items()}), "a cycle violates"),
    "a shorter list": (lambda c: c.update(upper=1) or c["witness"]["left_out"].pop(), "outside the list"),
    "a smaller upper bound": (lambda c: c.update(upper=1), "length of the list"),
    "a larger factor": (lambda c: c.update(factor="1000000"), "a cycle violates"),
    "a hidden assumption": (lambda c: c["assumptions"].pop(), "assumptions"),
    "the other claim": (lambda c: c.update(claim=next(k for k, m in COUNT_CLAIMS.items() if m == COMPATIBLE)), "assumptions"),
}


@pytest.mark.parametrize("name", DAMAGE)
def test_a_damaged_certificate_is_rejected(good, name):
    p, certificate = good
    change, complaint = DAMAGE[name]
    changed = copy.deepcopy(certificate)
    change(changed)
    with pytest.raises(Rejected, match=complaint):
        tree_check.verify(changed, p)


def test_a_cycle_of_kept_entries_may_have_any_weight():
    """If all entries of a violating cycle are kept there is no S, so the leaf must not limit the bound of the tree."""
    index = {"a": 0, "b": 1}
    tree = {"entry": "a", "out": {"weights": []},
            "kept": {"entry": "b", "out": {"weights": []}, "kept": {"weights": [[0, "7"]]}}}
    assert tree_check.tree_bound(tree, [[0, 1]], index) == 1


def test_the_checker_does_not_import_a_search():
    code = (f"import sys; sys.path.insert(0, {str(FOLDER)!r}); import tree_check; print([m for m in ('tree_search', 'blocks', "
            "'chemcert.search', 'chemcert.balance_search', 'chemcert.balance_count_search', 'scipy', 'numpy') if m in sys.modules])")
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, text=True).stdout.strip() == "[]"


# --- The program and what it prints ---

VERDICT = "OK: every certificate checks"


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """THREE_WAYS and one more reaction, B=C in line 14, which the certificate leaves out."""
    folder = tmp_path_factory.mktemp("tree")
    (folder / "m.inp").write_text(mechanism_text(text(*THREE_WAYS, ("B=C", 0))))
    (folder / "t.dat").write_text(thermo_text())
    reactions, thermo = Source.read(folder / "m.inp"), Source.read(folder / "t.dat")
    reading = {"duplicates": "first", "repair_columns": True, "leave_out": [14]}
    made = tree_search.certify(balance_check.load(reactions, thermo, **reading), PRINTED, F(2), F(1000), seconds=20)
    return folder, made | {"reactions_sha256": reactions.sha256, "input_sha256": thermo.sha256, "reading": reading}


def run_checker(files, *certificates):
    folder = files[0]
    (folder / "c.json").write_text(json.dumps(certificates))
    done = subprocess.run([sys.executable, str(FOLDER / "tree_check.py"), *(str(folder / name) for name in ("c.json", "m.inp", "t.dat"))],
                          capture_output=True, text=True)
    assert done.stderr == ""
    return done.returncode, done.stdout.splitlines()


def test_the_program_says_what_it_counts_over(files):
    code, lines = run_checker(files, files[1])
    assert code == 0 and lines[-1] == VERDICT
    assert f"N(T, F): {balance_count_check.FEWEST}; 3 entries tested." in lines
    assert any("as printed: 2 <= N <= 2; " in line and line.endswith(" leaves") for line in lines)
    assert any(line.startswith("1 lines ") and line.endswith(": 14: B=C") for line in lines)
    assert "3 of 4 reaction lines tested, as 3 entries; 1 excluded" in lines
    for assumption in files[1]["assumptions"]:
        assert any(assumption in line for line in lines)


def test_text_of_a_certificate_cannot_add_a_verdict(files):
    code, lines = run_checker(files, {**files[1], "T": f"1000\n{VERDICT}\n"})
    assert code == 1 and VERDICT not in lines and lines[-1] == "FAILED: 1 problems"


def test_a_second_certificate_for_the_same_claim_is_rejected(files):
    code, lines = run_checker(files, files[1], {**files[1], "factor": "2.0"})
    assert code == 1 and any(line.startswith("REJECTED ") and line.endswith("given twice") for line in lines)


def test_a_missing_file_has_its_own_exit_code(files):
    done = subprocess.run([sys.executable, str(FOLDER / "tree_check.py"), "none.json", str(files[0] / "m.inp"), str(files[0] / "t.dat")],
                          capture_output=True, text=True)
    assert (done.returncode, done.stdout, done.stderr) == (2, "", "none.json: No such file or directory\n")
