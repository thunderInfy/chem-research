"""Checker for count certificates with a branching tree. Never imports the search code. A prototype beside chemcert.balance_count_check, which
does everything here except the tree: it reads the files, tests every cycle (`violates`) and tests the list behind the upper bound.

Usage: uv run python experiments/count1/tree_check.py CERTIFICATES.json REACTIONS THERMO

  N(T, F) = the smallest number of entries to leave out so that some g bring all others within F at T.

Witness of the lower bound: violating cycles C_1, C_2, ... and a binary tree. An inner node names an entry r and has two children, "out"
and "kept". A leaf has weights y_j >= 0 on some of the cycles. Let Out and Kept be the entries on the way from the root to the leaf. We test:
  (a) no cycle with a weight in the leaf has an entry in Out;
  (b) for every entry that is not in Kept, the weights of the cycles through it add up to at most 1.
The bound of the leaf is |Out| + ceil(sum_j y_j), and the bound of the tree is the smallest one of its leaves.

Proof. Let S be a set that can be left out. Every violating cycle has an entry in S (balance_count_check). Walk from the root: at a node r go
to "out" if r is in S, else to "kept". This ends in one leaf, with Out inside S and Kept outside S. Each weighted cycle of this leaf meets S, by (a) not in
Out, and not in Kept because S has no entry there. So with R = S minus Out,
  sum_j y_j <= sum_j y_j |R and C_j| = sum_(r in R) sum_(j: r in C_j) y_j <= |R| = |S| - |Out|,
where the last step is (b), as no entry of R is in Kept. |R| is an integer, so |S| >= |Out| + ceil(sum_j y_j). This leaf is not
known, but its bound is at least the smallest one. In the "compatible" mode a cycle counts as violating only if it violates for every choice of the L_r within the
printed digits, and nothing else in the proof depends on L_r.

A tree that is a single leaf is the packing bound of balance_count_check. If every entry of a cycle is in Kept, no such S exists; the leaf may then
have any weight on this cycle, which needs no rule of its own."""
import argparse
import json
import sys
from fractions import Fraction
from math import ceil

from chemcert import balance_count_check as count_check
from chemcert.balance_check import open_files, read_cycle, require_same_reading, temperature
from chemcert.check import Rejected, exact, listed, require
from chemcert.source import Source

NODE, LEAF = {"entry", "out", "kept"}, {"weights"}


def tree_bound(tree, cycles, index):
    """The bound of the tree. cycles: lists of entry numbers, each tested to be a violating cycle. index: {entry name: number}."""
    smallest, todo = None, [(tree, frozenset(), frozenset())]
    while todo:
        node, out, kept = todo.pop()
        require(type(node) is dict and set(node) in (NODE, LEAF), "a node of the tree is neither a branching nor a leaf")
        if set(node) == NODE:
            require(isinstance(node["entry"], str) and node["entry"] in index, "the tree branches on an entry that is not tested")
            entry = index[node["entry"]]
            require(entry not in out | kept, "the tree branches twice on one entry")
            todo += [(node["out"], out | {entry}, kept), (node["kept"], out, kept | {entry})]
            continue
        total, load, seen = Fraction(0), {}, set()
        for item in listed(node["weights"], "the weights of a leaf"):
            number, text = listed(item, "a weight", 2)
            require(type(number) is int and 0 <= number < len(cycles), "a leaf uses a cycle that is not given")
            require(number not in seen, "a leaf gives a cycle two weights")
            require(isinstance(text, str), "weights must be strings")
            weight = exact(text, "a weight")
            require(weight >= 0, "a weight is negative")
            seen.add(number)
            total += weight
            for i in cycles[number]:
                require(i not in out, "a leaf uses a cycle through an entry that is left out")
                if i not in kept:
                    load[i] = load.get(i, 0) + weight
        require(all(weight <= 1 for weight in load.values()), "the weights on one entry add up to more than 1")
        bound = len(out) + ceil(total)
        smallest = bound if smallest is None else min(smallest, bound)
    return smallest


def verify(cert, problem):
    """Raise Rejected unless the certificate proves lower <= N(T, F) <= upper."""
    witness = cert["witness"]
    # Claim, assumptions, T, F and the upper bound: the existing checker, with nothing claimed about the lower one.
    count_check.verify({**cert, "lower": 0, "witness": {**witness, "cycles": []}}, problem)
    mode, t, factor = count_check.COUNT_CLAIMS[cert["claim"]], temperature(cert["T"]), exact(cert["factor"], "the factor")
    cycles = []
    for item in listed(witness["cycles"], "the cycles"):
        cycle = read_cycle(problem, item)
        require(all(cycle.values()), "a coefficient is zero")
        require(count_check.violates(problem, mode, cycle, factor, t), "could not certify that a cycle violates the factor")
        cycles.append(list(cycle))
    require(type(cert["lower"]) is int and cert["lower"] == tree_bound(witness["tree"], cycles, problem.index),
            "the lower bound is not the one of the tree")


def main():
    parser = argparse.ArgumentParser(description="Check count certificates with a branching tree against their input files.")
    parser.add_argument("certificates")
    parser.add_argument("reactions")
    parser.add_argument("thermo")
    args = parser.parse_args()
    reactions, thermo = Source.read(args.reactions), Source.read(args.thermo)
    certificates, options, problem, complaint = open_files(args.certificates, reactions, thermo)
    if complaint or not certificates:
        print(f"FAILED: {complaint or 'there is no certificate'}")
        return 1
    bad = 0
    for cert in certificates:
        label = f"T = {cert.get('T')} K, F = {cert.get('factor')}, {count_check.COUNT_CLAIMS.get(cert.get('claim'))}"
        try:
            require(cert["reactions_sha256"] == reactions.sha256 and cert["input_sha256"] == thermo.sha256, "made for other files")
            require_same_reading(cert, options)
            verify(cert, problem)
        except (Rejected, KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, AttributeError) as err:
            print(f"REJECTED {label}: {type(err).__name__}: {err}")
            bad += 1
        else:
            print(f"{label}: {cert['lower']} <= N <= {cert['upper']}; {len(cert['witness']['cycles'])} cycles, "
                  f"{json.dumps(cert['witness']['tree']).count('weights')} leaves")
    print(f"FAILED: {bad} problems" if bad else "OK: every certificate checks")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
