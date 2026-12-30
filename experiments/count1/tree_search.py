"""Search for N(T, F) by an implicit hitting set, with a branching tree for the lower bound. Untrusted: tree_check.verify tests the result.

Usage: uv run python experiments/count1/tree_search.py REACTIONS THERMO --temperature T --factor F [--within-digits] --out FILE
           [--seconds S] [--pool FILE]     (the pool keeps the cycles and the best list, so that a search can be continued)

A set can be left out exactly if it meets every violating cycle. The steps, repeated until the time is over or the bounds meet:
  1. price: solve the LP relaxation over the cycles known so far and look for violating cycles whose entries have a total price below 1;
  2. solve the hitting set over the known cycles as an integer program. If its solution S meets every violating cycle, S is optimal. If not,
     add violating cycles that miss S;
  3. take some entries out of the best list and find the best way to replace them, by step 2 on what is left (this lowers the upper bound).
The pricing is heuristic: it minimises sum(price |c|) at a fixed violation, not the price of the support."""
import argparse
import json
import pickle
import sys
import time
from fractions import Fraction
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix, csr_matrix, hstack, vstack

import tree_check
from chemcert import balance_check
from chemcert import balance_count_check as count_check
from chemcert.balance_count_search import Count
from chemcert.balance_search import Search
from chemcert.search import short
from chemcert.source import Source

ROOM = 1e-6


class Hitting:
    def __init__(self, count, say=lambda *text: None, seed=0):
        self.count, self.say, self.rng = count, say, np.random.default_rng(seed)
        self.n, self.species = count.matrix.shape
        self.equations = vstack([hstack([count.matrix.T, -count.matrix.T]),
                                 csr_matrix(np.concatenate([count.lo, -count.hi])[None, :])]).tocsc()
        self.pool, self.known, self.best, self.lp_value = [], set(), None, 0.0
        entries, _ = count.short_cycles()
        for row in entries:
            self.add(frozenset(int(i) for i in row if i >= 0))

    def add(self, cycle):
        fresh = cycle not in self.known
        if fresh:
            self.known.add(cycle)
            self.pool.append(cycle)
        return fresh

    # --- Violating cycles ---

    def solve(self, prices, keep):
        """The c with entries in keep, sum(c L) - ln F sum|c| = 1, and the smallest sum of prices |c|. None if keep fits."""
        if not len(keep):
            return None
        r = linprog(np.concatenate([prices[keep]] * 2), A_eq=self.equations[:, np.concatenate([keep, keep + self.n])],
                    b_eq=[0.0] * self.species + [1.0], method="highs-ds")
        if r.x is None:
            return None
        c = np.zeros(self.n)
        c[keep] = r.x[:len(keep)] - r.x[len(keep):]
        return c

    @staticmethod
    def support(c):
        return frozenset(np.flatnonzero(abs(c) > 1e-7 * abs(c).max()).tolist())

    def cycle(self, prices, keep, times=2):
        """The support of a violating cycle in keep, with a small sum of prices: entries with a large |c| get cheaper a few times."""
        c = self.solve(prices, keep)
        if c is None:
            return None
        found = self.support(c)
        for _ in range(times):
            c = self.solve(prices / (abs(c) / abs(c).max() + 0.02), keep)
            if c is None or self.support(c) == found:
                break
            other = self.support(c)
            if prices[list(other)].sum() >= prices[list(found)].sum():
                break
            found = other
        return found

    def rest(self, out):
        keep = np.ones(self.n, bool)
        keep[list(out)] = False
        return np.flatnonzero(keep)

    def missed(self, out, repeats=3):
        """Adds violating cycles that miss `out`, in groups that share no entry. How many were found; 0 means that the rest fits."""
        found = 0
        for repeat in range(repeats):
            used = set(out)
            while True:
                prices = np.ones(self.n) if repeat == 0 else self.rng.random(self.n) + 0.05
                cycle = self.cycle(prices, self.rest(used))
                if cycle is None:
                    break
                found += 1
                self.add(cycle)
                used |= cycle
            if not found:
                break
        return found

    # --- Hitting sets over the known cycles ---

    def rows(self, cycles):
        ends = np.cumsum([0] + [len(c) for c in cycles])
        entries = np.fromiter((i for c in cycles for i in c), int, ends[-1])
        return csc_matrix((np.ones(len(entries)), entries, ends), (self.n, len(cycles))).T.tocsr()

    def cover(self, cycles, kept=()):
        """(value, x, weights): the LP relaxation, with x = 0 for kept entries. The weights are the packing. Value inf if infeasible."""
        if not cycles:
            return 0.0, np.zeros(self.n), np.zeros(0)
        top = np.ones(self.n)
        top[list(kept)] = 0
        r = linprog(np.ones(self.n), A_ub=-self.rows(cycles), b_ub=-np.ones(len(cycles)), bounds=np.stack([0 * top, np.where(top > 0, np.inf, 0)], 1),
                    method="highs")
        if r.x is None:
            return np.inf, None, None
        return r.fun, r.x, -r.ineqlin.marginals

    def integer(self, cycles, seconds):
        """(hitting set, lower bound on its size) over the given cycles. Small random costs, so that ties are broken differently."""
        if not cycles:
            return set(), 0
        cost = 1 + 1e-4 * self.rng.random(self.n)
        r = milp(cost, constraints=LinearConstraint(self.rows(cycles), 1, np.inf), integrality=np.ones(self.n), bounds=Bounds(0, 1),
                 options={"time_limit": max(1.0, seconds)})
        if r.x is None:
            return None, 0
        return set(np.flatnonzero(r.x > 0.5).tolist()), ceil(r.mip_dual_bound / (1 + 1e-4) - ROOM)

    def price(self, until, tries=20):
        """LP rounds until no cheap cycle is found or the time is over."""
        every = np.arange(self.n)
        while True:
            self.lp_value, x, _ = self.cover(self.pool)
            trial, new = x + 1e-3, 0
            for _ in range(tries):
                cycle = self.cycle(trial, every)
                if cycle is None:
                    break
                on = list(cycle)
                if x[on].sum() < 1 - 1e-4:
                    new += self.add(cycle)
                trial[on] = 1.5 * trial[on] + 0.05
            self.say(f"  LP {self.lp_value:.4f}, {new} new cycles, {len(self.pool)} known")
            if not new or time.time() > until:
                return new

    # --- The upper bound ---

    def smaller(self, out):
        """Puts entries back while the rest fits."""
        out = set(out)
        for r in self.rng.permutation(sorted(out)):
            if r in out:
                g = self.count.fits(self.rest(out - {r}))
                if g is not None:
                    out &= set(np.flatnonzero(self.count.excess(g) > 0).tolist())
        return out

    def offer(self, out):
        if self.best is None or len(out) < len(self.best):
            self.best = set(out)
            self.say(f"  upper bound {len(out)}")

    def replace(self, size, until):
        """Takes `size` entries out of the best list, those that share cycles with a random one, and replaces them by as few as possible."""
        first = int(self.rng.choice(sorted(self.best)))
        near = {i: 0.0 for i in self.best}
        for cycle in self.pool:
            if first in cycle:
                for i in cycle & self.best:
                    near[i] += 1 / len(cycle)
        order = sorted(self.best, key=lambda i: (i != first, -near[i] - 0.05 * self.rng.random()))
        fixed = self.best - set(order[:size])
        while time.time() < until:
            open_cycles = [c for c in self.pool if not c & fixed]
            chosen, bound = self.integer(open_cycles, 10)
            if chosen is None or len(chosen) >= size or bound >= size:
                return
            if not self.missed(fixed | chosen, repeats=2):
                self.offer(self.smaller(fixed | chosen))
                return

    # --- The tree ---

    def tree(self, target, until):
        """(tree with float weights, list of cycles) that proves N >= target over the known cycles, or None."""
        leaves = 0

        def grow(cycles, out, kept):
            nonlocal leaves
            if time.time() > until:
                raise TimeoutError
            need = target - len(out)
            if need <= 0:
                leaves += 1
                return {"weights": []}
            open_cycles = [c for c in cycles if not c & out]
            dead = next((c for c in open_cycles if c <= kept), None)
            if dead:
                leaves += 1
                return {"weights": [(dead, float(need))]}
            value, x, weights = self.cover(open_cycles, kept)
            if value > need - 1 + 1e-5:
                leaves += 1
                return {"weights": [(c, w) for c, w in zip(open_cycles, weights) if w > 1e-9]}
            # Branch where both children are likely to rise: a middle price on an entry of many cycles that are tight.
            use = np.zeros(self.n)
            for c, w in zip(open_cycles, weights):
                if w > 1e-9:
                    use[list(c)] += 1
            score = np.minimum(x, 1 - x) * (1 + use)
            candidates = [int(i) for i in np.argsort(-score)[:6] if score[i] > 1e-9]
            if not candidates:  # an integer solution below the target: the known cycles do not prove it
                raise ValueError(f"the known cycles have a hitting set of {len(out) + round(value)}")
            best = None
            for i in candidates:
                down = self.cover([c for c in open_cycles if i not in c], kept)[0] + 1
                up = self.cover(open_cycles, kept | {i})[0]
                gains = [min(v, need) - value for v in (down, up)]
                mark = max(gains[0], 1e-3) * max(gains[1], 1e-3)
                if best is None or mark > best[0]:
                    best = mark, i
            i = best[1]
            return {"entry": i, "out": grow(open_cycles, out | {i}, kept), "kept": grow(open_cycles, out, kept | {i})}

        try:
            made = grow(self.pool, frozenset(), frozenset())
        except (TimeoutError, ValueError) as err:
            self.say(f"  no tree for {target}: {type(err).__name__} {err} after {leaves} leaves")
            return None
        self.say(f"  tree for {target} with {leaves} leaves")
        return made


def exact_cycle(count, support):
    """An exact violating cycle with entries in `support`: {row: coefficient}, or None."""
    keep = np.array(sorted(support))
    m = count.matrix[keep]
    equations = np.vstack([np.hstack([m.toarray().T, -m.toarray().T]), np.concatenate([count.lo[keep], -count.hi[keep]])[None, :]])
    r = linprog(np.ones(2 * len(keep)), A_eq=equations, b_eq=[0.0] * m.shape[1] + [1.0], method="highs-ds")
    if r.x is None:
        return None
    c = np.zeros(len(count.rows))
    c[keep] = r.x[:len(keep)] - r.x[len(keep):]
    return count.exact(c)


def exact_weights(found, kept):
    """Fractions near the solver's weights with a load of at most 1 on every entry that is not kept."""
    def fullest(weights):
        load = {}
        for (cycle, _), w in zip(found, weights):
            for i in cycle - kept:
                load[i] = load.get(i, 0) + w
        return max(load.values(), default=Fraction(0))

    weights = [Fraction(w).limit_denominator(1000) for _, w in found]
    if fullest(weights) > 1:
        weights = [Fraction(floor(w * 10**9), 10**9) for _, w in found]
        most = max(Fraction(1), fullest(weights))
        weights = [Fraction(floor(w / most * 10**9), 10**9) for w in weights]
    return weights


def certificate(count, tree, best):
    """The certificate for tree_check, with everything exact."""
    problem, used, number = count.problem, [], {}
    names = [problem.entries[i].name for i in count.rows]

    def exactly(node, kept):
        if "entry" in node:
            return {"entry": names[node["entry"]], "out": exactly(node["out"], kept), "kept": exactly(node["kept"], kept | {node["entry"]})}
        items = []
        for (cycle, _), w in zip(node["weights"], exact_weights(node["weights"], kept)):
            if w > 0:
                if cycle not in number:
                    number[cycle] = len(used)
                    closed = exact_cycle(count, cycle)
                    if closed is None or not set(closed) <= cycle:
                        raise RuntimeError("a cycle of the pool is not certainly violating")
                    used.append({names[k]: str(c) for k, c in closed.items()})
                items.append([number[cycle], str(w)])
        return {"weights": items}

    done = exactly(tree, frozenset())
    keep = np.array([i for i in range(len(count.rows)) if i not in best], int)
    g = [short(x, 15) for x in (count.fits(keep) if len(keep) else np.zeros(len(problem.species)))]
    left_out = sorted(count_check.outside(problem, count.mode, g, count.factor, count.t))
    claim = next(claim for claim, mode in count_check.COUNT_CLAIMS.items() if mode == count.mode)
    cycles = [[problem.index[name] for name in cycle] for cycle in used]
    return {"claim": claim, "T": str(count.t), "factor": str(count.factor), "lower": tree_check.tree_bound(done, cycles, problem.index),
            "upper": len(left_out), "assumptions": count_check.count_assumptions(claim, problem.mechanism.energy_unit),
            "witness": {"cycles": used, "tree": done, "left_out": [problem.entries[i].name for i in left_out], "g": [str(x) for x in g]}}


def search(count, seconds, say=lambda *text: None, state=None, save=lambda state: None):
    """(Hitting, lower bound in floats) when the bounds meet or the time is over."""
    start = time.time()
    until, h, lower = start + seconds, Hitting(count, say), 0
    if state:
        for cycle in state["pool"]:
            h.add(cycle)
        h.best = state["best"]
    if h.best is None:
        g = np.array([float(x) for x in count.upper()])
        h.offer(set(np.flatnonzero(count.excess(g) > 0).tolist()))
    turn = 0
    while time.time() < until and (lower < len(h.best)):
        if turn % 4 == 0:
            h.price(min(until, time.time() + 0.15 * seconds))
        chosen, bound = h.integer(h.pool, until - time.time())
        lower = max(lower, bound)
        if chosen is not None and not h.missed(chosen):
            h.offer(chosen)
        for size in (8, 14, 20):
            if lower < len(h.best) and time.time() < until:
                h.replace(min(size, len(h.best)), min(until, time.time() + 0.05 * seconds))
        turn += 1
        say(f"{time.time() - start:.0f} s: LP {h.lp_value:.3f}, integer program {lower}, upper bound {len(h.best)}, {len(h.pool)} cycles")
        save({"pool": h.pool, "best": h.best})
    return h, lower


def certify(problem, mode, factor, t, seconds=60, say=lambda *text: None, state=None, save=lambda state: None):
    """A certificate that tree_check has accepted: the best tree that the time allows (as long again as the search)."""
    count = Count(Search(problem), mode, factor, t)
    h, lower = search(count, seconds, say, state, save)
    tree, until = None, time.time() + seconds
    for target in range(lower, 0, -1):
        tree = h.tree(target, until)
        if tree or time.time() > until:
            break
    if tree is None:  # the packing alone, which needs no branching
        value, _, weights = h.cover(h.pool)
        tree = {"weights": [(c, w) for c, w in zip(h.pool, weights) if w > 1e-9]}
    made = certificate(count, tree, h.best)
    tree_check.verify(made, problem)
    return made


def main():
    parser = argparse.ArgumentParser(description="Bounds on N(T, F) with a branching tree.")
    parser.add_argument("reactions")
    parser.add_argument("thermo")
    parser.add_argument("--temperature", type=Fraction, required=True)
    parser.add_argument("--factor", type=Fraction, required=True)
    parser.add_argument("--within-digits", action="store_true")
    parser.add_argument("--seconds", type=float, default=600)
    parser.add_argument("--pool", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    reactions, thermo = Source.read(args.reactions), Source.read(args.thermo)
    reading = {"duplicates": "first", "repair_columns": True, "leave_out": []}
    problem = balance_check.load(reactions, thermo, **reading)
    # The pool is a file of our own; never open one from elsewhere, since unpickling can run code.
    state = pickle.loads(args.pool.read_bytes()) if args.pool and args.pool.exists() else None

    def save(state):
        if args.pool:
            args.pool.write_bytes(pickle.dumps(state))

    mode = balance_check.COMPATIBLE if args.within_digits else balance_check.PRINTED
    made = certify(problem, mode, args.factor, args.temperature, args.seconds, lambda text: print(text, flush=True), state, save)
    made |= {"reactions_sha256": reactions.sha256, "input_sha256": thermo.sha256, "reading": reading}
    args.out.write_text(json.dumps([made], indent=1) + "\n", encoding="utf-8")
    print(f"{made['lower']} <= N <= {made['upper']}, written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
