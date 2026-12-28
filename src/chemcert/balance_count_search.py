"""Finds bounds on how many entries break detailed balance. Untrusted: every certificate goes through
balance_count_check.verify before it is returned."""
from fractions import Fraction
from math import ceil

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, csr_matrix, hstack, identity, vstack

from chemcert import balance_count_check as check
from chemcert.balance_search import Search
from chemcert.search import short

MARGIN = 1e-6  # room for solver tolerances, in ln units
PAIRS_UP_TO = 5000  # entries; short cycles are found by listing all pairs, which needs memory for about n^2 numbers


class Count:
    """One temperature, factor and mode. An entry is within F if lo_r <= ln Kc_r <= hi_r."""

    def __init__(self, search, mode, factor, t):
        self.search, self.mode, self.factor, self.t = search, mode, factor, t
        self.problem = search.problem
        self.rows, low, high = search.ends(mode, t)
        limit = float(np.log(float(factor)))
        self.matrix = search.matrix[self.rows]
        self.lo, self.hi = low - limit, high + limit

    # --- Lower bound: a packing of violating cycles ---

    def short_cycles(self):
        """All violating cycles of 2 to 4 entries with coefficients +-1, as (entries, coefficients), two arrays with
        four columns; entry -1 fills up. Two sums of at most two entries with the same net change make a cycle."""
        n, dense = len(self.rows), self.matrix.toarray()
        none = np.zeros((0, 4), int), np.zeros((0, 4), int)
        whole = np.flatnonzero((dense == np.rint(dense)).all(axis=1) & dense.any(axis=1))
        if n > PAIRS_UP_TO or len(whole) < 2:
            return none
        # Net changes are compared through random 64-bit keys. A false match would be rejected later.
        keys = np.rint(dense).astype(np.int64) @ np.random.default_rng(0).integers(-2**62, 2**62, dense.shape[1])
        i, j = (whole[k] for k in np.triu_indices(len(whole), 1))
        parts = [(keys[whole], self.lo[whole], self.hi[whole], whole, np.full(len(whole), -1), np.zeros(len(whole), int)),
                 (keys[i] + keys[j], self.lo[i] + self.lo[j], self.hi[i] + self.hi[j], i, j, np.ones(len(i), int)),
                 (keys[i] - keys[j], self.lo[i] - self.hi[j], self.hi[i] - self.lo[j], i, j, -np.ones(len(i), int))]
        key, low, high, first, second, sign = map(np.concatenate, zip(*parts))
        flip = np.where(key < 0, -1, 1)
        key, low, high = key * flip, np.where(flip > 0, low, -high), np.where(flip > 0, high, -low)
        order = np.argsort(key, kind="stable")
        edges = np.flatnonzero(np.r_[True, np.diff(key[order]) != 0, True])
        ones, others = [], []
        for a, b in zip(edges, edges[1:]):
            if b - a > 1 and key[order[a]]:
                group = order[a:b]
                x, y = np.nonzero(low[group][:, None] > high[group][None, :] + MARGIN)
                ones.append(group[x])
                others.append(group[y])
        if not ones:
            return none
        p, q = np.concatenate(ones), np.concatenate(others)
        entries = np.stack([first[p], second[p], first[q], second[q]], axis=1)
        weights = np.stack([flip[p], flip[p] * sign[p], -flip[q], -flip[q] * sign[q]], axis=1)
        ordered = np.sort(entries, axis=1)
        distinct = ((np.diff(ordered, axis=1) != 0) | (ordered[:, 1:] == -1)).all(axis=1)
        _, chosen = np.unique(ordered[distinct], axis=0, return_index=True)
        return entries[distinct][chosen], weights[distinct][chosen]

    def cheapest(self, prices):
        """The violating cycle with the smallest sum of price * |c| for its size of violation, or None."""
        n, species = self.matrix.shape
        if not hasattr(self, "_equations"):
            self._equations = vstack([hstack([self.matrix.T, -self.matrix.T]),
                                      csr_matrix(np.concatenate([self.lo, -self.hi])[None, :])]).tocsr()
        result = linprog(np.concatenate([prices, prices]), A_eq=self._equations, b_eq=[0.0] * species + [1.0],
                         method="highs-ds", options={"presolve": False})
        return None if result.x is None else result.x[:n] - result.x[n:]

    def pack(self, cycles):
        """(value, weight of each cycle, price of each entry): the most weight with at most 1 on every entry."""
        ends = np.cumsum([0] + [len(cycle) for cycle in cycles])
        entries = np.fromiter((i for cycle in cycles for i in cycle), int, ends[-1])
        result = linprog(-np.ones(len(cycles)), b_ub=np.ones(len(self.rows)), method="highs",
                         A_ub=csc_matrix((np.ones(len(entries)), entries, ends), (len(self.rows), len(cycles))).tocsr())
        return -result.fun, result.x, -result.ineqlin.marginals

    def lower(self, rounds, tries=25):
        """[(weight, {entry name: c})]: short cycles first, then longer ones that the prices ask for."""
        entries, weights = self.short_cycles()
        used = entries >= 0
        pool = [{int(i): int(c) for i, c, u in zip(*row) if u} for row in zip(entries[:1500], weights[:1500], used)]
        known = {frozenset(cycle) for cycle in pool}
        value, y, prices = self.pack(pool) if pool else (0, [], np.zeros(len(self.rows)))

        def add(cycle):
            fresh = frozenset(cycle) not in known
            if fresh:
                known.add(frozenset(cycle))
                pool.append(cycle)
            return fresh

        while len(entries) > 1500:
            cost = np.where(used, prices[entries], 0).sum(axis=1)
            cheap = np.argsort(cost, kind="stable")[:1500]
            new = [add({int(i): int(c) for i, c, u in zip(entries[k], weights[k], used[k]) if u})
                   for k in cheap if cost[k] < 1 - 1e-7]
            if not any(new):
                break
            value, y, prices = self.pack(pool)
        for _ in range(rounds):
            trial, added = prices + 1e-3, False
            for _ in range(tries):
                c = self.cheapest(trial)
                if c is None:
                    break
                cycle = self.exact(c)
                on = np.flatnonzero(abs(c) > 1e-7 * abs(c).max())
                if cycle and prices[list(cycle)].sum() < 1 - 1e-7:
                    added |= add(cycle)
                trial[on] = 1.5 * trial[on] + 0.05
            if not added:
                break
            value, y, prices = self.pack(pool)
        return self.rational([(w, cycle) for w, cycle in zip(y, pool) if w > 1e-9])

    def exact(self, c):
        """Close the cycle exactly and keep it if it certainly violates; {position in self.rows: coefficient}."""
        closed = self.search.close({self.rows[k]: c[k] for k in np.flatnonzero(c)})
        if not closed or not check.violates(self.problem, self.mode, closed, self.factor, self.t):
            return None
        place = {i: k for k, i in enumerate(self.rows)}
        return {place[i]: value for i, value in closed.items()}

    def rational(self, found):
        """Exact weights: the simple fractions nearest to the solver's if they fit, else rounded down."""
        found = [(w, {self.rows[k]: Fraction(c) for k, c in cycle.items()}) for w, cycle in found]
        found = [(w, cycle) for w, cycle in found
                 if check.violates(self.problem, self.mode, cycle, self.factor, self.t)]

        def fullest(weights):
            loads = {}
            for w, (_, cycle) in zip(weights, found):
                for i in cycle:
                    loads[i] = loads.get(i, 0) + w
            return max(loads.values(), default=0)

        weights = [Fraction(w).limit_denominator(1000) for w, _ in found]
        if fullest(weights) > 1:
            weights = [Fraction(int(w * 10**9), 10**9) for w, _ in found]
            most = max(Fraction(1), fullest(weights))
            weights = [Fraction(int(w / most * 10**9), 10**9) for w in weights]
        names = [entry.name for entry in self.problem.entries]
        return [(w, {names[i]: c for i, c in cycle.items()}) for w, (_, cycle) in zip(weights, found) if w]

    # --- Upper bound: a list of entries to leave out ---

    def excess(self, g):
        value = self.matrix @ g
        return np.maximum(0, np.maximum(value - self.hi, self.lo - value))

    def elastic(self, weights):
        """The g that minimise the weighted sum of what each entry exceeds F by."""
        n, species = self.matrix.shape
        slack = identity(n, format="csr")
        result = linprog(np.concatenate([np.zeros(species), weights]), method="highs",
                         A_ub=vstack([hstack([self.matrix, -slack]), hstack([-self.matrix, -slack])]).tocsr(),
                         b_ub=np.concatenate([self.hi, -self.lo]) - MARGIN,
                         bounds=[(None, None)] * species + [(0, None)] * n)
        return result.x[:species]

    def fits(self, keep):
        """g that bring all of keep within F, or None."""
        matrix = self.matrix[keep]
        result = linprog(np.zeros(matrix.shape[1]), A_ub=vstack([matrix, -matrix]).tocsr(), method="highs-ds",
                         b_ub=np.concatenate([self.hi[keep], -self.lo[keep]]) - MARGIN, bounds=(None, None))
        return result.x

    def upper(self, sharpness=(0.3, 0.1, 0.03), steps=8):
        """Exact g_k. An entry's weight is reduced the more it exceeds F, so that the excess gathers on few entries;
        then the entries left out are put back one at a time while the others still fit."""
        if not self.rows:
            return [Fraction(0)] * len(self.problem.species)
        weights, best, fewest = np.ones(len(self.rows)), None, None
        for epsilon in sharpness:
            if best is not None:
                weights = 1 / (self.excess(best) + epsilon)
            for _ in range(steps):
                g = self.elastic(weights / weights.max())
                excess = self.excess(g)
                if fewest is None or (excess > 0).sum() < fewest:
                    best, fewest = g, (excess > 0).sum()
                weights = 1 / (excess + epsilon)
        excess = self.excess(best)
        out = excess > 0
        for r in np.argsort(excess, kind="stable"):
            if out[r]:
                out[r] = False
                g = self.fits(np.flatnonzero(~out))
                if g is None:
                    out[r] = True
                else:
                    best, out = g, out & (self.excess(g) > 0)
        return [short(x, 15) for x in best]


def certify_counts(problem, temperatures, factors, rounds=4, progress=lambda certificate: None):
    """One certificate per temperature, factor and mode."""
    search, certificates = Search(problem), []
    names = [entry.name for entry in problem.entries]
    for t in temperatures:
        for factor in factors:
            for claim, mode in check.COUNT_CLAIMS.items():
                count = Count(search, mode, factor, t)
                cycles, g = count.lower(rounds) if count.rows else [], count.upper()
                left_out = sorted(check.outside(problem, mode, g, factor, t))
                total = sum((w for w, _ in cycles), Fraction(0))
                certificate = {"claim": claim, "T": str(t), "factor": str(factor), "lower": ceil(total),
                               "upper": len(left_out),
                               "assumptions": check.count_assumptions(claim, problem.mechanism.energy_unit),
                               "witness": {"cycles": [{"weight": str(w), "cycle": {n: str(c) for n, c in cycle.items()}}
                                                      for w, cycle in cycles],
                                           "left_out": [names[i] for i in left_out], "g": [str(x) for x in g]}}
                check.verify(certificate, problem)  # a failure here is a bug in the search, so let it stop the run
                certificates.append(certificate)
                progress(certificate)
    return certificates
