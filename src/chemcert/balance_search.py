"""Finds bounds and witnesses for detailed balance. Untrusted: every certificate goes through balance_check.verify
before it is returned."""
from fractions import Fraction

import numpy as np
from flint import fmpq, fmpq_mat
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, hstack, vstack

from chemcert import balance_check as check
from chemcert.balance_check import AT, CLAIMS, COMPATIBLE, EVERY, OWN, PRINTED, SOME, ball
from chemcert.check import Rejected
from chemcert.search import short, to_fraction

SCALE = 10**12  # bounds are stated to 12 decimals
NAMES = {value: claim for claim, value in CLAIMS.items()}


def down(x):
    return Fraction(x * SCALE // 1, SCALE)


def up(x):
    return -down(-x)


def temperatures(first, last, count):
    """About count temperatures, equally spaced in ln T and rounded to whole kelvins, with the exact end points."""
    inner = {Fraction(round(t)) for t in np.geomspace(float(first), float(last), count)}
    return [first] + sorted(t for t in inner if first < t < last) + [last]


class Search:
    def __init__(self, problem):
        self.problem = problem
        self.column = {name: k for k, name in enumerate(problem.species)}
        items = [(-float(nu), i, self.column[name]) for i, entry in enumerate(problem.entries)
                 for name, nu in entry.nu.items()]
        values, rows, columns = zip(*items)
        shape = (len(problem.entries), len(problem.species))
        self.matrix = coo_matrix((values, (rows, columns)), shape=shape).tocsr()  # ln Kc = matrix @ g

    def ends(self, mode, t):
        """(rows, low, high) at T in floats, for the entries whose sums are certainly positive."""
        found = [(i, *(form.at(t) for form in forms)) for i, forms in enumerate(self.problem.ends[mode])]
        found = [(i, float(low), float(high)) for i, low, high in found if low is not None and high is not None]
        return [i for i, _, _ in found], np.array([x for _, x, _ in found]), np.array([x for _, _, x in found])

    def solve(self, mode, t):
        """(cycle, g): the best cycle as {entry name: c}, empty if none is needed, and exact g_k.

        Minimises t with low_r - t <= ln Kc_r <= high_r + t. A negative t means that 0 is allowed, with room to spare
        for the rounding of g."""
        rows, low, high = self.ends(mode, t)
        species = len(self.problem.species)
        if not rows:
            return {}, [Fraction(0)] * species
        matrix, slack = self.matrix[rows], coo_matrix(-np.ones((len(rows), 1)))
        result = linprog([0.0] * species + [1.0],
                         A_ub=vstack([hstack([matrix, slack]), hstack([-matrix, slack])]).tocsr(),
                         b_ub=np.concatenate([high, -low]), method="highs-ds",
                         bounds=[(None, None)] * (species + 1))
        if result.x is None:
            raise RuntimeError(f"the linear program failed at {float(t)} K: {result.message}")
        multipliers = np.asarray(result.ineqlin.marginals)
        dual = multipliers[:len(rows)] - multipliers[len(rows):]
        cycle = self.close(dict(zip(rows, dual))) if result.x[-1] > 1e-9 else {}
        return {self.problem.entries[i].name: str(c) for i, c in cycle.items()}, [short(x, 15) for x in result.x[:-1]]

    def close(self, weights):
        """The exact cycle nearest to approximate multipliers: tiny ones dropped, dependent ones solved for."""
        largest = max(map(abs, weights.values()))
        for cut in (1e-7, 1e-9, 1e-5):
            support = [i for i, w in weights.items() if abs(w) > cut * largest]
            names = sorted({name for i in support for name in self.problem.entries[i].nu})
            if not names:  # reactions without net change
                return {i: Fraction(1 if weights[i] > 0 else -1) for i in support}
            columns = [self.problem.entries[i].nu for i in support]
            rows = [[fmpq(int(c.get(n, 0).numerator), int(c.get(n, 0).denominator)) for c in columns] for n in names]
            reduced, rank = fmpq_mat(rows).rref()
            pivots = [next(k for k in range(len(support)) if reduced[row, k] != 0) for row in range(rank)]
            free = [k for k in range(len(support)) if k not in pivots]
            if not free:
                continue
            # An elementary cycle has one free coefficient. It is scaled to +-1, so that the others are exact.
            unit = abs(weights[support[free[0]]])
            value = {k: short(weights[support[k]] / unit, 9) for k in free}
            for row, pivot in enumerate(pivots):
                value[pivot] = -sum((Fraction(int(reduced[row, k].p), int(reduced[row, k].q)) * value[k] for k in free),
                                    Fraction(0))
            scale = min(abs(v) for v in value.values() if v)
            return {support[k]: v / scale for k, v in sorted(value.items()) if v}
        return {}

    def lower(self, mode, cycle, t):
        """The bound that a cycle gives at T, rounded down, at least 0."""
        if not cycle:
            return Fraction(0)
        exact = check.read_cycle(self.problem, cycle)
        value = self.problem.cycle_form(exact, mode).at(t)
        if value is None:
            return Fraction(0)
        return max(Fraction(0), down(to_fraction(value.lower()) / sum(map(abs, exact.values()))))

    def upper(self, mode, g, t):
        """The bound that the g_k give at T, rounded up, or None if some L_r is undefined."""
        largest = Fraction(0)
        for entry, forms in zip(self.problem.entries, self.problem.ends[mode]):
            low, high = (form.at(t) for form in forms)
            if low is None or high is None:
                return None
            ln_kc = ball(-sum((nu * g[self.column[name]] for name, nu in entry.nu.items()), Fraction(0)))
            largest = max(largest, to_fraction((low - ln_kc).upper()), to_fraction((ln_kc - high).upper()))
        return up(largest)

    def lower_on(self, mode, cycle, a, b):
        """A bound that the cycle gives on all of [a, b], just below the smallest of 9 samples if possible."""
        guess = min(self.lower(mode, cycle, a + (b - a) * Fraction(k, 8)) for k in range(9))
        for margin in (Fraction(1, 10**9), Fraction(1, 10**4), Fraction(1, 100), Fraction(1, 10)):
            if guess > margin:
                try:
                    check.check_cycle(self.problem, mode, cycle, guess - margin, a, b)
                    return guess - margin
                except Rejected:
                    pass
        return Fraction(0)

    def upper_on(self, mode, nodes, potentials, guess):
        """A bound that the interpolated potentials give between the first and the last node, or None."""
        pairs = list(zip(nodes, potentials))
        for margin in (0, "1e-6", "1e-4", "1e-3", "0.01", "0.02", "0.05", "0.1", "0.2", "0.5", 1):
            try:
                check.check_potentials(self.problem, mode, pairs, guess + Fraction(margin))
                return guess + Fraction(margin)
            except Rejected:
                pass
        return None

    def least_squares(self, t):
        """(Euclidean distance from L to the consistent set, number of reactions), in floats."""
        rows, values, _ = self.ends(PRINTED, t)
        matrix = self.matrix[rows].toarray()
        solution = np.linalg.lstsq(matrix, values, rcond=None)[0]
        return {"least_squares_distance": float(np.linalg.norm(values - matrix @ solution)), "reactions": len(rows)}

    def resolution(self, cycle, t):
        """sum |c_r| u_r / sum |c_r| as a float, with u_r how far rounding of the printed rate parameters can move L_r
        in the direction that shrinks |sum c_r L_r|. None without a cycle or if some L_r is undefined."""
        exact = check.read_cycle(self.problem, cycle) if cycle else {}
        printed = self.problem.cycle_form(exact, PRINTED).at(t) if exact else None
        if printed is not None and printed < 0:
            exact = {i: -c for i, c in exact.items()}
            printed = -printed
        within = self.problem.cycle_form(exact, COMPATIBLE).at(t) if exact else None
        if printed is None or within is None:
            return None
        return float((printed - within) / check.ball(sum(map(abs, exact.values()))))

    def own(self, mode, t):
        """(table, lower, upper) for the distance from the file's own thermo; upper is None if some L_r is undefined."""
        table, lower, upper = {}, Fraction(0), Fraction(0)
        for entry, forms in zip(self.problem.entries, self.problem.ends[mode]):
            ends = [form.at(t) for form in forms]
            if None in ends:
                table[entry.name] = None
                continue
            low, high = (end - self.problem.own_ln_kc(entry, t) for end in ends)
            table[entry.name] = [str(down(to_fraction(low.lower()))), str(up(to_fraction(high.upper())))]
            for distance in (low, -high):
                lower = max(lower, down(to_fraction(distance.lower())))
                upper = max(upper, up(to_fraction(distance.upper())))
        return table, lower, None if None in table.values() else upper


def certify(problem, first, last, factor, count):
    """For each mode: size(T) and the distance from the file's thermo at each T, then the two claims on the range."""
    search, nodes, certificates = Search(problem), temperatures(first, last, count), []

    def emit(kind, mode, lower, upper, witness, **fields):
        claim = NAMES[kind, mode]
        certificate = {"claim": claim, "verdict": check.verdict(lower, upper, factor), "factor": str(factor), **fields,
                       "range": [str(first), str(last)], "lower": str(lower),
                       "upper": None if upper is None else str(upper),
                       "assumptions": check.assumptions(claim, problem.mechanism.energy_unit), "witness": witness}
        check.verify(certificate, problem)  # a failure here is a bug in the search, so let it stop the run
        certificates.append(certificate)

    for mode in (PRINTED, COMPATIBLE):
        cycles, potentials = zip(*(search.solve(mode, t) for t in nodes))
        lowers = [search.lower(mode, cycle, t) for cycle, t in zip(cycles, nodes)]
        uppers = [search.upper(mode, g, t) for g, t in zip(potentials, nodes)]
        texts = [[str(x) for x in g] for g in potentials]
        for t, cycle, g, lower, upper in zip(nodes, cycles, texts, lowers, uppers):
            extra = {"informational": {**search.least_squares(t), "resolution": search.resolution(cycle, t)}
                     } if mode == PRINTED else {}
            emit(AT, mode, lower, upper, {"cycle": cycle, "g": g}, T=str(t), **extra)
            table, lower, upper = search.own(mode, t)
            emit(OWN, mode, lower, upper, {"ln(kf/kr) - ln Kc": table}, T=str(t))

        top = max(range(len(nodes)), key=lambda k: lowers[k])
        upper = None if None in uppers else search.upper_on(mode, nodes, potentials, max(uppers))
        emit(EVERY, mode, lowers[top], upper,
             {"T": str(nodes[top]), "cycle": cycles[top],
              "nodes": [{"T": str(t), "g": g} for t, g in zip(nodes, texts)]})

        lower, pieces = None, []
        for k, (a, b) in enumerate(zip(nodes, nodes[1:])):
            options = [(search.lower_on(mode, cycle, a, b), cycle) for cycle in cycles[k:k + 2] if cycle]
            bound, cycle = max(options, key=lambda option: option[0], default=(Fraction(0), {}))
            lower = bound if lower is None else min(lower, bound)
            pieces.append({"to": str(b), "cycle": cycle})
        known = [k for k, value in enumerate(uppers) if value is not None]
        best = min(known, key=lambda k: uppers[k], default=None)
        emit(SOME, mode, lower, None if best is None else uppers[best],
             {"pieces": pieces if lower else [],
              "node": None if best is None else {"T": str(nodes[best]), "g": texts[best]}})
    return certificates
