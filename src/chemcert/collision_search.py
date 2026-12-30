"""Search for collision-limit certificates: where k/k_lim is largest, and pieces of the range that prove an upper bound.

Floats find the maximum; every bound is then taken from the checker's ball arithmetic, so an item that is returned
passes it. Not part of the trusted base."""
from fractions import Fraction

import numpy as np

from chemcert.collision_check import (BATH, CLAIM, COMPATIBLE, ENTRIES_DIFFER, PRESSURES, PRINTED, WITNESS_CLAIM, AtPressure,
                                      Direction, Ratio, assumptions, entries_text, sum_of_rates, verdict)
from chemcert.falloff import Undefined
from chemcert.outward import below

TOLERANCE = Fraction(1, 100)  # high/low - 1, for a ratio that is not far below every F
COARSE = Fraction(1, 2)  # the same for one that is
FINEST = Fraction(1, 10**6)  # where we give up when F lies between low and high
STEP = Fraction(1, 1000)  # K; witnesses are rounded to it, and one lies this far above each Tmid


def rounded(value, up, digits=7):
    """A positive rational as a decimal string with so many digits, or one more, rounded up or down."""
    value = Fraction(value)
    power = digits - len(str(value.numerator)) + len(str(value.denominator))
    scaled = value * Fraction(10)**power
    return f"{-(-scaled // 1) if up else scaled // 1}e{-power}"


def rounded_down(log_ball):
    """A decimal string that is certainly below exp of every number in the ball."""
    mantissa, exponent = log_ball.exp().lower().mid().man_exp()
    return rounded(Fraction(int(mantissa)) * Fraction(2)**int(exponent), up=False)


class Floats:
    """ln(k/k_lim) on an array of T, from the balls of the checker's Ratio. k <= 0 gives -inf."""

    def __init__(self, ratio, a, b):
        terms = ratio.terms(a, b)
        terms = [t for t in terms if not t.a.is_zero()] or terms[:1]  # the exponent of a term 0 could hide the others
        self.terms = [(float(t.a), float(t.p), float(t.q), float(t.r), [float(c) for c in t.c]) for t in terms]
        limit = ratio.limit
        self.scale, self.eps, self.a, self.b = map(float, (limit.log_scale, limit.eps, limit.a, limit.b))
        self.waves = [(float(c), float(d)) for c, d in limit.terms]

    def __call__(self, t):
        x, log_t = t / self.eps, np.log(t)
        omega = self.a * x**-self.b + sum(c * np.exp(-d * x) for c, d in self.waves)
        limit = self.scale + log_t / 2 + np.log(omega)
        exponents = [p + q * log_t + r / t + np.polyval([*reversed(c), 0.0], t) - limit for _, p, q, r, c in self.terms]
        top = np.max(exponents, axis=0)
        total = sum(a * np.exp(e - top) for (a, *_), e in zip(self.terms, exponents))
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(total > 0, top + np.log(np.where(total > 0, total, 1)), -np.inf)


def segments(ratio, first, last):
    """The range cut at every Tmid. If it starts at one, the first part is that single T, where the data below it count."""
    cuts = [first, *sorted({t for t in ratio.tmid.values() if first <= t < last}), last]
    return list(zip(cuts, cuts[1:]))


def highest(ratio, parts, points=300, defined=None):
    """(ln ratio, T) of the largest value found, with T a rational. defined: tells for an exact T whether a value there counts."""
    best = -np.inf, parts[0][0]
    for i, (a, b) in enumerate(parts):
        function = Floats(ratio, a, b)
        start = a + min(STEP, (b - a) / 2) if i else a  # at Tmid itself the data below it count
        low, high = float(start), float(b)
        for _ in range(4):
            grid = np.linspace(low, high, points)
            values = function(grid)
            if defined:
                values = np.where([defined(Fraction(float(t))) for t in grid], values, -np.inf)
            k = int(np.argmax(values))
            low, high = grid[max(k - 1, 0)], grid[min(k + 1, points - 1)]
        t = min(max(round(Fraction(float(grid[k])) / STEP) * STEP, start), b)
        if values[k] > best[0]:
            best = float(values[k]), t
    return best


def peak(function, parts, points=(100, 20, 20)):
    """(ball, T) with the largest value that this function of an exact T takes on some grids, or None. The function returns
    a ball, or None, or raises Undefined, where it has no value."""
    def value(t):
        try:
            return function(t)
        except Undefined:
            return None

    best = None
    for i, (a, b) in enumerate(parts):
        start = a + min(STEP, (b - a) / 2) if i else a  # at Tmid itself the data below it count
        low, high = start, b
        for count in points:
            grid = [low + (high - low) * k / count for k in range(count + 1)]
            grid = sorted({low, high, *(min(max(round(t / STEP) * STEP, low), high) for t in grid)})
            found = [(float(v.mid()), k, v) for k, v in enumerate(map(value, grid)) if v is not None]
            if not found:
                break
            _, k, v = max(found, key=lambda entry: entry[0])
            if best is None or v.mid() > best[0].mid():
                best = v, grid[k]
            low, high = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    return best


def cover(holds, a, b, depth=16):
    """Nodes after a, up to b, with holds(x, y) true on each piece, or None."""
    if holds(a, b):
        return [b]
    middle = round((a + b) / 2 / STEP) * STEP
    if depth == 0 or not a < middle < b:
        return None
    left = cover(holds, a, middle, depth - 1)
    right = left and cover(holds, middle, b, depth - 1)
    return right and left + right


def prove(ratio, parts, bound):
    """Nodes from one end of the range to the other on which the checker proves the bound, or None."""
    first = parts[0][0]
    if not ratio.at_most(Fraction(bound), first, first):
        return None
    nodes = [first]
    for a, b in parts:
        if a == b:
            continue
        more = cover(lambda x, y: ratio.at_most(Fraction(bound), x, y), a, b)
        if more is None:
            return None
        nodes += more
    return nodes


def signs(doubtful, problem):
    """({entry: nodes that prove a positive sum}, {entry: T where the sum is <= 0}) for these PLOG entries with an A <= 0."""
    positive, not_positive = {}, {}
    for key, rates in doubtful.items():
        def value(a, b):
            return sum_of_rates(rates, problem.kelvin, a, b)
        grid = [problem.first + (problem.last - problem.first) * k / 200 for k in range(201)]
        grid = [problem.first, *(Fraction(round(t)) for t in grid[1:-1]), problem.last]
        t = min(grid, key=lambda t: float(value(t, t)))
        if value(t, t) <= 0:
            not_positive[key] = str(t)
        elif more := cover(lambda a, b: value(a, b) > 0, problem.first, problem.last):
            positive[key] = [str(x) for x in (problem.first, *more)]
    return positive, not_positive


def tolerance_at(low, factors):
    return COARSE if 10 * low < min(factors) else TOLERANCE


def enclose(ratios, parts, start, tolerance, factors, name):
    """(high, {pressure: nodes}): an upper bound of all these ratios that the checker proves. It lies the tolerance above
    start, or more if that fails, or closer if an F lies between them."""
    def attempt(tolerance):
        bound, nodes = rounded(start * (1 + tolerance), up=True), {}
        for text, each in ratios.items():
            pieces = prove(each, parts, bound)
            if pieces is None:
                return bound, None
            nodes[text] = [str(x) for x in pieces]
        return bound, nodes

    high, nodes = attempt(tolerance)
    while nodes is None:
        tolerance *= 2
        if tolerance > 1000:
            raise ArithmeticError(f"no upper bound found for {name}")
        high, nodes = attempt(tolerance)
    for f in sorted(factors, reverse=True):
        if start * (1 + FINEST) <= f < Fraction(high):
            finer = attempt((f / start - 1) / 2)
            high, nodes = finer if finer[1] else (high, nodes)
    return high, nodes


def certify(direction, problem, factors, one_sided=False):
    """The item for one direction. one_sided: without an upper bound, see certify_one_sided."""
    at, doubtful = direction.slices(), direction.doubtful()
    positive, not_positive = ({}, {}) if one_sided else signs(doubtful, problem)
    bounded = not one_sided and set(positive) == set(doubtful)
    ratios = {text: Ratio(d, problem) for text, (d, _) in at.items()}
    parts = segments(next(iter(ratios.values())), problem.first, problem.last)

    def largest(count):
        """(ball or None, pressure, T) of the largest sum at a printed pressure at which count(pressure, T) is true."""
        found = {text: highest(ratio, parts, defined=count and (lambda t, text=text: count(text, t)))
                 for text, ratio in ratios.items() if at[text][1]}
        pressure = max(found, key=lambda text: found[text][0])
        t = found[pressure][1]
        return ratios[pressure].at(t) if count is None or count(pressure, t) else None, pressure, t

    def defined(text, t, mode=PRINTED):
        return not direction.plog() or direction.defined_at(pressures[text], t, problem.kelvin, mode)

    pressures, digits = direction.pressures(), None
    top, pressure, t = largest(None)
    value = top
    if Direction.doubtful(direction):  # the upper bound is for the sum of the numbers, a lower one only where each PLOG line has a rate
        value, pressure, t = largest(defined)
    ratio, low = ratios[pressure], "0" if value is None else rounded_down(value)
    if top is None:  # k is nowhere certainly positive, so any bound will do
        start, tolerance = min(factors) / 2, Fraction(1)
    else:
        start = Fraction(rounded_down(top))
        tolerance = tolerance_at(start, factors)
    high, nodes = enclose(ratios, parts, start, tolerance, factors if top is not None else (),
                          direction.name) if bounded else (None, None)
    if Fraction(low) > min(factors):
        smallest = ratio.within_digits(t) if defined(pressure, t, COMPATIBLE) else None
        digits = {"T": str(t), "low": "0" if smallest is None else rounded_down(smallest)}
    item = {"channels": [c.name for c in direction.channels], "direction": direction.label, "class": direction.kind,
            "T": str(t), "low": low, "high": high,
            "verdicts": {str(f): verdict(Fraction(low), high and Fraction(high), f) for f in factors},
            "within_digits": digits}
    if direction.plog():
        return {**item, "P": pressure, "nodes": nodes, "positive": positive, "not_positive": not_positive}
    return {**item, "nodes": nodes and nodes[None]}


def certify_one_sided(direction, problem, factors):
    """The item for a direction of Problem.one_sided: a lower bound for all transport entries of its reactants."""
    item = certify(direction, problem, factors, one_sided=True)
    return {**item, "entries": entries_text(direction, problem),
            "reason": ENTRIES_DIFFER if "UNKNOWN" in item["verdicts"].values() else None}


def witness(direction, problem, factors, gas, pressures):
    """The item for falloff lines of one direction in this gas: for each F the lowest pressure at which k > F k_lim."""
    rate, points = AtPressure(direction, problem, gas), {str(f): None for f in factors}
    if rate.obstacle is None:
        parts = segments(rate.ratio, problem.first, problem.last)
        for pressure in sorted(pressures, key=Fraction):
            best = peak(lambda t: rate.at(t, Fraction(pressure)), parts)
            low = best and below(Fraction(rounded_down(best[0])), ".6g")  # the reports print it as it is
            for f in factors if best else ():
                if points[str(f)] is None and Fraction(low) > f:
                    points[str(f)] = {"T": str(best[1]), "P": pressure, "low": low}
            if all(points.values()):
                break
    return {"channels": [c.name for c in direction.channels], "direction": direction.label, "reason": rate.obstacle,
            "at": points, "verdicts": {f: "REFUTED" if point else "UNKNOWN" for f, point in points.items()}}


def certificate(problem, factors, gas=BATH, pressures=PRESSURES):
    """The certificate for all tested directions, without the hashes of the input files."""
    return {"claim": CLAIM, "range": [str(problem.first), str(problem.last)], "factors": [str(f) for f in factors],
            "definition": problem.definition,
            "assumptions": assumptions(problem.definition, problem.mechanism.energy_unit, problem.labelled),
            "items": [certify(direction, problem, factors) for direction in problem.directions.values()],
            "one_sided": [certify_one_sided(direction, problem, factors) for direction in problem.one_sided.values()],
            "witness_claim": WITNESS_CLAIM, "gas": gas, "pressures": list(pressures),
            "witnesses": [witness(d, problem, factors, gas, pressures) for d in problem.falloffs().values()]}
