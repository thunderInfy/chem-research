"""python experiments/survey1/falloff.py [KEY ...]

A float estimate on a grid, not certified: what could be said about k(T, P) of falloff lines, and not only about their printed
kinf(T)? The formulas, the bounds with their proofs and the results are in notes/falloff-pressure.md. Writes
results/falloff.json (only with no KEY).

    (U) k(T, P) <= F k_lim at every T in the range, every pressure and every mixture. Tested with the bound
        kinf max(1, Fcent) for TROE, kinf for LOW alone, kinf d T^e max(1, B) for SRI, B = a exp(-b/T) + exp(-T/c).
    (W) k(T, P) > F k_lim at one T, pressure and mixture. Tested at F = 1 for each direction above k_lim with its printed kinf,
        and for each one below it whose bound is above it or missing.

Two readings of TROE lines with a 0:
    printed   exp(-T/0) is not defined, so no bound; T** = 0 is a term exp(0) = 1
    program   as Cantera: exp(-T/0) = 0, no third term for T** = 0, and Fcent is at least 1e-300
All rates at a finite pressure are in the second one.

[M] = P/(R T) with all efficiencies 1 (a choice, not a mixture of the files), or pure N2 with its printed efficiency. For a
line with a named collider (+X) the first is pure X; in pure N2 it has no rate unless X is N2.

Temperatures: every STEP K. The numbers above F for the printed kinf are compared with the certified ones in results/KEY.json."""
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import survey  # noqa: E402
from finf import exponentials, numbers  # noqa: E402
from mechanisms import FACTORS, MECHANISMS, RANGES, options  # noqa: E402

from chemcert import collision_check as single  # noqa: E402
from chemcert import collision_total_check as total  # noqa: E402
from chemcert.balance_check import ball, log_ball  # noqa: E402
from chemcert.mechanism import parse_rate_number  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results"
STEP = 1
PRESSURES = 0.01, 0.1, 1, 10, 100  # atm
SCAN = np.arange(-6, 14.01, 0.05)  # log10 of the pressures in atm among which the first one above the limit is searched
GAS = 82.05736608  # cm3 atm/(mol K)
TINY = -300.0  # log10 of the smallest Fcent, as in Cantera
UNDEFINED = "Fcent or B is not defined as printed"
SIGNS = "A of kinf and of k0 have opposite signs"
CENTRE = "Fcent > 1 or B > 1"
NONE = "no main sum"


# --- One falloff line ---

def log10(x):
    """Of a ball >= 0, as a float."""
    return float(x.log() / arb(10).log()) if x > 0 else -np.inf


@dataclass
class Line:
    """The numbers of a falloff line on a grid of temperatures, as arrays. printed and program are log10 of Fcent (TROE) or of B
    (SRI) in the two readings, NaN where not defined; scale is d T^e."""
    form: str
    low: np.ndarray  # log10(k0/kinf), k0/kinf in cm3/mol; -inf if k0 = 0; NaN if the signs differ
    printed: np.ndarray
    program: np.ndarray
    scale: np.ndarray


def centre(data, t, printed):
    """Fcent of a TROE line at t as a ball, or None if it is not defined."""
    a, t3, t1, *t2 = data
    if printed and not (t3 and t1):
        return None
    terms = [(c, -t / x) for c, x in ((1 - a, t3), (a, t1)) if x]
    terms += [(1, -x / t) for x in t2 if x or printed]
    found = exponentials(terms)
    return found if found > 0 or not printed else None


def read(r, grid, kelvin):
    """The Line of a reaction with LOW."""
    texts = dict(zip(r.keywords, r.data))
    a0, n0, e0 = [parse_rate_number(x).value for x in texts["LOW"].split()]  # reads 4.8749+04 too
    data = {key: numbers(texts[key]) for key in ("TROE", "SRI") if key in texts}
    a, n, e = r.forward.a.value, r.forward.n.value, r.forward.e.value
    if a0 / a < 0:
        low = np.full(len(grid), np.nan)
    elif a0 == 0:
        low = np.full(len(grid), -np.inf)
    else:
        low = np.array([log10(ball(a0 / a) * (ball(n0 - n) * log_ball(t) - ball((e0 - e) * kelvin / t)).exp()) for t in grid])
    one = np.ones(len(grid))
    if "TROE" in data:
        printed = [centre(data["TROE"], t, True) for t in grid]
        program = [centre(data["TROE"], t, False) for t in grid] if 0 in data["TROE"] or None in printed else printed
        return Line("TROE", low, np.array([np.nan if x is None else log10(x) for x in printed]),
                    np.array([max(TINY, log10(x)) for x in program]), one)
    if "SRI" in data:
        a, b, c, *more = data["SRI"]
        brackets = [exponentials([(a, -b / t), (1, -t / c)]) if c else arb(-1) for t in grid]
        found = np.array([np.nan if x < 0 else log10(x) for x in brackets])
        scale = [float(ball(more[0]) * (ball(more[1]) * log_ball(t)).exp()) for t in grid] if more else one
        return Line("SRI", low, found, found, np.array(scale))
    return Line("LOW", low, 0 * one, 0 * one, one)


def blend(line, log_m, reading="program"):
    """k/kinf at log10 [M], [M] in mol/cm3: a number, or an array over the grid."""
    log_pr, log_f = line.low + log_m, getattr(line, reading)
    with np.errstate(all="ignore"):
        share = 1 / (1 + 10.0**-log_pr)
        if line.form == "LOW":
            return share
        if line.form == "SRI":
            power = 1 / (1 + log_pr**2)
            factor = line.scale * np.where(power > 0, 10.0**(log_f * power), 1)
        else:
            x = log_pr - 0.4 - 0.67 * log_f
            below = 0.75 - 1.27 * log_f - 0.14 * x
            # 1/(1 + (x/below)^2), written without the pole at below = 0
            factor = 10.0**(log_f * below**2 / (below**2 + x**2))
        return np.where(log_pr == -np.inf, 0, share * factor)


def bound(line, reading):
    """The bound on k/kinf over all [M] of Proposition 1, NaN where there is none."""
    return np.where(np.isnan(line.low), np.nan, line.scale * np.maximum(1, 10.0**getattr(line, reading)))


# --- Sums of lines ---

class Case:
    """A mechanism on a grid of temperatures (fractions). `rates` below is a list of (channel name, array): the rate constant over
    k_lim, for a falloff line that of its printed kinf, over Kc in reverse."""

    def __init__(self, problem, grid):
        self.problem, self.grid, self.t = problem, grid, np.array([float(t) for t in grid])
        self.of_line, self.lines = {str(r.line): r for r in problem.mechanism.reactions}, {}

    def rates(self, direction):
        """direction: without PLOG tables. In floats, from the terms that the checker evaluates with balls."""
        ratio, found = single.Ratio(direction, self.problem), []
        limit, cuts = ratio.limit, sorted(set(ratio.tmid.values()))
        x = self.t / float(limit.eps)
        omega = float(limit.a) * x**-float(limit.b) + sum(float(c) * np.exp(-float(d) * x) for c, d in limit.terms)
        log_limit = float(limit.log_scale) + np.log(self.t) / 2 + np.log(omega)
        piece = np.array([sum(t > cut for cut in cuts) for t in self.grid])  # at one T = Tmid the data below it count
        for i in np.unique(piece):
            at = piece == i
            first, t = self.grid[int(np.argmax(at))], self.t[at]
            found.append([float(term.a) * np.exp(np.polyval([float(c) for c in reversed(term.c)] + [float(term.p)], t)
                                                 + float(term.q) * np.log(t) + float(term.r) / t - log_limit[at])
                          for term in ratio.terms(first, first)])
        return [(c.name, np.concatenate(k)) for c, k in zip(direction.channels, zip(*found), strict=True)]

    def line(self, name):
        """The Line behind a channel name, or None if it is no falloff line."""
        r = self.of_line[name[:-1]]
        if r.falloff and r.line not in self.lines:
            self.lines[r.line] = read(r, self.grid, self.problem.kelvin)
        return self.lines[r.line] if r.falloff else None

    def bounded(self, rates, reading):
        """The sum over k_lim, with the bound of each falloff line. One with a negative kinf has the bound 0, except for SRI with
        d < 0: there it is max(0, kinf d) T^e max(1, B)."""
        return sum(k if self.line(name) is None else np.maximum(0, k * bound(self.line(name), reading)) for name, k in rates)

    def efficiency(self, name, gas):
        """Of this line in a gas of efficiency 1 (None), or in the pure gas of this name."""
        r = self.of_line[name[:-1]]
        if gas is None:
            return 1.0
        return float(r.efficiencies.get(gas, 1)) if r.collider == "M" else float(r.collider == gas)

    def at(self, rates, pressure, gas=None):
        """k(T, P)/k_lim on the grid, at a pressure in atm."""
        found = np.zeros(len(self.t))
        for name, k in rates:
            line, efficiency = self.line(name), self.efficiency(name, gas)
            if line is None:
                found += k
            elif efficiency:
                found += k * blend(line, np.log10(pressure * efficiency / (GAS * self.t)))
        return found

    def first_above(self, rates, gas=None):
        """[pressure in atm at which k/k_lim first passes 1 somewhere on the grid, that T], or None."""
        above = [self.at(rates, 10.0**x, gas).max() > 1 for x in SCAN]
        if not any(above):
            return None
        i = above.index(True)
        low, high = (SCAN[i - 1], SCAN[i]) if i else (SCAN[0], SCAN[0])
        for _ in range(40):
            middle = (low + high) / 2
            low, high = (low, middle) if self.at(rates, 10.0**middle, gas).max() > 1 else (middle, high)
        return [number(10.0**high), int(self.t[self.at(rates, 10.0**high, gas).argmax()])]

    def highest(self, rates, reading):
        """The largest k/k_lim over the grid and all [M], efficiencies 1, by a scan of log10 Pr of the first line, and at the [M]
        where F = Fcent for each TROE line: that peak is narrow if N is near 0."""
        lines = [self.line(name) for name, _ in rates]
        places = [x - lines[0].low for x in np.arange(-6, 20, 0.01)]
        places += [0.4 + 0.67 * getattr(line, reading) - line.low for line in lines if line.form == "TROE"]
        return max(float(np.nanmax(sum(k * blend(line, x, reading) for line, (_, k) in zip(lines, rates)))) for x in places)

    def no_bound(self, rates):
        """Why a falloff line has no bound in the printed reading, or None."""
        lines = [self.line(name) for name, _ in rates if self.line(name)]
        return (SIGNS if any(np.isnan(x.low).any() for x in lines) else
                UNDEFINED if any(np.isnan(x.printed).any() for x in lines) else None)

    def peak(self, values):
        """[largest value, its T]"""
        return [number(values.max()), int(self.t[values.argmax()])]


def number(x):
    return float(f"{float(x):.4g}")


# --- The three questions ---

def refuted(verdicts, kind):
    """The certified numbers of REFUTED by F."""
    return {str(f): verdicts.get(kind, {}).get(str(f), {}).get("REFUTED", 0) for f in FACTORS}


def single_directions(case, directions):
    bounds, pressures, counts = [], [], {str(f): Counter() for f in FACTORS}
    for d in directions:
        rates = case.rates(d)
        kinf, missing = sum(k for _, k in rates), case.no_bound(rates)
        upper = {"program": case.bounded(rates, "program"), **({} if missing else {"printed": case.bounded(rates, "printed")})}
        entry = {"channels": [c.name for c in d.channels], "direction": d.label,
                 "form": "+".join(case.line(c.name).form for c in d.channels)}
        fails = {"printed": [], "program": []}
        for f in FACTORS:
            count = counts[str(f)]
            count["kinf above F" if kinf.max() > f else "kinf below F"] += 1
            if kinf.max() <= f:
                for reading, failed in fails.items():
                    if reading in upper and upper[reading].max() <= f:
                        count[f"bound below F, {reading}"] += 1
                    else:
                        failed.append(f)
        if any(fails.values()):
            bounds.append({**entry, "fails at F": fails, "reason": missing or CENTRE, "kinf": case.peak(kinf),
                           "bound": {reading: case.peak(values) for reading, values in upper.items()},
                           "largest over T and [M]": {reading: number(case.highest(rates, reading)) for reading in upper}})
        if kinf.max() > 1 or any(1 in failed for failed in fails.values()):
            pressures.append({**entry, "kinf": case.peak(kinf),
                              "at P": {str(p): case.peak(case.at(rates, p)) for p in PRESSURES},
                              "first above 1": case.first_above(rates),
                              "N2 efficiency": [case.efficiency(name, "N2") for name, _ in rates],
                              "at P in N2": {str(p): case.peak(case.at(rates, p, "N2")) for p in PRESSURES},
                              "first above 1 in N2": case.first_above(rates, "N2")})
    above = [x for x in pressures if x["kinf"][0] > 1]
    for gas in ("", " in N2"):
        for p in PRESSURES:
            counts["1"][f"kinf and k at {p} atm{gas} above 1"] = sum(x[f"at P{gas}"][str(p)][0] > 1 for x in above)
        counts["1"][f"kinf and k at some P{gas} above 1"] = sum(x[f"first above 1{gas}"] is not None for x in above)
    return {"directions": len(directions), "counts": counts, "bound fails": bounds, "k at a pressure": pressures}


def pair_sums(case, totals):
    """What the bounds would make of the sums of every pair with A + B (+M)."""
    today = {d.reactants: d.kind for d in totals.sums.values() if d.kind != total.AT_HIGH_PRESSURE}
    found, above = [], {str(f): 0 for f in FACTORS}
    for d in totals.sums.values():
        if d.kind != total.AT_HIGH_PRESSURE:
            continue
        # This class has only its highest pressure; for the bound every printed one counts
        whole = single.Direction(d.label, d.reactants, d.kind, d.channels)
        slices = [case.rates(at) for at, _ in whole.slices().values()]
        kinf = sum(k for _, k in slices[-1])
        for f in FACTORS:
            above[str(f)] += bool(kinf.max() > f)
        missing = case.no_bound(slices[0])
        plain = [[k for name, k in rates if case.line(name) is None] for rates in slices]
        found.append({"pair": d.label, "today": today.get(d.reactants, NONE),
                      "falloff lines": sorted({c.name for c in d.channels if case.line(c.name)}),
                      "stays out": sorted({reason for *_, reason in d.left_out} | ({missing} if missing else set())),
                      "main": number(max(np.max(sum(ks)) for ks in plain)) if plain[0] else 0.0,
                      "bound": number(max(case.bounded(rates, "program" if missing else "printed").max() for rates in slices)),
                      "with kinf": number(kinf.max())})
    counts = {}
    for kind in (total.INCOMPLETE, total.LOW_DENSITY, NONE):
        of_kind = [x for x in found if x["today"] == kind]
        done = [x for x in of_kind if not x["stays out"]]
        counts[kind] = {
            **({} if kind == NONE else {"sums today": sum(k == kind for k in today.values())}),
            "with (+M)": len(of_kind), "would be complete": len(done),
            "stays out": Counter(reason for x in of_kind for reason in x["stays out"]),
            "complete": {str(f): {"bound below F": sum(x["bound"] <= f for x in done), "main above F": sum(x["main"] > f for x in done),
                                  "undecided": sum(x["main"] <= f < x["bound"] for x in done)} for f in FACTORS}}
    return {"counts": counts, "with kinf above F": above,
            "complete, bound above 1": [x for x in found if not x["stays out"] and x["bound"] > 1]}


def one(job):
    key, name = job
    low, high = map(int, RANGES[name])
    problem = single.load(*survey.sources(key), Fraction(low), Fraction(high), **options(key))
    case = Case(problem, [Fraction(t) for t in range(low, high + 1, STEP)])
    published = json.loads((RESULTS / f"{key}.json").read_text(encoding="utf-8"))["collision"][name]
    out = {"temperatures": len(case.grid),
           "single": single_directions(case, [d for d in problem.directions.values() if d.kind == single.HIGH_PRESSURE]),
           "sums": pair_sums(case, total.Totals(problem))}
    ours = {f: count["kinf above F"] for f, count in out["single"]["counts"].items()}
    out["agrees with the certified numbers of REFUTED"] = [
        ours == refuted(published["verdicts"], single.HIGH_PRESSURE),
        out["sums"]["with kinf above F"] == refuted(published["total"]["verdicts"], total.AT_HIGH_PRESSURE)]
    out["TROE with commas, which the checker does not read"] = [
        r.line for r in problem.mechanism.reactions if r.line in case.lines and any("," in text for text in r.data)]
    return key, name, out


def add(a, b):
    """The sum of two nested dictionaries of numbers."""
    if isinstance(a, dict) or isinstance(b, dict):
        a, b = a or {}, b or {}
        return {k: add(a.get(k), b.get(k)) for k in {**a, **b}}
    return (a or 0) + (b or 0)


def main(keys):
    found, totals = {}, {name: {"single": {}, "sums": {}} for name in RANGES}
    jobs = [(key, name) for key in keys or MECHANISMS for name in RANGES]
    with ProcessPoolExecutor(2) as pool:
        for key, name, out in pool.map(one, jobs):
            found.setdefault(key, {})[name] = out
            for what in totals[name]:
                totals[name][what] = add(totals[name][what], out[what]["counts"])
            print(key, name, "agrees with the certified numbers of REFUTED:",
                  out["agrees with the certified numbers of REFUTED"], flush=True)
    print(json.dumps(totals, indent=1))
    if not keys:
        text = json.dumps({"what": "float estimate on a grid, not certified", "step in K": STEP,
                           "[M]": "P/(R T) with all efficiencies 1, or pure N2 with its printed efficiency",
                           "ratios": "k/k_lim, as [largest value, its T in K]; pressures in atm",
                           "all mechanisms": totals, "mechanisms": found}, indent=1)
        (RESULTS / "falloff.json").write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
