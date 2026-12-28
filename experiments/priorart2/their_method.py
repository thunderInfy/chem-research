"""python experiments/priorart2/their_method.py [KEY ...]            compare, and write results/KEY.json (aramco, ffcm1)
python experiments/priorart2/their_method.py --table1            the 11 directions of their Table 1 in AramcoMech 3.0

The collision-limit screening of Yalamanchi, Tingas, Im and Sarathy, Int. J. Chem. Kinet. 52 (2020) 599-610, doi
10.1002/kin.21373, as we implemented it from the description, in floating point. It is not their code, and what it prints
is not their result. their_list.py compares it with the list they printed.

Their rule: k_lim with the (2,2)* fit of Neufeld et al. (the paper writes (1,1)*, but their code and the k_coll they
printed are those of (2,2)*) and no factor 1/2 for A + A; T = 300, 350, ..., 2000 K; every
reaction line and direction by itself; the high-pressure limit for (+M); a PLOG line at each pressure printed in it; the
reverse rate is kf/Kc, or the printed one; a violation is k > k_lim.

Our choices where the description leaves something open: the first of several transport entries of one species counts;
thermo polynomials are used outside the temperatures of their cards; Kc has the standard pressure 1 atm. Only lines with
mass-action rates that our certified check can read are screened. The M of a PLOG line is dropped, since its rate depends on
the pressure already. That adds the reverse of C4H6+M=A+B+M, three lines of AramcoMech 3.0. With them we screen as many
directions as they count in the Supporting Information, in each of their six classes; until 2026-12-28 we left them out.

The comparison is with the REFUTED directions at F = 1 in experiments/survey1/results/KEY.json. --table1 also needs the
certificates in out/survey1/ (experiments/survey1/survey.py search aramco)."""
import json
import math
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "survey1"))
from mechanisms import OUT, RANGES, options, paths  # noqa: E402

from chemcert import collision_check  # noqa: E402
from chemcert.mechanism import plog_table  # noqa: E402
from chemcert.outward import below  # noqa: E402
from chemcert.transport import ATOMIC_WEIGHTS  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results"
CERTIFIED = ROOT / "experiments" / "survey1" / "results"
GRID = range(300, 2001, 50)
R, AVOGADRO, ATM = 8.31446261815324, 6.02214076e23, 101325.0
HALF, SUM = "factor 1/2 for A + A", "sum over DUPLICATE lines"
BETWEEN, OUTSIDE = "temperature between their grid points", "temperature outside 300-2000 K"

# (number and direction in their Table 1, for AramcoMech 1.3; line and direction in the AramcoMech 3.0 file)
TABLE_1 = ((1, "608f"), (2, "611f"), (3, "616f"), (4, "617f"), (5, "1552f"), (6, "1397f"), (7, "923r"), (8, "1646r"),
           (9, "1788r"), (10, "2367r"), (11, "786r"))


def limit(sigma, eps, mass, t):
    """N_A sigma^2 sqrt(8 pi kB T/mu) Omega in cm3/(mol s); sigma in Angstrom, eps in K, reduced mass in g/mol."""
    x = t / eps
    omega = 1.16145 * x**-0.14874 + 0.52487 * math.exp(-0.7732 * x) + 2.16178 * math.exp(-2.43787 * x)
    return AVOGADRO * sigma**2 * 1e-14 * math.sqrt(8000 * math.pi * R * t / mass) * omega


def arrhenius(rate, t):
    a, n, e = rate
    return a * t**n * math.exp(-e / t)


class Way:
    """One direction of one reaction line, with two reactant molecules."""

    def __init__(self, line, way, reactants, rate, thermal, problem, standard_pressure=ATM):
        self.line, self.way, self.name = line, way, f"{line.line}{way}"
        self.reactants, self.thermal, self.standard_pressure = reactants, thermal, standard_pressure

        def numbers(x):
            return float(x.a.value), float(x.n.value), float(x.e.value * problem.kelvin)

        self.rate, self.table = numbers(rate), None
        if "PLOG" in line.keywords:
            self.table = [(float(p.value), [numbers(x) for x in rates]) for p, rates in plog_table(line)[0]]
        pair = [problem.transport.entries[name][0] for name in reactants]
        self.sigma = sum(float(x.sigma.value) for x in pair) / 2
        self.eps = math.sqrt(math.prod(float(x.eps.value) for x in pair))
        a, b = (sum(float(ATOMIC_WEIGHTS[e.upper()] * n) for e, n in problem.thermo.species[s].composition.items() if n)
                for s in reactants)
        self.mass = a * b / (a + b)
        self.cards = []
        if thermal:
            for name, nu in line.nu.items():
                card = problem.thermo.species[name]
                self.cards.append((float(nu), float(card.tmid.value), [float(x.value) for x in card.low],
                                   [float(x.value) for x in card.high]))

    @property
    def equation(self):
        sides = self.line.left, self.line.right
        tail = "(+M)" if self.line.falloff else ""
        return "=>".join("+".join((f"{n} " if n != 1 else "") + s for s, n in side.items()) + tail
                         for side in (sides if self.way == "f" else sides[::-1]))

    def pressures(self):
        return [p for p, _ in self.table] if self.table else [None]

    def forward(self, t, p):
        """The printed rate at t, for a PLOG line at p in atm."""
        if not self.table:
            return arrhenius(self.rate, t)
        ks = [(q, sum(arrhenius(x, t) for x in rates)) for q, rates in self.table]
        if p <= ks[0][0]:
            return ks[0][1]
        for (q1, k1), (q2, k2) in zip(ks, ks[1:]):
            if p <= q2:
                w = math.log(p / q1) / math.log(q2 / q1)
                return k2 if w == 1 else k1 ** (1 - w) * k2**w
        return ks[-1][1]

    def ln_kc(self, t):
        """Of the forward reaction, in mol/cm3."""
        total = 0.0
        for nu, tmid, low, high in self.cards:
            a = low if t <= tmid else high
            h = sum(a[i] * t**i / (i + 1) for i in range(5)) + a[5] / t
            s = a[0] * math.log(t) + sum(a[i] * t**i / i for i in range(1, 5)) + a[6]
            total -= nu * (h - s)
        return total + sum(nu for nu, *_ in self.cards) * math.log(self.standard_pressure / (R * t) * 1e-6)

    def factor(self, t):
        """What turns the printed rate at t into k/k_lim. It does not depend on the pressure."""
        return (math.exp(-self.ln_kc(t)) if self.thermal else 1) / limit(self.sigma, self.eps, self.mass, t)

    def ratio(self, t, p=None):
        return self.forward(t, p) * self.factor(t)

    def largest(self, t):
        """(largest k/k_lim over the printed pressures, that pressure or None)"""
        k, p = max((self.forward(t, p), p or 0) for p in self.pressures())
        return k * self.factor(t), p or None


def directions(problem, **settings):
    """{name: Way} of everything their rule screens."""
    found = {}
    for r in problem.mechanism.reactions:
        if set(r.keywords) & collision_check.OTHER_RATE_FORMS or not collision_check._mass_action(r):
            continue
        if r.falloff and "LOW" not in r.keywords:
            continue
        for way, left, rate, thermal in (("f", r.left, r.forward, False),
                                         ("r", r.right, r.reverse or r.forward, not r.reverse)):
            if "PLOG" in r.keywords:
                left = {name: n for name, n in left.items() if name != "M"}
            if "M" in left or sum(left.values()) != 2 or any(n not in (1, 2) for n in left.values()):
                continue
            if way == "r" and thermal and r.arrow == "=>":
                continue
            reactants = [name for name, n in left.items() for _ in range(int(n))]
            if all(name in problem.transport.entries for name in reactants):
                found[f"{r.line}{way}"] = Way(r, way, reactants, rate, thermal, problem, **settings)
    return found


def screen(ways):
    """{name: {T: (largest k/k_lim over the printed pressures, that pressure)}} of the directions with k > k_lim, with
    the temperatures of the grid at which they exceed it."""
    found = {}
    for name, way in ways.items():
        at = {t: way.largest(float(t)) for t in GRID}
        if over := {t: x for t, x in at.items() if x[0] > 1}:
            found[name] = over
    return found


def missing_from_theirs(item, ways):
    """The smallest sets of our choices that, put into their rule, make this certified direction exceed the limit."""
    lines = [ways[name] for name in item["channels"]]
    t, p = float(Fraction(item["T"])), float(item["P"]) if "P" in item else None
    half = len(set(lines[0].reactants)) == 1
    pressures = sorted({q for way in lines for q in way.pressures() if q} | ({p} if p else set())) or [None]
    other = BETWEEN if GRID[0] <= t <= GRID[-1] else OUTSIDE
    enough = []
    for size in range(1, 4):
        for chosen in combinations((HALF, other, SUM), size):
            if HALF in chosen and not half or SUM in chosen and len(lines) == 1:
                continue
            if any(set(e) <= set(chosen) for e in enough):
                continue
            groups = [(lines, pressures)] if SUM in chosen else [([way], way.pressures()) for way in lines]
            ts = {*map(float, GRID), *([t] if other in chosen else [])}
            largest = max(sum(way.ratio(x, q) for way in group) for group, qs in groups for x in ts for q in qs)
            if largest * (2 if HALF in chosen else 1) > 1:
                enough.append(chosen)
    return [" and ".join(e) for e in enough] or ["not explained"]


def compare(theirs, ways, certified, problem):
    """certified: the REFUTED directions of the range of this problem. A direction of ours may have several lines."""
    first, last = float(problem.first), float(problem.last)
    excluded = {f"{line}{way}": reason for line, way, _, reason in problem.excluded}
    known = {name: item for item in certified for name in item["channels"]}
    both = [item for item in certified if any(name in theirs for name in item["channels"])]
    rows = {"both": [describe(theirs, ways, item["channels"]) | {"certified": item["low"]} for item in both],
            "only theirs": [], "only ours": []}
    groups = {}
    for name in theirs:
        if name not in known:
            groups.setdefault(next((d.name for d in problem.directions.values() if name in d.name.split("+")), name),
                              []).append(name)
    for names in groups.values():
        reasons = {excluded[n] for n in names if n in excluded}
        if not reasons:
            inside = [t for n in names for t in theirs[n] if first <= t <= last]
            reasons = {"not explained" if inside else "only at temperatures outside our range"}
        rows["only theirs"].append(describe(theirs, ways, names) | {"reason": "; ".join(sorted(reasons))})
    for item in certified:
        if item not in both:
            rows["only ours"].append({
                "channels": item["channels"], "direction": item["direction"], "class": item["class"],
                "certified": item["low"], "T": item["T"], **({"P": item["P"]} if "P" in item else {}),
                "reason": "; or ".join(missing_from_theirs(item, ways))})
    return rows


def describe(theirs, ways, names):
    """The largest finding of their rule among these lines."""
    names = [n for n in names if n in theirs]
    ratio, t, p, name = max((x, t, p or 0, n) for n in names for t, (x, p) in theirs[n].items())
    temperatures = sorted({t for n in names for t in theirs[n]})
    return {"channels": names, "direction": ways[name].equation, "ratio": float(f"{ratio:.4g}"), "T": t,
            **({"P": p} if p else {}), "exceeds at": f"{temperatures[0]}-{temperatures[-1]} K, {len(temperatures)} points"}


def load(key, ends):
    return collision_check.load(*paths(key), *map(Fraction, ends), None, **options(key))


def run(key):
    """Compare on both ranges and write results/KEY.json."""
    result = {"rule": "that of Yalamanchi et al. (2020) as we implemented it, in floating point; not their result"}
    certified = json.loads((CERTIFIED / f"{key}.json").read_text(encoding="utf-8"))["collision"]
    problems = {name: load(key, ends) for name, ends in RANGES.items()}
    first = next(iter(problems.values()))  # their rule has its own temperatures, so either will do
    ways = directions(first)
    theirs = screen(ways)
    # A standard pressure of 1 bar changes reverse rates by 1.3 % per molecule gained or lost
    bar = screen(directions(first, standard_pressure=1e5))
    result |= {"the same list with a standard pressure of 1 bar": set(bar) == set(theirs)}
    result |= {"screened": len(ways), "exceeding": [
        describe(theirs, ways, [n]) for n in sorted(theirs, key=lambda n: -max(x for x, _ in theirs[n].values()))]}
    for name, problem in problems.items():
        refuted = [item for item in certified[name]["exceeding"] if item["verdicts"]["1"] == "REFUTED"]
        rows = compare(theirs, ways, refuted, problem)
        result[name] = {"certified": len(refuted), **rows}
        print(f"{key} {name}: {len(ways)} line directions screened, {len(theirs)} exceed; certified {len(refuted)}; both "
              f"{len(rows['both'])}")
        for side in ("only theirs", "only ours"):
            print(f"  {side} {len(rows[side])}: {dict(Counter(row['reason'] for row in rows[side]))}")
            for row in rows[side]:
                print("   ", row)
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / f"{key}.json").write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")


def table_1():
    """The largest certified k/k_lim of these directions, from the certificates."""
    rows = []
    for name, ends in RANGES.items():
        problem = load("aramco", ends)
        excluded = {f"{line}{way}": reason for line, way, _, reason in problem.excluded}
        ways = directions(problem)
        theirs = screen(ways)
        items = json.loads((OUT / f"aramco-{name}.json").read_text(encoding="utf-8"))["items"]
        by_channel = {channel: item for item in items for channel in item["channels"]}
        for number, channel in TABLE_1:
            item = by_channel.get(channel)
            rows.append({"number": number, "line": channel, "direction": ways[channel].equation, "range": name,
                         **({"channels": item["channels"], "low": item["low"], "high": item["high"], "T": item["T"],
                             "verdict": item["verdicts"]["1"]} if item else {"not tested": excluded[channel]}),
                         "their rule": describe(theirs, ways, [channel]) if channel in theirs else None})
            print(number, channel, ways[channel].equation, name,
                  f"{below(item['low'], '.3g')} at {float(Fraction(item['T'])):.5g} K {item['verdicts']['1']} "
                  f"{item['channels']}" if item else excluded[channel],
                  "| their rule:", rows[-1]["their rule"] and rows[-1]["their rule"]["exceeds at"])
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "table1.json").write_text(json.dumps(rows, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if sys.argv[1:] == ["--table1"]:
        table_1()
    else:
        for key in sys.argv[1:] or ("aramco", "ffcm1"):
            run(key)
