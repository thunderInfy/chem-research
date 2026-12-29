"""python experiments/survey1/finf.py [KEY ...]

A float estimate on a grid of temperatures, not certified: which verdicts about falloff lines would be others if the tested
number were the value of the rate formula at infinite pressure, kinf Finf, and not the printed kinf(T)? Writes
results/finf.json (only with no KEY).

In the CHEMKIN formula k = kinf Pr/(1 + Pr) F. For Pr -> infinity:
    LOW alone  F = 1
    TROE       log10 F = log10 Fcent/(1 + (x/(N - 0.14 x))^2), and x/(N - 0.14 x) -> -1/0.14, so Finf = Fcent^(1/(1 + 1/0.14^2))
    SRI        F = d T^e (a exp(-b/T) + exp(-T/c))^X with X -> 0, so Finf = d T^e, or 1 without d and e
The factor is the same for both directions of a line. If all efficiencies are zero, k = 0 at every pressure: listed. T** = 0 is
read as no third term, as Cantera does. Where T3 or T1 is 0, Fcent is not defined as printed: listed, and Finf = 1 is taken.

The directions are those of the class "high-pressure limit" of chemcert.collision_check and the sums "with high-pressure
limits" of chemcert.collision_total_check, there with the PLOG lines at their highest printed pressure. The temperatures are
every STEP K from the first to the last of a range. The numbers above F for the printed kinf are compared with the certified
ones in results/KEY.json."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import exp
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import survey  # noqa: E402
from mechanisms import FACTORS, MECHANISMS, RANGES, options  # noqa: E402

from chemcert import collision_check as single  # noqa: E402
from chemcert import collision_total_check as total  # noqa: E402
from chemcert.balance_check import ball, log_ball  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results"
STEP = 1
POWER = 1 / (1 + 1 / 0.14**2)


def numbers(text):
    return [float(x.upper().replace("D", "E")) for x in text.replace(",", " ").split()]


def factor(r, t):
    """Finf of a falloff line at t, or None if it is not defined as printed."""
    data = dict(zip(r.keywords, r.data))
    try:
        if "TROE" in data:
            a, t3, t1, *t2 = numbers(data["TROE"])
            centre = (1 - a) * exp(-t / t3) + a * exp(-t / t1) + sum(exp(-x / t) for x in t2 if x)
            return centre**POWER if centre > 0 else None
        if "SRI" in data:
            _, _, _, *more = numbers(data["SRI"])
            return more[0] * t ** more[1] if more else 1.0
    except (ZeroDivisionError, OverflowError):
        return None
    return 1.0


def always_zero(r, species):
    """Whether [M] is 0 at every pressure: no species has an efficiency other than 0."""
    return bool(r.efficiencies) and all(r.efficiencies.get(name, 1) == 0 for name in species)


def largest(direction, problem, of_line, grid, factors):
    """((largest k/k_lim, T) with the printed kinf, the same with kinf Finf)."""
    ratio, best = single.Ratio(direction, problem), [(0.0, None), (0.0, None)]
    for t in grid:
        point, log_t = ball(t), log_ball(t)
        limit, sums = ratio.limit.log(point, log_t), [0.0, 0.0]
        for channel, term in zip(direction.channels, ratio.terms(t, t)):
            k, r = float(term.a * (term.exponent(point, log_t) - limit).exp()), of_line[channel.name[:-1]]
            if r.falloff and (r.line, t) not in factors:
                factors[r.line, t] = factor(r, float(t))
            f = factors[r.line, t] if r.falloff else 1.0
            sums = [sums[0] + k, sums[1] + k * (1.0 if f is None else f)]
        best = [max(old, (x, int(t)), key=lambda pair: pair[0]) for old, x in zip(best, sums)]
    return best


def one(job):
    key, name = job
    low, high = RANGES[name]
    problem = single.load(*survey.sources(key), Fraction(low), Fraction(high), **options(key))
    reactions, grid = problem.mechanism.reactions, [Fraction(t) for t in range(low, high + 1, STEP)]
    of_line, factors = {str(r.line): r for r in reactions}, {}
    published = json.loads((RESULTS / f"{key}.json").read_text(encoding="utf-8"))["collision"][name]
    sums = [d for d in total.Totals(problem).sums.values() if d.kind == total.AT_HIGH_PRESSURE]
    out = {"temperatures": len(grid)}
    for what, directions, kind, verdicts in (
            ("single", [d for d in problem.directions.values() if d.kind == single.HIGH_PRESSURE], single.HIGH_PRESSURE,
             published["verdicts"]),
            ("sums", sums, total.AT_HIGH_PRESSURE, published["total"]["verdicts"])):
        above, changed = {str(f): [0, 0] for f in FACTORS}, []
        for d in directions:
            at = list(d.slices().values())[-1][0] if d.plog() else d
            printed, formula = largest(at, problem, of_line, grid, factors)
            for f in FACTORS:
                exceeds = printed[0] > f, formula[0] > f
                above[str(f)] = [n + x for n, x in zip(above[str(f)], exceeds)]
                if exceeds[0] != exceeds[1]:
                    changed.append({"channels": [c.name for c in d.channels], "direction": d.label, "F": str(f),
                                    "printed kinf": [float(f"{printed[0]:.5g}"), printed[1]],
                                    "kinf Finf": [float(f"{formula[0]:.5g}"), formula[1]]})
        certified = {str(f): verdicts.get(kind, {}).get(str(f), {}).get("REFUTED", 0) for f in FACTORS}
        out[what] = {"tested": len(directions), "above F, printed kinf and kinf Finf": above, "changed": changed,
                     "certified REFUTED, printed kinf": certified}
    defined = [f for f in factors.values() if f is not None]
    out["Finf"] = [float(f"{x:.5g}") for x in (min(defined), max(defined))] if defined else None
    out["lines tested"] = len({line for line, _ in factors})
    out["lines with Finf > 1 somewhere"] = sorted({line for (line, _), f in factors.items() if f is not None and f > 1})
    out["Finf not defined"] = sorted({line for (line, _), f in factors.items() if f is None})
    used = {str(line) for line, _ in factors}
    out["T** = 0"] = [r.line for r in reactions if str(r.line) in used and "TROE" in r.keywords
                      and numbers(dict(zip(r.keywords, r.data))["TROE"])[3:] == [0]]
    out["all efficiencies zero"] = [r.line for r in reactions if r.falloff and always_zero(r, problem.mechanism.species)]
    return key, name, out


def main(keys):
    found = {}
    jobs = [(key, name) for key in keys or MECHANISMS for name in RANGES]
    with ProcessPoolExecutor(2) as pool:
        for key, name, out in pool.map(one, jobs):
            found.setdefault(key, {})[name] = out
            print(key, name, json.dumps(out), flush=True)
            for what in ("single", "sums"):
                ours = {f: n[0] for f, n in out[what]["above F, printed kinf and kinf Finf"].items()}
                if ours != out[what]["certified REFUTED, printed kinf"]:
                    print(f"  {what}: the numbers above F differ from the certified ones")
    if not keys:
        text = json.dumps({"what": "float estimate on a grid, not certified", "step in K": STEP, "mechanisms": found}, indent=1)
        (RESULTS / "finf.json").write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
