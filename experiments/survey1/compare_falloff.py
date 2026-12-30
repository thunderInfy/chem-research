"""python experiments/survey1/compare_falloff.py [KEY ...]

The certified claims about falloff lines at a finite pressure against the floats of falloff.py, item by item. It needs the
certificates that survey.py leaves in out/survey1. For every direction of falloff lines: does k(T, P) exceed F k_lim in pure
N2 at 1 or 100 atm? For every pair with a falloff line: is there a bound of the total at every pressure, and is it below
F k_lim? Every item on which the two differ is listed, and so is every difference to what results/falloff.json holds. With no
KEY it writes results/compare_falloff.json."""
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import falloff  # noqa: E402
import survey  # noqa: E402
from mechanisms import FACTORS, MECHANISMS, OUT, RANGES, bath, options  # noqa: E402

from chemcert import collision_check as single  # noqa: E402
from chemcert import collision_total_check as total  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results"


def certificate(key, name, ending=""):
    return json.loads((OUT / f"{key}-{name}{ending}.json").read_text(encoding="utf-8"))


def witnesses(case, key, name):
    """The directions of falloff lines, all of them and those with kinf REFUTED at F = 1."""
    cert, gas = certificate(key, name), bath(key)
    kinf = {"+".join(i["channels"]): i["verdicts"]["1"] for i in cert["items"]}
    counts, differ, excess, above = Counter(), [], [], []
    for item in cert["witnesses"]:
        channels = "+".join(item["channels"])
        rates = case.rates(case.problem.directions[channels])
        peaks = {p: float(case.at(rates, float(p), gas).max()) for p in cert["pressures"]}
        counts["directions"] += 1
        counts["no witness possible"] += item["reason"] is not None
        for f in FACTORS:
            point = item["at"][str(f)]
            expected = next((p for p in cert["pressures"] if peaks[p] > f), None)
            got = point and point["P"]
            if got:
                counts[f"F = {f}: above at {got} atm"] += 1
                excess.append(float(Fraction(point["low"])) / peaks[got] - 1)
                if f == 1:
                    counts[f"kinf {kinf[channels]}, above at {got} atm"] += 1
                    above.append({"channels": channels, "direction": item["direction"], "kinf": kinf[channels], **point,
                                  "float": falloff.number(peaks[got])})
            if got != expected:
                differ.append({"channels": channels, "F": f, "certified": got, "float": expected, "reason": item["reason"],
                               "k/k_lim, float": {p: falloff.number(x) for p, x in peaks.items()}})
        counts["kinf REFUTED"] += kinf[channels] == "REFUTED"
    return {"counts": counts, "above k_lim": above, "differ": differ,
            "certified over float - 1": [min(excess, default=0), max(excess, default=0)]}


def bounds(case, key, name):
    """The pairs with a falloff line."""
    cert, sums = certificate(key, name, "-total"), total.Totals(case.problem)
    items = {"+".join(i["channels"]): i for i in cert["bounded"]}
    counts, differ, excess, listed = Counter(), [], [], dict(sums.not_bounded)
    for pair in sums.sums.values():  # which pairs, from the class of kinf, as the floats have it
        if pair.kind != total.AT_HIGH_PRESSURE:
            continue
        slices = [case.rates(at) for at, _ in
                  single.Direction(pair.label, pair.reactants, pair.kind, pair.channels).slices().values()]
        complete = not pair.left_out and not case.no_bound(slices[0])
        item = items.pop("+".join(c.name for c in pair.channels), None)
        counts["pairs with a tested falloff line"] += 1
        counts["with a bound"] += item is not None
        if (item is not None) != complete:
            differ.append({"pair": pair.label, "bound certified": item is not None, "float": complete,
                           "why": listed.get(pair.label)})
        if item is None or not complete:
            continue
        value, high = max(float(case.bounded(rates, "printed").max()) for rates in slices), item["high"]
        for f in FACTORS:
            counts[f"F = {f}: {item['verdicts'][str(f)]}"] += 1
            if (item["verdicts"][str(f)] == "VERIFIED") != (value <= f):
                differ.append({"pair": pair.label, "F": f, "certified": item["verdicts"][str(f)], "bound": high, "float": value})
        if high is not None and value:
            excess.append((float(Fraction(high)) / value - 1, pair.label))
    differ += [{"channels": channels, "bound certified": True, "float": "no such pair"} for channels in items]
    return {"counts": counts, "differ": differ, "certified over float - 1": [min(excess, default=0), max(excess, default=0)]}


def stored(key, name):
    """The differences between the certificates and results/falloff.json, which has the directions and pairs above F = 1 one by
    one and the others as counts."""
    old, cert, sums = json.loads((RESULTS / "falloff.json").read_text(encoding="utf-8"))["mechanisms"][key][name], \
        certificate(key, name), certificate(key, name, "-total")
    lowest = {"+".join(i["channels"]): next((p for p in cert["pressures"] if i["at P in N2"][p][0] > 1), None)
              for i in old["single"]["k at a pressure"]}
    found = {"+".join(i["channels"]): i["at"]["1"] and i["at"]["1"]["P"] for i in cert["witnesses"]}
    differ = [{"channels": c, "certified": found.get(c), "falloff.json": lowest.get(c)} for c in {**lowest, **found}
              if found.get(c) != lowest.get(c)]
    above = {i["pair"] for i in old["sums"]["complete, bound above 1"]}
    unknown = {i["direction"] for i in sums["bounded"] if i["verdicts"]["1"] != "VERIFIED"}
    differ += [{"pair": p, "certified": p not in unknown, "falloff.json": p not in above} for p in sorted(above ^ unknown)]
    counts = [x for x in old["sums"]["counts"].values() if "would be complete" in x]
    pairs = [("pairs with a bound", len(sums["bounded"]), sum(x["would be complete"] for x in counts))]
    pairs += [(f"F = {f}: VERIFIED", sum(i["verdicts"][str(f)] == "VERIFIED" for i in sums["bounded"]),
               sum(x["complete"][str(f)]["bound below F"] for x in counts)) for f in FACTORS]
    return differ + [{"count": what, "certified": a, "falloff.json": b} for what, a, b in pairs if a != b]


def one(job):
    key, name = job
    low, high = map(int, RANGES[name])
    problem = single.load(*survey.sources(key), Fraction(low), Fraction(high), **options(key))
    case = falloff.Case(problem, [Fraction(t) for t in range(low, high + 1, falloff.STEP)])
    return key, name, stored(key, name), {"at a pressure": witnesses(case, key, name),
                                          "at every pressure": bounds(case, key, name)}


def main(keys):
    jobs, found = [(key, name) for key in keys or MECHANISMS for name in RANGES], {}
    totals = {name: {"at a pressure": Counter(), "at every pressure": Counter()} for name in RANGES}
    with ProcessPoolExecutor(2) as pool:
        for key, name, old, out in pool.map(one, jobs):
            found.setdefault(key, {})[name] = {**out, "differences to falloff.json": old}
            print(key, name, "differences to falloff.json:", json.dumps(old), flush=True)
            for what, entry in out.items():
                totals[name][what] += entry["counts"]
                print(key, name, what, "differ:", json.dumps(entry["differ"]), "over float:", entry["certified over float - 1"],
                      flush=True)
    print(json.dumps(totals, indent=1))
    if not keys:
        text = json.dumps({"what": "certified claims against the floats of falloff.py", "all mechanisms": totals,
                           "mechanisms": found}, indent=1)
        (RESULTS / "compare_falloff.json").write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
