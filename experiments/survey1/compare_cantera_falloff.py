"""python experiments/survey1/compare_cantera_falloff.py [KEY ...]

k(T, P) of falloff.py against Cantera's rate objects: the forward rate constant of every falloff line with LOW, for the
mechanisms of mechanisms.py and for the made-up lines below, with [M] = P/(R T) and all efficiencies 1, and for pure N2 with
the efficiency that each program reads. The files are converted as in compare_cantera.py, which compares kinf, and also the
equilibrium constants. Floats on both sides. Writes results/cantera_falloff.json (only with no KEY)."""
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import exp, log10
from pathlib import Path
from types import SimpleNamespace

import cantera as ct

sys.path.insert(0, str(Path(__file__).resolve().parent))
import falloff  # noqa: E402
import survey  # noqa: E402
from compare_cantera import convert, copies, matches, sides  # noqa: E402
from mechanisms import MECHANISMS, OUT, options  # noqa: E402

from chemcert.collision_check import load  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results" / "cantera_falloff.json"
TEMPERATURES = 300, 500, 1000, 2000, 2500
KELVIN = 1.987204258640832  # cal/(mol K), for the made-up lines
# kinf = 1E13, k0 = 1E17 T^-1 exp(-500 cal/mol /RT). Two SRI lines are all that the 13 files have
MADE_UP = {
    "LOW": (), "TROE, Fcent < 1": (.6, 100, 1000, 2000), "TROE without T**": (.6, 100, 1000),
    "TROE, T** = 0": (.6, 100, 1000, 0), "TROE, T*** = T* = 0": (.5, 0, 0, 0), "TROE, tiny Fcent": (.5, 1, 1),
    "TROE, Fcent near 2": (.1, 1e30, 1e30, 10), "TROE, Fcent up to 5.4": (-5, 1e4, 200), "TROE, Fcent = 3.9 at 300 K": (1, 1e30, 1.0, -410),
    "SRI, 3 numbers": (.45, 797, 979), "SRI, 5 numbers": (.45, 797, 979, 1.5, -.1), "SRI, B > 1": (5, 100, 1e4, 2, .1),
    "SRI, B near 0": (1e-6, 10, 20)}


def difference(a, b):
    return abs(a - b) / max(abs(a), abs(b)) if a or b else 0.0


def ours(line, i, t, a, n, e, kelvin, pressure, efficiency):
    """k in mol, cm3 and s at the temperature number i of the line."""
    log_m = log10(pressure * efficiency / (falloff.GAS * t))
    return a * t**n * exp(-e * kelvin / t) * float(falloff.blend(line, log_m)[i])


def theirs(rate, t, order, pressure, efficiency):
    """The same, order: the number of reactant molecules without M."""
    return rate(t, pressure * ct.one_atm / (ct.gas_constant * t) * efficiency) * 1000 ** (order - 1)


def one(key):
    grid = [Fraction(t) for t in TEMPERATURES]
    problem = load(*survey.sources(key), Fraction(500), Fraction(2000), **options(key))
    files, _ = copies(key, problem)
    out = OUT / "ck2yaml" / key / "mechanism.yaml"
    convert(files, out)
    species = ct.Species.list_from_file(str(out))
    gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=[])
    names, forms, notes = {s.name for s in species}, Counter(), []
    found = {"lines": forms, "values": 0, "largest relative difference": [0.0], "lines above 1e-9": [], "notes": notes}
    for r, way, rate, left, _, reaction in matches(problem.mechanism, ct.Reaction.list_from_file(str(out), gas), names, set(),
                                                   notes.append):
        if way == "r" or not r.falloff or "LOW" not in r.keywords:
            continue
        if not hasattr(reaction.rate, "low_rate"):
            raise SystemExit(f"{key} line {r.line}: no falloff rate in Cantera")
        line, worst = falloff.read(r, grid, problem.kelvin), [0.0]
        forms[line.form] += 1
        printed = [float(x.value) for x in (rate.a, rate.n, rate.e)]
        order = sum(sides(reaction)[0].values())
        own_n2 = float(r.efficiencies.get("N2", 1)) if r.collider == "M" else float(r.collider == "N2")
        their_n2 = (reaction.third_body.efficiency("N2") if reaction.third_body.name == "M" else
                    float(reaction.third_body.name == "N2"))
        if own_n2 != their_n2:
            notes.append(f"line {r.line}: efficiency of N2 {own_n2} against {their_n2}")
        for i, t in enumerate(TEMPERATURES):
            for pressure in falloff.PRESSURES:
                for gas_name, own, other in ((None, 1.0, 1.0), ("N2", own_n2, their_n2)):
                    if not own or not other:
                        continue
                    a = ours(line, i, t, *printed, float(problem.kelvin), pressure, own)
                    b = theirs(reaction.rate, t, order, pressure, other)
                    found["values"] += 1
                    worst = max(worst, [difference(a, b), r.line, line.form, t, pressure, gas_name or "all 1", a, b],
                                key=lambda x: x[0])
        if worst[0] > 1e-9:
            found["lines above 1e-9"].append(worst)
        found["largest relative difference"] = max(found["largest relative difference"], worst, key=lambda x: x[0])
    return key, found


def made_up():
    """Every made-up line at every T and 41 pressures from 1e-10 to 1e10 atm."""
    grid, found = [Fraction(t) for t in TEMPERATURES], {}
    constant = SimpleNamespace(a=SimpleNamespace(value=Fraction(10**13)), n=SimpleNamespace(value=Fraction(0)),
                               e=SimpleNamespace(value=Fraction(0)))
    high = ct.ArrheniusRate(1e13 / 1000, 0, 0)
    low = ct.ArrheniusRate(1e17 / 1000**2, -1, 500 * 4184)
    for name, data in MADE_UP.items():
        form = name[:4].strip(",")
        keywords, numbers = ("LOW",), ("1E17 -1 500",)
        if data:
            keywords, numbers = ("LOW", form), (*numbers, " ".join(map(repr, data)))
        line = falloff.read(SimpleNamespace(keywords=keywords, data=numbers, forward=constant), grid,
                            1 / Fraction(repr(KELVIN)))
        kind = {"LOW": ct.LindemannRate, "TROE": ct.TroeRate, "SRI": ct.SriRate}[form]
        rate = kind(low=low, high=high, falloff_coeffs=list(data))
        rows = [(difference(ours(line, i, t, 1e13, 0, 0, 0, 10.0**x, 1), theirs(rate, t, 2, 10.0**x, 1)), t, x)
                for i, t in enumerate(TEMPERATURES) for x in (y / 2 for y in range(-20, 21))]
        worst = max(rows)
        found[name] = {"numbers": data, "log10 Fcent or B at the temperatures": [falloff.number(x) for x in line.program],
                       "values": len(rows), "largest relative difference": worst[0], "at T, log10 P": worst[1:]}
    return found


def main(keys):
    found = {"what": "k(T, P) of falloff.py against Cantera, floats", "temperatures": TEMPERATURES,
             "pressures in atm": falloff.PRESSURES, "made up": made_up(), "mechanisms": {}}
    print(json.dumps(found["made up"], indent=1))
    with ProcessPoolExecutor(2) as pool:
        for key, result in pool.map(one, keys or MECHANISMS):
            found["mechanisms"][key] = result
            print(key, json.dumps(result), flush=True)
    every = found["mechanisms"].values()
    found["all"] = {"lines": falloff.add({}, {form: sum(x["lines"][form] for x in every) for form in ("LOW", "TROE", "SRI")}),
                    "values": sum(x["values"] for x in every),
                    "largest relative difference": max(x["largest relative difference"][0] for x in every)}
    print(json.dumps(found["all"]))
    if not keys:
        RESULTS.write_text(json.dumps(found, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
