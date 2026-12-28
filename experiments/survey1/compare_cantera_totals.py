"""python experiments/survey1/compare_cantera_totals.py KEY [KEY ...]

The sums over a pair that have PLOG lines, against Cantera, at the T and P of the certificates of survey.py search. The
channels are looked up in Cantera's own reactions: every rate with the reactants A + B and nothing else on that side,
without falloff and without a third body M; with high-pressure limits also the kinf of A + B (+M). So a channel that we
miss or count twice shows up. For an incomplete pair the sum then has the left-out channels too; it is listed apart. k_lim
is written out here, with Cantera's molar masses, epsilon and sigma, halved for A = B like ours. Rates and thermo data are
evaluated by Cantera's objects one at a time, as in compare_cantera.py. Writes results/cantera-totals.json."""
import json
import sys
from fractions import Fraction
from math import exp, log, pi, sqrt
from pathlib import Path

import cantera as ct

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_cantera import convert, copies, sides  # noqa: E402
from mechanisms import MECHANISMS, OUT, RANGES, options, paths  # noqa: E402

from chemcert.collision_check import load  # noqa: E402
from chemcert.collision_total_check import AT_HIGH_PRESSURE, COLLIDER, FALLOFF, INCOMPLETE  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results" / "cantera-totals.json"


def collision_limit(pair, t):
    """k_lim in m3/kmol/s of two ct.Species, halved if they are the same."""
    masses = [s.molecular_weight / ct.avogadro for s in pair]
    sigma = sum(s.transport.diameter for s in pair) / 2
    x = ct.boltzmann * t / sqrt(pair[0].transport.well_depth * pair[1].transport.well_depth)
    omega = 1.16145 * x**-0.14874 + 0.52487 * exp(-0.7732 * x) + 2.16178 * exp(-2.43787 * x)
    k = ct.avogadro * sigma**2 * sqrt(8 * pi * ct.boltzmann * t * sum(masses) / (masses[0] * masses[1])) * omega
    return k / 2 if pair[0].name == pair[1].name else k


def by_reactants(reactions):
    """{(A, B): [(reaction, "f" or "r")]} for two molecules, without A + B + M."""
    found = {}
    for reaction in reactions:
        if reaction.third_body and reaction.third_body.name == "M" and not hasattr(reaction.rate, "high_rate"):
            continue
        for way, side in zip("fr" if reaction.reversible else "f", sides(reaction)):
            if sum(side.values()) == 2 and all(n in (1, 2) for n in side.values()):
                pair = tuple(sorted(name for name, n in side.items() for _ in range(int(n))))
                found.setdefault(pair, []).append((reaction, way))
    return found


def rate_constant(reaction, way, t, pressure, thermo):
    """k in m3/kmol/s, pressure in Pa."""
    rate = reaction.rate
    if hasattr(rate, "high_rate"):
        k = rate.high_rate(t)
    else:
        k = rate(t, pressure) if isinstance(rate, ct.PlogRate) else rate(t)
    if way == "r":
        left, right = sides(reaction)
        log_c = log(ct.one_atm / (ct.gas_constant * t))
        k *= exp(sum((right.get(n, 0) - left.get(n, 0)) * ((thermo[n].h(t) / t - thermo[n].s(t)) / ct.gas_constant - log_c)
                     for n in {**left, **right}))
    return k


def compare(key):
    problem = load(*paths(key), Fraction(500), Fraction(2000), **options(key))
    files, _ = copies(key, problem)
    out = OUT / "ck2yaml" / key / "mechanism.yaml"
    if convert(files, out):
        raise SystemExit(f"{key}: ck2yaml refuses the transport file")
    species = {s.name: s for s in ct.Species.list_from_file(str(out))}
    gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=list(species.values()), reactions=[])
    pairs = by_reactants(ct.Reaction.list_from_file(str(out), gas))
    thermo, result = {name: s.thermo for name, s in species.items()}, {}
    for name in RANGES:
        items = json.loads((OUT / f"{key}-{name}-total.json").read_text(encoding="utf-8"))["items"]
        items = [item for item in items if "P" in item]
        entry = result[name] = {"sums": len(items), "REFUTED at F = 1": 0, "largest relative difference": 0.0,
                                "differ by more than 1e-6": [], "another number of channels": [],
                                "incomplete: k/k_lim listed, with the left-out channels, T, P": []}
        for item in items:
            pair, t = tuple(item["direction"].split(" + ")), float(Fraction(item["T"]))
            channels = [c for c in pairs[pair] if item["class"] == AT_HIGH_PRESSURE or not hasattr(c[0].rate, "high_rate")]
            k = sum(rate_constant(*c, t, float(Fraction(item["P"])) * ct.one_atm, thermo) for c in channels)
            ratio, own = k / collision_limit([species[n] for n in pair], t), float(Fraction(item["low"]))
            entry["REFUTED at F = 1"] += item["verdicts"]["1"] == "REFUTED"
            extra = 0
            if item["class"] == INCOMPLETE:
                extra = sum(reason not in (FALLOFF, COLLIDER) for *_, reason in item["left_out"])
                entry["incomplete: k/k_lim listed, with the left-out channels, T, P"].append(
                    [item["direction"], own, ratio, item["T"], item["P"]])
            else:
                difference = abs(ratio - own) / max(ratio, own)
                entry["largest relative difference"] = max(entry["largest relative difference"], difference)
                if difference > 1e-6:
                    entry["differ by more than 1e-6"].append([item["direction"], item["class"], own, ratio])
            if len(channels) != len(item["channels"]) + extra:
                entry["another number of channels"].append([item["direction"], item["class"], item["channels"],
                                                            [f"{r.equation} {way}" for r, way in channels]])
    return result


if __name__ == "__main__":
    for mechanism_key in sys.argv[1:]:
        found = compare(mechanism_key)
        known = json.loads(RESULTS.read_text(encoding="utf-8")) if RESULTS.exists() else {}
        known[mechanism_key] = found
        RESULTS.write_text(json.dumps({k: known[k] for k in MECHANISMS if k in known}, indent=1, ensure_ascii=False)
                           + "\n", encoding="utf-8")
        print(mechanism_key, json.dumps(found, ensure_ascii=False)[:3000], flush=True)
