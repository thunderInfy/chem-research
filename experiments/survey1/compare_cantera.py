"""python experiments/survey1/compare_cantera.py KEY [KEY ...]

Our reader against Cantera's ck2yaml, for the mechanisms of mechanisms.py. ck2yaml gets copies in out/survey1/ck2yaml/,
with the repairs that are printed. Compared: the species list, the number of reactions, both sides of every reaction, k of
every direction that `chemcert collision` tests at 500, 1000 and 2000 K, k of both directions of every PLOG line at the same
T and at the pressures of plog_pressures(), epsilon and sigma of every species, and the
number of reactions whose elements do not balance (counted here from Cantera's reactions and compositions, exactly:
the shortest decimal that gives Cantera's float is the number printed in the file, up to 15 digits).

Rates and thermo data are evaluated by Cantera's objects one at a time: a whole ct.Solution would refuse a mechanism
with an unbalanced reaction or an unmarked duplicate. Writes results/cantera.json."""
import json
import re
import sys
from fractions import Fraction
from math import exp, log
from pathlib import Path

import cantera as ct
from cantera import ck2yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import MECHANISMS, OUT, options, paths  # noqa: E402

from chemcert.balance_check import ball, log_ball  # noqa: E402
from chemcert.collision_check import (PLOG, STANDARD_PRESSURE, Direction, Ratio, channel as channel_of,  # noqa: E402
                                      is_plog, load, ways)
from chemcert.mechanism import plog_table  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results" / "cantera.json"
TEMPERATURES = 500, 1000, 2000
# What ck2yaml cannot read, by file: (pattern, replacement, what it is), for every line that matches. Found by running it.
EDITS = {
    "h2_co_nuig_chem.inp": [(r"4\.8749\+04", "4.8749E+04", "exponent without E"),
                            (r"^(OH\*<=>OH\+HV)", r"!\1", "reaction with a photon taken out")],
    "FFCM1_trandat-d.txt": [(r"^((H|H2|O|N2) +\w+ +-\d)", r"!\1", "fit of a binary diffusion coefficient taken out")],
    "ethanol_mech.txt": [(r"^thermo\s*$", "!", "empty THERMO section taken out")],
    "Mech_JetSurF2.0.txt": [(r"^(\s*TROE.*?),(.*?),(.*?),", r"\1 \2 \3 ", "commas between TROE numbers"),
                            (r"^( HCCO +)HCCOH", r"\1     ", "HCCOH, which has no readable thermo card, taken out of SPECIES"),
                            (r"^( (C2H2\+OH = HCCOH|HCCOH\+H = CH2CO)\+H )", r"!\1", "reaction of HCCOH taken out")],
}
# Text after the reactions that ck2yaml reads as a section: everything from this line on is taken out
CUT = {"Mech_JetSurF2.0.txt": r"^\s+References and Notes:", "Trandat.txt": r"^H HE   -9[.]66994"}
# Thermo entries of four cards taken out whole, by their first card: none is of a species of the mechanism
ENTRIES = {"ethanol_v1b_therm.txt": (r"^\S+.* 1000[.]00  1000[.]00 +1\s*$", "entry with Tmid = Thigh taken out")}


def copies(key, problem):
    """The three files, repaired where needed, and the list of repairs. A combined file is given once."""
    folder, repairs, found = OUT / "ck2yaml" / key, [], []
    folder.mkdir(parents=True, exist_ok=True)
    for path in dict.fromkeys(paths(key)):
        lines = path.read_text("latin-1").splitlines()
        for pattern, replacement, what in EDITS.get(path.name, ()):
            changed = [i for i, line in enumerate(lines) if re.search(pattern, line)]
            if not changed:
                raise SystemExit(f"{path.name}: nothing to repair for {what}")
            for i in changed:
                lines[i] = re.sub(pattern, replacement, lines[i])
            repairs.append(f"{path.name} line {', '.join(str(i + 1) for i in changed)}: {what}")
        if path.name in CUT:
            start = next(i for i, line in enumerate(lines) if re.search(CUT[path.name], line))
            if "END" not in [line.strip() for line in lines[start - 10:start]]:
                raise SystemExit(f"{path.name}: no END before line {start + 1}")
            del lines[start:]
            repairs.append(f"{path.name} from line {start + 1} on: the text after END taken out")
        if path.name in ENTRIES:
            pattern, what = ENTRIES[path.name]
            starts = [i for i, line in enumerate(lines) if re.search(pattern, line)]
            names = {lines[i].split()[0] for i in starts}
            if names & set(problem.mechanism.species):
                raise SystemExit(f"{path.name}: the entry of a species of the mechanism would be taken out")
            for i in starts:
                lines[i:i + 4] = ["!"] * 4
            repairs.append(f"{path.name} line {', '.join(str(i + 1) for i in starts)}: {what}")
        if path == paths(key)[1]:
            for remark in problem.thermo.remarks:  # the cards that our reader repaired, and reports
                for number, what in re.findall("[(]line ([0-9]+): ([^)]*)[)]", remark if "REPAIRED" in remark else ""):
                    card = lines[int(number) - 1]
                    lines[int(number) - 1] = (card[:43] + " G" + card[45:] if "phase" in what
                                              else card[:60].ljust(79) + "4")
                    repairs.append(f"{path.name} line {number}: {what}")
        found.append(folder / path.name)
        found[-1].write_text("\n".join(lines) + "\n", "latin-1")
    return found, repairs


def convert(files, out):
    """Run ck2yaml with the transport file, or without it if it refuses; return what it said when it refused."""
    names = dict(zip(("input_file", "thermo_file", "transport_file"), map(str, files)))
    try:
        ck2yaml.convert(**names, out_name=str(out), quiet=True, permissive=True)
        return None
    except ck2yaml.InputError as err:
        if "transport_file" not in names:
            raise
        del names["transport_file"]
        ck2yaml.convert(**names, out_name=str(out), quiet=True, permissive=True)
        return str(err).strip().splitlines()[0]


def sides(reaction):
    """Reactants and products as printed: Cantera may keep a species that stands on both sides as the third body."""
    falloff = hasattr(reaction.rate, "high_rate")  # there the collider, as in (+AR), is on neither side
    extra = reaction.third_body.name if reaction.third_body and not falloff else "M"
    both = {} if extra == "M" else {extra: 1}
    return [{n: side.get(n, 0) + both.get(n, 0) for n in {**side, **both}}
            for side in (reaction.reactants, reaction.products)]


def matches(mechanism, reactions, known, absent, note):
    """(our line, "f" or "r", our rate, reactants, products, Cantera's reaction), in the order of the file. Cantera writes a
    reaction with REV as two one-way reactions, or as one if A = 0. known: the species of the converted file. The lines
    that cannot be compared are added to the set `absent`, and `note` gets every difference in the count."""
    position = 0
    for r in mechanism.reactions:
        if any(n not in known for n in {**r.left, **r.right} if n not in ("M", "HV")):
            absent.add(str(r.line))
            note(f"line {r.line}: {r.equation} has a species that was taken out, and is not compared")
            continue
        for way, rate, left, right in (("f", r.forward, r.left, r.right), ("r", r.reverse, r.right, r.left)):
            if rate is None or way == "r" and not rate.a.value or "HV" in r.keywords:
                continue
            if position == len(reactions):
                raise SystemExit(f"Cantera has fewer reactions, from line {r.line}")
            yield r, way, rate, left, right, reactions[position]
            position += 1
    if position != len(reactions):
        note(f"Cantera has {len(reactions) - position} more reactions")


def plog_pressures(table):
    """{what: [pressures in atm]}: every printed one, one between the two middle ones, one below and one above all."""
    printed = [pressure.value for pressure, _ in table]
    middle = len(printed) // 2
    between = Fraction(round((float(printed[middle - 1]) * float(printed[middle])) ** 0.5, 6))
    return {"printed": printed, "between two": [between], "below the lowest": [printed[0] / 10],
            "above the highest": [printed[-1] * 10]}


def compare_plog(problem, theirs, thermo):
    """k of every PLOG line, forward and from thermo in reverse, also of those that the collision check does not test: the
    number of reactant molecules does not matter here."""
    found = {"lines": 0, "directions": 0, "k compared": {}, "largest relative difference": 0.0, "directions with another k": []}
    for r in problem.mechanism.reactions:
        if not is_plog(r):
            continue
        table, reason = plog_table(r)
        if reason or f"{r.line}f" not in theirs:
            raise SystemExit(f"line {r.line}: {reason or 'not in the converted file'}")
        found["lines"] += 1
        reaction = theirs[f"{r.line}f"]
        left, right = sides(reaction)
        if reaction.third_body:  # for a PLOG line ck2yaml takes M out
            raise SystemExit(f"line {r.line}: Cantera has a third body")
        for way, _, _, kind, _ in ways(r):
            if way == "r" and r.arrow == "=>":
                continue
            found["directions"] += 1
            worst = [0.0]
            line = channel_of(r, way, kind, table)
            for what, pressures in plog_pressures(table).items():
                for pressure in pressures:
                    direction, exact = Direction("", (), PLOG, (line,)).at_pressure(pressure)
                    if not exact:
                        raise SystemExit(f"line {r.line}: only an upper bound between the pressures")
                    ratio = object.__new__(Ratio)  # its terms need no transport data
                    ratio.direction, ratio.problem = direction, problem
                    for t in TEMPERATURES:
                        low = frozenset(n for n in line.nu or () if t <= problem.thermo.species[n].tmid.value)
                        own = sum(float(term.a * term.exponent(ball(Fraction(t)), log_ball(Fraction(t))).exp())
                                  for term in (ratio._term(c, low) for c in direction.channels))
                        k = reaction.rate(t, float(pressure) * ct.one_atm)
                        if way == "r":
                            # ln c0 of the standard pressure, 1 atm
                            log_c = log(float(STANDARD_PRESSURE) / (ct.gas_constant * t))
                            k *= exp(sum((right.get(n, 0) - left.get(n, 0)) * (thermo[n].h(t) / t - thermo[n].s(t)
                                         - ct.gas_constant * log_c) / ct.gas_constant for n in {**left, **right}))
                        k *= 1000 ** (sum((right if way == "r" else left).values()) - 1)
                        found["k compared"][what] = found["k compared"].get(what, 0) + 1
                        difference = abs(own - k) / max(abs(own), abs(k)) if own or k else 0.0
                        found["largest relative difference"] = max(found["largest relative difference"], difference)
                        if difference > max(1e-9, worst[0]):
                            worst = [difference, float(pressure), t, own, k]
            if worst[0]:
                found["directions with another k"].append([f"{r.line}{way}", *worst])
    return found


def compare(key):
    problem = load(*paths(key), Fraction(500), Fraction(2000), **options(key))
    files, repairs = copies(key, problem)
    out = OUT / "ck2yaml" / key / "mechanism.yaml"
    result = {"repairs": repairs, "differences": []}
    note = result["differences"].append
    try:
        refused = convert(files, out)
    except Exception as err:  # whatever stops ck2yaml is the result
        return {**result, "converted": False, "message": str(err).strip()[:1500]}
    if refused:
        note(f"ck2yaml refuses the transport file: {refused}")
    species = ct.Species.list_from_file(str(out))
    gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=[])
    reactions = ct.Reaction.list_from_file(str(out), gas)
    ours = problem.mechanism
    result.update(converted=True, species=[len(ours.species), len(species)], reactions=[len(ours.reactions), len(reactions)])
    if list(ours.species) != [s.name for s in species]:
        note("the species lists differ")
    composition = {s.name: s.composition for s in species}

    theirs, unbalanced, checked, absent = {}, [], 0, set()
    for r, way, _, left, right, reaction in matches(ours, reactions, composition, absent, note):
        theirs[f"{r.line}{way}"] = reaction
        for side, reference in zip((left, right), sides(reaction)):
            if {n: float(v) for n, v in side.items() if n != "M"} != reference:
                note(f"line {r.line}{way}: {r.equation} against {reaction.equation}")
        if way == "f":
            checked += 1
            total = {}
            for sign, side in zip((-1, 1), sides(reaction)):
                for name, count in side.items():
                    for element, n in composition[name].items():
                        total[element] = total.get(element, 0) + sign * Fraction(repr(count)) * Fraction(repr(n))
            if any(total.values()):
                unbalanced.append(r.line)
    result["unbalanced"], result["balance checked"] = unbalanced, checked

    thermo = {s.name: s.thermo for s in species}
    largest, compared, k_differ = 0.0, 0, {}
    for t in TEMPERATURES:
        g = {name: (data.h(t) / t - data.s(t)) / ct.gas_constant for name, data in thermo.items()}
        log_c = log(ct.one_atm / (ct.gas_constant * t))  # kmol/m3
        for direction in problem.directions.values():
            if direction.kind == PLOG:
                continue  # compare_plog
            for channel, term in zip(direction.channels, Ratio(direction, problem).terms(Fraction(t), Fraction(t)),
                                     strict=True):
                line, way = channel.name[:-1], channel.name[-1]
                if line in absent:
                    continue
                explicit = channel.name in theirs
                reaction = theirs[channel.name if explicit else f"{line}f"]
                rate = reaction.rate
                k = rate.high_rate(t) if hasattr(rate, "high_rate") else rate(t)
                if not explicit:
                    left, right = sides(reaction)
                    k *= exp(sum((right.get(n, 0) - left.get(n, 0)) * (g[n] - log_c) for n in {**left, **right}))
                k *= 1000 ** (sum(sides(reaction)[way == "r" and not explicit].values()) - 1)  # to mol/cm3 units
                own = float(term.a) * exp(float(term.exponent(ball(Fraction(t)), log_ball(Fraction(t)))))
                compared += 1
                difference = abs(own - k) / max(abs(own), abs(k)) if own or k else 0.0
                if difference > 1e-9:
                    k_differ.setdefault(channel.name, {"line": f"{line}{way}", "equation": reaction.equation, "k": {}})
                    k_differ[channel.name]["k"][t] = [own, k]
                else:
                    largest = max(largest, difference)
    result.update({"k compared": compared, "directions with another k": list(k_differ.values()),
                   "largest other relative difference": largest})
    if any(is_plog(r) for r in ours.reactions):
        result["PLOG"] = compare_plog(problem, theirs, thermo)

    if not refused:
        for s in species:
            entry = problem.transport.find(s.name)[0]
            if entry is None or s.transport is None:
                note(f"no transport data to compare for {s.name}")
                continue
            values = [float(entry.eps.value), float(entry.sigma.value)]
            other = [s.transport.well_depth / ct.boltzmann, s.transport.diameter * 1e10]
            if any(abs(a - b) > 1e-6 * abs(a) for a, b in zip(values, other)):
                note(f"transport data of {s.name}: {values} against {other}")
    return result


if __name__ == "__main__":
    for mechanism_key in sys.argv[1:]:
        found = compare(mechanism_key)
        known = json.loads(RESULTS.read_text(encoding="utf-8")) if RESULTS.exists() else {}
        known[mechanism_key] = found
        RESULTS.parent.mkdir(exist_ok=True)
        RESULTS.write_text(json.dumps({k: known[k] for k in MECHANISMS if k in known}, indent=1, ensure_ascii=False)
                           + "\n", encoding="utf-8")
        short = {k: (v if not isinstance(v, list) or len(v) < 6 else f"{len(v)}: {v[:4]}") for k, v in found.items()}
        print(mechanism_key, json.dumps(short, ensure_ascii=False), flush=True)
