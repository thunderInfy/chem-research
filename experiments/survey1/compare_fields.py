"""python experiments/survey1/compare_fields.py KEY [KEY ...]      the files of mechanisms.py, one after another
python experiments/survey1/compare_fields.py --changed          GRI-Mech 3.0 against changed copies of itself

Every number that our reader takes from a mechanism against the number that Cantera's objects hold after ck2yaml, field by
field: parameters, not k. compare_cantera.py makes the copies for ck2yaml, repairs them (the repairs are printed there), and
matches our lines with Cantera's reactions. So on a repaired line this compares with the repaired copy.

"f" is the printed rate of a line, "r" its REV rate. Our values are exact, Cantera's are floats. Where Cantera converts a unit
(A, Ea, P) the two may differ by TOLERANCE, relative. Everywhere else Cantera's float must be the one nearest to the printed
number; for T*** and T* of TROE it must be 1/(1/x) in floats, x being that float. LOW, TROE, SRI and PLOG are kept as text by our reader; they are parsed here with its parse_rate_number.

A difference has a cause only if the condition named by the cause was checked on that line. All others are UNEXPLAINED, and
then we give no verdict for the file. Writes results/cantera_fields.json."""
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import cantera as ct

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_cantera import convert, copies, matches, sides  # noqa: E402
from mechanisms import MECHANISMS, OUT, options, paths  # noqa: E402

from chemcert.mechanism import parse_rate_number, read_mechanism  # noqa: E402
from chemcert.reader import read_thermo  # noqa: E402
from chemcert.source import Source  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results" / "cantera_fields.json"
TOLERANCE = 1e-12
UNEXPLAINED = "UNEXPLAINED"
JOULE_PER_KMOL = {"cal/mol": Fraction(4184), "kcal/mol": Fraction(4184000), "J/mol": Fraction(1000), "kJ/mol": Fraction(10**6),
                  "K": Fraction(repr(ct.gas_constant))}
FIELDS = ("species list", "reactants and products", "rate form", "reversible", "DUPLICATE", "A", "b", "Ea", "REV A", "REV b", "REV Ea",
          "LOW A", "LOW b", "LOW Ea", "HIGH A", "HIGH b", "HIGH Ea", "TROE, how many numbers", "TROE", "SRI", "PLOG, how many rows",
          "PLOG P", "PLOG A", "PLOG b", "PLOG Ea", "Chebyshev", "third body", "efficiencies", "default efficiency", "FORD and RORD",
          "other keywords", "NASA Tlow", "NASA Tmid", "NASA Thigh", "NASA high range", "NASA low range", "composition")
FORMS = {frozenset(): "ArrheniusRate", frozenset({"PLOG"}): "PlogRate"}
for pressure_limit in ("LOW", "HIGH"):
    FORMS.update({frozenset({pressure_limit}): "LindemannRate", frozenset({pressure_limit, "TROE"}): "TroeRate",
                  frozenset({pressure_limit, "SRI"}): "SriRate"})

T2_ZERO = "T** is printed as 0; Cantera's object drops a fourth TROE number that is 0"
PLOG_BODY = "ck2yaml takes M out of the equation of a PLOG line; A of its rows is compared in the unit without M"
ONE_RANGE = "both ranges have the same coefficients: ck2yaml writes one range and drops Tmid, Cantera then has Tmid = Thigh"
BOTH_SIDES = "a species on both sides, which Cantera holds as the third body with efficiency 1 and default 0: the same rate law"


class Tally:
    """What was compared, field by field."""

    def __init__(self):
        self.fields = {name: {"compared": 0, "differ": 0, "unexplained": 0, "differences": [], "not compared": {}} for name in FIELDS}
        self.largest, self.same_form = 0.0, {}

    def skip(self, field, why, count=1):
        reasons = self.fields[field]["not compared"]
        reasons[why] = reasons.get(why, 0) + count

    def equal(self, field, where, ours, theirs, same=None, cause=None):
        entry = self.fields[field]
        entry["compared"] += 1
        if ours == theirs if same is None else same:
            return
        entry["differ"] += 1
        entry["unexplained"] += cause is None
        shown = [str(float(v)) if isinstance(v, Fraction) else v for v in (ours, theirs)]
        entry["differences"].append([where, *shown, cause or UNEXPLAINED])

    def number(self, field, where, ours, theirs, scale=None, cause=None):
        """ours: an exact value or None. scale: from the file's unit to Cantera's, or None if there is nothing to convert."""
        if ours is None or theirs is None:
            return self.equal(field, where, None if ours is None else float(ours), theirs, ours is theirs, cause)
        if scale is None:
            return self.equal(field, where, float(ours), theirs, cause=cause)
        value = float(ours * scale)
        off = abs(value - theirs) / max(abs(value), abs(theirs)) if value != theirs else 0.0
        if off <= TOLERANCE:
            self.largest = max(self.largest, off)
        self.equal(field, where, value, theirs, off <= TOLERANCE, cause)

    def rate(self, name, where, ours, theirs, order, energy):
        """ours: (A, b, E) as exact values. order: of the reaction, so that A goes from cm3, mol to m3, kmol."""
        name = f"{name} " if name else ""
        power = 3 * (1 - order)
        scale = Fraction(10) ** int(power) if power == int(power) else Fraction(10.0 ** float(power))
        self.number(f"{name}A", where, ours[0], theirs.pre_exponential_factor, scale)
        self.number(f"{name}b", where, ours[1], theirs.temperature_exponent)
        self.number(f"{name}Ea", where, ours[2], theirs.activation_energy, energy)


def numbers(text):
    return [parse_rate_number(token).value for token in re.split(r"[\s,]+", text.strip())]  # JetSurF 2.0 has commas in one TROE


def values(rate):
    return rate.a.value, rate.n.value, rate.e.value


def compare_rate(tally, r, way, rate, left, reaction, energy):
    where, theirs = f"{r.line}{way}", reaction.rate
    keywords = set(r.keywords) if way == "f" else set()
    data = dict(zip(r.keywords, r.data)) if way == "f" else {}
    order = sum(left.values())
    for (keyword, name), value in r.orders.items():
        if keyword == ("FORD" if way == "f" else "RORD"):
            order += value - left.get(name, 0)
    if "CHEB" in keywords:
        raise SystemExit(f"line {r.line}: the comparison of Chebyshev data is not written, no file of the survey has them")
    known = {"LOW", "HIGH", "TROE", "SRI", "PLOG"}
    for keyword in sorted(keywords - known):
        tally.equal("other keywords", where, keyword, None)
    form = FORMS.get(frozenset(keywords & known), "no such form: " + " ".join(sorted(keywords)))
    activated = getattr(theirs, "chemically_activated", False)
    found = type(theirs).__name__
    tally.equal("rate form", where, form + " HIGH" * ("HIGH" in keywords), found + " HIGH" * bool(activated))
    if form != found or activated != ("HIGH" in keywords):
        for field in ("A", "b", "Ea"):
            tally.skip(field, "another rate form, see there")
        return
    if form == "PlogRate":
        rows = sorted((numbers(text) for key, text in zip(r.keywords, r.data) if key == "PLOG"), key=lambda row: row[0])
        for field in ("A", "b", "Ea"):
            tally.skip(field, "printed line of a PLOG reaction: Cantera does not keep it, and it is not used")
        tally.equal("PLOG, how many rows", where, len(rows), len(theirs.rates))
        for i, (row, (pressure, other)) in enumerate(zip(rows, theirs.rates), 1):
            tally.number("PLOG P", f"{where} row {i}", row[0], pressure, Fraction(101325))
            tally.rate("PLOG", f"{where} row {i}", row[1:], other, order - left.get("M", 0), energy)
        return
    if form == "ArrheniusRate":
        tally.rate("REV" * (way == "r"), where, values(rate), theirs, order, energy)
        return
    if activated:
        tally.rate("", where, values(rate), theirs.low_rate, order, energy)
        tally.rate("HIGH", where, numbers(data["HIGH"]), theirs.high_rate, order - 1, energy)
    else:
        tally.rate("", where, values(rate), theirs.high_rate, order, energy)
        tally.rate("LOW", where, numbers(data["LOW"]), theirs.low_rate, order + 1, energy)
    coefficients = [float(v) for v in theirs.falloff_coeffs]
    if form == "TroeRate":
        ours = numbers(data["TROE"])
        dropped = T2_ZERO if len(ours) == 4 and not ours[3] and len(coefficients) == 3 else None
        tally.equal("TROE, how many numbers", where, len(ours), len(coefficients), cause=dropped)
        for i, (a, b) in enumerate(zip(ours, coefficients)):
            if i in (1, 2) and float(a):  # Cantera holds 1/T*** and 1/T* and returns the reciprocal
                a = Fraction(1 / (1 / float(a)))
            tally.number("TROE", f"{where} {('a', 'T***', 'T*', 'T**')[i]}", a, b)
    if form == "SriRate":
        ours = numbers(data["SRI"])
        if len(ours) == 3:  # d = 1 and e = 0 by definition; the object always has five
            ours += [Fraction(1), Fraction(0)]
        for name, a, b in zip("abcde", ours, coefficients, strict=True):
            tally.number("SRI", f"{where} {name}", a, b)


def compare_body(tally, r, way, left, right, reaction):
    """The third body or the collider of a falloff reaction, and its efficiencies."""
    where, body = f"{r.line}{way}", reaction.third_body
    ours = (f"(+{r.collider})" if r.collider else "+M" if "M" in left else None)
    theirs = None if body is None else f"+{body.name}" if body.mass_action else f"(+{body.name})"
    alone = body is not None and body.name != "M" and dict(body.efficiencies) == {body.name: 1.0} and body.default_efficiency == 0
    if ours is None and alone and body.mass_action and body.name in left and body.name in right:
        tally.equal("third body", where, None, None)
        tally.same_form[BOTH_SIDES] = tally.same_form.get(BOTH_SIDES, 0) + 1
        return
    if ours is not None and body is None and "PLOG" in r.keywords:
        tally.equal("third body", where, ours, None, cause=PLOG_BODY)
        for name, value in r.efficiencies.items():
            tally.number("efficiencies", f"{where} {name}", value, None)
        return
    tally.equal("third body", where, ours, theirs)
    if r.collider and r.collider != "M":  # (+AR): only AR counts, and our reader refuses efficiencies here
        tally.equal("default efficiency", where, 0.0, body and body.default_efficiency)
        tally.equal("efficiencies", f"{where} {r.collider}", {r.collider: 1.0}, body and dict(body.efficiencies))
        return
    found = dict(body.efficiencies) if body else {}
    if ours or body:
        tally.equal("default efficiency", where, 1.0 if ours else None, body and body.default_efficiency)
    for name in {**r.efficiencies, **found}:
        tally.number("efficiencies", f"{where} {name}", r.efficiencies.get(name), found.get(name))


def compare_thermo(tally, name, ours, theirs):
    data = theirs.thermo
    if type(data).__name__ != "NasaPoly2":
        raise SystemExit(f"{name}: {type(data).__name__}, expected two ranges of seven coefficients")
    where, coefficients = f"{ours.line} {name}", [float(v) for v in data.coeffs]
    single = ([a.value for a in ours.high] == [a.value for a in ours.low] and coefficients[1:8] == coefficients[8:]
              and coefficients[0] == data.max_temp)
    for field, a, b, cause in (("NASA Tlow", ours.tlow, data.min_temp, None),
                               ("NASA Tmid", ours.tmid, coefficients[0], ONE_RANGE if single else None),
                               ("NASA Thigh", ours.thigh, data.max_temp, None)):
        tally.number(field, where, a.value, b, cause=cause)
    for field, own, other in (("NASA high range", ours.high, coefficients[1:8]), ("NASA low range", ours.low, coefficients[8:])):
        for i, (a, b) in enumerate(zip(own, other, strict=True), 1):
            tally.number(field, f"{where} a{i}", a.value, b)
    own = {element.upper(): count for element, count in ours.composition.items() if count}
    other = {element.upper(): count for element, count in theirs.composition.items() if count}
    for element in {**own, **other}:
        tally.number("composition", f"{where} {element}", own.get(element), other.get(element))


def compare_fields(mechanism, thermo, path, taken_out=()):
    """Our reading against the file that ck2yaml wrote. taken_out: species that a repair of the copy has removed."""
    tally, absent, notes = Tally(), set(), []
    species = {s.name: s for s in ct.Species.list_from_file(str(path))}
    gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=list(species.values()), reactions=[])
    reactions = ct.Reaction.list_from_file(str(path), gas)
    energy = JOULE_PER_KMOL[mechanism.energy_unit]

    expected = [name for name in mechanism.species if name not in taken_out]
    if taken_out:
        tally.skip("species list", f"taken out of the copy: {', '.join(taken_out)}", len(taken_out))
    for name in dict.fromkeys([*expected, *species]):
        tally.equal("species list", name, name if name in expected else None, name if name in species else None)
    if set(expected) == set(species):
        tally.equal("species list", "order", None, None, expected == list(species))

    for r, way, rate, left, right, reaction in matches(mechanism, reactions, species, absent, notes.append):
        where = f"{r.line}{way}"
        own = [{n: float(v) for n, v in side.items() if n != "M"} for side in (left, right)]
        tally.equal("reactants and products", where, own, sides(reaction))
        tally.equal("reversible", where, r.arrow != "=>" and r.reverse is None, reaction.reversible)
        tally.equal("DUPLICATE", where, r.duplicate, reaction.duplicate)
        orders = {name: value for (key, name), value in r.orders.items() if key == ("FORD" if way == "f" else "RORD")}
        for name in {**orders, **reaction.orders}:
            tally.number("FORD and RORD", f"{where} {name}", orders.get(name), reaction.orders.get(name))
        if way == "f" and r.reverse is None:
            for (key, name), value in r.orders.items():
                if key == "RORD":
                    tally.number("FORD and RORD", f"{where} {key} {name}", value, None)
        compare_rate(tally, r, way, rate, left, reaction, energy)
        compare_body(tally, r, way, left, right, reaction)
    lines = []
    for r in mechanism.reactions:
        if str(r.line) in absent:
            lines.append([r.line, r.equation, "has a species that a repair of the copy took out"])
        elif "HV" in r.keywords:
            lines.append([r.line, r.equation, "photon: ck2yaml cannot read the line, which is taken out of the copy"])
        elif r.reverse and not r.reverse.a.value:
            for field in ("REV A", "REV b", "REV Ea"):
                tally.skip(field, "REV with A = 0: Cantera has no reaction for it")
    extra = [note for note in notes if note.startswith("Cantera has")]

    for name in expected:
        if name in species and name in thermo.species:
            compare_thermo(tally, name, thermo.species[name], species[name])
        else:
            for field in FIELDS[-6:]:
                tally.skip(field, "no readable thermo entry on one of the sides: " + name)
    return {"species": [len(mechanism.species), len(species)], "reactions": [len(mechanism.reactions), len(reactions)],
            "differences in the count": extra, "lines not compared": lines,
            "unexplained": len(extra) + sum(f["unexplained"] for f in tally.fields.values()),
            "same rate law in another form": tally.same_form, "largest relative difference after unit conversion": tally.largest,
            "fields": tally.fields}


def read(key):
    reactions, thermo, _ = paths(key)
    return SimpleNamespace(mechanism=read_mechanism(Source.read(reactions).columns), thermo=read_thermo(thermo, **options(key)))


def compare(key):
    ours = read(key)
    files, repairs = copies(key, ours)
    out = OUT / "ck2yaml" / key / "fields.yaml"
    try:
        refused = convert(files, out)
    except Exception as err:  # whatever stops ck2yaml is the result
        return {"repairs": repairs, "converted": False, "message": str(err).strip()[:1500]}
    taken_out = ("HCCOH",) if key == "jetsurf" else ()  # EDITS of compare_cantera.py
    return {"repairs": repairs, "converted": True, "without the transport file": refused,
            **compare_fields(ours.mechanism, ours.thermo, out, taken_out)}


# One number or mark of GRI-Mech 3.0 changed in the copy for ck2yaml only: (0 reactions or 1 thermo, line, printed, changed, field)
CHANGES = [(0, 86, "H2O/6.00/", "H2O/6.01/", "efficiencies"),
           (0, 84, "2.620E+33", "2.621E+33", "LOW A"),
           (0, 85, "2941.00", "2942.00", "TROE"),
           (0, None, "DUPLICATE", "", "DUPLICATE"),
           (0, 87, "10840.00", "10841.00", "Ea"),
           (1, 59, " 7.48514950E-02", " 7.48514951E-02", "NASA high range")]


def changed():
    """GRI-Mech 3.0 as printed against copies with one change each. Compared with the unchanged copy, exactly one difference more
    must be reported, in the changed field and unexplained."""
    ours, found = read("gri30"), []
    folder = OUT / "ck2yaml" / "gri30-changed"
    folder.mkdir(parents=True, exist_ok=True)

    def differences(files):
        convert(files, folder / "fields.yaml")
        result = compare_fields(ours.mechanism, ours.thermo, folder / "fields.yaml")
        return [[name, *d] for name, entry in result["fields"].items() for d in entry["differences"]]

    unchanged = differences(copies("gri30", ours)[0])
    for which, line, printed, new, field in CHANGES:
        files, _ = copies("gri30", ours)
        lines = files[which].read_text("latin-1").splitlines()
        if line is None:
            line = next(i for i, text in enumerate(lines, 1) if text.strip().upper() == printed)
        if lines[line - 1].count(printed) != 1:
            raise SystemExit(f"{files[which].name} line {line}: no {printed!r}")
        lines[line - 1] = lines[line - 1].replace(printed, new)
        files[which] = folder / files[which].name
        files[which].write_text("\n".join(lines) + "\n", "latin-1")
        everything = differences(files)
        added = [d for d in everything if d not in unchanged]
        found.append({"file": files[which].name, "line": line, "printed": printed, "in the copy": new, "field": field,
                      "reported besides those of the unchanged copy": added,
                      "exactly this field, once": [(d[0], d[-1]) for d in added] == [(field, UNEXPLAINED)]
                      and len(everything) == len(unchanged) + 1})
        print(json.dumps(found[-1], ensure_ascii=False), flush=True)
    return found


def main(arguments):
    known = json.loads(RESULTS.read_text(encoding="utf-8")) if RESULTS.exists() else {"files": {}, "changed copies of GRI-Mech 3.0": []}
    for key in arguments:
        if key == "--changed":
            known["changed copies of GRI-Mech 3.0"] = changed()
        else:
            result = known["files"][key] = compare(key)
            if not result["converted"]:
                print(key, "NOT CONVERTED:", result["message"], flush=True)
            else:
                print(f"{key}: {result['unexplained']} unexplained, largest relative difference after unit conversion "
                      f"{result['largest relative difference after unit conversion']:.1e} (float)", flush=True)
                for name, entry in result["fields"].items():
                    print(f"  {name}: {entry['compared']} compared, {entry['differ']} differ, {entry['unexplained']} unexplained",
                          entry["not compared"] or "", *entry["differences"][:3], flush=True)
        known["files"] = {k: known["files"][k] for k in MECHANISMS if k in known["files"]}
        RESULTS.write_text(json.dumps(known, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
