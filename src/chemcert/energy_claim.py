"""Check a claimed total energy of a crystal against an interval that we have certified: VERIFIED, REFUTED or UNKNOWN.

    uv run python -m chemcert.energy_claim claim.json

prints the report and exits with code 0. If there is no verdict, the reason goes to stderr, and the code is 2 if the claim cannot be used and
3 if our side is broken. The claim is a JSON file; notes/energy-claims.md describes its fields. The interval comes from a record in
chemcert/crystals. It is NOT recomputed here: the record names the certificate and the command that does it. Computed here, as balls: the
constants that the interval omits (ewald.py). Every decision is made with fractions, rounded outward.
Trusted: this file, ewald.py with the Ewald formula, outward.py (for the printed decimals), source.py, python-flint, and the
record with its assumptions.
"""
import argparse
import json
import re
import sys
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path

from chemcert.source import Source, imports, run

with imports(__name__):
    from flint import ctx

    from chemcert import ewald
    from chemcert.outward import above, below

FOLDER = Path(__file__).parent / "crystals"
KINDS = {"fcc": ("type", "a_squared_bohr2"), "hcp": ("type", "a_squared_bohr2", "c2_over_a2")}  # the fields of each geometry
THEORY = ("method", "exchange_correlation", "nuclei", "temperature_kelvin", "basis")
POTENTIAL = ("form", "z", "r_loc_bohr", "c1_hartree", "c2_hartree", "nonlocal")
NUMBERS = {"temperature_kelvin", "a_squared_bohr2", "c2_over_a2", "z", "r_loc_bohr", "c1_hartree", "c2_hartree"}
TERMS = {"ewald": "the ion-ion (Ewald) energy", "psp_g0": "the G -> 0 rest of the local potential"}
PER = ("atom", "primitive cell")
HARTREE_EV = "27.211386245981"  # CODATA 2022, https://physics.nist.gov/cgi-bin/cuu/Value?hrev, read 2026-12-29
UNITS = {"Ry": Fraction(1), "Ha": Fraction(1, 2), "eV": Fraction(HARTREE_EV) / 2}  # one Rydberg in this unit
DIGITS, EXPONENT = 50, 50
DECIMAL = re.compile(r"[+-]?([0-9]+)(?:\.([0-9]+))?(?:[eE]([+-]?[0-9]+))?")
RATIO = re.compile(r"[+-]?([0-9]+)/([0-9]+)")
VERIFIED, REFUTED, UNKNOWN = "VERIFIED", "REFUTED", "UNKNOWN"


class Unusable(ValueError):
    """The claim cannot be used as it is written. One line."""


class DifferentModel(Exception):
    """The claim is well formed, but no record has its model."""


class Broken(Exception):
    """Something on our side is broken. One line."""


@dataclass(frozen=True)
class Claim:
    energy: str
    tolerance: str
    unit: str
    per: str
    terms: frozenset  # those included, of TERMS
    model: dict
    numerics: dict

    @property
    def range(self):
        energy, tolerance = Fraction(self.energy), Fraction(self.tolerance)
        return energy - tolerance, energy + tolerance


@dataclass(frozen=True)
class Reference:
    """What we know of one crystal, in Ry per primitive cell."""
    record: dict
    crystal: ewald.Crystal
    interval: tuple
    constants: dict  # term -> (lower, upper)

    @property
    def atoms(self):
        return len(self.crystal.positions)

    def total(self, terms, unit, per):
        """The interval with these terms added, in this unit and per atom or per cell."""
        factor = UNITS[unit] / (self.atoms if per == "atom" else 1)
        return tuple(factor * (self.interval[end] + sum(self.constants[term][end] for term in terms)) for end in (0, 1))


# Reading

def require(condition, message):
    if not condition:
        raise Unusable(message)


def shown(x):
    """An untrusted value on one printable line."""
    try:
        text = ascii(x)
    except RecursionError:
        return "a value nested too deeply to print"
    return text if len(text) <= 80 else text[:77] + "..."


def number(text, where, ratio=False):
    """The text of a decimal number, or also of a ratio p/q, small enough to compute with."""
    require(isinstance(text, str), f"{where} must be a number in quotes, not {shown(text)}")
    kind = "a decimal number or a ratio p/q" if ratio else "a decimal number"
    match = DECIMAL.fullmatch(text) or (ratio and RATIO.fullmatch(text))
    require(match, f"{where} must be {kind}, not {shown(text)}")
    if match.re is RATIO:
        require(max(map(len, match.groups())) <= DIGITS, f"{where} has more than {DIGITS} digits above or below the line")
        require(int(match[2]), f"{where} has the denominator zero")
        return text
    require(len(match[1] + (match[2] or "")) <= DIGITS, f"{where} has more than {DIGITS} digits")
    exponent = match[3] or "0"
    require(len(exponent) <= 5 and abs(int(exponent)) <= EXPONENT, f"{where} has an exponent outside -{EXPONENT} ... {EXPONENT}")
    return text


def fields(x, names, where, optional=()):
    require(isinstance(x, dict), f"{where} must be an object with the fields {', '.join(names)}")
    for name in x:
        require(name in names or name in optional, f"{where} has the unknown field {shown(name)}")
    for name in names:
        require(name in x, f"{where} has no field {name!r}")
    return x


def choice(x, options, where):
    require(isinstance(x, str) and x in options, f"{where} must be {' or '.join(map(repr, options))}, not {shown(x)}")
    return x


def parse(text):
    """JSON, but a field given twice, NaN and Infinity are errors."""
    def pairs(items):
        seen = {}
        for name, value in items:
            require(name not in seen, f"the field {shown(name)} is given twice")
            seen[name] = value
        return seen

    def constant(name):
        raise Unusable(f"{name} is not a number")

    def integer(digits):
        require(len(digits) <= DIGITS, f"an integer has more than {DIGITS} digits")
        return int(digits)
    try:
        return json.loads(text, object_pairs_hook=pairs, parse_constant=constant, parse_int=integer)
    except json.JSONDecodeError as err:
        raise Unusable(f"not JSON: {err}") from None
    except RecursionError:
        raise Unusable("not usable JSON: nested too deeply") from None


def read_model(x):
    """The model as it is written, once all its fields are there and of the right kind."""
    fields(x, ("theory", "geometry", "potential", "zone"), "model")
    require(isinstance(x["geometry"], dict) and isinstance(x["geometry"].get("type"), str), "model.geometry must have a type in quotes")
    known = KINDS.get(x["geometry"]["type"])
    fields(x["geometry"], known or KINDS["fcc"], "model.geometry", () if known else KINDS["hcp"])
    fields(x["theory"], THEORY, "model.theory")
    fields(x["potential"], POTENTIAL, "model.potential")
    for name, value in flat(x):
        if name.split(".")[-1] in NUMBERS:
            number(value, f"model.{name}", ratio=True)
        else:
            require(isinstance(value, str), f"model.{name} must be a text in quotes, not {shown(value)}")
    return x


def flat(model):
    for part in ("theory", "geometry", "potential"):
        yield from ((f"{part}.{name}", value) for name, value in model[part].items())
    yield "zone", model["zone"]


def read_numerics(x):
    fields(x, ("k_grid", "cutoff_hartree"), "numerics")
    grid, cutoff = x["k_grid"], x["cutoff_hartree"]
    require(grid is None or isinstance(grid, list) and len(grid) == 3 and all(type(n) is int and n > 0 for n in grid),
            f"numerics.k_grid must be three positive integers in a list, or null, not {shown(grid)}")
    if cutoff is not None:
        require(Fraction(number(cutoff, "numerics.cutoff_hartree")) > 0, "numerics.cutoff_hartree must be positive, or null")
    return x


def read_claim(text):
    x = fields(parse(text), ("energy", "tolerance", "unit", "per", "terms", "model", "numerics"), "the claim")
    energy, tolerance = (number(x[name], name) for name in ("energy", "tolerance"))
    require(Fraction(tolerance) >= 0, "tolerance must not be negative")
    terms = fields(x["terms"], tuple(TERMS), "terms")
    included = frozenset(name for name in TERMS if choice(terms[name], ("in", "out"), f"terms.{name}") == "in")
    return Claim(energy, tolerance, choice(x["unit"], tuple(UNITS), "unit"), choice(x["per"], PER, "per"), included,
                 read_model(x["model"]), read_numerics(x["numerics"]))


# Our side

def check_record(record, kind):
    """The parts of a record that the verdict or the report uses."""
    fields(record, ("name", "model", "interval", "assumptions", "certificate", "log", "commit", "recompute"), "the record")
    require(read_model(record["model"])["geometry"]["type"] == kind, "the record is of another crystal")
    interval = fields(record["interval"], ("lower", "upper", "unit", "per", "omits", "printed", "source"), "interval")
    lower, upper = (Fraction(number(interval[end], f"interval.{end}", ratio=True)) for end in ("lower", "upper"))
    require(lower < upper, "the interval is empty")
    require((interval["unit"], interval["per"], interval["omits"]) == ("Ry", "primitive cell", list(TERMS)), "the interval is of another kind")
    fields(record["certificate"], ("path", "sha256"), "certificate")
    fields(record["commit"], ("run", "public", "note"), "commit")
    fields(record["recompute"], ("commands", "cost"), "recompute")
    for name, lines in (("assumptions", record["assumptions"]), ("recompute.commands", record["recompute"]["commands"])):
        require(isinstance(lines, list) and lines and all(isinstance(line, str) for line in lines), f"{name} must be a list of texts")
    return lower, upper


def constants(crystal, potential):
    """Both constants in Ry per cell, rounded outward."""
    z, *rest = (potential[name] for name in ("z", "r_loc_bohr", "c1_hartree", "c2_hartree"))
    with ctx.workprec(ewald.PRECISION):
        balls = {"ewald": ewald.ewald_energy(crystal, z), "psp_g0": ewald.psp_g0_energy(crystal, z, *rest)}
        return {name: tuple(2 * end for end in ewald.ends(x)) for name, x in balls.items()}


def load_record(kind):
    path = FOLDER / f"helium-{kind}.json"
    try:
        record = parse(path.read_text(encoding="utf-8"))
        return record, check_record(record, kind)
    except OSError as err:
        raise Broken(f"our record {path.name} cannot be read: {err.strerror}") from None
    except ValueError as err:
        raise Broken(f"our record {path.name} is not usable: {err}") from None


def reference(record, interval):
    geometry = record["model"]["geometry"]
    build = {"fcc": ewald.fcc, "hcp": ewald.hcp}[geometry["type"]]
    try:
        crystal = build(*(geometry[name] for name in KINDS[geometry["type"]][1:]))
        return Reference(record, crystal, interval, constants(crystal, record["model"]["potential"]))
    except (ValueError, ArithmeticError) as err:
        raise Broken(f"the constants of our record {record['name']} cannot be computed: {err}") from None


# Comparing the models

def close(x, y):
    return abs(x - y) <= abs(y) / 1000


def advice(name, value, ours):
    """Help with the mistakes that are easy to make. It decides nothing."""
    if name != "geometry.a_squared_bohr2":
        return ""
    value, ours = Fraction(value), Fraction(ours)
    if close(value**2, ours):
        return "; this looks like a, and the field asks for a^2"
    if close(value, ours):
        return "; the square of a rounded a is another number, so write the exact a^2 if your crystal is this one"
    return ""


def compare(model, ours):
    """An error that names every field that differs. Numbers are compared exactly, texts letter by letter."""
    lines, mine = [], dict(flat(ours))
    for name, value in flat(model):
        numeric = name.split(".")[-1] in NUMBERS
        if (Fraction(value) != Fraction(mine[name])) if numeric else value != mine[name]:
            lines.append(f"  {name} is {shown(value)}, our record has {shown(mine[name])}{advice(name, value, mine[name])}")
    if lines:
        raise DifferentModel("\n".join(lines))


def find(model):
    """The record with exactly this model, and its interval."""
    kind = model["geometry"]["type"]
    if kind not in KINDS:
        raise DifferentModel(f"  geometry.type is {shown(kind)}, our records have {' and '.join(map(repr, KINDS))}")
    record, interval = load_record(kind)
    compare(model, record["model"])
    return record, interval


# The verdict

def decide(ours, claimed):
    """Of two closed intervals. The exact energy is somewhere in ours."""
    if claimed[0] <= ours[0] and ours[1] <= claimed[1]:
        return VERIFIED
    if ours[1] < claimed[0] or claimed[1] < ours[0]:
        return REFUTED
    return UNKNOWN


def judge(claim, known):
    return decide(known.total(claim.terms, claim.unit, claim.per), claim.range)


def hints(claim, known):
    """Single changes of a refuted claim that would make it VERIFIED."""
    changes = [(f"if its unit were {unit}", {"unit": unit}) for unit in UNITS if unit != claim.unit]
    if known.atoms > 1:
        changes += [(f"if it were per {per}", {"per": per}) for per in PER if per != claim.per]
    for term, name in TERMS.items():
        changes.append((f"{'without' if term in claim.terms else 'with'} {name}", {"terms": claim.terms ^ {term}}))
    return [text for text, change in changes if judge(replace(claim, **change), known) == VERIFIED]


# The report

def bounds(interval, spec):
    return f"[{below(interval[0], spec)}, {above(interval[1], spec)}]"


def count(n):
    return f"{n} atom" + "s" * (n > 1)


def describe_claim(claim, known):
    n = 1 if claim.per == "atom" else known.atoms
    grid, cutoff = claim.numerics["k_grid"], claim.numerics["cutoff_hartree"]
    yield f"claim: {claim.energy} +- {claim.tolerance} {claim.unit} per {claim.per}; the energy refers to {count(n)}"
    yield "  included: kinetic + local + Hartree energy (always)"
    yield from (f"  {'included' if term in claim.terms else 'not included'}: {name}" for term, name in TERMS.items())
    yield (f"  k-grid {'x'.join(map(str, grid)) if grid else 'not given'}, cutoff {f'{cutoff} Ha' if cutoff else 'not given'}"
           " (as stated by the claimant; no effect on the verdict)")


def describe_model(known):
    model = known.record["model"]
    for part in ("theory", "geometry", "potential"):
        yield f"  {part}: " + ", ".join(f"{name} {value}" for name, value in model[part].items())
    yield f"  zone: {model['zone']}"
    atoms = ", ".join("(" + ", ".join(map(str, position)) + ")" for position in known.crystal.positions)
    yield f"  {count(known.atoms)} per primitive cell, in units of the lattice vectors: {atoms}"


def describe_interval(claim, known, ours):
    yield f"our stored interval, without the two constants: {bounds(known.interval, '.8f')} Ry per primitive cell"
    yield "constants, computed in this run:"
    for term, name in TERMS.items():
        yield f"  {name}: {bounds(known.constants[term], '.15f')} Ry per primitive cell, {'added' if term in claim.terms else 'not added'}"
    if claim.unit == "eV":
        yield f"  1 Ha = {HARTREE_EV} eV (CODATA 2022, NIST), taken as exact by convention"
    yield f"our interval for the claimed energy: {bounds(ours, '.10f')} {claim.unit} per {claim.per}"
    yield f"the claimed range: {bounds(claim.range, '.10f')} {claim.unit} per {claim.per}"


def explain(claim, known, ours, verdict):
    half = (ours[1] - ours[0]) / 2
    if verdict == VERIFIED:
        yield "The exact energy of the stated model is within the tolerance of this number."
    elif verdict == REFUTED:
        yield "The exact energy of the stated model is not within the tolerance of this number."
        yield "This says nothing about a bug in a program. A coarse k-grid is a possible cause, not a diagnosis."
    else:
        yield "Our interval is neither inside the claimed range nor apart from it, so it does not decide this claim."
    if Fraction(claim.tolerance) < half:
        yield (f"VERIFIED was impossible from the start: the tolerance is below half the width of our interval, "
               f"{above(1000 * half, '.4f')} m{claim.unit} per {claim.per} (rounded up).")
        yield "A tolerance of exactly half the width is enough only for a claim at the centre of our interval."
    if verdict == REFUTED and (found := hints(claim, known)):
        yield "Hints, not part of the verdict:"
        yield from (f"  the number would fit {text}" for text in found)


def describe_trust(claim, known):
    record = known.record
    yield "assumptions:"
    yield from (f"  - {line}" for line in record["assumptions"])
    if "ewald" in claim.terms:
        yield "  - the Ewald formula, (1) in notes/energy-claims.md, is taken as known; it is not proved there"
    yield ("  - for the constants: python-flint, src/chemcert/ewald.py, and the proofs in notes/energy-claims.md. The proofs of the tails were "
           "read by a second language model, which found no error. No person has refereed them and they are not formally verified.")
    yield "The stored interval was NOT recomputed in this run, and its certificate was not opened:"
    yield f"  {record['certificate']['path']}, sha256 {record['certificate']['sha256']}"
    yield f"To recompute it ({record['recompute']['cost']}):"
    yield from (f"  {line}" for line in record["recompute"]["commands"])


def report(claim, known):
    ours, verdict = known.total(claim.terms, claim.unit, claim.per), judge(claim, known)
    return "\n".join([
        *describe_claim(claim, known), f"model, the same as in our record {known.record['name']}:", *describe_model(known),
        *describe_interval(claim, known, ours), "", verdict, *explain(claim, known, ours, verdict), "", *describe_trust(claim, known)])


def answer(source):
    """The exit code and the text for a claim file that is already read. 0: a verdict. 2: the claim cannot be used. If our side is broken,
    this raises Broken, and `run` makes 3 of it."""
    try:
        try:
            claim = read_claim(source.text)
        except UnicodeDecodeError:
            raise Unusable("not UTF-8 text") from None
        record, interval = find(claim.model)
        return 0, f"claim file {shown(source.name)}, sha256 {source.sha256}\n" + report(claim, reference(record, interval))
    except Unusable as err:
        return 2, f"malformed claim {shown(source.name)}: {err}"
    except DifferentModel as err:
        return 2, ("a different model: the claim does not match any of our records, so there is no verdict\n"
                   f"{err}\nTwo descriptions of one crystal can differ in this way; we only compare the fields.")


def main():
    parser = argparse.ArgumentParser(prog="chemcert.energy_claim", description=__doc__.split("\n\n")[0])
    parser.add_argument("claim", type=Source.read, help="the claim, a JSON file")
    code, text = answer(parser.parse_args().claim)
    print(text, file=sys.stderr if code else sys.stdout)
    return code


if __name__ == "__main__":
    run(main)
