"""Check a claimed energy of He, Li+ or H2 (at R = 7/5 bohr) against an interval proven in the same run: VERIFIED, REFUTED or UNKNOWN.

    uv run python -m chemcert.molecule_claim claim.json

prints the report and exits with code 0. If there is no verdict, the reason goes to stderr, and the code is 2 if the claim cannot be used and
3 if our side is broken. The claim is a JSON file; notes/molecule-claims.md describes its fields. The interval is computed here, by the checker
in chemcert/twoel from the certificate beside it. That takes a second or two for an atom and 7 to 15 s for H2. All decisions use fractions.
Trusted: this file, claim.py, outward.py (for the printed decimals), source.py, python-flint, and the checker of the system with its proof:
twoel/he_check.py, or twoel/h2_check.py with twoel/h2plus_check.py. The certificates are not trusted.
"""
import argparse
import sys
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path

from chemcert.source import Source, imports, run

with imports(__name__):
    from chemcert.claim import (
        HARTREE_EV, REFUTED, UNITS, VERIFIED, Broken, DifferentModel, Unusable, bounds, choice, decide, fields, number, parse, require, shown)
    from chemcert.outward import above
    from chemcert.twoel import h2_check, he_check

FOLDER = Path(__file__).parent / "twoel" / "certificates"
MODEL = "exact nonrelativistic energy, fixed point nuclei"
TOTAL, BINDING = "total energy", "binding energy at this R"
HYDROGEN = Fraction(-1, 2)  # hartree, the exact energy of one hydrogen atom in this model
NO_MINIMUM = "R = 7/5 bohr, the only distance we have, is not exactly the minimum of the energy curve"
DISSOCIATION = dict.fromkeys(("D_e", "De"), NO_MINIMUM) | dict.fromkeys(("D_0", "D0"), f"{NO_MINIMUM}, and D_0 also needs the zero-point energy")


@dataclass(frozen=True)
class System:
    checker: object
    certificate: str
    parameter: str      # the first thing that the checker reads from the certificate,
    value: Fraction     # and what it must be for this system
    quantities: tuple
    about: str
    trust: tuple


ATOM = ("two electrons, one point nucleus that does not move, Coulomb forces, no relativity, no radiation",
        "the proof in notes/two-electron-helium.md",
        "src/chemcert/twoel/he_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint (FLINT) are correct")
MOLECULE = ("two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation",
            "the proofs in notes/h2-exact.md and notes/h2plus-exact.md",
            "src/chemcert/twoel/h2_check.py and h2plus_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint "
            "(FLINT) are correct")
MODELS = {
    "He": System(he_check, "he-2.json", "Z", Fraction(2), (TOTAL,), "two electrons, one nucleus of charge 2", ATOM),
    "Li+": System(he_check, "he-3.json", "Z", Fraction(3), (TOTAL,), "two electrons, one nucleus of charge 3", ATOM),
    "H2": System(h2_check, "h2-R1.4.json", "R", Fraction(7, 5), (TOTAL, BINDING), "two electrons, two protons at the distance R = 7/5 bohr", MOLECULE)}


@dataclass(frozen=True)
class Claim:
    system: str
    quantity: str
    energy: str
    tolerance: str
    unit: str

    @property
    def range(self):
        energy, tolerance = Fraction(self.energy), Fraction(self.tolerance)
        return energy - tolerance, energy + tolerance


@dataclass(frozen=True)
class Known:
    """What this run has proven: lower <= total energy <= upper, in hartree."""
    interval: tuple
    sha256: str  # of the certificate

    def of(self, quantity, unit):
        """The interval for this quantity in this unit. D = 2 E(H) - E0 falls when E0 rises, so its ends come from the opposite ends."""
        lower, upper = self.interval
        if quantity == BINDING:
            lower, upper = 2 * HYDROGEN - upper, 2 * HYDROGEN - lower
        factor = UNITS[unit] / UNITS["Ha"]
        return factor * lower, factor * upper


# Reading

def read_claim(text):
    """The claim, if it is about one of our models. First everything that is malformed, then what is another model."""
    x = fields(parse(text), ("system", "quantity", "energy", "tolerance", "unit", "model"), "the claim", ("R_bohr", "R_angstrom"))
    for name in ("system", "quantity", "model"):
        require(isinstance(x[name], str), f"{name} must be a text in quotes, not {shown(x[name])}")
    energy, tolerance = (number(x[name], name) for name in ("energy", "tolerance"))
    require(Fraction(tolerance) >= 0, "tolerance must not be negative")
    unit = choice(x["unit"], tuple(UNITS), "unit")
    lengths = {name: Fraction(number(x[name], name, ratio=True)) for name in ("R_bohr", "R_angstrom") if name in x}
    if x["system"] not in MODELS:
        raise DifferentModel(f"system is {shown(x['system'])}, we have {', '.join(map(repr, MODELS))}")
    system = MODELS[x["system"]]
    if x["quantity"] in DISSOCIATION:
        raise DifferentModel(f"quantity is {x['quantity']}, which we cannot check: {DISSOCIATION[x['quantity']]}")
    choice(x["quantity"], system.quantities, f"the quantity for {x['system']}")
    if system.parameter == "R":
        require(lengths, "the claim has no field 'R_bohr', which H2 needs")
        if "R_angstrom" in lengths:
            raise DifferentModel(f"the distance is given in angstrom, ours is exactly R_bohr = {system.value}; a converted length is another number")
        if lengths["R_bohr"] != system.value:
            raise DifferentModel(f"R_bohr is {x['R_bohr']}, ours is exactly {system.value}")
    else:
        require(not lengths, f"{' and '.join(lengths)} given, but {x['system']} has only one nucleus")
    if x["model"] != MODEL:
        raise DifferentModel(f"model is {shown(x['model'])}, ours is {MODEL!r}")
    return Claim(x["system"], x["quantity"], energy, tolerance, unit)


# Our side

def prove(name):
    """Runs the checker of this system on our certificate."""
    system = MODELS[name]
    try:
        source = Source.read(FOLDER / system.certificate)
        certificate = system.checker.read(source.data)
    except OSError as err:
        raise Broken(f"our certificate {system.certificate} cannot be read: {err.strerror}") from None
    except system.checker.Refused as err:
        raise Broken(f"our certificate {system.certificate} is refused: {err}") from None
    if certificate[0] != system.value:
        raise Broken(f"our certificate {system.certificate} has {system.parameter} = {certificate[0]}, and {name} needs {system.value}")
    interval = system.checker.interval(certificate)
    if interval is None:
        raise Broken(f"our certificate {system.certificate} proves no interval")
    return Known(interval, source.sha256)


# The verdict

def judge(claim, known):
    return decide(known.of(claim.quantity, claim.unit), claim.range)


def hints(claim, known):
    """Single changes of a refuted claim that would make it VERIFIED."""
    for unit in UNITS:
        if unit != claim.unit and judge(replace(claim, unit=unit), known) == VERIFIED:
            yield f"if its unit were {unit}"
    if claim.system == "H2" and claim.quantity == TOTAL:
        repulsion = 1 / MODELS["H2"].value
        electrons = replace(known, interval=tuple(end - repulsion for end in known.interval))
        if judge(claim, electrons) == VERIFIED:
            yield f"the energy without the repulsion 1/R of the protons, which is {repulsion} hartree less"


# The report

def explain(claim, ours, known, verdict):
    half = (ours[1] - ours[0]) / 2
    if verdict == VERIFIED:
        yield "The exact energy of the stated model is within the tolerance of this number."
    elif verdict == REFUTED:
        yield "The exact energy of the stated model is not within the tolerance of this number."
        yield ("If the number comes from an approximate method or a finite basis, this only says that its error exceeds the tolerance; it says nothing "
               "about a bug in a program.")
    else:
        yield "Our interval is neither inside the claimed range nor apart from it, so it does not decide this claim."
    if Fraction(claim.tolerance) < half:
        yield (f"VERIFIED was impossible from the start: the tolerance is below half the width of our interval, "
               f"{above(1000 * half, '.7f')} m{claim.unit} (rounded up).")
        yield "A tolerance of exactly half the width is enough only for a claim at the centre of our interval."
    if verdict == REFUTED and (found := list(hints(claim, known))):
        yield "Hints, not part of the verdict:"
        yield from (f"  the number would fit {text}" for text in found)


def report(claim, known):
    system, ours, verdict = MODELS[claim.system], known.of(claim.quantity, claim.unit), judge(claim, known)
    lines = [f"claim: the {claim.quantity} of {claim.system} is {claim.energy} +- {claim.tolerance} {claim.unit}",
             f"model: {MODEL}; {system.about}"]
    if claim.system == "H2":
        lines.append("  the total energy includes the repulsion 1/R of the protons")
    lines.append(f"proven in this run: {bounds(known.interval, '.9f')} Ha for the total energy")
    if claim.quantity == BINDING:
        lines += ["  binding energy D = 2 E(H) - E, with E(H) = -1/2 Ha exactly in this model; positive if the molecule is bound at this R",
                  f"  so D is in {bounds(known.of(BINDING, 'Ha'), '.9f')} Ha: its lower end comes from the upper end of E"]
    if claim.unit == "eV":
        lines.append(f"  1 Ha = {HARTREE_EV} eV (CODATA 2022, NIST), taken as exact by convention")
    lines += [f"our interval for the claimed energy: {bounds(ours, '.10f')} {claim.unit}", f"the claimed range: {bounds(claim.range, '.10f')} {claim.unit}",
              "", verdict, *explain(claim, ours, known, verdict), "",
              "assumptions:", *(f"  - {line}" for line in system.trust),
              f"certificate, read and checked in this run: src/chemcert/twoel/certificates/{system.certificate}", f"  sha256 {known.sha256}"]
    return "\n".join(lines)


def answer(source):
    """The exit code and the text for a claim file that is already read. 0: a verdict. 2: the claim cannot be used. If our side is broken,
    this raises Broken, and `run` makes 3 of it."""
    try:
        try:
            claim = read_claim(source.text)
        except UnicodeDecodeError:
            raise Unusable("not UTF-8 text") from None
    except Unusable as err:
        return 2, f"malformed claim {shown(source.name)}: {err}"
    except DifferentModel as err:
        return 2, f"a different model: the claim is not about one of ours, so there is no verdict\n  {err}"
    return 0, f"claim file {shown(source.name)}, sha256 {source.sha256}\n{report(claim, prove(claim.system))}"


def main():
    parser = argparse.ArgumentParser(prog="chemcert.molecule_claim", description=__doc__.split("\n\n")[0])
    parser.add_argument("claim", type=Source.read, help="the claim, a JSON file")
    code, text = answer(parser.parse_args().claim)
    print(text, file=sys.stderr if code else sys.stdout)
    return code


if __name__ == "__main__":
    run(main)
