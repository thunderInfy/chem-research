"""Check a claimed energy of He, Li+, H2 (at R = 7/5 bohr) or HeH+ (at R = 73/50 bohr), or of He + H+ -> HeH+, against an interval proven in
the same run: VERIFIED, REFUTED or UNKNOWN.

    uv run python -m chemcert.molecule_claim claim.json

prints the report and exits with code 0. If there is no verdict, the reason goes to stderr, and the code is 2 if the claim cannot be used and
3 if our side is broken. The claim is a JSON file; notes/molecule-claims.md describes its fields. The interval is computed here, by the checker
in chemcert/twoel from the certificate beside it. That takes a second or two for an atom, about 20 s for H2 and 33 to 39 s of
processor time for HeH+, which was about a minute on a shared machine. The reaction needs two certificates, for HeH+ and for He. All decisions
use fractions.
Trusted: this file, claim.py, outward.py (for the printed decimals), source.py, python-flint, and the checker of the system with its proof:
twoel/he_check.py; or twoel/h2_check.py with twoel/h2plus_check.py; or twoel/hehp_check.py with these two and twoel/heh2plus_check.py, and for
the reaction also twoel/he_check.py. The certificates are not trusted.
"""
import argparse
import sys
from collections.abc import Callable
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path

from chemcert.source import Source, imports, run

with imports(__name__):
    from chemcert.claim import (
        HARTREE_EV, REFUTED, UNITS, VERIFIED, Broken, DifferentModel, Unusable, bounds, choice, decide, fields, number, parse, require, shown)
    from chemcert.outward import above
    from chemcert.twoel import h2_check, he_check, hehp_check

FOLDER = Path(__file__).parent / "twoel" / "certificates"
MODEL = "exact nonrelativistic energy, fixed point nuclei"
TOTAL, BINDING, REACTION = "total energy", "binding energy at this R", "reaction energy He + H+ -> HeH+ at this R"
HYDROGEN = Fraction(-1, 2)  # hartree, the exact energy of one hydrogen atom in this model
NO_MINIMUM = "R = 7/5 bohr, the only distance we have, is not exactly the minimum of the energy curve"
DISSOCIATION = dict.fromkeys(("D_e", "De"), NO_MINIMUM) | dict.fromkeys(("D_0", "D0"), f"{NO_MINIMUM}, and D_0 also needs the zero-point energy")
NOT_SHOWN = "it belongs to the minimum of the energy curve, and we have not shown that R = 73/50 bohr, the only distance we have, is that minimum"
AFFINITY = f"it needs the zero-point energy, the temperature and moving nuclei; its usual sign is also the opposite of that of our {REACTION!r}"
REFUSED_HEHP = (dict.fromkeys(("proton affinity", "PA"), AFFINITY) | dict.fromkeys(("D_e", "De"), NOT_SHOWN)
                | dict.fromkeys(("D_0", "D0"), f"{NOT_SHOWN}; D_0 also needs the zero-point energy")
                | {BINDING: f"for HeH+ use {REACTION!r}, which is negative if the molecule is lower, where a binding energy is positive"})


def itself(total):
    return total


def binding(total):
    """D = 2 E(H) - E falls when E rises, so its ends come from the opposite ends."""
    return 2 * HYDROGEN - total[1], 2 * HYDROGEN - total[0]


@dataclass(frozen=True)
class Quantity:
    """`of` makes the interval for this quantity from those for the total energies of the system and of the systems in `needs`, in hartree."""
    trust: tuple                 # the assumptions, as printed
    of: Callable = itself
    needs: tuple = ()
    notes: tuple = ()            # lines of the report; {} is the interval in hartree
    sign: str = ""               # what a claim with the opposite sign has mixed up, for the hint; empty: no such hint


@dataclass(frozen=True)
class System:
    checker: object
    certificate: str
    parameters: tuple            # (name, value) of what the checker reads first from the certificate, in its order
    quantities: dict             # name: Quantity
    refused: dict                # name of a quantity that we cannot check: the reason
    about: str
    repulsion: tuple = ()        # of the nuclei: its name and its value in hartree

    @property
    def distance(self):
        return dict(self.parameters).get("R")


ATOM = ("two electrons, one point nucleus that does not move, Coulomb forces, no relativity, no radiation",
        "the proof in notes/two-electron-helium.md",
        "src/chemcert/twoel/he_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint (FLINT) are correct")
MOLECULE = ("two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation",
            "the proofs in notes/h2-exact.md and notes/h2plus-exact.md",
            "src/chemcert/twoel/h2_check.py and h2plus_check.py, molecule_claim.py, claim.py, outward.py and source.py, Python and python-flint "
            "(FLINT) are correct")
HEHP = ("two electrons, two nuclei of charges 2 and 1 as fixed points, Coulomb forces, no relativity, no radiation",
        "the proofs in notes/hehp-exact.md, notes/h2-exact.md and notes/heh2plus-exact.md",
        "src/chemcert/twoel/hehp_check.py, h2_check.py, heh2plus_check.py and h2plus_check.py, molecule_claim.py, claim.py, outward.py and source.py, "
        "Python and python-flint (FLINT) are correct")
HEHP_AND_HE = ("two electrons, nuclei as fixed points (charges 2 and 1 in HeH+, 2 in He), Coulomb forces, no relativity, no radiation",
               "the proofs in notes/hehp-exact.md, notes/h2-exact.md, notes/heh2plus-exact.md and notes/two-electron-helium.md",
               "src/chemcert/twoel/hehp_check.py, h2_check.py, heh2plus_check.py, h2plus_check.py and he_check.py, molecule_claim.py, claim.py, "
               "outward.py and source.py, Python and python-flint (FLINT) are correct")
MODELS = {
    "He": System(he_check, "he-2.json", (("Z", Fraction(2)),), {TOTAL: Quantity(ATOM)}, DISSOCIATION, "two electrons, one nucleus of charge 2"),
    "Li+": System(he_check, "he-3.json", (("Z", Fraction(3)),), {TOTAL: Quantity(ATOM)}, DISSOCIATION, "two electrons, one nucleus of charge 3"),
    "H2": System(
        h2_check, "h2-depth-R1.4.json", (("R", Fraction(7, 5)),),
        {TOTAL: Quantity(MOLECULE),
         BINDING: Quantity(MOLECULE, binding, notes=(
             "binding energy D = 2 E(H) - E, with E(H) = -1/2 Ha exactly in this model; positive if the molecule is bound at this R",
             "so D is in {} Ha: its lower end comes from the upper end of E"))},
        DISSOCIATION, "two electrons, two protons at the distance R = 7/5 bohr", ("1/R of the protons", Fraction(5, 7))),
    "HeH+": System(
        hehp_check, "hehp-R1.46.json", (("ZA", Fraction(2)), ("ZB", Fraction(1)), ("R", Fraction(73, 50))),
        {TOTAL: Quantity(HEHP),
         REACTION: Quantity(HEHP_AND_HE, hehp_check.reaction, needs=("He",), notes=(
             "reaction energy E(HeH+) - E(He); the bare proton has energy 0 in this model; negative if the molecule is lower",
             "so it is in {} Ha: lower end of HeH+ minus upper end of He, upper end of HeH+ minus lower end of He",
             "this is for one distance and nuclei at rest, without zero-point energy; it is not the measured proton affinity"),
             sign="E(HeH+) - E(He) is negative if the molecule is lower")},
        REFUSED_HEHP, "two electrons, two nuclei of charges 2 and 1 at the distance R = 73/50 bohr", ("2/R of the nuclei", Fraction(100, 73)))}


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

    @property
    def rule(self):
        return MODELS[self.system].quantities[self.quantity]

    @property
    def systems(self):
        """Those whose total energy this claim needs, its own first."""
        return self.system, *self.rule.needs


@dataclass(frozen=True)
class Known:
    """What this run has proven for one system: lower <= total energy <= upper, in hartree."""
    interval: tuple
    sha256: str  # of the certificate


def proven(claim, known, unit="Ha"):
    """The interval for the quantity of the claim in this unit. `known` has one entry for each of claim.systems."""
    factor = UNITS[unit] / UNITS["Ha"]
    return tuple(factor * end for end in claim.rule.of(*(x.interval for x in known)))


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
    if x["quantity"] in system.refused:
        raise DifferentModel(f"quantity is {x['quantity']}, which we cannot check: {system.refused[x['quantity']]}")
    choice(x["quantity"], tuple(system.quantities), f"the quantity for {x['system']}")
    if system.distance:
        require(lengths, f"the claim has no field 'R_bohr', which {x['system']} needs")
        if "R_angstrom" in lengths:
            raise DifferentModel(f"the distance is given in angstrom, ours is exactly R_bohr = {system.distance}; a converted length is another number")
        if lengths["R_bohr"] != system.distance:
            raise DifferentModel(f"R_bohr is {x['R_bohr']}, ours is exactly {system.distance}")
    else:
        require(not lengths, f"{' and '.join(lengths)} given, but {x['system']} has only one nucleus")
    if x["model"] != MODEL:
        raise DifferentModel(f"model is {shown(x['model'])}, ours is {MODEL!r}")
    return Claim(x["system"], x["quantity"], energy, tolerance, unit)


# Our side

def read_certificate(name):
    """What the checker of this system reads from our certificate, and the sha256."""
    system = MODELS[name]
    try:
        source = Source.read(FOLDER / system.certificate)
        certificate = system.checker.read(source.data)
    except OSError as err:
        raise Broken(f"our certificate {system.certificate} cannot be read: {err.strerror}") from None
    except system.checker.Refused as err:
        raise Broken(f"our certificate {system.certificate} is refused: {err}") from None
    for (parameter, value), found in zip(system.parameters, certificate):
        if found != value:
            raise Broken(f"our certificate {system.certificate} has {parameter} = {found}, and {name} needs {value}")
    return certificate, source.sha256


def prove(names):
    """Runs the checker of each of these systems on our certificate. All certificates are read before the first run."""
    read, known = [read_certificate(name) for name in names], []
    for name, (certificate, sha256) in zip(names, read):
        interval = MODELS[name].checker.interval(certificate)
        if interval is None or None in interval:
            raise Broken(f"our certificate {MODELS[name].certificate} proves no interval")
        known.append(Known(interval, sha256))
    return tuple(known)


# The verdict

def judge(claim, known):
    return decide(proven(claim, known, claim.unit), claim.range)


def hints(claim, known):
    """Single changes of a refuted claim that would make it VERIFIED."""
    for unit in UNITS:
        if unit != claim.unit and judge(replace(claim, unit=unit), known) == VERIFIED:
            yield f"if its unit were {unit}"
    if claim.quantity == TOTAL and (repulsion := MODELS[claim.system].repulsion):
        name, value = repulsion
        electrons = [replace(x, interval=tuple(end - value for end in x.interval)) for x in known]
        if judge(claim, electrons) == VERIFIED:
            yield f"the energy without the repulsion {name}, which is {value} hartree less"
    if claim.rule.sign and judge(replace(claim, energy=str(-Fraction(claim.energy))), known) == VERIFIED:
        yield f"with the opposite sign: {claim.rule.sign}"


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
    system, ours, verdict = MODELS[claim.system], proven(claim, known, claim.unit), judge(claim, known)
    of = "" if claim.quantity == REACTION else f" of {claim.system}"  # the name of the reaction says it already
    lines = [f"claim: the {claim.quantity}{of} is {claim.energy} +- {claim.tolerance} {claim.unit}",
             f"model: {MODEL}; {system.about}"]
    if system.repulsion:
        lines.append(f"  the total energy includes the repulsion {system.repulsion[0]}")
    lines.append(f"proven in this run: {bounds(known[0].interval, '.9f')} Ha for the total energy" + (f" of {claim.system}" if claim.rule.needs else ""))
    lines += [f"  and {bounds(x.interval, '.9f')} Ha for the total energy of {name}" for name, x in zip(claim.rule.needs, known[1:])]
    lines += [f"  {note.format(bounds(proven(claim, known), '.9f'))}" for note in claim.rule.notes]
    if claim.unit == "eV":
        lines.append(f"  1 Ha = {HARTREE_EV} eV (CODATA 2022, NIST), taken as exact by convention")
    lines += [f"our interval for the claimed energy: {bounds(ours, '.10f')} {claim.unit}", f"the claimed range: {bounds(claim.range, '.10f')} {claim.unit}",
              "", verdict, *explain(claim, ours, known, verdict), "",
              "assumptions:", *(f"  - {line}" for line in claim.rule.trust)]
    for name, x in zip(claim.systems, known):
        lines += [f"certificate, read and checked in this run: src/chemcert/twoel/certificates/{MODELS[name].certificate}", f"  sha256 {x.sha256}"]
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
    return 0, f"claim file {shown(source.name)}, sha256 {source.sha256}\n{report(claim, prove(claim.systems))}"


def main():
    parser = argparse.ArgumentParser(prog="chemcert.molecule_claim", description=__doc__.split("\n\n")[0])
    parser.add_argument("claim", type=Source.read, help="the claim, a JSON file")
    code, text = answer(parser.parse_args().claim)
    print(text, file=sys.stderr if code else sys.stdout)
    return code


if __name__ == "__main__":
    run(main)
