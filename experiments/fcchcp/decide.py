"""Checks whether hcp helium lies below fcc helium in our model, from records of certified runs and the enclosed ion-ion energies.

With L <= E_fcc, E_hcp <= U (electrons, Ry per primitive cell of 1 and 2 atoms) and I in balls (ion_balls.py, Ry per atom):
    D = (L + I_fcc) - (U/2 + I_hcp)                         VERIFIED if D > 0, otherwise UNKNOWN
From the other ends of the two crystals: E_fcc - E_hcp per atom <= M = (U' + I_fcc) - (L'/2 + I_hcp), whatever its sign. Fractions only;
D is rounded down, M up. Theory: notes/ion-ion.md. This program reads the records of the runs. It does not repeat them.

A record is OUTPUT CERTIFICATE, for the interval of rhfnband also the file of the crystal. It is refused (exit code 2) if its text does
not state the crystal, density, potential, kind of bound, cell, model and complete list of orbits that its place needs, or if its bytes
are not those of a record that we know. A record of rhfnband or fcclower is also refused if it does not state that its run took no result
from an existing log.

    uv run experiments/fcchcp/decide.py
"""
import argparse
import json
import re
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(Path(__file__).resolve().parent)]
from chemcert.source import InputError, Source, imports, run, say  # noqa: E402

with imports(__name__):
    import ion_balls
    from ion_balls import decimal

RUNS = ROOT / "experiments"
HCP_NBAND = RUNS / "rhfnband/runs"                             # the run in one go used the certificate in the folder of the older run
PLACES = {  # name: (crystal, side, the files)
    "fcc-lower": ("fcc", "lower", (RUNS / "fcclower/runs/helium-26-fresh/output.txt", RUNS / "fcclower/certificates/helium-26.json")),
    "hcp-upper": ("hcp", "upper", tuple(RUNS / "explicit/runs/hcp-21-21-13" / x for x in ("output.txt", "certificate.json"))),
    "fcc-upper": ("fcc", "upper", tuple(RUNS / "explicit/runs/fcc-14" / x for x in ("output.txt", "certificate.json"))),
    "hcp-lower": ("hcp", "lower", (HCP_NBAND / "hcp-21-21-13-one-run/output.txt", HCP_NBAND / "hcp-21-21-13/hcp.json",
                                    ROOT / "src/chemcert/crystals/helium-hcp.json")),
}
KNOWN = {  # SHA-256 of the files of each record
    ("1585f68d0e90f4fa40c9e2da8c6163c903ce7bbf24f30f3833b15b8ddfaa5e61",
     "0c2a8555e5d99399a9112b5a08ff18c19cd52b929daa91c935379ac88e41982f"),
    ("e11bcc993a2db4cff823f703cb06ca26566d94fadbc3732a0e355f43111c1a86",
     "dfc75306916a50d1811b22951e310b1ab5f18079261feadbdf973bd7108b890b"),
    ("3542bb358b5a32086c405ff015a0cf133a8d5cd29b80f63d79a97864648b2277",
     "66eb61f40e44164a0bd14e6364ff3d9c8c4379e110681e99e5c87ad81c3fbd3d"),
    ("4af69ca0c80dd6594a0dac2064fdde903c2f67c9144a5b5dc4fb86b4ca4a2ee4",
     "028f3e66d66e46efdf4501839399f34f12a630cd1541be93908b642c542f18fa",
     "6c42012243ab488a8cd44c0fa5f2c4d969ac0517a9122063ed438142a34f7fd0"),
}
ATOMS = {"fcc": 1, "hcp": 2}                                                             # in the primitive cell
SHAPE = {"fcc": (ion_balls.FCC_A2, None), "hcp": (ion_balls.HCP_A2, ion_balls.HCP_C2)}   # a^2 in bohr^2, (c/a)^2
POTENTIAL = tuple(map(Fr, (str(ion_balls.Z), "0.2", "-9.11202340", "1.69836797")))       # Z, r_loc in bohr, C1 and C2 in Ha
MODEL = (  # both lines are in the output of explicit/check.py and rhfnband/check.py
    "  - the model: reduced Hartree-Fock (no exchange, no correlation), a local pseudopotential, clamped nuclei; the G = 0 terms are dropped;",
    "  - the energy is that of states with the period of the lattice, per cell, in the limit of the full zone;")
FCCLOWER_MODEL = ("assumes: the model above, its parameters read as exact numbers: reduced Hartree-Fock, so no exchange or correlation; "
                  "G = 0 dropped; states with the period of the lattice; a local pseudopotential. It is a model, not real helium")
NUMBER = r"(-?\d+(?:\.\d+)?)"
SCOPE = ("This is a statement about this model: no exchange, no correlation, no zero-point motion, ideal c/a, one density. "
         "Each of these may be far larger than the difference; we have no estimate for each here. It does not say which structure helium has.")


@dataclass(frozen=True)
class Record:
    crystal: str
    shape: tuple
    potential: tuple
    atoms: int
    ends: dict       # "lower", "upper": Ry per primitive cell
    orbits: int
    rests_on: str


def need(true, reason):
    if not true:
        raise InputError(reason)


def match(pattern, text, what):
    """The groups of the only line that has this form."""
    found = [m for line in text.split("\n") if (m := re.fullmatch(pattern, line))]
    need(len(found) == 1, f"{len(found)} lines with {what}, need one")
    return found[0].groups()


def proven(pattern, text):
    """The groups of the PROVEN line; there must be one in all, whatever its form."""
    lines = [line for line in text.split("\n") if line.lstrip().startswith("PROVEN")]
    need(len(lines) == 1, f"{len(lines)} lines with PROVEN, need one")
    return match(pattern, lines[0], "a bound per cell of the form that this checker prints")


def complete(names, sizes, points, stated):
    """Every orbit is there: as many as stated, no name twice, and the sizes add up to the whole grid."""
    names = [tuple(x) for x in names]
    need(len(set(names)) == len(names) == stated, f"{stated} orbits in the output, {len(set(names))} in the certificate")
    need(sum(sizes) == points, f"the orbits have {sum(sizes)} points, the grid has {points}")


def read_explicit(text, cert):
    """Output of experiments/explicit/check.py: an upper end."""
    name, *grid, done, total = match(r"What is computed: (\w+)-helium, an upper bound; grid \((\d+), (\d+), (\d+)\), (\d+) of (\d+) orbits, .*",
                                     text, "what is computed")
    crystal, shape, atoms, electrons, bands = match(
        r"  - (\w+) helium, (.*); per primitive cell (\d+) atoms?, (\d+) electrons, (\d+) doubly occupied bands?;", text, "the crystal")
    need(name == crystal and cert["model"] == f"{crystal}-helium", "the names of the crystal differ")
    need(int(electrons) == 2 * int(atoms) == 2 * int(bands), "need 2 electrons and one band for each atom")
    if crystal == "fcc":
        shape = Fr(*match(rf"a = {NUMBER} bohr", shape, "a"))**2, None
    else:
        shape = tuple(map(Fr, match(rf"a\^2 = {NUMBER} bohr\^2, \(c/a\)\^2 = (\d+/\d+)", shape, "a and c/a")))
    potential = match(rf"  - E: the energy per primitive cell, in Ry; potential: GTH-PADE-q2 for He, local part, Z = {NUMBER}, "
                      rf"r_loc = {NUMBER} bohr, C1 = {NUMBER} Ha, C2 = {NUMBER} Ha;", text, "the unit and the potential")
    match(r"  - left out of E: the ion-ion \(Ewald\) energy, and the finite rest of the local potential at G = 0\. .*", text, "what is left out")
    for line in MODEL:
        match(re.escape(line), text, "the model")
    grid = [int(x) for x in grid]
    need(cert["grid"] == grid and done == total, "not all orbits, or another grid than the certificate")
    rows = re.findall(r"^orbit (\d+) n \((\d+), (\d+), (\d+)\) size (\d+): ", text, re.M)
    need([[int(x) for x in row] for row in rows] == [[i, *x["n"], x["size"]] for i, x in enumerate(cert["orbits"])],
         "the orbits in the output are not those of the certificate")
    complete([x["n"] for x in cert["orbits"]], [x["size"] for x in cert["orbits"]], grid[0] * grid[1] * grid[2], int(total))
    shown, = proven(rf"PROVEN, given the assumptions above: E <= {NUMBER} Ry per cell", text)
    upper = Fr(*match(r"  exactly: (-?\d+/\d+)", text, "the exact bound"))
    need(decimal(upper, 8, True) == shown, "the exact bound and its decimal differ")
    return Record(crystal, shape, tuple(map(Fr, potential)), int(atoms), {"upper": upper}, int(total),
                  "theorem 3 of notes/explicit-trial-state.md")


def read_nband(text, cert, about):
    """Output of experiments/rhfnband/check.py, both ends. The file of the crystal must say the same as the output."""
    need(cert["model"] == "hcp-helium" == about["name"].removeprefix("helium-") + "-helium" and cert["N"] == 2, "need hcp-helium with 2 bands")
    theory, shape, potential, interval = (*(about["model"][x] for x in ("theory", "geometry", "potential")), about["interval"])
    need((theory["method"], theory["exchange_correlation"], theory["nuclei"], about["model"]["zone"], potential["form"], potential["nonlocal"])
         == ("reduced Hartree-Fock", "none", "clamped", "full", "GTH local", "none"), "another model")
    need((interval["unit"], interval["per"], interval["omits"]) == ("Ry", "primitive cell", ["ewald", "psp_g0"]), "another unit, cell or energy")
    reused, computed = [tuple(map(int, match(rf"{what}: (\d+) pairs, (\d+) k-points", text, "the number of k-points")))
                        for what in ("from an existing log, not computed again", "computed in this run")]
    need(reused == (0, 0), f"{sum(reused)} results are from an existing log")
    for line in MODEL:
        match(re.escape(line), text, "the model")
    lattice = match(rf"  - crystal: hcp helium, a\^2 = {NUMBER} bohr\^2 \(a = .* bohr, rounded\), \(c/a\)\^2 = (\d+/\d+);", text, "the crystal")
    match(r"    per primitive cell: 2 atoms, 4 electrons, 2 doubly occupied bands;", text, "the content of the cell")
    match(r"  - E: the energy per primitive cell of 2 atoms, in Ry;", text, "the unit")
    printed = match(rf"  - potential: GTH-PADE-q2 for He, local part only \(it has no other\), with Z = {NUMBER}, r_loc = {NUMBER} bohr, "
                    rf"C1 = {NUMBER} Ha, C2 = {NUMBER} Ha;", text, "the potential")
    match(r"  - left out of E: the ion-ion \(Ewald\) energy, and the finite rest of the local potential at G = 0\. .*", text, "what is left out")
    shape = Fr(shape["a_squared_bohr2"]), Fr(shape["c2_over_a2"])
    potential = tuple(Fr(potential[x]) for x in ("z", "r_loc_bohr", "c1_hartree", "c2_hartree"))
    need((tuple(map(Fr, lattice)), tuple(map(Fr, printed))) == (shape, potential), "the crystals in the output and in the file of the crystal differ")
    points = 1
    for m in cert["grid"]["m"]:
        points *= m
    need(computed[0] == len(cert["pairs"]), "not all pairs")
    complete([x for x, _ in cert["orbits"]], [size for _, size in cert["orbits"]], points, computed[1])
    shown = proven(rf"PROVEN, given the assumptions above: {NUMBER} <= E <= {NUMBER} Ry per cell", text)
    lower, upper = map(Fr, match(r"  exactly: \[(-?\d+/\d+), (-?\d+/\d+)\]", text, "the exact ends"))
    need((decimal(lower, 8, False), decimal(upper, 8, True)) == shown, "the exact ends and their decimals differ")
    need((Fr(interval["lower"]), Fr(interval["upper"])) == (lower, upper), "the ends in the file of the crystal differ")
    return Record("hcp", shape, potential, cert["N"], {"lower": lower, "upper": upper}, len(cert["orbits"]),
                  "theorem (Z27) of notes/nband-zone.md")


def read_fcclower(text, cert):
    """Output of experiments/fcclower/check.py: a lower end, which it prints rounded down."""
    model, proof = json.loads(*match(r"model: (\{.*\})", text, "the model")), cert["proof"]
    need(model == cert["model"], "the models in the output and the certificate differ")
    need((model["kind"], model["k"]) == ("rhf-3d", "full zone"), "another model")
    match(re.escape(FCCLOWER_MODEL), text, "the assumptions")
    shown, grid, orbits, eta = proven(rf"PROVEN   E_inf >= {NUMBER} Ry per cell   \((\d+)\^3 k-grid, (\d+) orbits, eta (\d+/\d+)\)", text)
    need(int(grid) == proof["grid"] and Fr(eta) == Fr(proof["eta"]), "another grid or eta than the certificate")
    reused, computed = map(int, match(r"results from an existing log, not computed again: (\d+); computed in this run: (\d+)", text,
                                      "the number of results from a log"))
    need(reused == 0, f"{reused} results are from an existing log")
    complete([x["j"] for x in proof["orbits"]], [x["size"] for x in proof["orbits"]], int(grid)**3, int(orbits))
    need(computed == int(orbits) + len(proof["kinetic"]), f"{computed} results computed, need one for each orbit and each pair (a, b)")
    lower, terms = Fr(shown), match(rf"2<l> {NUMBER}; D/2 {NUMBER}; 2A_f (\S+); 2 tau (\S+); .*", text, "the terms")
    first, *rest = map(Fr, terms)
    need(abs(first - sum(rest) - lower) <= Fr("1.2e-7"), "the bound is not the sum of its printed terms")   # one unit in each last digit
    v = model["pseudopotential"]
    return Record(model["lattice"], (Fr(model["a_bohr"])**2, None), tuple(Fr(v[x]) for x in ("Z", "r", "C1", "C2")), model["pairs_per_cell"],
                  {"lower": lower}, int(orbits), "sections 2 and 3 of notes/fcc-lower-strip.md")


def read(place, files):
    """The record in these files, if it can stand in this place. The bytes come last, so that a mix-up is named by what is mixed up."""
    crystal, side, _ = PLACES[place]
    output, *rest = files = [Source.read(x) for x in files]
    with output.named():
        try:
            text, data = output.text, [json.loads(x.text) for x in rest]
            readers = {"explicit-upper/1": read_explicit, "fcclower/1": read_fcclower, None: read_nband}
            reader = readers.get(data[0].get("format")) if data else None
            need(reader and len(data) == (2 if reader is read_nband else 1), f"not a record of a checker that {place} can take")
            record = reader(text, *data)
        except InputError:
            raise
        except (ValueError, KeyError, TypeError, AttributeError, IndexError, ZeroDivisionError) as err:
            raise InputError(f"not a readable record: {err!r}") from err
        need(record.crystal == crystal, f"{place} needs {crystal}, this is {record.crystal}")
        need(side in record.ends, f"{place} needs a bound from {'below' if side == 'lower' else 'above'}, this record has none")
        need(record.atoms == ATOMS[crystal], f"{record.atoms} atoms per cell, {crystal} has {ATOMS[crystal]}")
        need(record.shape == SHAPE[crystal], "another lattice constant, density or c/a than the ion-ion energy")
        need(record.potential == POTENTIAL, "another pseudopotential")
        need(tuple(x.sha256 for x in files) in KNOWN, "the files are not those of a record that we know (SHA-256)")
        return record


def differences(records, ions):
    """D and M in Ry per atom. ions: ends in Ry per atom, from ion_balls.enclose()."""
    def end(place, take):
        crystal, side, _ = PLACES[place]
        return records[place].ends[side] / records[place].atoms + ions[crystal][take]
    return end("fcc-lower", 0) - end("hcp-upper", 1), end("fcc-upper", 1) - end("hcp-lower", 0)


def report(records, ions):
    least, most = differences(records, ions)
    if least > most:
        raise ArithmeticError("the two certified ends contradict each other")
    say("hcp against fcc helium in one model, energy per atom with the ion-ion energy")
    for place, record in records.items():
        crystal, side, _ = PLACES[place]
        per_atom, up = record.ends[side] / record.atoms, side == "upper"
        say(f"  {crystal} electrons {'<=' if up else '>='} {decimal(per_atom, 10, up)} Ry per atom ({record.atoms} per cell, {record.orbits} orbits)")
    for crystal in ATOMS:
        low, high = ions[crystal]
        say(f"  {crystal} ion-ion in [{decimal(low, 16, False)}, {decimal(high, 16, True)}] Ry per atom, computed now")
    say("trusted, not checked here:",
        "  that the runs were made by the committed checkers and printed these outputs; their SHA-256 is that of the files in the repository",
        "assumptions of the bounds on the electrons:",
        "  the model: reduced Hartree-Fock (no exchange, no correlation), a local pseudopotential, clamped nuclei; the G = 0 terms are dropped",
        "  the energy is that of states with the period of the lattice, in the limit of the full zone",
        "  left out: the finite rest of the local potential at G = 0, the same per atom in both because the density is the same")
    for text in dict.fromkeys(x.rests_on for x in records.values()):
        say(f"  proof on paper: {text}")
    say("  numpy's integer arithmetic, python-flint and FLINT, Python", "of the ion-ion energy:", *ion_balls.ASSUMES.split("\n")[1:-1])
    verdict = least > 0
    if verdict:
        say(f"VERIFIED  hcp is lower than fcc in this model by at least {decimal(10**6 * least, 6, False)} micro-Ry per atom")
    else:
        say(f"UNKNOWN  these bounds do not put hcp below fcc: D >= {decimal(10**6 * least, 6, False)} micro-Ry per atom only")
    upper = f"{decimal(10**6 * most, 6, True)} micro-Ry per atom"
    if verdict:
        say(f"  other side: hcp is lower by at most {upper}")
    else:                                                                  # "hcp is lower" is not known here
        say(f"  other side: E_fcc - E_hcp <= {upper}{'; by these bounds either sign is possible' if least < 0 < most else ''}")
    say(f"  {SCOPE}")
    return 0 if verdict else 1


def main():
    parser = argparse.ArgumentParser(description="Is hcp helium below fcc helium in our model?")
    for place, (crystal, side, files) in PLACES.items():
        parser.add_argument(f"--{place}", nargs="+", metavar="FILE", default=files, help=f"record with the {side} end of {crystal}")
    args = vars(parser.parse_args())
    records = {place: read(place, args[place.replace("-", "_")]) for place in PLACES}
    return report(records, ion_balls.enclose())


if __name__ == "__main__":
    run(main)
