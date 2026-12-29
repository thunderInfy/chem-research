"""Our mechanism reader against Cantera's ck2yaml, for GRI-Mech 3.0 as printed and for the three forgeries that aim at the reader.

    uv run python experiments/vign1/attack_methane.py build TRUE.json nitrogen-named-SPEC SPECIES-before-a-reaction reaction-added
    uv run python experiments/vign1/forged_cantera.py

Compared: the species list, the number of reactions and both sides of every reaction. ck2yaml is run twice: with the mechanism and
the thermo file, and with one file that has the thermo cards in front of REACTIONS. The converted files go to out/methane/ck2yaml/.
Another version of our reader is compared by putting its folder first in PYTHONPATH."""
import contextlib
import io
import sys
from pathlib import Path

import cantera as ct
from cantera import ck2yaml

import chemcert
from chemcert.mechanism import read_mechanism

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "methane"
MECHANISM, THERMO = ROOT / "cache" / "grimech30.dat", ROOT / "cache" / "thermo30.dat"
sys.path.insert(0, str(ROOT / "experiments" / "survey1"))
from compare_cantera import sides  # noqa: E402


def cantera_reactions(name, files):
    """Species names and [reactants, products] of every reaction, or what ck2yaml said when it refused."""
    out = OUT / "ck2yaml" / f"{name}-{len(files)}.yaml"
    out.parent.mkdir(exist_ok=True)
    try:
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):  # the exception says it all
            ck2yaml.convert(*map(str, files), out_name=str(out), quiet=True, permissive=True)
    except ck2yaml.InputError as err:
        return " ".join(str(err).split())[:150]
    species = ct.Species.list_from_file(str(out))
    gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=[])
    return [s.name for s in species], [sides(r) for r in ct.Reaction.list_from_file(str(out), gas)]


def our_reactions(path):
    try:
        found = read_mechanism(path.read_text("latin-1"))
    except ValueError as err:
        return str(err)[:150]
    for remark in found.remarks:
        print(f"  our remark: {remark[:150]}")
    return list(found.species), [[{n: float(v) for n, v in side.items() if n != "M"} for side in (r.left, r.right)]
                                 for r in found.reactions]


def main():
    print(f"Reader: {Path(chemcert.__file__).parent}; Cantera {ct.__version__}")
    for name in ("plain", "nitrogen-named-SPEC", "SPECIES-before-a-reaction", "reaction-added"):
        mechanism = MECHANISM if name == "plain" else OUT / f"{name}.mechanism.dat"
        thermo = OUT / f"{name}.thermo.dat"
        thermo = thermo if thermo.exists() else THERMO
        print(name)
        ours = our_reactions(mechanism)
        joint = OUT / "ck2yaml" / f"{name}.inp"
        joint.parent.mkdir(exist_ok=True)
        head, rest = mechanism.read_text("latin-1").split("\nREACTIONS", 1)
        joint.write_text(f"{head}\n{thermo.read_text('latin-1').rstrip()}\nREACTIONS{rest}", "latin-1")
        found = {"ours": ours, "ck2yaml, two files": cantera_reactions(name, [mechanism, thermo]),
                 "ck2yaml, one file": cantera_reactions(name, [joint])}
        for reader, result in found.items():
            if isinstance(result, str):
                print(f"  {reader}: REFUSED {result}")
                continue
            print(f"  {reader}: {len(result[0])} species, {len(result[1])} reactions")
            if reader != "ours" and not isinstance(ours, str):
                missing = [r for r in result[1] if r not in ours[1]]
                print(f"    species {'the same' if result[0] == ours[0] else 'DIFFER'}, reactions "
                      f"{'the same, in the same order' if result[1] == ours[1] else f'DIFFER; not in ours: {missing}'}")


if __name__ == "__main__":
    main()
