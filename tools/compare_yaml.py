#!/usr/bin/env python3
"""Compare a CHEMKIN thermo file with a Cantera YAML file, exactly, and list every difference.

Usage: uv run python tools/compare_yaml.py cache/thermo30.dat [YAML]   (default: the gri30.yaml shipped with Cantera)"""
import pathlib
import sys

from chemcert.reader import read_thermo


def differences(ours, theirs):
    found = [f"only in the CHEMKIN file: {n}" for n in ours.species.keys() - theirs.species.keys()]
    found += [f"only in the YAML file: {n}" for n in theirs.species.keys() - ours.species.keys()]
    for name in [n for n in ours.species if n in theirs.species]:
        a, b = ours.species[name], theirs.species[name]
        fields = [(t, getattr(a, t), getattr(b, t)) for t in ("tlow", "tmid", "thigh")]
        fields += [(f"a{k + 1} {side}", getattr(a, side)[k], getattr(b, side)[k])
                   for side in ("high", "low") for k in range(7)]
        found += [f"{name} {field}: {x.text} vs {y.text}" for field, x, y in fields if x.value != y.value]
        if a.composition != b.composition:
            found.append(f"{name} composition: {a.composition} vs {b.composition}")
    return found


if __name__ == "__main__":
    if len(sys.argv) > 2:
        yaml = sys.argv[2]
    else:
        import cantera
        yaml = pathlib.Path(cantera.__file__).parent / "data" / "gri30.yaml"
    ours, theirs = read_thermo(sys.argv[1]), read_thermo(yaml)
    found = differences(ours, theirs)
    print(f"{len(ours.species)} and {len(theirs.species)} species, 3 temperatures and 14 coefficients each: "
          f"{len(found)} differences")
    for line in found:
        print("  " + line)
