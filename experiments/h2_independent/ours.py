"""Our numbers at the distances that both have: H2+ levels, and for H2 the lower bound and the energy of the same vector."""
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from chemcert.twoel import h2_check, h2plus_check as ion

FOLDER = Path("src/chemcert/twoel/certificates")
OUT = Path("experiments/h2_independent/ours.json")
NAMES = {"1.3": "h2-depth-R1.3", "1.35": "h2-depth-R1.35", "1.375": "h2-depth-R1.375", "1.4": "h2-depth-R1.4", "1.45": "h2-depth-R1.45",
         "1.6": "h2-depth-R1.6", "16": "h2plus-depth-R16", "1.4 upper": "h2-R1.4"}


def one(item):
    R, name = item
    data = (FOLDER / f"{name}.json").read_bytes()
    row = {"certificate": f"{name}.json", "sha256": hashlib.sha256(data).hexdigest()}
    if name.startswith("h2plus"):
        certificate = ion.read(data)
    else:
        whole = h2_check.read(data)
        certificate = whole[3]
        low, high = h2_check.interval(whole)
        row |= {"lower": ion.down(low, 9), "upper": ion.up(high, 9)}
    levels = ion.intervals(certificate)
    for level, ends in zip(("even", "odd"), levels):
        row[level] = [ion.down(ends[0], 18), ion.up(ends[1], 18)]
    if name.startswith("h2plus"):
        e0 = ion.shifts(certificate[0], *levels)[0]
        row["lower"] = ion.down(e0, 9)
    return R, row


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        rows = dict(pool.map(one, NAMES.items()))
    OUT.write_text(json.dumps(rows, indent=1) + "\n")
    print(OUT.read_text())
