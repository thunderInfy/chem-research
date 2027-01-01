"""Make the small trial files of cases/. For us only; the clean room gets the files, not this program.

    uv run python experiments/second_checker/make_cases.py argon
    uv run python experiments/second_checker/make_cases.py diamond

One crystal for each run, because the folders of the two crystals have modules of the same names. One thread, no random numbers.
The columns come from eigenvectors of LAPACK, whose basis of a degenerate level may differ between machines; the files in cases/ are
the ones that the numbers of expected.md belong to (their sha256 is there).
"""
import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

import argparse
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tests"))
from plain_imports import PlainImports  # noqa: E402

SIZE = {"nk": 20, "nq": 400, "r": 16, "degrees": (2, 2, 2)}
ARGON = {"argon-a": {"width": 1.2}, "argon-b": {"width": 0.9}}
DIAMOND = {"diamond-a": {"atom": 1.3, "bond": 0.9, "share": 0.5}, "diamond-b": {"atom": 0.9, "bond": 0.8, "share": 0.4}}


def argon():
    with PlainImports(ROOT / "experiments" / "gaproute_bands"):
        import make_argon
        for name, model in ARGON.items():
            yield name, make_argon.small(**SIZE, **model), make_argon.helium.save


def diamond():
    folders = [ROOT / "experiments" / x for x in ("diamond_energy", "diamond_gap", "gaproute_bands", "gaproute")]
    with PlainImports(*folders):
        import direct  # noqa: F401    (first: it puts the folders in the right order)
        sys.path.insert(0, str(folders[0]))
        import make_trial
        for name, model in DIAMOND.items():
            yield name, make_trial.small(**SIZE, **model), make_trial.dm.check.save


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("crystal", choices=("argon", "diamond"))
    p.add_argument("--out", type=Path, default=HERE / "cases")
    a = p.parse_args()
    a.out.mkdir(exist_ok=True)
    for name, data, save in {"argon": argon, "diamond": diamond}[a.crystal]():
        path = a.out / f"{name}.xz"
        save(path, data)
        blob = path.read_bytes()
        print(path.name, len(blob), "bytes, sha256", hashlib.sha256(blob).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
