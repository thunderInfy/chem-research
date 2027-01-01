"""The float program of ../diamond_float with its scratch files and its results in scratch-diamond/, so that the record of that study stays as it is.

    uv run python experiments/diamond_energy/floats.py run 24 24 6            the words are those of ../diamond_float/diamond.py
    sh experiments/diamond_energy/inputs.sh                                   the density and the columns of the rehearsal

Floats: nothing here is an enclosure.
"""
import os
import sys
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")
HERE = Path(__file__).resolve().parent
SCRATCH = HERE.parents[1] / "scratch-diamond"
os.environ.setdefault("DIAMOND_SCRATCH", str(SCRATCH))
sys.path.insert(0, str(HERE.parent / "diamond_float"))
import diamond  # noqa: E402

diamond.scf.RESULTS = diamond.scf.SCRATCH / "results.json"

if __name__ == "__main__":
    diamond.scf.SCRATCH.mkdir(exist_ok=True)
    diamond.main(sys.argv[1:])
