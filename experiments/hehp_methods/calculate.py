"""Energies of HeH+ (R = 1.46 bohr), He, and He with the functions of a hydrogen atom at the distance R, with PySCF. Nothing here is proven.

    uv run --no-project --with pyscf==2.15.1 --with numpy==2.5.5 --with scipy==1.18.1 \
        python experiments/hehp_methods/calculate.py experiments/hehp_methods/results.json

Methods, bases, settings, output format and the unit (bohr) are those of ../twoel_methods/compute.py, imported; only the systems differ.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twoel_methods"))
import compute  # noqa: E402  sets one thread per process before it loads numpy

compute.SYSTEMS = {  # atoms in bohr, charge, number of unpaired electrons
    "HeH+": ("He 0 0 0; H 0 0 1.46", 1, 0),
    "He": compute.SYSTEMS["He"],
    "He+gH": ("He 0 0 0; GHOST-H 0 0 1.46", 0, 0),  # PySCF: the basis of H, no charge, no electron
}

if __name__ == "__main__":
    compute.main(sys.argv[1], *([sys.argv[2].split(",")] if len(sys.argv) > 2 else []))
