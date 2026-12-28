# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Independent float energies on finer and finer k-grids, against the certified enclosures of the full-zone energy.

    uv run experiments/rhf1k/compare.py

The solver is `energy` of ../rhf1/compare.py: finite differences in real space, Fermi-Dirac occupations and a Newton
method. It shares no code with make.py or check.py. Besides grids through k = 0 there is a shifted one: both must
converge to the same number. T = 1e-3 is small against these gaps. The stencil error is much smaller at 128 points of the
cell than at 64.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).parents[1] / "rhf1"))
from compare import energy  # noqa: E402

CERTS = Path(__file__).parent / "certificates"


def job(args):
    names, nk, shift, points = args
    certs = {name: json.loads((CERTS / f"{name}.json").read_text()) for name in names}
    e, residual = energy({**certs[names[0]]["model"], "grid": {"n": nk, "shift": shift}}, points, 1e-3)
    line = f"{names[0][:-3]:10} {nk:2} k-points, shift {shift:4}, {points:3} x-points: E={e:.13f} (residual {residual:.0e})"
    for name, cert in certs.items():
        off = float(max(Fraction(e) - Fraction(cert["E_high"]), 0) or min(Fraction(e) - Fraction(cert["E_low"]), 0))
        line += f"  {name}: " + (f"outside by {off:+.1e}" if off else "inside")
    return line


def main():
    grids = ((4, "0", 64), (8, "0", 64), (16, "0", 64), (16, "1/50", 64), (12, "0", 128))
    cases = (("insulator-64", "insulator-24"), ("strong-64", "strong-32"), ("two-pairs-64", "two-pairs-32"))
    with ProcessPoolExecutor(2) as pool:
        for line in pool.map(job, [(names, *grid) for names in cases for grid in grids]):
            print(line, flush=True)


if __name__ == "__main__":
    main()
