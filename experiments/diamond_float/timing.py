"""The time per quadrature point and of the inner products for diamond: ../argon_float/timing.py with two projector columns in place of five.

    uv run python experiments/diamond_float/timing.py R D POINTS [REPEATS]
    uv run python experiments/diamond_float/timing.py gram FAMILIES

Diamond has one s projector on each of two atoms. With the origin at the centre of a bond they are the real columns sqrt(2) beta cos(G.t) and
sqrt(2) beta sin(G.t), so the shapes are those of argon with 2 for 5, and 3 entries of P* P for 15. CPU seconds of one thread; only the
shapes matter, nothing is proved or checked.
"""
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("argon_float_timing", HERE.parent / "argon_float" / "timing.py")
argon = importlib.util.module_from_spec(spec)
spec.loader.exec_module(argon)

argon.COLUMNS, argon.RESULTS = 2, HERE / "timing.json"
plain = argon.matrix
argon.matrix = lambda rows, columns: plain(rows, 3 if columns == 15 else columns)                 # 15 = 5 (5 + 1) / 2 is written out there

if __name__ == "__main__":
    if sys.argv[1] == "gram":
        argon.setup(int(sys.argv[2]))
    else:
        r, d, *rest = map(int, sys.argv[1:])
        if r == 15:
            raise SystemExit("r = 15 is taken for the 15 entries of P* P")
        argon.main(r, d, *rest)
