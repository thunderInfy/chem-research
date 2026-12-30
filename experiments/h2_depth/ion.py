"""Float levels of H2+ over R, and what they give for H2: e0, rho and b (notes/h2-well-depth.md, P5 and P6). Not a proof.

    uv run python experiments/h2_depth/ion.py > experiments/h2_depth/ion.txt
"""
import os
import sys
from itertools import product
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")   # before numpy loads

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twoel"))
import h2plus

GRID = (0.578, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 2.2, 2.5, 2.8, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5,
        6.0, 6.25, 6.5, 6.75, 7.0, 7.5, 8.0, 9.0, 10.0, 11.0, 12.0, 14.0, 17.0, 20.0, 27.0, 33.0)


def level(R, parity):
    """Temple bound and Ritz value of the lowest level; None if no trial energy is below the separator -1/2."""
    best = None
    sizes = [(6, 6)] if R < 5 else [(3, 4), (4, 5)]         # at large R more functions are linearly dependent in floats
    for (M, K), p in product(sizes, R * np.array([0.5, 0.55, 0.65, 0.8, 1.0, 1.2])):
        try:
            e, _, var = h2plus.levels(R, parity, p, M, K)
        except np.linalg.LinAlgError:
            continue
        if e < h2plus.SEPARATOR - 1e-9:
            low = h2plus.temple(e, abs(var))
            if best is None or low > best[0]:
                best = low, e
    return best


def bounds(R):
    """g, o, e0 = b, rho, width of g. An odd level not found below -1/2 is replaced by -1/2."""
    g, ritz = level(R, 0)
    odd = level(R, 1)
    o = odd[0] if odd else -0.5
    return g, o, 2 * g + 1 / R, 1 / R + min(g - 0.5, 2 * o), ritz - g


if __name__ == "__main__":
    print("     R         g           o        e0 = b      rho      Ritz - g")
    with Pool(2) as pool:
        for R, (g, o, e0, rho, width) in zip(GRID, pool.imap(bounds, GRID)):
            print(f"{R:6.3f}  {g:.7f}  {o:.7f}  {e0:.6f}  {rho:.6f}  {width:.1e}", flush=True)
