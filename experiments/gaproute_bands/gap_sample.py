"""lambda_5 in plain floats at random k, to be compared with beta'. Nothing here is a proof, and only the cells and the reader of the
trial file are shared with gap.py: H is that of ../gaproute_general/floats.py (its own projectors, potential and lattice; iterative eigenvalues).

    uv run python experiments/gaproute_bands/gap_sample.py TRIAL.xz [K = 12] [each = 2] [m = 2]

K: waves |G + k| <= K; each: random points per cell (uniform in the cell). Then points near Gamma, along three directions.
"""
import importlib.util
import os
import sys
import time
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gap_cells  # noqa: E402
import gap_model  # noqa: E402


def floats():
    spec = importlib.util.spec_from_file_location("gaproute_general_floats", HERE.parent / "gaproute_general" / "floats.py")
    fl = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = fl
    spec.loader.exec_module(fl)
    return fl


def crystal(fl, path):
    """The crystal of floats.py with the density of the trial file in its array of Fourier coefficients (index n: G = n_1 b_1 + n_2 b_2 + n_3 b_3)."""
    trial = gap_model.read_trial(path)
    m, where, _, values = gap_model.spread(trial)
    Q = 2 * np.pi / 10.04 * np.sqrt(trial.nq) * (1 + 1e-9)
    make, table = fl.nl.CRYSTALS["ar"]
    c = fl.Crystal(*make(), Q * Q / 4, Q * Q, table)
    c.rho = np.zeros(c.rho.shape)
    n = np.stack([m[:, 1] + m[:, 2], m[:, 0] + m[:, 2], m[:, 0] + m[:, 1]]) // 2
    if (2 * np.abs(n).max(1) >= c.rho.shape).any():
        raise SystemExit("the array of the density is too small")
    c.rho[tuple(n)] = np.ldexp(values[where].astype(float), -gap_model.RHO_BITS)                 # negative n count from the end
    c.rho[0, 0, 0] = gap_model.ZION
    print(f"trial density {trial.digest}")
    return c, Q


def main(words):
    path, K, each, m = words[0], *(f(x) for f, x in zip((float, int, int), [*words[1:], *("12", "2", "2")[len(words) - 1:]]))
    fl, start = floats(), time.process_time()
    c, Q = crystal(fl, path)
    s, rng, u = fl.Sphere(c, K, Q), np.random.default_rng(336), 2 * np.pi / 10.04
    lowest = []
    for name, cells in gap_cells.mesh(m).items():
        for i, t in enumerate(cells):
            for _ in range(each):
                k = rng.dirichlet(np.ones(4)) @ np.array(t, float) * u
                e, _ = s.solve(k, 5, None, 1e-6)
                lowest.append((e[4], e[3], name, i, k / u))
    lowest.sort(key=lambda x: x[0])
    print(f"{len(lowest)} random points, K = {K:g}; lowest lambda_5 and lambda_4 there (Ry):")
    for five, four, name, i, k in lowest[:6]:
        print(f"   {five:.6f}  {four:.6f}  {name} {i}  k = ({k[0]:.4f}, {k[1]:.4f}, {k[2]:.4f}) 2pi/a")
    print(f"highest lambda_4: {max(x[1] for x in lowest):.6f}")
    print("near Gamma: |k| / (2 pi / a), lambda_5 along (1,0,0), (1,1,0), (1,1,1)")
    for r in (0, 0.02, 0.05, 0.1, 0.2):
        row = [s.solve(r * u * np.array(d) / np.linalg.norm(d), 5, None, 1e-6)[0][4] for d in ((1, 0, 0), (1, 1, 0), (1, 1, 1))]
        print(f"   {r:4.2f}  " + "  ".join(f"{x:.6f}" for x in row))
    print(f"CPU {time.process_time() - start:.0f} s")


if __name__ == "__main__":
    main(sys.argv[1:])
