# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float estimates that go with kpoint.py: what the slack in g costs, and how far rho.json is from the density it leads to.

    uv run experiments/rhfpsp/measure.py width 0.003        # 4A_f, B, alpha and the width (11)' for several U and m, given |rho~ - rho|
    uv run experiments/rhfpsp/measure.py step 300 8 12 16   # one step from rho.json at 300 Ry on three k-grids

Nothing here is proven, and kpoint.py uses nothing from here.
"""
import importlib.util
import sys
import time
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("rhfpsp_kpoint", Path(__file__).parent / "kpoint.py")
kpoint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kpoint)
estimate = kpoint.estimate
TOP = -0.1819                       # top of the band in the estimate of section 3 (4^3 grid, 200 Ry)


def width(mismatch, excess=5.7e-7, tail=1.1001e-5):
    e3, crystal = estimate.bounds(), estimate.Crystal(ecut=20)
    print(f"<u-l> {excess}, |rho~-rho| {mismatch}, tail 4 tau {kpoint.show(4 * tail, up=True)}\nU, mu, g, m: 4A, alpha, 2B, density term, width")
    for top in (TOP, -0.1805, -0.180, -0.179, -0.175):
        p = estimate.Problem(crystal, top)                                    # mu = (nu + U)/2, g = (nu - U)/2
        alpha = e3.alpha(p, excess)
        for m in (35, 36, 37, 38):
            A, B = e3.energy_part(p, m)[0], e3.density_part(p, m)
            density = (mismatch + alpha + 2 * B)**2 / 2
            print(f"{top} {p.mu:.5f} {p.g:.5f} {m}: {4 * A:.3e} {alpha:.5f} {2 * B:.5f} {density:.3e} "
                  f"{4 * A + density + 2 * excess + 4 * tail:.3e}", flush=True)


def step(ecut, *grids):
    """The density of the lowest states for the potential of rho.json, on each grid, against rho.json and the grid before."""
    pot = kpoint.Potential(kpoint.read_rho(), far=None)
    unit = float(pot.unit.mid())
    solver, old = kpoint.Solver(pot, ecut / unit), None
    d = solver.d
    rho = np.zeros(d.L**3)
    rho[d.index(pot.G)] = np.array([float(pot.rho.get(G, 0)) for G in pot.orbits])[pot.orbit]
    rho = rho.reshape(d.V.shape)
    for m in grids:
        start, new, levels = time.process_time(), np.zeros_like(rho), []
        ks, sizes = estimate.grid(m)
        for i, (k, w) in enumerate(zip(ks, sizes / sizes.sum())):
            G, _, e, U = d.solve(k, solver.W_r, tol=1e-5)
            f = np.zeros(d.L**3)
            f[d.index(G)] = U[:, 0] / np.linalg.norm(U[:, 0])
            new += 2 * w * estimate.sf.ifftn(estimate.sf.fftn(f.reshape(rho.shape), workers=2)**2, workers=2).real
            levels.append(e[:2])
            if i % 100 == 99:
                print(f"   {i + 1} of {len(ks)}, {time.process_time() - start:.0f} CPU s", flush=True)
        new, levels = d.symmetrise(new), np.array(levels)
        new[0, 0, 0] = 0
        change = "" if old is None else f", |rho~ - rho~ of the grid before| {d.dual2(new - old)**0.5:.2e}"
        print(f"{ecut} Ry, m {m}, {len(ks)} orbits: |rho~ - rho| {d.dual2(np.where(d.inside, new - rho, 0))**0.5:.2e}{change}; first level "
              f"{levels[:, 0].min():.5f} to {levels[:, 0].max():.5f} at {np.array(ks[levels[:, 0].argmax()]).round(4)}, second from "
              f"{levels[:, 1].min():.5f} at {np.array(ks[levels[:, 1].argmin()]).round(4)}; {time.process_time() - start:.0f} CPU s", flush=True)
        old = new
    return d, new


if __name__ == "__main__":
    what, *rest = sys.argv[1:]
    width(float(rest[0])) if what == "width" else step(*map(int, rest))
