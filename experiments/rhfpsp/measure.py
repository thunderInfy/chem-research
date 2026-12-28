# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float estimates that go with kpoint.py: what the slack in g costs, and how far rho.json is from the density it leads to.

    uv run experiments/rhfpsp/measure.py width 0.001        # 4A_f, B, alpha and the width (11)' for several U and m, given |rho~ - rho|
    uv run experiments/rhfpsp/measure.py step 300 8 12 16   # one step from rho.json at 300 Ry on three k-grids
    uv run experiments/rhfpsp/measure.py compare CERT LOG   # the density of check.py at every k in its log against the float density
    uv run experiments/rhfpsp/measure.py whole CERT LOG 8   # |rho~ - rho| of check.py on a complete 8^3 grid against the float value

Nothing here is proven, and kpoint.py uses nothing from here.
"""
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")                             # before numpy is loaded
import numpy as np

spec = importlib.util.spec_from_file_location("rhfpsp_kpoint", Path(__file__).parent / "kpoint.py")
kpoint = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kpoint)
estimate = kpoint.estimate
TOP = -0.0832                       # top of the band in the potential of rho.json (8^3 and 12^3 grids, 600 Ry)


def width(mismatch, excess=5.7e-7, tail=1.1001e-5):
    e3, crystal = estimate.bounds(), estimate.Crystal(ecut=20)
    print(f"<u-l> {excess}, |rho~-rho| {mismatch}, tail 4 tau {kpoint.show(4 * tail, up=True)}\nU, mu, g, m: 4A, alpha, 2B, density term, width")
    for top in (TOP, -0.0825, -0.082, -0.080, -0.075):
        p = estimate.Problem(crystal, top)                                    # mu = (nu + U)/2, g = (nu - U)/2
        alpha = e3.alpha(p, excess)
        for m in (36, 38, 39, 40, 41, 42):
            A, B = e3.energy_part(p, m)[0], e3.density_part(p, m)
            density = (mismatch + alpha + 2 * B)**2 / 2
            print(f"{top} {p.mu:.5f} {p.g:.5f} {m}: {4 * A:.3e} {alpha:.5f} {2 * B:.5f} {density:.3e} "
                  f"{4 * A + density + 2 * excess + 4 * tail:.3e}", flush=True)


def step(ecut, *grids, pot=None):
    """The density of the lowest states for the potential `pot` of a rho (by default rho.json), on each grid, against rho and the grid
    before."""
    pot = pot or kpoint.Potential(kpoint.read_rho(), far=None)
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
            new += w * d.density(G, U[:, 0])
            levels.append(e[:2])
            if i % 100 == 99:
                print(f"   {i + 1} of {len(ks)}, {time.process_time() - start:.0f} CPU s", flush=True)
        new, levels = d.symmetrise(new), np.array(levels)
        if not abs(new[0, 0, 0] - 2) < 1e-9:
            raise RuntimeError(f"{new[0, 0, 0]} electrons per cell, not 2")
        new[0, 0, 0] = 0
        change = "" if old is None else f", |rho~ - rho~ of the grid before| {d.dual2(new - old)**0.5:.2e}"
        off = np.where(d.inside, new - rho, 0)                                # inside reaches beyond the cutoff g2 of rho
        print(f"{ecut:.6g} Ry, m {m}, {len(ks)} orbits: |rho~ - rho| {d.dual2(off)**0.5:.2e}, of this up to the cutoff of rho "
              f"{d.dual2(np.where(d.G2 <= pot.g2, off, 0))**0.5:.2e}{change}; first level "
              f"{levels[:, 0].min():.5f} to {levels[:, 0].max():.5f} at {np.array(ks[levels[:, 0].argmax()]).round(4)}, second from "
              f"{levels[:, 1].min():.5f} at {np.array(ks[levels[:, 1].argmin()]).round(4)}; {time.process_time() - start:.0f} CPU s", flush=True)
        old = new
    return d, new


def orbits(d, new, g2=kpoint.G2):
    """{orbit of G: coefficient} for 0 < |G|^2 <= g2, from an array of step; multiples of 2^-48."""
    where = kpoint.waves((0, 0, 0), 1, g2)[0][1:]
    return {G: Fraction(round(x * 2.0**48), 2**48) for G, x in zip(map(tuple, kpoint.shape(where).tolist()), new.ravel()[d.index(where)])}


# --- the densities of check.py against those made here --------------------------------------------------------------------------

def checker():
    spec = importlib.util.spec_from_file_location("rhfpsp_check", Path(__file__).parent / "check.py")
    check = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    return check


def dual(pot, x):
    """Dual norm of coefficients in the order of pot.orbits."""
    n2 = [sum(i * i for i in G) for G in pot.orbits]
    return (float(pot.kappa.mid()) * sum(int(s) * float(y)**2 / n for s, y, n in zip(pot.sizes, x, n2)))**0.5


def compare(cert, path):
    """For every k in the log of check.py: its density (exact convolution of its trial vector) against the float density of a state that
    is solved for again here, more tightly."""
    check, cert = checker(), json.loads(Path(cert).read_text())
    p = check.parse(cert)
    pot = kpoint.Potential(p.rho, p.a, p.psp, p.g2, None)
    solver, log, worst = kpoint.Solver(pot, p.trial), check.Log(path, check.key(cert)), []
    print("k; electrons per cell in floats (check.py keeps no coefficient at G = 0); largest difference of a coefficient; dual norm of the difference, of the density")
    for line in log.done.values():
        what, j = line["task"]
        if what == "k":
            G, _, _, U = solver.d.solve(tuple(i / p.m for i in j), solver.W_r, tol=1e-7)
            raw = solver.d.density(G, U[:, 0])
            mine = solver.d.symmetrise(raw).ravel()[solver.d.index(np.array(pot.orbits))]
            theirs = np.array([x / 2**60 for x in check.result(pot, "k", line["out"])["density"]])
            worst.append((abs(mine - theirs).max(), dual(pot, mine - theirs)))
            print(f"{','.join(str(Fraction(i, p.m)) for i in j)}; {raw[0, 0, 0]:.9f}; {worst[-1][0]:.1e}; "
                  f"{worst[-1][1]:.1e}, {dual(pot, theirs):.4f}", flush=True)
    log.file.close()
    print(f"{len(worst)} k-points, largest: " + ", ".join(f"{x:.1e}" for x in np.max(worst, 0)))


def whole(cert, path, m):
    """|rho~ - rho| of check.py on a complete coarse grid, with everything else as in the certificate, against the float value there. No
    strip is wide enough for so coarse a grid, so the two strip sums are put to 0: the bounds on the energy mean nothing and are not shown."""
    check, cert = checker(), json.loads(Path(cert).read_text())
    cert["proof"]["grid"] = m
    p, listed = check.parse(cert), check.orbits(m)
    if not check.trial(cert, path, [j for j, _ in listed], out=lambda s: print(s, flush=True) if "NOT PROVEN" in s else None):
        raise SystemExit("not every k-point is proven")
    pot, log = kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far), check.Log(path, check.key(cert))
    results = [log.get("k", list(j))["out"] for j, _ in listed]
    log.file.close()
    check.rhf3k.strip_sum = lambda *args, **options: kpoint.arb(0)
    detail = check.enclosure(p, pot, listed, results)[3]
    d, new = step(p.trial * float(pot.unit.mid()), m, pot=kpoint.Potential(p.rho, p.a, p.psp, p.g2, None))
    mine = new.ravel()[d.index(np.array(pot.orbits))]
    theirs = [sum(Fraction(size, m**3) * x for (_, size), x in zip(listed, column)) / 2**60 for column in zip(*(r["density"] for r in results))]
    rho = [p.rho.get(G, 0) for G in pot.orbits]
    print(f"{m}^3 grid, {len(listed)} orbits: |rho~ - rho| {kpoint.show(detail['|rho~-rho|'], up=True)} from check.py (of this beyond the cutoff "
          f"{kpoint.show(detail['beyond the cutoff'], up=True)}), {dual(pot, [x - float(y) for x, y in zip(mine, rho)]):.3g} in floats; dual norm of "
          f"the difference of the two rho~ {dual(pot, [x - float(y) for x, y in zip(mine, theirs)]):.2g}, of rho~ {dual(pot, theirs):.4f}; "
          f"alpha {kpoint.show(detail['alpha'], up=True)}")


if __name__ == "__main__":
    what, *rest = sys.argv[1:]
    if what == "width":
        width(float(rest[0]))
    elif what == "step":
        step(*map(int, rest))
    elif what == "compare":
        compare(*rest)
    elif what == "whole":
        whole(*rest[:2], int(rest[2]))
    else:
        raise SystemExit(__doc__)
