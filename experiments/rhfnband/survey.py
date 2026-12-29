"""Before a full run: c_k, the strip values and the number of waves at every orbit. An estimate, nothing here is proven or trusted.

    uv run python experiments/rhfnband/survey.py CERT --rho RHO --out OUT.json [--every 10 | --orbits 7 40] [--jobs 2] [--trial 120]

c_k comes from `zone.weight`, the function of the checker. The strips come from `strip.choose`, in floats, with M = X'HX replaced by the float
levels of the solver, on waves up to --trial (default: that of the certificate); `strip.strip` is not called, so no positivity is tested exactly. Not a file of the checker: it is not in the key.
"""
import os

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
import argparse
import json
import multiprocessing
import time
import types
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def modules():
    module = types.ModuleType("load")
    module.__file__ = str(HERE / "load.py")
    exec(compile((HERE / "load.py").read_bytes(), module.__file__, "exec"), module.__dict__)
    return module.Loader()


def one(job, strips, zone, trial, index):
    cert, model, clock, start = job.cert, job.model, {}, time.process_time()

    def lap(name):
        nonlocal start
        clock[name], start = round(time.process_time() - start, 3), time.process_time()
    n = cert.orbits[index][0]
    z = cert.grid.z(n)
    c = zone.weight(cert.grid, n, sorted(cert.c_w), cert.g0, cert.waves, model.kappa)
    lap("c_w")
    j, m, _ = model.crystal.point(z)
    lattice = model.crystal.lattice
    waves, t = lattice.waves(j, m, trial)
    X, levels = model.solver.with_levels(j, m, trial, cert.N)
    lap("solver")
    Z, L = model.crystal.kinetic(waves, t, z)
    Gamma = model.crystal.block.gram(X.astype(object), X.astype(object))
    C = [[Fr(x) for x in row] for row in model.crystal.block.inverse([[Fr(x) for x in row] for row in Gamma])]
    e = [Fr(float(x)) / Fr(float(model.unit.mid())) for x in levels[:cert.N]]
    M = [[Fr(Gamma[i][k]) * (e[i] + e[k]) / 2 for k in range(cert.N)] for i in range(cert.N)]
    point = strips.Point(model.crystal.A, Z, L, X, C, M, model.delta, [(p.a, p.b) for p in cert.pairs.values()], cert.nu, X)
    out = {"n": list(n), "weight": cert.orbits[index][1], "c": {str(x): float(y) for x, y in c.items()}, "levels": [float(x) for x in levels[:cert.N + 1]],
           "waves": {str(x): len(lattice.waves(j, m, x)[0]) for x in (cert.count["E"], cert.count["F"], cert.trial)}, "strip": {}}
    lap("matrices")
    for f in cert.families:
        free = strips.choose(point, f, cert.polytope)
        out["strip"][f.name] = None if free is None else {
            "near": float(f.h * free.r1_real), "far": float(f.h * free.r1 + f.eta**2 * free.r2), "pair": list(cert.pairs)[free.pair]}
        lap(f"strip, {f.name}")
    return {**out, "clock": clock}


class WithLevels:
    """The solver of the model, with its float levels in Ry."""

    def __init__(self, model, kp):
        self.model, self.kp, self.kept = model, kp, {}

    def with_levels(self, j, m, trial, N):
        if trial not in self.kept:
            self.kept[trial] = self.kp.Solver(self.model.pot, trial)
        return self.kept[trial](j, m, N)


def start_job(certificate, rho, trial):
    """The certificate and the modules, once in each process."""
    global JOB
    loader = modules()
    check, strips, zone = loader.get("check"), loader.get("strip"), loader.get("zone")
    job = check.Job(certificate, rho)
    job.model.solver = WithLevels(job.model, loader.get("rhfhcp/kpoint.py"))
    JOB = job, strips, zone, trial or job.cert.trial


def row(index):
    return {"index": index, **one(*JOB, index)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("certificate")
    parser.add_argument("--rho", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--every", type=int, default=1)
    parser.add_argument("--orbits", type=int, nargs="+", help="only these, by their index in the certificate; then --every is ignored")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--trial", type=int)
    args = parser.parse_args()
    start_job(args.certificate, args.rho, args.trial)
    job, rows, start = JOB[0], [], time.time()
    with multiprocessing.get_context("spawn").Pool(args.jobs, start_job, (args.certificate, args.rho, args.trial)) as pool:
        for x in pool.imap(row, args.orbits or range(0, len(job.cert.orbits), args.every)):
            rows.append(x)
            if len(rows) % 20 == 1:
                print(f"{len(rows)} points, {time.time() - start:.0f} s, {x['clock']}", flush=True)
    Path(args.out).write_text(json.dumps(rows, indent=1) + "\n")

    show = lambda name, x: print(f"{name}: min {min(x):.5f}, median {np.median(x):.5f}, max {max(x):.5f} at n = {rows[int(np.argmax(x))]['n']}")
    print(f"{len(rows)} of {len(job.cert.orbits)} orbits, {sum(sum(r['clock'].values()) for r in rows):.0f} CPU s")
    for t, claim in job.cert.c_w.items():
        show(f"c_k at t = {float(t):.4f} (claimed c_w {float(claim):.5f})", [r["c"][str(t)] for r in rows])
    for name in ("energy", "density"):
        for side in ("near", "far"):
            show(f"strip, {name}, {side}", [r["strip"][name][side] if r["strip"][name] else np.inf for r in rows])
    for cut in rows[0]["waves"]:
        show(f"waves up to {cut}", [r["waves"][cut] for r in rows])


if __name__ == "__main__":
    main()
