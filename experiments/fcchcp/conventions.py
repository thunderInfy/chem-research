# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Do the fcc and hcp code paths use the same pseudopotential, G = 0 term and units? Floats.

    uv run experiments/fcchcp/conventions.py
"""

import importlib.util
import json
import os
import resource
import sys
import time
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = sys.modules[name] = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


crystal = load("fcchcp_crystal", HERE / "crystal.py")
import numpy as np


def atomic(c):
    """V_G Omega / S_G, the transform of one atom's potential, against |G|: the same function in every cell if the conventions agree."""
    n = np.stack(np.meshgrid(*(np.fft.fftfreq(L, 1 / L) for L in c.shape), indexing="ij"), -1)
    S = sum(np.cos(2 * np.pi * (n @ x)) for _, x in c.atoms)
    keep = (abs(S) > 0.4) & (c.G2 > 0) & c.inside
    return c.G2[keep], c.V[keep] * c.omega / S[keep]


def main():
    out, ecut = {}, 100
    cells = {name: crystal.Cell(name, ecut) for name in crystal.CELLS}
    ps = load("rhfpsp_estimate", EXPERIMENTS / "rhfpsp" / "estimate.py")
    frozen = ps.Crystal(ecut=ecut)
    form = lambda K: ps.v_loc(K, 1.0, frozen.psp)
    for name, c in cells.items():
        G2, v = atomic(c)
        out[f"{name}: largest |v_atom(G) - frozen fcc formula|, Ry bohr^3"] = float(abs(v - form(G2**0.5)).max())
        out[f"{name}: V_0"], out[f"{name}: rho_0 / N"] = float(c.V[0, 0, 0]), float(c.rho[0, 0, 0] / c.N)
        out[f"{name}: volume per atom"], out[f"{name}: kappa * volume / 8 pi"] = c.omega / c.N, c.kappa * c.omega / (8 * np.pi)
    # The frozen path measures |G|^2 in units (2 pi/a)^2, so its kappa is 8 pi/Omega over that unit
    out["frozen fcc: V_0"], out["frozen fcc: kappa * unit * volume / 8 pi"] = float(frozen.V[0, 0, 0]), frozen.kappa * frozen.unit * frozen.omega / (8 * np.pi)
    # one level at one k from the frozen path and from ours, same Gaussian density
    G, T, e, _ = frozen.solve(np.zeros(3), frozen.real_space(frozen.W), 1)[:4]
    c = cells["fcc1"]
    out["lowest level at Gamma, frozen path minus ours, Ry"] = float(e[0] - c.levels_at((0, 0, 0), c.real_space(c.W), tol=1e-7)[1][0])
    # DFTK: the same model in a code that is not ours. The constants, then the energy
    d = {k: tomllib.loads((EXPERIMENTS / f / "dftk" / "results.toml").read_text()) for k, f in (("fcc", "rhfpsp"), ("hcp", "rhfnband"))}
    out["DFTK psp G = 0 constant per atom, Ry, fcc and hcp"] = [d["fcc"]["model"]["PspCorrection"], d["hcp"]["model"]["PspCorrection_left_out"] / 2]
    out["DFTK Ewald per atom, Ry, fcc and hcp"] = [d["fcc"]["model"]["Ewald"], d["hcp"]["model"]["Ewald_left_out"] / 2]
    ours = json.loads((HERE / "results" / "crystal.json").read_text())
    for key, name, run, per in (("hcp 4x4x3 300", "hcp", "k443_E150", 2), ("fcc1 4x4x4 300", "fcc", "k4_E150", 1)):
        if key in ours:
            mine = ours[key]["E_low_Ry_per_atom"] + ours[key]["miss_Ry_per_atom"] / 2
            out[f"{key}: ours minus DFTK, micro-Ry per atom"] = (mine - d[name][run]["energy"] / per) * 1e6
    out["cpu_s"], out["peak_MB"] = round(time.process_time(), 1), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
    (HERE / "results" / "conventions.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    os.nice(10)
    main()
