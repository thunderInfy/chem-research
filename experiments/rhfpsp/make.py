# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Write the certificate for check.py. Nothing here is trusted: check.py decides.

    uv run experiments/rhfpsp/make.py start 300 4          # rho.json: the self-consistent density of estimate.py, 4^3 grid at 300 Ry
    uv run experiments/rhfpsp/make.py rho 600 8 12         # rho.json: one damped step from the present one on each of these grids, at 600 Ry
    uv run experiments/rhfpsp/make.py draft 40             # certificates/helium-40.json, from rho.json, with no claim about the energy
    uv run experiments/rhfpsp/make.py claim CERT LOW HIGH  # puts in E_low and E_high, as printed by check.py after the full run

A step takes the density rho~ of the lowest states in the potential of rho.json, and puts rho + MIX (rho~ - rho) in rho.json.
An undamped step turns the slowest part of an error in rho into -0.89 times itself (floats, 4^3 grid at 300 Ry). If all
factors lie in [-0.89, 0], a damped step leaves at most 0.35 of each part.
The free constants (a, eta, t, rel) come from the scan in ../rhf3k/make.py.
"""
import importlib.util
import json
import os
import sys
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")                             # before numpy is loaded
measure = load("rhfpsp_measure", HERE / "measure.py")
import numpy as np
from flint import ctx

kpoint, scan = measure.kpoint, load("rhf3k_make", HERE.parent / "rhf3k" / "make.py")
MODEL = {"kind": "rhf-3d", "lattice": "fcc", "k": "full zone", "a_bohr": kpoint.A_HE, "pairs_per_cell": 1, "pseudopotential": kpoint.HELIUM}
PAIRS = [("0.35", "1.48", 166, 624), ("0.65", "5.0", 166, 624)]                # (3)': a, b in Ry, E and F in units of u; the second is for (8)
NU, U = "0.625", "-0.082"                                                      # Ry: below the second level at L, above the top of the band

MIX = Fr(65, 100)


def write_rho(rho, text):
    rho = {" ".join(map(str, G)): int(x * 2**48) for G, x in rho.items()}
    text = f"Trial density, floats from make.py: {text}. One coefficient per orbit of G, times 2^-bits. Nothing depends on where it comes from."
    (HERE / "rho.json").write_text(json.dumps({"description": text, "bits": 48, "rho": rho}, indent=0) + "\n")


def start(ecut, m):
    crystal = measure.estimate.Crystal(ecut=ecut).scf(m, log=print)
    write_rho(measure.orbits(crystal, crystal.rho), f"self-consistent on the {m}^3 grid at {ecut} Ry")


def steps(ecut, *grids):
    for m in grids:
        rho = kpoint.read_rho()
        new = measure.orbits(*measure.step(ecut, m, pot=kpoint.Potential(rho, far=None)))
        write_rho({G: Fr(round((rho.get(G, 0) + MIX * (x - rho.get(G, 0))) * 2**48), 2**48) for G, x in new.items()},
                  f"the last damped step was on the {m}^3 grid at {ecut} Ry")


def constants(model, pairs, nu, U, m):
    """a, eta, t, rel for the three estimates, by the scan of rhf3k."""
    unit, nu, U = (2 * np.pi / float(Fr(model["a_bohr"])))**2, float(Fr(nu)), float(Fr(U))
    p = measure.estimate.Problem(SimpleNamespace(unit=unit, kappa=8 / (np.pi * float(Fr(model["a_bohr"]))), a=float(Fr(model["a_bohr"]))), U)
    p.mu, p.g = (nu + U) / 2, (nu - U) / 2
    p.full = {**scan.rhf3.FIXED, "k": "full zone", "a_bohr": model["a_bohr"], "pairs_per_cell": 1, "V_ry": {}}
    ks = [(Fr(0),) * 3, (Fr(1, 2),) * 3, (Fr(1), Fr(1, 2), Fr(0))]
    try:
        out = scan.constants(p, m, ks, [(float(a), float(b)) for a, b, *_ in pairs])
    finally:
        ctx.prec = 128
    return {part: {name: x for name, x in values.items() if name != "b"} for part, values in out.items()}


def certificate(model, rho, m, pairs, nu, U, count, trial, g2=kpoint.G2, far=kpoint.G2_FAR):
    """A draft. rho: {orbit: integer over 2^48}."""
    pairs = [{"a": a, "b": b, "E": E, "F": F} for a, b, E, F in pairs]
    return {"format": "rhfpsp/1", "description": "Draft: it claims no energy. From make.py.", "model": model,
            "proof": {"grid": m, "g2": g2, "far": far, "nu": nu, "U": U, "count": count, "trial": trial, "kinetic": pairs,
                      **constants(model, [(x["a"], x["b"]) for x in pairs], nu, U, m),
                      "rho": {"bits": 48, "coefficients": {" ".join(map(str, G)): x for G, x in rho.items()}}}}


def draft(m, U=U):
    d, rho = kpoint.DEFAULT, {G: int(x * 2**48) for G, x in kpoint.read_rho().items()}
    cert = certificate(MODEL, rho, m, PAIRS, NU, U, {name: d[name] for name in ("c", "E", "F")}, kpoint.TRIAL)
    path = HERE / "certificates" / f"helium-{m}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(cert, indent=1) + "\n")
    print({name: cert["proof"][name] for name in ("energy", "density", "vectors")}, f"-> {path}, {path.stat().st_size / 1000:.0f} kB")


def claim(path, low, high):
    cert = json.loads(Path(path).read_text())
    Path(path).write_text(json.dumps({**cert, "description": "From make.py and the full run of check.py.", "E_low": low, "E_high": high}, indent=1) + "\n")


if __name__ == "__main__":
    what, *rest = sys.argv[1:]
    if what == "claim":
        claim(*rest)
    elif what == "rho":
        steps(*map(int, rest))
    elif what == "start":
        start(*map(int, rest))
    else:
        draft(int(rest[0]), *rest[1:])
