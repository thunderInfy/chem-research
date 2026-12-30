# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Write a certificate for check.py. Nothing here is trusted: check.py decides.

    uv run experiments/fcclower/make.py draft 26              # certificates/helium-26.json, from ../rhfpsp/rho.json; claims no energy
    uv run experiments/fcclower/make.py claim CERT E_LOW      # puts in E_low, as printed by check.py after the run

The parameters of the lemma come from the float search in ../rhfstrip/estimate.py at every orbit, with trial vectors at a low cutoff. eta is the
smallest strip of all orbits times SAFETY; the common mu is the middle of the interval that holds at every orbit.
"""
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")                             # before numpy is loaded
HERE = Path(__file__).parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


check = load("fcclower_check", HERE / "check.py")
search = load("fcclower_search", HERE.parent / "rhfstrip" / "estimate.py")
import numpy as np

kpoint = check.kpoint
MODEL = {"kind": "rhf-3d", "lattice": "fcc", "k": "full zone", "a_bohr": kpoint.A_HE, "pairs_per_cell": 1, "pseudopotential": kpoint.HELIUM}
PAIRS = [("0.35", "1.48", 166, 624), ("0.65", "5.0", 166, 624)]                # (3)': a, b in Ry, E and F in units of (2 pi/a)^2
NU, U, COUNT = "0.625", "-0.082", {"c": 3, "E": 42, "F": 416}
G2, FAR = 2448, 3000                                                           # |G| <= 42 bohr^-1; direct sum for the tail up to 46
COARSE, SAFETY = 208, 0.99                                                     # |K|^2 of the vectors for the search (150 Ry); part of the float eta


def digits(x, up=False, n=6):
    """A decimal string with n digits: to nearest, or not below x."""
    return f"{np.ceil(x * 10**n) / 10**n if up else x:.{n}f}"


def float_point(pot, solver, j, m, x=None, trial=None):
    """What the float formulas need to know about one k: a `Point` of ../rhfstrip/estimate.py."""
    trial = trial or solver.trial
    x = solver(j, m, tol=1e-4) if x is None else x
    G, t = kpoint.waves(j, m, trial)
    unit = float(pot.unit.mid())
    top = unit * float(kpoint.residual(pot, j, m, G, t, x)[1])
    X = (x / np.linalg.norm(x.astype(float)))[:, None]
    D = unit**0.5 * (G + np.array(j) / m)
    return search.Point(unit * t / m**2, X, top * X, np.stack([2 * D[:, i:i + 1] * X for i in range(3)]))


def parameters(points, h, nu, ab, log=print):
    """(eta, rows for strip, common mu, rows for energy) from floats."""
    found, y = [], None
    for p in points:
        eta, x, y = search.best(p, h, nu, ab, start=y)
        found.append((eta, x))
    los, his, xs = zip(*(search.mu_interval(p, h, nu, ab) for p in points))
    lo, hi, etas = max(los), min(his), [e for e, _ in found]
    log(f"strip {min(etas):.5f} to {max(etas):.5f}, smallest at {np.argmin(etas)}; one mu: {lo:.4f} to {hi:.4f}")
    if not (lo < hi and min(etas) > 0):
        raise SystemExit("no strip, or no common mu")
    strips = [{"mu": digits(x[0]), "a": digits(x[2]), "sigma": digits((x[1] + 1e-6 + h * x[3]**-0.5) / x[2], up=True), "u": digits(x[3])}
              for _, x in found]
    energy = [{"a": digits(x[0]), "sigma": digits((1e-6 + h * x[1]**-0.5) / x[0], up=True), "u": digits(x[1])} for x in xs]
    return min(etas), strips, digits((lo + hi) / 2), energy


def certificate(model, rho, m, pairs, nu, U, count, trial, g2=G2, far=FAR, coarse=COARSE, safety=SAFETY, log=print):
    """A draft. rho: {G: integer over 2^48}."""
    psp = check.psp
    pot = kpoint.Potential({G: Fr(x, 2**48) for G, x in rho.items()}, model["a_bohr"], model["pseudopotential"], g2, None)
    solver, listed = kpoint.Solver(pot, coarse), psp.orbits(m)
    h = float(check.covering_radius(pot.unit, m).mid())
    points = [float_point(pot, solver, j, m) for j, _ in listed]
    ab = tuple(np.array(x) for x in zip(*sorted((float(a), float(b)) for a, b, *_ in pairs)))
    eta, strips, mu, energy = parameters(points, h, float(nu), ab, log)
    rows = [{"j": list(j), "size": size, "strip": s, "energy": e} for (j, size), s, e in zip(listed, strips, energy)]
    return {"format": check.FORMAT, "description": "Draft: it claims no energy. From make.py.", "model": model,
            "proof": {"grid": m, "g2": g2, "far": far, "nu": nu, "U": U, "mu": mu, "eta": digits(safety * eta), "count": count, "trial": trial,
                      "kinetic": [{"a": a, "b": b, "E": E, "F": F} for a, b, E, F in pairs],
                      "rho": {"bits": 48, "coefficients": {" ".join(map(str, G)): x for G, x in rho.items()}},
                      "orbits": rows}}


def write(cert, path):
    """One orbit per line."""
    proof = cert["proof"]
    text = json.dumps({**cert, "proof": {**proof, "orbits": "ROWS"}}, indent=1)
    rows = ",\n".join("   " + json.dumps(r) for r in proof["orbits"])
    path.parent.mkdir(exist_ok=True)
    path.write_text(text.replace('"ROWS"', "[\n" + rows + "\n  ]") + "\n")
    size, cpu = path.stat().st_size / 1000, time.process_time()
    print(f"{path}, {size:.0f} kB, eta {proof['eta']}, mu {proof['mu']}, {len(proof['orbits'])} orbits, {cpu:.0f} CPU s")


if __name__ == "__main__":
    what, *rest = sys.argv[1:] or [""]
    if what == "draft":
        m = int(rest[0])
        rho = {G: int(x * 2**48) for G, x in kpoint.read_rho().items()}
        write(certificate(MODEL, rho, m, PAIRS, NU, U, COUNT, kpoint.TRIAL), HERE / "certificates" / f"helium-{m}.json")
    elif what == "claim":
        path = Path(rest[0])
        write({**check.read(path), "description": "From make.py and the run of check.py.", "E_low": rest[1]}, path)
    else:
        raise SystemExit(__doc__)
