# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Search for the certificate. Nothing here is trusted: check.py decides.

    uv run experiments/rhf3k/make.py NAME              # writes certificates/NAME.json, NAME one of CASES
    uv run experiments/rhf3k/make.py NAME M ECUT ...   # other grids and cutoffs for that crystal, to compare; writes nothing

1. SCF in double precision on a coarse grid; its density, cut off and rounded, is the trial rho.
2. One diagonalisation at every k of the M x M x M grid for the trial states, the levels and the gap.
3. The free constants (a, b, eta, t, rel) from a scan of the formulas in floats.
4. E_low and E_high are the bounds that check.py computes from these data, rounded outward.
"""
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction as Fr
from math import ceil, floor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.linalg as sl
from flint import ctx

HERE = Path(__file__).parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


estimate = load("estimate3d", HERE.parent / "rhf1k" / "estimate3d.py")
sys.path.insert(0, str(HERE))
import check  # noqa: E402

rhf3, rhf3_make = check.rhf3, estimate.rhf3
MARGIN, BITS, DIGITS = 1e-11, 96, 5
# deep: V of ionic times 3, so an even larger gap and a coarse grid is enough. Only there to have a fast test
estimate.CRYSTALS["deep"] = ({G: str(3 * Fr(x)) for G, x in estimate.CRYSTALS["ionic"][0].items()}, 1)
# grid and Ecut of the committed certificates; Ecut for (3); cutoff of rho (None: Ecut); grid and Ecut of the SCF
CASES = {"ionic": ((14, 40), 100, None, (6, 50)), "deep": ((6, 30), 45, 12, (4, 40))}


def down(x, digits=12):
    return f"{floor(x * 10**digits)}e-{digits}"


def up(x, digits=12):
    return f"{ceil(x * 10**digits)}e-{digits}"


def state(name):
    """The self-consistent problem on the coarse grid, with the density in p.rho and the last SCF change in p.residual."""
    _, kinetic_ecut, cut, (grid, ecut) = CASES[name]
    p = estimate.Three(name, grid, ecut)
    p.kinetic_ecut, p.cut, p.scf = kinetic_ecut, cut, f"SCF on the {grid}^3 grid, Ecut {ecut}"
    V, pairs = estimate.CRYSTALS[name]
    p.full = {**rhf3.FIXED, "k": "full zone", "a_bohr": "8", "pairs_per_cell": pairs, "V_ry": V}
    _, p.rho = p.f.scf(ecut, 1e-11)
    p.residual = abs(p.kappa * p.rho / np.maximum(p.f.G2, 1) - p.f.Vh).max()
    return p


def trial_density(p, cut):
    out, done = {}, set()
    for G in sorted(rhf3.plane_waves((0, 0, 0), cut), key=lambda G: (rhf3.norm2(G, (0, 0, 0)), [-x for x in G])):
        if any(G) and G not in done:
            done |= rhf3.orbit(G)
            if (value := round(p.rho[G] * 10**12)) != 0:
                out[" ".join(map(str, G))] = f"{value}e-12"
    return out


def schur(p, k, ecut, cut, scale=1):
    """The matrix S of rhf-3d.md in floats, for scale (k+G)^2 + W, as a function of the level it is compared with."""
    P, kin = p.f.waves(k, ecut)
    Q, kin_q = p.f.waves(k, Fr((ecut**0.5 + max(cut, 11) ** 0.5 + 1e-6) ** 2))
    Q, kin_q = Q[kin_q > kin.max() + 1e-9], kin_q[kin_q > kin.max() + 1e-9]
    W, H = p.f.look(p.F, P[:, None] - Q[None]), p.f.look(p.F, P[:, None] - P[None]) + np.diag(scale * kin)
    return lambda top: H - (W / (scale * kin_q - abs(p.F).sum() - top)) @ W.T


def kinetic(p, cut):
    """Pairs (a, b) that the checker can prove at its cutoff: b >= - the lowest level of S(-b)."""
    out = []
    for a in np.arange(40, 95, 4) / 100:
        S, b = schur(p, (0, 0, 0), p.kinetic_ecut, cut, 1 - a), abs(p.F).sum()
        for _ in range(6):                          # from above, so that b stays large enough
            b = 1e-6 - sl.eigh(S(-b), eigvals_only=True, subset_by_index=[0, 0])[0]
        if p.unit * p.kinetic_ecut * (1 - a) > abs(p.F).sum() - b and \
                sl.eigh(S(-b - 1e-4), eigvals_only=True, subset_by_index=[0, 0])[0] > -b - 9e-5:
            out.append((a, b + 1e-4))
    return out


def constants(p, m, ks, ab):
    """The scan. p.mu and p.g must be set."""
    ctx.prec = 64
    model, ts = rhf3.Model(check.grid_model(p.full, m)), [Fr(x, 4) for x in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32)]
    cs = [[float(x) for x in check.c_w_squared(model, k, ts)] for k in (ks[0], ks[len(ks) // 2], ks[-1])]
    cs, h = np.sqrt(np.max(cs, 0)), p.cover(m)
    best = {"energy": (np.inf,), "density": (np.inf,), "vectors": (np.inf,)}
    for a, b in ab:
        Y, M = (p.g + p.mu + b) / a, p.mu + b
        if (size := estimate.reach(p, a, b)) > h:
            eta = 0.99999 * np.sqrt(size**2 - h * h)
            value = p.N * estimate.box(p, h, eta, a, b)[2] * p.lattice_sum(eta * m)
            best["energy"] = min(best["energy"], (value, a, b, eta))
        for t, c in zip(map(float, ts), cs):
            value = c * np.sqrt((Y + t) / p.g * ((M - p.g) / a + t))
            best["vectors"] = min(best["vectors"], (value, a, b, t))
            for rel in p.g / (Y + t) * np.geomspace(1e-3, 0.9, 60):
                if (size := estimate.reach(p, a, b, rel, t)) > h:
                    eta = 0.99999 * np.sqrt(size**2 - h * h)
                    value = c / rel * p.N * estimate.box(p, h, eta, a, b, rel, t)[2] * p.lattice_sum(eta * m)
                    best["density"] = min(best["density"], (value, a, b, eta, t, rel))
    if len(best["density"]) == 1 or len(best["energy"]) == 1:
        raise check.Undecided("no strip on this grid")
    names = {"energy": ("a", "b", "eta"), "density": ("a", "b", "eta", "t", "rel"), "vectors": ("a", "b", "t")}
    return {part: {name: up(x, 6) if name == "b" else str(round(float(x), 4)) if name in ("a", "t") else down(x, 9)
                   for name, x in zip(names[part], best[part][1:])} for part in names}


def certificate(p, m, ecut, digits=DIGITS, jobs=2):
    """A certificate, its width and the split."""
    cut, ecut_up = p.cut or ecut, ecut + 10
    ks, _ = rhf3_make.grid(m)
    rho = trial_density(p, cut)
    ctx.prec = BITS
    p.F = np.zeros_like(p.f.V)
    for G, x in check.potential(rhf3.Model(check.grid_model(p.full, m)), rhf3.coefficients(rho)).items():
        p.F[G] = float(x)
    p.f.Vh = p.F - p.f.V
    C, highest, second = [], -np.inf, np.inf
    for k in ks:
        _, e, U = p.f.solve(k, ecut_up)
        x = U[:, :p.N] / abs(U[:, :p.N]).max()
        C.append([[round(y * 10**digits) for y in column] for column in x.T.tolist()])
        highest, second = max(highest, e[p.N - 1]), min(second, e[p.N])
    S, top = [schur(p, k, ecut, cut) for k in ks], second - 1e-3
    lowest = lambda top: [sl.eigh(matrix(top), eigvals_only=True, subset_by_index=[0, p.N]) for matrix in S]
    below = lowest(top)                             # mu + g will be lower, and S(mu+g) >= S(top)
    lo, hi = ceil((highest + 1e-4) * 1000), floor(min(top, min(e[p.N] for e in below) - 1e-6) * 1000)
    mu, g = Fr(lo + hi, 2000), Fr(hi - lo, 2000)    # lo = 1000 (mu - g), hi = 1000 (mu + g)
    p.mu, p.g, below = float(mu), float(g), lowest(hi / 1000)
    levels = [[down(x - MARGIN) for x in e[:p.N]] for e in below]
    proof = {"grid": m, "gap": {"mu": str(mu), "g": str(g)}, "kinetic_ecut": str(p.kinetic_ecut),
             **constants(p, m, ks, kinetic(p, cut)), "ecut": str(ecut), "trial_ecut": str(ecut_up), "rho": rho, "kpoints": [[str(x) for x in k] for k in ks],
             "levels": levels, "C": C}
    ctx.prec = BITS
    low, high, split = check.bounds(p.full, proof, jobs)
    E_low, E_high = int((low * 10**9).floor().unique_fmpz()), int((high * 10**9).ceil().unique_fmpz())
    cert = {"format": "rhf3k/1", "description": "a model crystal chosen because it is easy (narrow band, large gap); made by "
            "make.py", "model": p.full, "precision_bits": BITS, "E_low": f"{E_low}e-9", "E_high": f"{E_high}e-9",
            "proof": proof}
    return cert, float(high - low), {name: float(x) for name, x in split.items()}


def main(args):
    name, numbers = args[0], list(map(int, args[1:]))
    cases = list(zip(numbers[::2], numbers[1::2])) or [CASES[name][0]]
    t = time.time()
    p = state(name)
    print(f"{name}: {p.scf}: last change of V_rho {p.residual:.1e} Ry, {time.time() - t:.0f}s", flush=True)
    for m, ecut in cases:
        t = time.time()
        try:
            cert, width, split = certificate(p, m, ecut)
        except check.Undecided as e:
            print(f"m={m} Ecut {ecut}: {e}", flush=True)
            continue
        text = json.dumps(cert, separators=(",", ":")).replace("],[", "],\n[") + "\n"
        print(f"m={m} Ecut {ecut}: {len(cert['proof']['kpoints'])} orbits, [{cert['E_low']}, {cert['E_high']}], width "
              f"{width:.2e} = " + " + ".join(f"{key} {x:.1e}" for key, x in split.items())
              + f", {len(text) / 1e6:.2f} MB, {time.time() - t:.0f}s")
        print("   " + ", ".join(f"{key} {cert['proof'][key]}" for key in ("gap", "energy", "density", "vectors")), flush=True)
        if not numbers:
            (HERE / "certificates").mkdir(exist_ok=True)
            (HERE / "certificates" / f"{name}.json").write_text(text)


if __name__ == "__main__":
    main(sys.argv[1:])
