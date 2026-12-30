# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""The four one-sided errors a certificate would have, as functions of the grid, micro-Ry PER ATOM. Float estimates only.

    uv run experiments/fcchcp/losses.py strip     # hcp: direct strip and 2 A_f from a few k-points; tau for hcp
    uv run experiments/fcchcp/losses.py table     # everything together, from what `strip` and ../explicit left

Upper end, U - E: order-1 explicit state (notes/explicit-trial-state.md, eq. (8)) = 2 * fourth order + density term
                  + 2<u - e>, the finite cutoff of the trial vectors.
Lower end, E - L: 2 A_f (direct strip) + 2 N tau(R) + 2<e - l>, the enclosure of the levels, + density mismatch.
Only 2<u - l> is measured; we charge all of it to each side, which is too much for both.
"""

import importlib.util
import json
import os
import resource
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
EXPLICIT = HERE.parent / "explicit" / "results"
FCC = (16, 18, 20, 22, 24, 26, 28, 30)
HCP = ((15, 15, 9), (18, 18, 11), (18, 18, 12), (20, 20, 12), (21, 21, 13), (22, 22, 13), (22, 22, 14), (24, 24, 14), (24, 24, 15),
       (26, 26, 16), (28, 28, 17), (30, 30, 18))
GAP = {"fcc": 1.11, "hcp": 0.4}  # 2<u - l>, micro-Ry per cell, fcc at 600 Ry, hcp at 700 Ry: notes/explicit-trial-state.md
# CPU s per orbit. fcc: 6.7 measured (lower end, frozen checker, R = 30) + 2.3 for R = 42 and the strip; upper 11, estimated there.
# hcp: 47 measured for the whole checker of the lower end and its order-0 upper end (notes/nband-zone.md, section 10); the same
# additions scaled by 47/6.7.
SECONDS = {"fcc": {"lower": 9.0, "upper": 11.0}, "hcp": {"lower": 63.0, "upper": 77.0}}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = sys.modules[name] = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024


def strip():
    clock = time.process_time()
    es = load("rhfstrip_estimate", HERE.parent / "rhfstrip" / "estimate.py")
    screen = es.screen
    c, ks, points, levels = es.crystal("he-hcp", es.EXTRA)
    W_r = c.real_space(c.W)
    corners = [(1 / 3, 1 / 3, 0), (1 / 3, 1 / 3, 0.5), (0.5, 0, 0), (0.5, 0, 0.5), (0, 0, 0.5)]
    more = [es.point(c, k, W_r) for k in corners]
    points = points + [p for p, _ in more]
    levels = np.vstack([levels, [e[: c.N + 1] for _, e in more]])
    out = {"points": len(points), "highest_occupied": float(levels[:, 1].max()), "lowest_empty": float(levels[:, 2].min()), "grids": {}, "tau": {}}
    top = -0.083  # above band 2, as in ../rhfhcp/kpoint.py
    if out["highest_occupied"] > top:
        raise ValueError("band 2 is above the bound used")
    d = es.Direct(c.A, 2, top, 0.625, [(0.3, 1.17), (0.7, 5.77)], [], points)
    out["strip_h0"] = float(d.strip())
    for s in HCP:
        a = float(d.on(s).energy_part())
        out["grids"]["x".join(map(str, s))] = {"orbits": screen.orbits(c.ops, s), "h": float(d.h), "eta": float(d.eta), "A_f_Ry_per_cell": a if np.isfinite(a) else None,
                                                "worst_k": int(d.worst) if np.isfinite(a) else None}
        print(s, out["grids"]["x".join(map(str, s))], flush=True)
    big = screen.Crystal(*screen.CRYSTALS["he-hcp"](), 60**2 / 4)
    for R in (30, 32, 34, 36, 38, 40, 42):
        out["tau"][R] = float(abs(big.V[big.G2 > R * R]).sum())
    out["cpu_s"], out["peak_MB"] = round(time.process_time() - clock, 1), peak()
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "strip-hcp.json").write_text(json.dumps(out, indent=1) + "\n")
    print(out["strip_h0"], out["tau"], out["cpu_s"], "CPU s")


def upper(name, shape):
    """(2 * fourth, density term) in micro-Ry per atom at any grid. Fourth moments of the cell of the grid are combinations of
    b^4, b^2 h^2, h^4 (b = 1/m1, h = 1/m3), fitted to the stored grids; the fit must be exact."""
    r = json.loads((EXPLICIT / {"fcc": "fcc-8x8x8-600.json", "hcp": "hcp-6x6x4-300.json"}[name]).read_text())
    stored = [tuple(map(int, s.split(","))) for s in r["fourth"]]
    if name == "fcc":
        four, two = (lambda s: [s[0] ** -4.0]), (lambda s: np.array([[s[0] ** -2.0]]))
    else:
        four = lambda s: [s[0] ** -4.0, s[0] ** -2.0 * s[2] ** -2.0, s[2] ** -4.0]
        two = lambda s: np.array([[s[0] ** -2.0, 0], [0, s[2] ** -2.0]])

    def fit(rows, values, x):
        rows, values = np.array(rows), np.array(values)
        w = 1 / abs(values)
        a = np.linalg.lstsq(rows * w[:, None], values * w, rcond=None)[0]
        assert abs(rows @ a * w - values * w).max() < 1e-6, "the scaling is not exact"
        return float(np.array(x) @ a)

    keys = list(r["fourth"])
    fourth = fit([four(s) for s in stored], [r["fourth"][k] for k in keys], four(shape))
    theta = fit([four(s) for s in stored], [r["remainder"][k] for k in keys], four(shape))
    scale = [r["second_moments"][keys[0]][i] / two(stored[0])[i, i] for i in range(len(two(shape)))]
    v = np.array([1.0, *(a * two(shape)[i, i] for i, a in enumerate(scale))])
    norm = max(0.0, v @ np.array(r["density_gram"]) @ v) ** 0.5
    N = {"fcc": 1, "hcp": 2}[name]
    return 2e6 * fourth / N, 0.5e6 * (norm + 2 * r["c_w"] * theta) ** 2 / N


def table():
    hcp = json.loads((RESULTS / "strip-hcp.json").read_text())
    low = json.loads((EXPLICIT / "lower.json").read_text())
    out = {"fcc": [], "hcp": []}
    for m in FCC:
        a, (f4, dens) = low["A"][str(m)], upper("fcc", (m,) * 3)
        out["fcc"].append({"grid": [m] * 3, "orbits": a["orbits"], "2A_f": 2e6 * a["direct"], "fourth": f4, "density": dens})
    for s in HCP:
        a, (f4, dens) = hcp["grids"]["x".join(map(str, s))], upper("hcp", s)
        out["hcp"].append({"grid": list(s), "orbits": a["orbits"], "2A_f": None if a["A_f_Ry_per_cell"] is None else 1e6 * a["A_f_Ry_per_cell"],
                           "fourth": f4, "density": dens})
    for name, rows in out.items():
        N = {"fcc": 1, "hcp": 2}[name]
        print(f"\n{name}: grid | orbits | U - E: 4th, density, 2<u-e> | sum | CPU h || E - L: 2A_f, 2<e-l> | sum | CPU h   (tau at R = 42: 0)")
        for r in rows:
            r["levels"] = GAP[name] / N
            r["upper"] = r["fourth"] + r["density"] + r["levels"]
            r["lower"] = None if r["2A_f"] is None else r["2A_f"] + r["levels"]
            r["upper_h"], r["lower_h"] = (r["orbits"] * SECONDS[name][x] / 3600 for x in ("upper", "lower"))
            g = lambda x: "-" if x is None else f"{x:.3g}"
            print("x".join(map(str, r["grid"])), "|", r["orbits"], "|", g(r["fourth"]), g(r["density"]), g(r["levels"]), "|", g(r["upper"]), "|", g(r["upper_h"]),
                  "||", g(r["2A_f"]), g(r["levels"]), "|", g(r["lower"]), "|", g(r["lower_h"]))
    for label, a, b in (("hcp lower: U_hcp with L_fcc", "hcp", "fcc"), ("fcc lower: U_fcc with L_hcp", "fcc", "hcp")):
        pairs = [(x["upper"] + y["lower"], x["upper_h"] + y["lower_h"], x["grid"], y["grid"]) for x in out[a] for y in out[b] if y["lower"] is not None]
        best = []
        for p in sorted(pairs, key=lambda p: p[1]):  # the pairs no other pair beats in both
            if not best or p[0] < best[-1][0]:
                best.append(p)
        out[label] = [{"sum": p[0], "cpu_h": p[1], "upper_grid": p[2], "lower_grid": p[3]} for p in best]
        print("\n" + label + ": sum of the two errors, CPU h, grids")
        for p in best:
            if p[0] < 40:
                print(f"{p[0]:.2f} {p[1]:.2f} {p[2]} {p[3]}")
    out["seconds_per_orbit"], out["cpu_s"], out["peak_MB"] = SECONDS, round(time.process_time(), 1), peak()
    (RESULTS / "losses.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    os.nice(10)
    {"strip": strip, "table": table}[sys.argv[1]]()
