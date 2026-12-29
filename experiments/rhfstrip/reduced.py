# /// script
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""The cost of hcp helium with the forced zeros left out of c_w: (Z22) to (Z24) of ../../notes/nband-zone.md. Floats, nothing here is a proof.
PLAN-reduced.md says what is computed. The strip, the box and the search are those of estimate.py, whose results.toml is not touched.

    uv run experiments/rhfstrip/reduced.py bands <m1> <m3>         band data at every orbit of a grid and at K, K', H; stops and resumes
    uv run experiments/rhfstrip/reduced.py constants <m1> <m3>     c_w over the orbits of a grid
    uv run experiments/rhfstrip/reduced.py control                 the old rows with the old c_w
    uv run experiments/rhfstrip/reduced.py cases                   c_w only, then the wider search
    uv run experiments/rhfstrip/reduced.py whole <m1> <m3>         strip and mu at every orbit; the central case again with these points
"""
import contextlib
import importlib.util
import math
import pickle
import sys
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("rhfstrip_estimate", HERE / "estimate.py")
es = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = es
spec.loader.exec_module(es)
nl, screen, TS = es.nl, es.screen, es.TS

NU, TOP, PAIRS = 0.625, -0.083, [(0.3, 1.17), (0.7, 5.77)]                                  # as in estimate.hcp
MORE_TS = (0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0)
CORNERS = [(1 / 3, 1 / 3, 0), (1 / 3, 2 / 3, 0), (1 / 3, 1 / 3, 0.5)]
OUT = HERE / "results-reduced.toml"


# --- c_w without the forced zeros ---------------------------------------------------------------------------------------------------

def forced(ops, G):
    """True where an operation x -> x R + t fixes G and multiplies the coefficient by e^{2 pi i G t} != 1."""
    out = np.zeros(len(G), bool)
    for R, t in ops:
        phase = G @ t
        out |= (G @ R.T == G).all(1) & (np.abs(phase - np.rint(phase)) > 1e-9)
    return out


def tail(c, G, r):
    """(Z23) in 1/bohr: a bound of the terms with |K| > r. infinite if r is too small for it."""
    cover = screen.covering_radius(c.B)
    c1 = cover + G
    s = r - 2 * cover - G
    return 4 * np.pi / abs(np.linalg.det(c.B)) * (1 / s + c1 / s**2 + c1**2 / (3 * s**3)) if s > 0 else np.inf


def c_w(c, ts, ks, r=24.0, g0=None, zeros=True, bound=True):
    """(Z24) for each t: (largest c_k, the k, the |G|^2 or 0 where U(0)/g0 is the larger). zeros=False keeps the forced zeros, bound=False takes the
    integral of 1/K^4 in place of (Z23)."""
    g0 = g0 or 4 * np.linalg.norm(c.B[0])**2 * 3 / 4                                       # |G|^2 < 4 in the scaled units of the note
    G, size = c.ball(g0 * (1 - 1e-9))
    keep = (size > 0) & (np.array([tuple(g) > (0, 0, 0) for g in G.tolist()]))             # one of each pair
    if zeros:
        keep &= ~forced(c.ops, G)
    G, size = G[keep], size[keep]
    rest = lambda g: tail(c, g, r) if bound else c.omega / (2 * np.pi**2 * r)
    best = [(0.0, None, None)] * len(ts)
    for k in ks:
        n, T = c.ball(r * r, k)
        far = [((n + np.array(k) + g) @ c.B) for g in G]
        far = [(x**2).sum(1) for x in far]
        for i, t in enumerate(ts):
            here = 1 / (T + t)
            rows = [(((here / (x + t)).sum() + rest(g**0.5)) / g, float(g)) for x, g in zip(far, size)]
            rows.append((((here**2).sum() + rest(0.0)) / g0, 0.0))
            value, g = max(rows)
            if (c.kappa * value)**0.5 > best[i][0]:
                best[i] = ((c.kappa * value)**0.5, tuple(k), g)
    return best


# --- the estimate -------------------------------------------------------------------------------------------------------------------

class Wide(es.Direct):
    """Direct with a finer search over rel in the density term. Every rel is valid, so the best of more is an estimate of the same quantity."""
    rels = np.geomspace(0.01, 0.8, 16)

    def density_part(self):
        if self.eta <= 0:
            return np.inf
        value, self.choice = np.inf, None
        a, b = self.ab[len(self.ab) // 2]
        for t, c in self.cs:
            for rel in self.g / ((self.g + self.mu + b) / a + t) * self.rels:
                eta, mu, _, _ = self.etas(self.h, rel, t, [self.worst])
                if eta > 0:
                    new = self.N * self.around(eta, mu, rel, t)[0] * self.lattice_sum(eta) * c / rel
                    if new < value:
                        value, self.choice = new, (rel, t, c, eta)
        return value


def inputs():
    z = tomllib.loads((HERE.parent / "rhfhcp" / "results.toml").read_text())
    s, e = z["seconds"], z["width_6N"]
    cases = {"low": (min(s), min(e), 1.0, 1), "central": (sum(s) / 3, sum(e) / 3, 1.0, 1), "high": (1.5 * max(s), max(e), 1.02, 10)}
    return z, cases


def run(c, points, cs, names, cls=es.Direct, ratios=(0.9, 1.0, 1.1, 1.2)):
    """The rows of estimate.hcp for given (t, c_w), with the parts of the width."""
    z, cases = inputs()
    natural, out = screen.third(c.A, 1000) / 1000, {}
    for name in names:
        sec, loss, f, d = cases[name]
        rows = []
        for ratio in ratios:
            p = cls(c.A, 2, TOP, NU, PAIRS, [(t, x * f) for t, x in cs], points)
            shape = lambda m: screen.mesh(c.A, m, screen.third(c.A, m, ratio * natural))
            args = (loss, z["tau"], d * z["mismatch"])
            m = es.smallest(p, args[0], shape, *args[1:])
            if not m:
                continue
            w = es.width(p, shape(m), *args, True)
            while w[2] > es.TARGET:
                m += 1
                w = es.width(p, shape(m), *args, True)
            n = screen.orbits(c.ops, shape(m))
            rows.append({"grid": [m, shape(m)[2], n, n * sec / 3600 + z["hours_3prime"], w[2]], "parts": [w[0], w[1], nl.e3.alpha(p, loss)],
                         "eta_h_rel_t": [p.eta, p.h, *p.choice[:2]], "strip": p.strip(), "mu": list(p.common_mu(p.h)), "mu_rel": list(p.common_mu(p.h, *p.choice[:2]))})
            print(name, ratio, rows[-1]["grid"], rows[-1]["parts"], rows[-1]["eta_h_rel_t"], flush=True)
        if not rows:
            out[f"{name}_grid"] = ["none"]
            continue
        row = min(rows, key=lambda r: r["grid"][3])
        out |= {f"{name}_{x}": row[x] for x in row}
    return out


def stored():
    return tomllib.loads(OUT.read_text()) if OUT.exists() else {}


def save(section, values):
    """One section of results-reduced.toml, in the format of nl.save."""
    class Box:                                                                             # nl.save writes HERE / "results.toml"
        def __truediv__(self, name):
            return OUT
    keep, nl.HERE = nl.HERE, Box()
    try:
        nl.save(section, values)
    finally:
        nl.HERE = keep
    OUT.write_text(OUT.read_text().replace("Written by estimate.py", "Written by reduced.py", 1))


def crystal():
    with contextlib.redirect_stdout(sys.stderr):
        return nl.ground("he-hcp", 200, 4)


def bands(c, m, m3):
    path = HERE / "cache" / f"grid-he-hcp-{m}-{m3}.pickle"                                 # git-ignored, the file of estimate.py grid
    ks = list(screen.grid(c.ops, (m, m, m3))[0]) + CORNERS
    done = pickle.loads(path.read_bytes()) if path.exists() else []
    path.parent.mkdir(exist_ok=True)
    W_r = c.real_space(c.W)
    for i in range(len(done), len(ks)):
        p, e = es.point(c, ks[i], W_r)
        done.append((p, e[:c.N + 1]))
        if i % 20 == 19 or i == len(ks) - 1:
            path.write_bytes(pickle.dumps(done))
            print(i + 1, "of", len(ks), flush=True)
    return ks, [p for p, _ in done], np.array([e for _, e in done])


def constants(c, m, m3):
    ks = screen.grid(c.ops, (m, m, m3))[0]
    old = tomllib.loads((HERE.parent / "rhfscreen" / "results.toml").read_text())["constants-he-hcp"]
    out = {"t": list(MORE_TS), "orbits": len(ks), "t_old": old["t"], "c_w_old": old["c_w"]}
    for label, args in (("c_w", {}), ("c_w_tail_estimate", {"bound": False}), ("c_w_all_G", {"zeros": False})):
        rows = c_w(c, MORE_TS, ks, **args)
        out |= {label: [x[0] for x in rows], f"{label}_k": [str(tuple(round(float(y), 4) for y in x[1])) for x in rows], f"{label}_G2": [x[2] for x in rows]}
        print(label, out[label], out[f"{label}_G2"], flush=True)
    save(f"c_w-{m}-{m3}", out)


def slopes(ts):
    """(t, the largest c_w over the grids computed so far)."""
    found = [dict(zip(x["t"], x["c_w"])) for name, x in stored().items() if name.startswith("c_w-")]
    return [(t, max(x[t] for x in found)) for t in ts]


def main(command, *shape):
    c = crystal()
    if command == "bands":
        bands(c, *shape)
    elif command == "constants":
        constants(c, *shape)
    elif command == "control":
        old = tomllib.loads((HERE.parent / "rhfscreen" / "results.toml").read_text())["constants-he-hcp"]
        save("control", run(c, es.crystal("he-hcp", es.EXTRA)[2], list(zip(old["t"], old["c_w"])), ("low", "central", "high")))
    elif command == "cases":
        points = es.crystal("he-hcp", es.EXTRA)[2]
        save("c_w_only", run(c, points, slopes(TS), ("low", "central", "high")))
        save("wider_search", run(c, points, slopes(MORE_TS), ("low", "central", "high"), Wide))
    elif command == "whole":
        whole(c, *shape)
    else:
        raise SystemExit(__doc__)


def whole(c, m, m3):
    ks, points, levels = bands(c, m, m3)
    row = stored()["wider_search"]
    rel, t = row["central_eta_h_rel_t"][2:]
    p = es.Direct(c.A, 2, TOP, NU, PAIRS, [], points).on((m, m, m3))
    name = lambda i: str(tuple(round(float(x), 4) for x in ks[i]))
    out = {"shape": [m, m, m3], "orbits": len(ks) - 3, "h": p.h, "rel": rel, "t": t, "highest_occupied": levels[:, 1].max(), "lowest_empty": levels[:, 2].min()}
    for label, args in (("", ()), ("_rel", (rel, t))):
        rows = p.etas(p.h, *args)[3]
        eta = np.array([r[0] for r in rows])
        mus = [es.mu_interval(q, p.h, NU, p.pairs, *args) for q in points]
        lo, hi = max(range(len(ks)), key=lambda i: mus[i][0]), min(range(len(ks)), key=lambda i: mus[i][1])
        out |= {f"smallest_eta{label}": eta.min(), f"smallest_eta{label}_k": name(eta.argmin()), f"smallest_eta{label}_five": [name(i) for i in eta.argsort()[:5]],
                f"eta{label}_five": np.sort(eta)[:5], f"mu{label}": [mus[lo][0], mus[hi][1]], f"mu{label}_k": [name(lo), name(hi)]}
    print(out, flush=True)
    save(f"whole-{m}-{m3}", out)
    # The central case again with all orbits in place of the sample.
    save(f"central_all_orbits-{m}-{m3}", run(c, points, slopes(MORE_TS), ("central",), Wide))


if __name__ == "__main__":
    main(sys.argv[1], *map(int, sys.argv[2:]))
