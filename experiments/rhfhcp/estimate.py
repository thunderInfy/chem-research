# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Floats around kpoint.py: the density it is given, and what its times and widths mean for a full run. Nothing here is proven.

    uv run experiments/rhfhcp/estimate.py density 225 8 6 4    # rho.json: SCF at 225 Ry on 8 x 8 x m3, then 4 damped steps at 699 Ry on 6 x 6 x m3
    uv run experiments/rhfhcp/estimate.py verdict              # reads cache/rhfhcp-*.json, writes results.toml
"""
import json
import sys
import time

import kpoint as kp
import numpy as np

screen = kp.load("rhfscreen_estimate", kp.HERE.parent / "rhfscreen" / "estimate.py")
CACHE, NAME = kp.HERE.parents[1] / "cache", "he-hcp"
UNIT = 4 * np.pi**2 / float(kp.A2)


def density():
    ecut, m, fine, steps = map(int, sys.argv[2:6])
    start = time.process_time()
    c = screen.ground(NAME, ecut, m)
    trial, cut = kp.TRIAL * UNIT, kp.G2 * UNIT * (1 + 1e-12)
    d = screen.Crystal(c.A, c.atoms, c.N, trial, (trial**0.5 + cut**0.5 + 0.1)**2)
    near = c.ball(min(cut, c.rho_cut))[0]
    d.rho[:] = 0
    d.rho.ravel()[d.index(near)] = c.rho.ravel()[c.index(near)]
    d.V = np.where(d.G2 <= cut, d.V, 0)
    shape = screen.mesh(d.A, fine, screen.third(d.A, fine))
    ks, sizes = screen.grid(d.ops, shape)
    U, norms = [None] * len(ks), []
    for step in range(steps + 1):
        W_r, new, levels = d.real_space(d.W), np.zeros(d.shape), []
        for i, k in enumerate(ks):
            G, _, e, U[i] = d.solve(k, W_r, d.N, U[i], 1e-6)
            new += sizes[i] / sizes.sum() * sum(d.density(G, U[i][:, j]) for j in range(d.N))
            levels.append(e[:3])
        diff = np.where(d.inside, d.symmetrise(new) - d.rho, 0)
        norms.append(float(d.dual2(diff)**0.5))
        beyond = d.dual2(np.where(d.G2 > cut, diff, 0))**0.5
        levels = np.array(levels)
        print(f"step {step}: |rho~ - rho| {norms[-1]:.2e}, of it beyond the cutoff {beyond:.1e}; top {levels[:, 1].max():.7f}, third {levels[:, 2].min():.7f}; "
              f"CPU {time.process_time() - start:.0f} s", flush=True)
        if step < steps:                                                      # the last pass only measures
            d.rho = d.rho + 0.65 * np.where(d.G2 <= cut, diff, 0)
    G = kp.HCP.waves((0, 0, 0), 12, kp.G2)[0][1:]
    rep, sign, zero = kp.symmetry(G)
    x = d.rho.ravel()[d.index(G)]
    print(f"largest error of the symmetry {abs(x - sign * d.rho.ravel()[d.index(rep)])[~zero].max():.1e}, at forced zeros {abs(x[zero]).max():.1e}")
    rho = {}
    for g in np.unique(rep[~zero], axis=0):
        value = round(float(d.rho.ravel()[d.index(g[None])[0]]) * 2**48)
        if value:
            rho[" ".join(map(str, g.tolist()))] = value
    lines = ",\n".join(f'"{g}": {v}' for g, v in rho.items())
    text = (f"hcp helium, electrons per cell, rho_0 = 4 not listed; value/2^bits at one G = (h, k, l) per orbit. estimate.py {' '.join(sys.argv[1:])}; "
            f"float |rho~ - rho| on {'x'.join(map(str, shape))}: {norms[-1]:.1e}")
    (kp.HERE / "rho.json").write_text(f'{{"description": {json.dumps(text)},\n"bits": 48,\n"rho": {{\n{lines}\n}}}}\n')
    kp.save("density", {"mismatch": norms[-1], "all": norms, "grid": list(shape), "coefficients": len(rho), "cpu_s": time.process_time() - start})


def cheapest(p, ops, e, extra, seconds, fixed):
    """As in ../rhfscreen, with `extra` in the width: [m, m3, orbits, CPU h, width], the grid with the fewest orbits."""
    best, natural = None, screen.third(p.A, 1000) / 1000
    for ratio in (0.9 * natural, natural, 1.1 * natural, 1.2 * natural):
        m = screen.smallest_m(p, e, ratio, 1e-3 - extra)
        if m:
            shape = screen.mesh(p.A, m, screen.third(p.A, m, ratio))
            n = screen.orbits(ops, shape)
            if best is None or n < best[2]:
                best = [m, shape[2], n, n * seconds / 3600 + fixed, float(screen.width(p, shape, e)[2]) + extra]
    return best or ["none"]


def verdict():
    c, z, _, _ = screen.inputs(NAME)
    read = lambda name: json.loads((CACHE / f"rhfhcp-{name}.json").read_text())
    three = {a: read(f"kinetic-{a}") for a, _ in kp.DEFAULT["pairs"]}
    points = [read(f"check-{k}") for k in ("0,0,0", "10,10,0", "13,7,5")]
    seconds = [sum(x["clock"].values()) for x in points]
    e, mismatch, tau = [x["width"] for x in points], read("density")["mismatch"], read("operator")["tau"]
    fixed = sum(sum(x["clock"].values()) for x in three.values()) / 3600
    nu, top, cs = float(kp.DEFAULT["nu"]), float(kp.DEFAULT["U"]), list(zip(z["t"], z["c_w"]))
    pairs = [(float(a), float(b)) for a, b in kp.DEFAULT["pairs"]]
    out = {"seconds": seconds, "width_6N": e, "tau": tau, "mismatch": mismatch, "hours_3prime": fixed}
    for name, s, loss, factor_c, d in (("low", min(seconds), min(e), 1.0, mismatch), ("central", sum(seconds) / 3, sum(e) / 3, 1.0, mismatch),
                                       ("high", 1.5 * max(seconds), max(e), 1.02, 10 * mismatch)):
        p = screen.Problem(c.A, c.N, top, nu, pairs, [(t, x * factor_c) for t, x in cs])
        p.on((41, 41, 24))
        inner = screen.e3.alpha(p, loss) + 2 * screen.lih.density_part(p, 1)
        extra = 8 * tau + d * inner + d * d / 2                               # the tail, and the mismatch under the square
        n = screen.orbits(c.ops, (41, 41, 24))
        out[name] = cheapest(p, c.ops, loss, extra, s, fixed)
        p.on((41, 41, 24))
        out[name + "_41x41x24"] = [n, n * s / 3600 + fixed, float(screen.width(p, (41, 41, 24), loss)[2]) + extra]
        out[name + "_extra"] = [8 * tau, extra - 8 * tau]
        print(name, out[name], out[name + "_41x41x24"], out[name + "_extra"], flush=True)
    (kp.HERE / "results.toml").write_text("# written by estimate.py verdict; floats [estimate]\n" + "".join(f'"{k}" = {json.dumps(x)}\n' for k, x in out.items()))


if __name__ == "__main__":
    {"density": density, "verdict": verdict}[sys.argv[1]]()
