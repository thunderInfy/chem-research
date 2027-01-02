"""Two-sided bounds of the rHF energy per cell of the sodium model, without assuming a gap.

    uv run python experiments/nogap_sodium/certificate.py L [--cut 40] [--record FILE] [--window]

One orbit of the grid L^3 at a time; finished orbits are kept in cache/nogap-sodium/ and a second start goes on from there. The file name
holds a hash of the programs, sigma and the parameters. --window adds the lower end by Lemma 3 with the bound of R*R (residual.py).
Verdict PROVED with two numbers, or UNKNOWN with the reason. Proofs: notes/no-gap-sodium.md."""
import argparse
import hashlib
import json
import resource
import sys
import time
from fractions import Fraction as Fr
from itertools import accumulate
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import residual  # noqa: E402
import sodium as s  # noqa: E402
from sodium import arb, ball, need  # noqa: E402

ROOT = HERE.parents[1]
PROGRAMS = [HERE / "sodium.py", HERE / "residual.py", HERE / "certificate.py", ROOT / "experiments/nogap_curvature/curvature.py",
            *(ROOT / "experiments/gaproute_bands" / f"{x}.py" for x in ("gap_floats", "gap_lemma7", "gap_model")),
            ROOT / "experiments/gaproute_projectors/bounds.py"]
ASSUMED = ["the proofs in notes/no-gap-sodium.md, notes/no-gap-route.md and notes/no-gap-curvature.md, read only by us",
           "IEEE double arithmetic, numpy/BLAS products within the usual error bound (A1-A5 of gap_floats.py), Arb/FLINT, Python integers"]


# --- assembly --------------------------------------------------------------------------------------------------------------------------

def dual2(sigma, other=None, names=None):
    """D(f, f) in Ry for f = sigma, or f = other - sigma with other = one ball per star of `names`."""
    table = sigma.table()
    if other is None:
        f = {t: ball(x) for t, x in table.items()}
    else:
        need(set(table) <= set(names), "sigma has a star that the densities lack")
        f = {t: x - ball(table.get(t, Fr(0))) for t, x in zip(names, other)}
    # a product: arb ** 2 is nan for a ball around 0
    total = sum((s.members(t) * s.hartree(sum(x * x for x in t)) * (f[t] * f[t]) for t in f if any(t)), arb(0))
    need(total.is_finite(), "a density term that is not finite")
    return total


def choose(levels, step, rate):
    """Floats only: a good nu. The lower end as a function of nu has its maximum at a level or just below a level minus `step`."""
    import numpy as np
    e, w = (np.array(x) for x in zip(*sorted(levels)))
    W, WE = np.concatenate([[0], np.cumsum(w)]), np.concatenate([[0], np.cumsum(w * e)])
    nu = np.concatenate([e, e - step - 1e-12])
    i = np.searchsorted(e, nu)
    value = 2 * float(s.PAIRS) * nu - 2 * (W[i] * nu - WE[i]) - rate * W[np.searchsorted(e, nu + step)]
    return float(nu[np.argmax(value)])


def lower_end(points, L, c, half, mesh, nu=None):
    """Theorems 1 and 2 with lambda_i >= low_i: {name: dict}. A point whose alpha is not above nu + c S_max takes Theorem 2 away."""
    mean, top, _ = mesh
    data = [(x, float(n / Fr(L)**3)) for p, n in points for x in p["low"]]
    step, out = c * top, {}
    for name, rate in (("Theorem 2", 2 * c * mean), ("Theorem 1", arb(0))):
        v = choose(data, float(step.mid()), float(rate.mid())) if nu is None else nu
        need(all(v <= p["alpha"] for p, _ in points), "nu <= alpha at every point")
        trace, count = arb(0), Fr(0)
        for p, n in points:
            trace += n * sum((arb(v) - arb(x) for x in p["low"] if x < v), arb(0))
            # every level that is not proved to be >= nu + c S_max counts
            count += n * sum(not arb(x) >= v + step for x in p["low"])
        trace, count = trace / L**3, count / L**3
        if name == "Theorem 2":
            if not all(arb(p["alpha"]) >= v + step for p, _ in points):
                out[name] = dict(failed="the levels below nu + c S_max are not all known")
                continue
            loss = rate * ball(count)
        else:
            loss = 2 * ball(s.PAIRS) * step
        grid = 2 * ball(s.PAIRS) * v - half - 2 * trace
        out[name] = dict(nu=v, grid=s.below(grid), count=float(count), cells=s.gf.above(loss), lower=s.below(grid - loss))
    return out


def fill(points, L):
    """Occupations (Fractions) of the levels up_i, lowest first, with sum of size f = N L^3 exactly."""
    left, out = s.PAIRS * L**3, {}
    for x, j, i in sorted((x, j, i) for j, (p, _) in enumerate(points) for i, x in enumerate(p["up"])):
        n = points[j][1]
        f = min(Fr(1), left / n)
        if f <= 0:
            break
        out[j, i] = f
        left -= f * n
    need(left == 0, "the columns cannot hold all electrons")
    return out


def upper_end(points, L, c, half, mesh, sigma, names):
    f = fill(points, L)
    energy, error, rho = arb(0), arb(0), [arb(0)] * len(names)
    for (j, i), x in f.items():
        p, n = points[j]
        w = ball(2 * x * n / Fr(L)**3)
        energy += w * arb(p["up"][i])
        error += w * arb(p["err"][i])
        rho = [a + w * arb(b) for a, b in zip(rho, p["dens"][i])]
    need(sum(x * points[j][1] for (j, _), x in f.items()) == s.PAIRS * L**3, "the mean trace is N")
    ring = arb(0, s.gf.above(error))
    density = dual2(sigma, [a / s.members(t) + ring for a, t in zip(rho, names)], names) / 2
    cells = 2 * ball(s.PAIRS) * c * mesh[2]
    return dict(grid=s.gf.above(energy - half), density=s.gf.above(density), cells=s.gf.above(cells),
                upper=s.gf.above(energy - half + density + cells), fermi=max(points[j][0]["up"][i] for j, i in f))


def assemble(points, L, sigma, names, c2, mesh=None):
    """points: [(record of Sodium.point, size of the orbit)]. Everything the two ends need, or an exception."""
    s.ctx.prec = s.PREC
    mesh = s.mesh(L) if mesh is None else mesh
    need(sum(n for _, n in points) == L**3, "the orbits do not fill the grid")
    need(0 < mesh[0] and mesh[0] <= mesh[1] and mesh[2] > 0 and c2 >= 0, "0 < <S> <= S_max, 0 < <|delta|^2> and C2 >= 0")
    for p, _ in points:
        need(all(map(s.math.isfinite, (*p["low"], *p["up"], p["alpha"]))), "finite levels")
        # the m lowest diagonal entries of Y* H Y have a sum >= the m lowest levels
        need(all(x <= y + 1e-12 for x, y in zip(accumulate(sorted(p["low"])), accumulate(sorted(p["up"])))), "lower bounds of levels above upper ones")
    c, half = 1 + ball(c2) / 2, dual2(sigma) / 2
    low, up = lower_end(points, L, c, half, mesh), upper_end(points, L, c, half, mesh, sigma, names)
    best = max((k for k in low if "lower" in low[k]), key=lambda k: low[k]["lower"])
    need(low[best]["lower"] <= up["upper"], "lower <= upper")
    residual_loss = sum(float(f * points[j][1] / Fr(L)**3) * 2 * (points[j][0]["up"][i] - points[j][0]["low"][i])
                        for (j, i), f in fill(points, L).items())
    return dict(theorem=best, lower=low[best]["lower"], upper=up["upper"], width=s.gf.up(up["upper"] - low[best]["lower"]),
                hartree=s.gf.above(half), below=low, above=up, levels=residual_loss)


# --- running ---------------------------------------------------------------------------------------------------------------------------

def digest(*parts):
    return hashlib.sha256(b"".join(parts)).hexdigest()


def collect(na, L, floor, path, log=print):
    done = {}
    if path.exists():
        for line in path.read_text().splitlines():
            try:
                p = json.loads(line)
            except ValueError:                                # the line that was being written when a run was stopped
                continue
            done[tuple(p["K"])] = p
    grid, out = s.orbits(L), []
    path.parent.mkdir(parents=True, exist_ok=True)
    start = time.time()
    with path.open("a") as f:
        f.write("\n")
        for j, (K, n) in enumerate(grid):
            if K not in done:
                done[K] = na.point(K, L, floor)
                f.write(json.dumps(done[K]) + "\n")
                f.flush()
            if (j + 1) % 50 == 0:
                log(f"   {j + 1}/{len(grid)} orbits, {time.time() - start:.0f} s", flush=True)
            out.append((done[K], n))
    return out


def run(L, sigma_path=HERE / "sigma.json", cut=40.0, eta=Fr(1, 10**5), c2=s.C2, folder=None, window=False, log=print):
    clock = time.process_time()
    record = dict(system="sodium", L=L, cut=cut, eta=str(eta), C2=str(c2))
    try:
        text = Path(sigma_path).read_bytes()
        record["programs"] = {p.name: digest(p.read_bytes())[:16] for p in PROGRAMS}
        record["sigma"] = digest(text)[:16]
        na = s.Sodium(s.read_sigma(sigma_path), cut, eta, c2)
        # the Fermi level is near 0.43; alpha has to be above nu + c S_max
        floor = 0.47 + float(((1 + ball(c2) / 2) * s.mesh(L)[1]).mid())
        key = digest(json.dumps(record, sort_keys=True).encode())[:16]
        folder = ROOT / "cache/nogap-sodium" if folder is None else Path(folder)
        points = collect(na, L, floor, folder / f"{L}-{key}.jsonl", log)
        record |= assemble(points, L, na.sigma, na.names, na.c2)
        if window and "nu" in record["below"]["Theorem 2"]:
            record["window"] = residual.lower_end(na, points, L, record["below"]["Theorem 2"]["nu"])
        record |= dict(verdict="PROVED", assumed=ASSUMED, tau=s.gf.above(na.pot.tau), b=s.gf.above(na.pot.b), orbits=len(points),
                       waves=[min(p["waves"] for p, _ in points), max(p["waves"] for p, _ in points)],
                       points=[dict(K=p["K"], size=n, alpha=p["alpha"], low=p["low"], up=p["up"]) for p, n in points])
    except s.FAULTS as e:
        record |= dict(verdict="UNKNOWN", reason=f"{type(e).__name__}: {e}")
    record |= dict(cpu=round(time.process_time() - clock, 1), peak_gib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 2))
    return record


def text(r):
    head = f"sodium, L = {r['L']}, block {r['cut']:g} Ry: {r['verdict']}"
    if r["verdict"] != "PROVED":
        return f"{head}\n  {r['reason']}"
    t, up = r["below"][r["theorem"]], r["above"]
    lines = [head, f"  {s.math.floor(r['lower'] * 1e8) / 1e8:.8f} <= E <= {s.math.ceil(r['upper'] * 1e8) / 1e8:.8f} Ry per cell, width {1e3 * r['width']:.4f} mRy, by {r['theorem']}",
             f"  lower end: grid {t['grid']:.8f}, cells -{t['cells']:.8f} (count {t['count']:.5f}, nu {t['nu']:.6f})",
             f"  upper end: grid {up['grid']:.8f}, cells +{up['cells']:.8f}, density +{up['density']:.1e}",
             f"  both grid numbers differ by {up['grid'] - t['grid']:.1e}; of this, width of the occupied levels {r['levels']:.1e}"]
    for name, x in r["below"].items():
        lines.append(f"  {name}: " + (f"lower end {x['lower']:.8f}" if "lower" in x else f"not available, {x['failed']}"))
    if "window" in r:
        lines.append(f"  Lemma 3 with the bound of R*R: lower end {r['window']['lower']:.8f}, R*R/c0 at most {r['window']['largest']:.1e}")
    lines += [f"  {r['orbits']} orbits, {r['waves'][0]}-{r['waves'][1]} waves, tau {r['tau']:.1e}, {r['cpu']} CPU s, {r['peak_gib']} GiB"]
    return "\n".join(lines + [f"  assumed: {x}" for x in r["assumed"]])


def main(words=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("L", type=int)
    p.add_argument("--cut", type=float, default=40.0)
    p.add_argument("--eta", type=Fr, default=Fr(1, 10**5))
    p.add_argument("--sigma", default=str(HERE / "sigma.json"))
    p.add_argument("--record")
    p.add_argument("--window", action="store_true")
    a = p.parse_args(words)
    r = run(a.L, a.sigma, a.cut, a.eta, window=a.window)
    print(text(r), flush=True)
    if a.record:
        Path(a.record).write_text(json.dumps(r, indent=1) + "\n")
    return 0 if r["verdict"] == "PROVED" else 1


if __name__ == "__main__":
    sys.exit(main())
