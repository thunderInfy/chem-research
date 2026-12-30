# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Float test of notes/explicit-trial-state.md on the helium crystals. NOTHING HERE IS A PROOF.

    uv run experiments/explicit/crystal.py run fcc 8 300        # k-grid, cutoff of the trial vectors in Ry
    uv run experiments/explicit/crystal.py run hcp 4,4,3 300
    uv run experiments/explicit/crystal.py lower                # fcc: A_f with both strips, tau against R
    uv run experiments/explicit/crystal.py show                 # every term of the width, from what these left in results/

At each k of the grid: eigenvectors X, correctors Y_j by conjugate gradients on (H0 - e_b) Y_jb = -2 (1 - P) D_j x_b, then the
averages of state.py. They depend on the size of the cell only through its moments, so one run gives every finer grid as far as
the k-mean of smooth functions is converged; comparing runs on several grids says how far that is."""

import importlib.util
import json
import os
import pickle
import sys
import time
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.fft as sf
from scipy.sparse.linalg import LinearOperator, lobpcg

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = sys.modules[name] = importlib.util.module_from_spec(spec)     # registered, so that its classes can be pickled
    spec.loader.exec_module(module)
    return module


st = load("explicit_state", HERE / "state.py")
MINUTES = 25
SECONDS = 20                                                    # CPU s per orbit for both ends, a guess: note, section 9
T_SHIFT = 1.0                                                   # t of c_w, Ry
AXES = {"fcc": np.array([[1., 1, 1]]), "hcp": np.array([[1., 1, 0], [0, 0, 1]])}      # the second moment is a sum of these diagonals


def crystal(name, ecut):
    """The crystal with the density rho* of the certified run and V, rho* cut where that run cuts them (30/bohr). V_all is not cut."""
    screen = load("rhfscreen_estimate", HERE.parent / "rhfscreen" / "estimate.py")
    c = screen.Crystal(*screen.CRYSTALS[f"he-{name}"](), ecut, max(4 * ecut, screen.R_CUT**2))
    c.rho[:] = 0
    top = screen.R_CUT**2
    n = c.ball(top)[0]
    if name == "fcc":
        data = json.loads((HERE.parent / "rhfpsp/certificates/helium-40.json").read_text())["proof"]["rho"]
        value = {tuple(map(int, g.split())): x / 2.0**data["bits"] for g, x in data["coefficients"].items()}
        cart = np.rint(n @ c.B / (2 * np.pi / screen.base.A_HE)).astype(int)
        c.rho.ravel()[c.index(n)] = [value[tuple(g[::-1])] if any(g) else 2 for g in np.sort(abs(cart), axis=1).tolist()]
    else:
        data = json.loads((HERE.parent / "rhfhcp/rho.json").read_text())
        for g, x in data["rho"].items():
            g = np.array(list(map(int, g.split())))
            for R, t in c.ops:                                  # rho_G = rho_(RG) cos(2 pi G t)
                c.rho.ravel()[c.index((R @ g)[None])] = x / 2.0**data["bits"] * np.cos(2 * np.pi * g @ t)
    c.rho[0, 0, 0] = 2 * c.N
    c.V_all, c.V = c.V, np.where(c.G2 <= top * (1 + 1e-12), c.V, 0)
    return screen, c


def cell(name, shape, c):
    if name == "fcc":
        return st.fcc_cell(shape[0], (c.B[0]**2).sum() / 3)
    b, h = (np.linalg.norm(c.B[i]) / shape[i] for i in (0, 2))
    return st.prism_cell(b * b / 3, h)


def conjugate_gradients(apply, project, T, rhs, tol):
    """Columns b of (H0 - e_b) Y = rhs, all orthogonal to X."""
    pre = lambda r: project(r / (T[:, None] + 3))
    x, r = np.zeros_like(rhs), rhs.copy()
    z = pre(r)
    p, rz = z.copy(), (r * z).sum(0)
    for step in range(200):
        q = project(apply(p))
        step_size = rz / (p * q).sum(0)
        x += step_size * p
        r -= step_size * q
        if np.linalg.norm(r, axis=0).max() < tol:
            return x, step + 1
        z = pre(r)
        rz, old = (r * z).sum(0), rz
        p = z + rz / old * p
    raise RuntimeError("no convergence")


def run(name, shape, ecut):
    screen, c = crystal(name, ecut)
    ks, sizes = screen.grid(c.ops, shape)
    W_r, N, axes = c.real_space(c.W), c.N, AXES[name]
    unit_cells = {",".join(map(str, s)): cell(name, s, c) for s in
                  ([(m,) * 3 for m in (8, 14, 20, 30, 40, 60)] if name == "fcc" else [(9, 9, 6), (12, 12, 8), (15, 15, 9), (21, 21, 13), (24, 24, 15)])}
    rho0, rho2, out = np.zeros(c.shape), np.zeros((len(axes),) + c.shape), []
    before, spent = None, 0.0
    label = f"{name}-{'x'.join(map(str, shape))}-{ecut}"
    save = HERE.parents[1] / "cache" / f"explicit-{label}.pickle"     # a run stops after MINUTES and the next one goes on
    save.parent.mkdir(exist_ok=True)
    if save.exists():
        out, rho0, rho2, before, spent = pickle.loads(save.read_bytes())
        print("going on after", len(out), "of", len(ks), flush=True)
    begin = time.time()
    for k, size in list(zip(ks, sizes))[len(out):]:
        if time.time() - begin > 60 * MINUTES:
            print("stopped after", len(out), "of", len(ks))
            return
        clock = time.process_time()
        G, T = c.ball(ecut, k)
        at = c.index(G)

        def H(x):
            """Two real columns share one complex transform: W_r is real, so the coefficients of W x are real too."""
            x = x.reshape(len(G), -1)
            out = T[:, None] * x
            for i in range(0, x.shape[1], 2):
                f = np.zeros(c.G2.size, complex)
                f[at] = x[:, i] if i + 1 == x.shape[1] else x[:, i] + 1j * x[:, i + 1]
                g = sf.ifftn(sf.fftn(f.reshape(c.shape), workers=1, overwrite_x=True) * W_r, workers=1, overwrite_x=True).ravel()[at]
                out[:, i] += g.real
                if i + 1 < x.shape[1]:
                    out[:, i + 1] += g.imag
            return out

        guess = np.random.default_rng(1).normal(size=(len(G), N + 1)) / (1 + T[:, None])**2
        guess[:N + 1] += np.eye(N + 1)
        if before is not None:                                  # the vectors of the last k
            guess = before[at]
        op, pre = (LinearOperator((len(G),) * 2, matvec=f, matmat=f, dtype=float)
                   for f in (H, lambda x: (x.reshape(len(G), -1) / (T[:, None] + 3)).reshape(x.shape)))
        e, X = lobpcg(op, guess, M=pre, tol=1e-6, maxiter=200, largest=False)
        X = X[:, np.argsort(e)]
        before = np.zeros((c.G2.size, N + 1))
        before[at] = X
        X, _ = st.orthonormal(X[:, :N], [])
        HX = H(X)
        A = X.T @ HX
        w, V = np.linalg.eigh(A)
        X, HX = X @ V, HX @ V
        D = ((G + np.array(k)) @ c.B).T
        project = lambda y: y - X @ (X.T @ y)
        Y, steps = [], []
        for Dj in D:
            y, s = conjugate_gradients(lambda y: H(y) - y * w, project, T, project(-2 * Dj[:, None] * X), 1e-5)
            Y.append(project(y))
            steps.append(s)
        HY = [H(y) for y in Y]
        A, M, K = st.forms(X, np.array(Y), HX, HY, D)
        row = {"k": list(k), "size": int(size), "level": float(np.trace(A)), "residual": float(np.linalg.norm(HX - X * w)),
               "curvature": [float(N * a.sum() + np.einsum("i,iiaa->", a, K)) for a in axes],
               "mass": [float(np.einsum("i,iiaa->", a, M)) for a in axes],
               "positive_K": float(np.linalg.eigvalsh(K.transpose(0, 2, 1, 3).reshape(3 * N, 3 * N)).max()),
               "fourth": {}, "remainder": {}, "cg": steps}
        for s, (mu2, mu4) in unit_cells.items():
            row["fourth"][s] = float(st.energy(A, M, K, mu2, mu4)[2])
            row["remainder"][s] = float(st.remainder(X, np.array(Y), M, T, T_SHIFT, mu4))

        def orbital(x):
            f = np.zeros(c.G2.size)
            f[at] = x
            return sf.fftn(f.reshape(c.shape), workers=1)

        fx = [orbital(x) for x in X.T]
        rho0 += 2 * size * sum(abs(f)**2 for f in fx)
        for i, y in enumerate(Y):
            part = sum(abs(orbital(v))**2 for v in y.T)
            part = part - sum(M[i, i][a, b].real * (fx[a] * fx[b].conj()).real for a in range(N) for b in range(N))
            for j, a in enumerate(axes):
                if a[i]:
                    rho2[j] += 2 * size * a[i] * part
        row["cpu"] = time.process_time() - clock
        out.append(row)
        spent += row["cpu"]
        save.with_suffix(".new").write_bytes(pickle.dumps((out, rho0, rho2, before, spent)))
        save.with_suffix(".new").replace(save)
        print(f"{k} level {row['level']:.8f} curvature {row['curvature']} cg {steps} {row['cpu']:.1f} s", flush=True)
    back = lambda f: c.symmetrise(sf.ifftn(f, workers=1).real / sizes.sum())
    rho0, rho2 = back(rho0), [back(f) for f in rho2]
    inside = c.G2 <= c.rho_cut
    diff = rho0 - np.where(inside, c.rho, 0)
    vectors = [diff, *rho2]
    gram = [[c.kappa * float((x * y * c.inv).sum()) for y in vectors] for x in vectors]
    if gram[0][0]**0.5 > 0.3:                                    # a wrong order of the indices of rho* once gave 1.5
        raise ValueError(f"the density of the trial vectors is {gram[0][0]**0.5:.2g} away from rho*")
    beyond = c.V_all - c.V                                      # the potential the Hamiltonian of the certificate leaves out
    mean = lambda f: float(sum(r["size"] * f(r) for r in out) / sizes.sum())
    cells = {s: [float(a[0, 0]), float(a[2, 2])][:len(axes)] if name == "hcp" else [float(a[0, 0])] for s, (a, _) in unit_cells.items()}
    result = {
        "crystal": name, "grid": list(shape), "ecut": ecut, "orbits": len(ks), "cpu_s": round(spent, 1),
        "half_dual_rho": 0.5 * c.dual2(c.rho),
        "level": mean(lambda r: r["level"]), "curvature": [mean(lambda r: r["curvature"][j]) for j in range(len(axes))],
        "mass": [mean(lambda r: r["mass"][j]) for j in range(len(axes))],
        "fourth": {s: mean(lambda r: r["fourth"][s]) for s in unit_cells}, "remainder": {s: mean(lambda r: r["remainder"][s]) for s in unit_cells},
        "second_moments": cells, "density_gram": gram,
        "tail": [float((beyond * v).sum()) for v in (rho0, *rho2)],
        "c_w": float(screen.c_w(c, T_SHIFT, ks[:3])), "largest_residual": max(r["residual"] for r in out),
        "largest_level": max(r["level"] for r in out), "positive_K": max(r["positive_K"] for r in out), "points": out}
    (HERE / "results").mkdir(exist_ok=True)
    path = HERE / "results" / f"{label}.json"
    path.write_text(json.dumps(result, indent=1) + "\n")
    print("wrote", path.name, f"{result['cpu_s']:.0f} CPU s")


def lower():
    """What the lower bound still needs, fcc: A_f with the strip of the frozen certificate (`old`) and with that of notes/direct-strip.md (`direct`,
    the smallest over the 4-grid and four more k), and tau = sum of |V_G| beyond R."""
    ps = load("rhfpsp_estimate", HERE.parent / "rhfpsp" / "estimate.py")
    e3, out = ps.bounds(), {"tau": {}, "A": {}}
    c = ps.Crystal(ecut=60)
    K = (c.unit * (ps.ball(60**2 / c.unit)[1:]**2).sum(1))**0.5
    V = abs(ps.v_loc(K, c.omega, c.psp))
    for R in (30, 32, 34, 36, 38, 40, 42):
        out["tau"][R] = float(V[K > R].sum())
    strip = load("rhfstrip_estimate", HERE.parent / "rhfstrip" / "estimate.py")
    d, _, points, levels = strip.crystal("he-fcc", strip.EXTRA)
    top = float(levels[:, 0].max())
    old = ps.Problem(c, top)
    new = strip.Direct(d.A, 1, top, ps.NU, ps.A_B, [], points)
    out["top"] = top
    for m in (8, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 36, 40, 44, 60):
        x, y = float(e3.energy_part(old, m)[0]), float(new.on((m,) * 3).energy_part())
        out["A"][m] = {"orbits": int(e3.orbits(m, True)), "old": x if np.isfinite(x) else None, "direct": y if np.isfinite(y) else None, "eta": float(new.eta)}
        print(m, out["A"][m], flush=True)
    (HERE / "results" / "lower.json").write_text(json.dumps(out, indent=1) + "\n")


def show():
    """All terms of (9) in micro-Ry. A grid that was run takes its own k-means. A finer one takes those of the finest run, with 0 for the mean
    curvature; the number in brackets is what the mean curvature of that run would give."""
    low = json.loads((HERE / "results" / "lower.json").read_text())
    runs = [json.loads(f.read_text()) for f in sorted((HERE / "results").glob("*x*x*.json"))]
    for r in runs:
        g = r["density_gram"]
        print(f"{r['crystal']} {r['grid']} {r['ecut']} Ry, {r['orbits']} orbits, {r['cpu_s']} CPU s: 2 level - D/2 {2 * r['level'] - r['half_dual_rho']:.8f}, "
              f"curvature {r['curvature']}, |rho_0 - rho*| {g[0][0]**0.5:.2e}, |rho_2| {[round(g[i][i]**0.5, 4) for i in range(1, len(g))]}, "
              f"fourth {list(r['fourth'].values())[-2]:.5e}, theta {list(r['remainder'].values())[-2]:.5e}, tail {r['tail'][0]:.1e}")
    print("\nthe right side of (8) in floats, for the grids that were run, against the certified interval, whose lower end any upper bound can be combined with")
    for r in runs:
        s, N = ",".join(map(str, r["grid"])), {"fcc": 1, "hcp": 2}[r["crystal"]]
        low_end, high_end = {"fcc": (-1.40586310, -1.40535577), "hcp": (-2.81189987, -2.81131410)}[r["crystal"]]
        if s in r["fourth"]:
            mu, gram, v = np.array(r["second_moments"][s]), np.array(r["density_gram"]), np.concatenate([[1], r["second_moments"][s]])
            base = 2 * r["level"] - r["half_dual_rho"] + r["tail"][0]
            zero = base + 2 * N * np.array([3.] if N == 1 else [2., 1]) @ mu + gram[0, 0] / 2
            one = base + 2 * mu @ r["curvature"] + 2 * r["fourth"][s] + (max(0, v @ gram @ v)**0.5 + 2 * r["c_w"] * r["remainder"][s])**2 / 2
            print(f"{r['crystal']} {s} {r['ecut']} Ry: order 0 {zero:.8f}, order 1 {one:.8f}; minus the certified lower end {(zero - low_end) * 1e6:.1f}, "
                  f"{(one - low_end) * 1e6:.1f} micro-Ry (certified width {(high_end - low_end) * 1e6:.1f})")
    f = lambda x: f"{x * 1e6:.4g}"
    # 2 <u - l>, tau and, for hcp, A_f of the certified runs
    for name, N, gap, tau in (("fcc", 1, 1.11e-6, low["tau"]["30"]), ("hcp", 2, 0.4e-6, 1.2497e-6)):
        mine = [r for r in runs if r["crystal"] == name]
        if not mine:
            continue
        finest = max(mine, key=lambda r: (r["ecut"], r["orbits"]))
        mult = np.array([3.] if name == "fcc" else [2., 1])
        print(f"\n{name}, micro-Ry; finest run {finest['grid']}, {finest['ecut']} Ry; 2<u-l> {f(gap)}, 2N tau {f(2 * N * tau)}")
        print("grid | order 0: kinetic, density, sum | order 1: curvature, 4th order, |rho_2-rho*|, 2 c_w theta, density, sum | 2A_f old, direct "
              "| width: order 0 old, order 1 old, order 1 direct")
        for s, mu in finest["second_moments"].items():
            own = [r for r in mine if ",".join(map(str, r["grid"])) == s and r["ecut"] == finest["ecut"]]
            r = own[0] if own else finest
            mu, gram = np.array(mu), np.array(r["density_gram"])
            curvature, v = 2 * mu @ r["curvature"], np.concatenate([[1], mu])
            zero = 2 * N * mult @ mu, gram[0, 0] / 2
            norm, rest = max(0, v @ gram @ v)**0.5, 2 * r["c_w"] * r["remainder"][s]
            one = curvature if own else 0.0, 2 * r["fourth"][s], (norm + rest)**2 / 2
            if name == "fcc":
                A = [2 * (low["A"][s.split(",")[0]][x] or np.inf) for x in ("old", "direct")]
            else:
                A = [36.1e-6 if s == "21,21,13" else np.nan, np.nan]
            base = gap + 2 * N * tau
            print(s, "|", *map(f, (*zero, sum(zero))), "|", f(one[0]) if own else f"0 ({f(curvature)})", *map(f, (one[1], norm, rest, one[2], sum(one))),
                  "|", *map(f, A), "|", f(base + A[0] + sum(zero)), f(base + A[0] + sum(one)), f(base + A[1] + sum(one)))
    # the choice of the grid for a certificate of both ends. Fourth moments scale exactly with m^-4, second ones with m^-2
    r = max((r for r in runs if r["crystal"] == "fcc"), key=lambda r: (r["ecut"], r["orbits"]))
    print(f"\nfcc, both ends on one grid with the direct strip, tau at R = 42, k-means of {r['grid']}, {r['ecut']} Ry; micro-Ry and CPU h at {SECONDS} s per orbit")
    print("m | orbits | 2A_f, 4th order, density, 2<u-l> + 2 tau | width | CPU h")
    for m, a in low["A"].items():
        x, mu = 8 / int(m), r["second_moments"]["8,8,8"][0] * (8 / int(m))**2
        gram = r["density_gram"]
        norm = (gram[0][0] + 2 * mu * gram[0][1] + mu**2 * gram[1][1])**0.5 + 2 * r["c_w"] * r["remainder"]["8,8,8"] * x**4
        parts = 2 * (a["direct"] or np.inf), 2 * r["fourth"]["8,8,8"] * x**4, norm**2 / 2, 1.11e-6 + 2 * low["tau"]["42"]
        print(m, "|", a["orbits"], "|", *map(f, parts), "|", f(sum(parts)), "|", f"{a['orbits'] * SECONDS / 3600:.2f}")


if __name__ == "__main__":
    if sys.argv[1] in ("lower", "show"):
        globals()[sys.argv[1]]()
    if sys.argv[1] == "run":
        shape = [int(x) for x in sys.argv[3].split(",")]
        run(sys.argv[2], tuple(shape * 3 if len(shape) == 1 else shape), int(sys.argv[4]))
