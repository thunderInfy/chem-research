"""Self-consistent density on the fixed sphere |G| <= K, for fcc argon (and helium, as a test) in reduced Hartree-Fock: Hartree term and
GTH-PADE pseudopotential, no exchange, no correlation. Floats: nothing here is an enclosure.

    uv run python experiments/argon_float/scf.py run NAME K Q GRID [START]   self-consistent field; GRID is 4, 6, .. (a k-grid) or g5
                                                                            (5^3 Gauss points on every tetrahedron of the zone wedge);
                                                                            START: the label of an earlier run
    uv run python experiments/argon_float/scf.py compare LABEL LABEL ..     energies and density terms between all pairs
    uv run python experiments/argon_float/scf.py levels LABEL               band edges on the k-grids and on the meshes m = 2, 3
    uv run python experiments/argon_float/scf.py tail LABEL                 size of the density beyond Q

The label of a run is NAME-K-Q-GRID. States go to scratch-argon/ after every step, so a run that was killed goes on where it stopped;
results go to experiments/argon_float/results.json. Energies in Ry, lengths in bohr.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "2")

import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.fft as sf
from scipy.linalg import eigh as sl_eigh  # noqa: F401  (used by lemma7.py)

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("gaproute_general_floats", HERE.parent / "gaproute_general" / "floats.py")
fl = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = fl
spec.loader.exec_module(fl)
nl, base = fl.nl, fl.base
THREADS = int(os.environ["OMP_NUM_THREADS"])
SCRATCH, RESULTS = HERE.parents[1] / "scratch-argon", HERE / "results.json"


def save(section, key, value):
    data = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    data.setdefault(section, {})[key] = value
    RESULTS.write_text(json.dumps(data, indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x)) + "\n")
    print(json.dumps({key: value}, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x)), flush=True)


def crystal(name, Q):
    """The crystal with density and potential cut at Q."""
    make, table = nl.CRYSTALS[name] if name in nl.CRYSTALS else (base.CRYSTALS[name], {})
    c = fl.Crystal(*make(), Q * Q / 4, Q * Q, table)
    c.name = name
    return c


class Sphere(fl.Sphere):
    """`Sphere` of ../gaproute_general with real transforms, a potential that can be replaced, and the density of given vectors."""

    def __init__(self, c, K, Q):
        super().__init__(c, K, Q)
        self.refresh()

    def refresh(self):
        self.fast = {}
        for where, (shape, _, source, target) in self.box.items():
            v = np.zeros(shape)
            v.ravel()[fl.at(shape, self.nv)] = self.c.W.ravel()[self.c.index(self.nv)]
            self.fast[where] = sf.rfftn(v, workers=THREADS).real

    def potential(self, X, where):
        shape, _, source, target = self.box[where]
        out = np.empty((len(target), X.shape[1]))
        for j in range(X.shape[1]):
            f = np.zeros(shape)
            f.ravel()[source] = X[:, j]
            out[:, j] = sf.irfftn(sf.rfftn(f, workers=THREADS) * self.fast[where], shape, workers=THREADS).ravel()[target]
        return out

    def density(self, U, where="near"):
        """2 sum_j |u_j|^2 at the vectors `nv` (exact there: the box holds 2K + Q)."""
        shape, _, source, _ = self.box[where]
        total = 0.0
        for j in range(U.shape[1]):
            f = np.zeros(shape)
            f.ravel()[source] = U[:, j]
            total = total + abs(sf.rfftn(f, workers=THREADS))**2
        return 2 * sf.irfftn(total, shape, workers=THREADS).ravel()


def points(c, grid):
    """k-points (Cartesian, shortest representative) and weights with sum 1."""
    if grid.startswith("g"):
        x, w = fl.gauss(int(grid[1:]))
        k, weight = zip(*((lambda p: (p[0], w * p[1]))(fl.place(t, x)) for t in fl.wedges(c)))
        k, weight = np.concatenate(k), np.concatenate(weight)
        return k, weight / weight.sum()
    ks, sizes = base.grid(c.ops, (int(grid),) * 3)
    shifts = fl.cube(*[np.arange(-2, 3)] * 3)
    k = [min(((np.array(k) + shifts) @ c.B), key=lambda y: round(y @ y, 9)) for k in ks]
    return np.array(k), sizes / sizes.sum()


def new_density(c, s, ks, weights, U, count, tol):
    """One sweep: levels, energy sum, symmetrised density."""
    total, level, levels = 0.0, 0.0, []
    for i, k in enumerate(ks):
        e, U[i] = s.solve(k, count, U[i], tol)
        total = total + weights[i] * s.density(U[i][:, :c.N])
        level += weights[i] * e[:c.N].sum()
        levels.append(e[:c.N + 1])
    F = np.zeros(c.shape)
    F.ravel()[c.index(s.nv)] = total[fl.at(s.box["near"][0], s.nv)]
    return c.symmetrise(F), level, np.array(levels)


class Anderson:
    """Mixing of densities: the combination of the last steps with the smallest residual in the norm of the density term."""

    def __init__(self, metric, depth=6, share=0.7):
        self.metric, self.depth, self.share, self.past = metric.ravel()**0.5, depth, share, []

    def __call__(self, rho, diff):
        self.past = (self.past + [(rho.copy(), diff.copy())])[-self.depth:]
        if len(self.past) > 1:
            D = np.stack([(diff - d).ravel() * self.metric for _, d in self.past[:-1]], 1)
            t = np.linalg.lstsq(D, diff.ravel() * self.metric, rcond=1e-10)[0]
            old, step = rho, diff
            for a, (r, d) in zip(t, self.past[:-1]):
                rho, diff = rho - a * (old - r), diff - a * (step - d)
        return rho + self.share * diff


def run(name, K, Q, grid, start=None, tol=1e-13, log=print):
    """Self-consistent to a density term below `tol`. Returns the crystal; c.energy is the energy of the last orbitals."""
    label, begin = f"{name}-{K:g}-{Q:g}-{grid}", time.process_time()
    c, path = crystal(name, Q), SCRATCH / f"{label}.npz"
    ks, weights = points(c, grid)
    SCRATCH.mkdir(exist_ok=True)
    done, spent, step = False, 0.0, 0
    if path.exists():
        z = np.load(path)
        c.rho, done, spent, step = z["rho"], bool(z["done"]), float(z["seconds"]), int(z["step"])
    elif start:
        z = np.load(SCRATCH / f"{start}.npz")
        if z["rho"].shape != c.rho.shape:
            raise ValueError("another Q")
        c.rho = z["rho"]
    s, U = Sphere(c, K, Q), [None] * len(ks)
    accuracy, mix = 1e-4, Anderson(c.inv)
    while not done:
        s.refresh()
        new, level, levels = new_density(c, s, ks, weights, U, c.N, accuracy)
        diff = new - c.rho
        miss = 0.5 * c.dual2(diff)
        c.energy, c.levels = 2 * level - 0.5 * c.dual2(c.rho) + miss, levels
        step, done = step + 1, miss < tol and accuracy <= 1e-7
        accuracy = min(accuracy, max(3e-8, 0.03 * miss**0.5))
        if not done:
            c.rho = mix(c.rho, diff)
        log(f"   {label} step {step}: E {c.energy:.10f}, density term {miss:.1e}, CPU {time.process_time() - begin:.0f} s", flush=True)
        kept = SCRATCH / f"{label}-part.npz"
        np.savez(kept, rho=c.rho, energy=c.energy, levels=levels, ks=ks, weights=weights, miss=miss, done=done, step=step,
                 seconds=spent + time.process_time() - begin, waves=len(s.n), K=K, Q=Q)
        kept.rename(path)
    return label


def load(label, sphere=True):
    """A finished run: the crystal with its density, K, Q and (if asked) the sphere."""
    z = np.load(SCRATCH / f"{label}.npz")
    if not z["done"]:
        raise ValueError(f"{label} is not converged")
    c = crystal(label.rsplit("-", 3)[0], float(z["Q"]))
    c.rho, c.energy, c.levels, c.ks, c.weights = z["rho"], float(z["energy"]), z["levels"], z["ks"], z["weights"]
    c.K, c.Q, c.miss, c.waves, c.seconds = float(z["K"]), float(z["Q"]), float(z["miss"]), int(z["waves"]), float(z["seconds"])
    return (c, Sphere(c, c.K, c.Q)) if sphere else c


def summary(label):
    c = load(label, False)
    low, high = c.levels[:, c.N - 1], c.levels[:, c.N]
    return {"energy": c.energy, "density term left": c.miss, "waves": c.waves, "k-points": len(c.ks), "top": low.max(), "next": high.min(),
            "bottom": c.levels[:, 0].min(), "indirect gap": high.min() - low.max(), "direct gap": (high - low).min(), "CPU s": round(c.seconds)}


def compare(labels):
    c = [load(x, False) for x in labels]
    for i in range(len(c)):
        for j in range(i):
            if c[i].rho.shape == c[j].rho.shape:
                save("compare", f"{labels[j]} / {labels[i]}",
                     {"energy difference": c[j].energy - c[i].energy, "density term": 0.5 * c[i].dual2(c[i].rho - c[j].rho)})


def mesh_points(c, m):
    cells = [cell for w in fl.wedges(c) for t in fl.tetrahedra(w) for cell in fl.cells(t, m)]
    return cells, np.unique(np.round(np.concatenate(cells), 9) + 0.0, axis=0)


def levels(label):
    """Band edges at the fixed density of the run."""
    c, s = load(label)
    sets = {"grid of the run": points(c, label.rsplit("-", 1)[1])[0], "grid 6": points(c, "6")[0]}
    sets |= {f"mesh m = {m}": mesh_points(c, m)[1] for m in (2, 3)}
    for name, ks in sets.items():
        U, e = None, []
        for k in ks:
            x, U = s.solve(k, c.N + 1, None, 1e-5)                              # a cold start: a symmetry of the last k cannot hide a level
            e.append(x[:c.N + 1])
        e = np.array(e)
        i, j = e[:, c.N - 1].argmax(), e[:, c.N].argmin()
        save("levels", f"{label}, {name}", {"points": len(ks), "top": e[i, c.N - 1], "top at |k|": np.linalg.norm(ks[i]), "next": e[j, c.N],
             "next at |k|": np.linalg.norm(ks[j]), "indirect gap": e[j, c.N] - e[i, c.N - 1], "direct gap": (e[:, c.N] - e[:, c.N - 1]).min()})


def tail(label):
    """0.5 || rho ||^2 of the part of the density of the vectors on Q < |G| <= 2K, which a potential cut at Q leaves in the density term."""
    c, s = load(label)
    big = c.ball((2 * c.K)**2)[0]
    shape = tuple(sf.next_fast_len(int(4 * c.K * x) + 3, real=True) for x in np.linalg.norm(c.A, axis=1) / (2 * np.pi))
    total = 0.0
    for k, w in zip(c.ks, c.weights):
        _, U = s.solve(k, c.N, None, 1e-7)
        for j in range(c.N):
            f = np.zeros(shape)
            f.ravel()[fl.at(shape, s.n)] = U[:, j]
            total = total + 2 * w * abs(sf.rfftn(f, workers=THREADS))**2
    rho = sf.irfftn(total, shape, workers=THREADS).ravel()[fl.at(shape, big)]      # not symmetrised: an upper estimate, by convexity
    G2 = ((big @ c.B)**2).sum(1)
    save("tail", label, {f"beyond {q:g}": 0.5 * c.kappa * (rho[G2 > q * q]**2 / G2[G2 > q * q]).sum() for q in (12, 15, 18, 21, 24, 28)})


def main(words):
    what, *rest = words
    if what == "run":
        label = run(rest[0], float(rest[1]), float(rest[2]), rest[3], *rest[4:])
        save("scf", label, summary(label))
    elif what == "compare":
        compare(rest)
    elif what in ("levels", "tail"):
        {"levels": levels, "tail": tail}[what](*rest)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
