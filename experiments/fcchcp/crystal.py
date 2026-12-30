# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""fcc and hcp helium in floats, in cells that share one in-plane k-mesh. NOTHING HERE IS A PROOF.

    uv run experiments/fcchcp/crystal.py hcp 6 6 6 300      # cell, k-mesh, cutoff in Ry
    uv run experiments/fcchcp/crystal.py fcc3 6 6 4 300     # fcc in the hexagonal cell, layers ABC

Cells: `hcp` (layers AB, 2 atoms), `fcc3` (layers ABC, 3 atoms), `fcc1` (primitive fcc). All have nearest-neighbour
distance 7.4/sqrt 2 bohr. Meshes contain Gamma; hcp (m, m, 3j) and fcc3 (m, m, 2j) have the same spacing along c.

For the density rho* that enters the potential, with rho_out the density of the lowest N levels on the mesh,
    E_low = 2 mean(sum of levels) - D(rho*, rho*)/2  <=  E_mesh  <=  E_low + D(rho_out - rho*)/2,
so the last term (`miss`) bounds what an unfinished self-consistency costs. Everything per atom, electronic part only
(2 Tr A - D/2, V_0 = 0), in Ry. Densities are kept in cache/ and a stopped run goes on from there.
"""

import importlib.util
import json
import os
import resource
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


screen = load("rhfscreen_estimate", HERE.parent / "rhfscreen" / "estimate.py")
import numpy as np
import scipy.fft as sf
from scipy.sparse.linalg import LinearOperator, lobpcg

A_FCC = 7.4
NN = A_FCC / 2**0.5
LAYER = (2 / 3) ** 0.5 * NN
PLANE = NN * np.array([[1, 0, 0], [-1 / 2, 3**0.5 / 2, 0]])
# primitive fcc vectors in the hexagonal cell: A -> B -> C is the shift (1/3, 2/3) per layer
P = np.array([[1, 2, 1], [-2, -1, 1], [1, -1, 1]]) / 3


def hexagonal(layers, sites):
    A = np.vstack([PLANE, [0, 0, layers * LAYER]])
    return A, [(screen.HE, np.array(x, float)) for x in sites], layers


CELLS = {
    "hcp": lambda: screen.CRYSTALS["he-hcp"](),
    "fcc3": lambda: hexagonal(3, [(0, 0, 0), (1 / 3, 2 / 3, 1 / 3), (2 / 3, 1 / 3, 2 / 3)]),
    "fcc1": lambda: screen.CRYSTALS["he-fcc"](),
}


def folded(k):
    """The three k of the primitive cell (fractional) that a k of the `fcc3` cell stands for."""
    return [tuple(P @ (np.array(k) + [0, 0, j])) for j in range(3)]


class Cell(screen.Crystal):
    """`Crystal` of ../rhfscreen with two real columns per complex transform."""

    def __init__(self, name, ecut):
        super().__init__(*CELLS[name](), ecut)
        self.name = name

    def levels_at(self, k, W_r, start=None, tol=1e-6, extra=1):
        """The lowest N + extra levels of |k+G|^2 + W; the vectors; the largest residual norm of the first N."""
        G, T = self.ball(self.ecut, k)
        at, size = self.index(G), self.N + extra
        box = np.empty(self.shape, complex)

        def apply(X):
            X = X.reshape(len(G), -1)
            out = T[:, None] * X
            for j in range(0, X.shape[1], 2):
                pair = X[:, j : j + 2]
                box[...] = 0
                box.ravel()[at] = pair[:, 0] + (1j * pair[:, 1] if pair.shape[1] == 2 else 0)
                y = sf.ifftn(sf.fftn(box) * W_r, overwrite_x=True).ravel()[at]
                out[:, j] += y.real
                if pair.shape[1] == 2:
                    out[:, j + 1] += y.imag
            return out

        def pre(X):
            return X.reshape(len(G), -1) / (T[:, None] + 3)

        op = LinearOperator((len(G),) * 2, matvec=apply, matmat=apply, dtype=float)
        M = LinearOperator((len(G),) * 2, matvec=pre, matmat=pre, dtype=float)
        if start is None or start.shape != (len(G), size):
            start = np.random.default_rng(1).normal(size=(len(G), size)) / (1 + T[:, None]) ** 2
            start[:size, :size] += np.eye(size)
        for _ in range(4):
            e, start = lobpcg(op, start, M=M, tol=tol, maxiter=60, largest=False)
            order = np.argsort(e)
            e, start = e[order], start[:, order]
            low = start[:, : self.N]
            residual = float(np.linalg.norm(apply(low) - low * e[: self.N], axis=0).max())
            if residual < 3 * tol:
                break
        return G, e, start, residual

    def rho_of(self, G, U):
        """2 sum |psi|^2 in real space, before symmetrising. For real coefficients the cross term of psi_1 + i psi_2 is odd
        under inversion and `symmetrise` removes it."""
        total, at = np.zeros(self.shape), self.index(G)
        for j in range(0, self.N, 2):
            f = np.zeros(self.G2.size, complex)
            f[at] = U[:, j]
            if j + 1 < self.N:
                f[at] += 1j * U[:, j + 1]
            total += 2 * abs(sf.fftn(f.reshape(self.shape), overwrite_x=True)) ** 2
        return total


def path(name, shape, ecut):
    return HERE.parents[1] / "cache" / f"fcchcp-{name}-{'x'.join(map(str, shape))}-{ecut}.npz"


def start_density(c, name, shape, ecut):
    """The density of the finest finished run of this cell, same cutoff first."""
    found = []
    for p in path(name, shape, ecut).parent.glob(f"fcchcp-{name}-*.npz"):
        mesh, cut = p.stem.split("-")[2:4]
        found.append((int(cut) == ecut, np.prod([int(x) for x in mesh.split("x")]), p))
    if not found:
        return "atoms"
    p = max(found)[2]
    z = np.load(p)
    c.rho = np.zeros(c.shape)
    keep = (z["n"] @ c.B) ** 2
    keep = keep.sum(1) <= c.rho_cut
    c.rho.ravel()[c.index(z["n"][keep])] = z["rho"][keep]
    c.crop()
    return p.stem


def anderson(c, history, mix):
    """The next density from the last (rho, rho_out - rho) pairs: least residual in the Coulomb norm."""
    rho, diff = history[-1]
    if len(history) > 1:
        dr, dd = ([x[i] - y[i] for x, y in zip(history[1:], history)] for i in (0, 1))
        gram = np.array([[(x * y * c.inv).sum() for y in dd] for x in dd])
        g = np.linalg.lstsq(gram, np.array([(x * diff * c.inv).sum() for x in dd]), rcond=1e-12)[0]
        rho = rho - sum(a * x for a, x in zip(g, dr))
        diff = diff - sum(a * x for a, x in zip(g, dd))
    return rho + mix * diff


def run(name, shape, ecut, tol=1e-9, mix=0.7):
    clock = time.process_time()
    c = Cell(name, ecut)
    source = start_density(c, name, shape, ecut)
    ks, sizes = screen.grid(c.ops, shape)
    weight, U, history = sizes / sizes.sum(), [None] * len(ks), []
    print(name, shape, ecut, "Ry:", len(c.ops), "operations,", len(ks), "orbits, box", c.shape, "from", source, flush=True)
    for step in range(30):
        W_r, new, level = c.real_space(c.W), np.zeros(c.shape), 0.0
        gap, top, worst = np.inf, -np.inf, 0.0
        for i, k in enumerate(ks):
            G, e, U[i], residual = c.levels_at(k, W_r, U[i], 1e-6)
            new += weight[i] * c.rho_of(G, U[i])
            level += weight[i] * e[: c.N].sum()
            gap, top, worst = min(gap, e[c.N]), max(top, e[c.N - 1]), max(worst, residual)
        new = np.where(c.G2 <= c.rho_cut, c.symmetrise(sf.ifftn(new).real), 0)
        diff = new - c.rho
        diff[0, 0, 0] = 0
        miss = 0.5 * c.dual2(diff) / c.N
        low = (2 * level - 0.5 * c.dual2(c.rho)) / c.N
        print(f"  step {step}: E_low {low:.11f}  miss {miss:.1e}  residual {worst:.1e}  CPU {time.process_time() - clock:.0f} s", flush=True)
        if miss < tol:
            break
        history = [*history[-4:], (c.rho, diff)]
        c.rho = anderson(c, history, mix)
        c.crop()
        n = c.ball(c.rho_cut)[0]
        path(name, shape, ecut).parent.mkdir(exist_ok=True)
        np.savez(path(name, shape, ecut), n=n, rho=c.rho.ravel()[c.index(n)])
    else:
        raise RuntimeError("the density did not converge")
    n = c.ball(c.rho_cut)[0]
    np.savez(path(name, shape, ecut), n=n, rho=c.rho.ravel()[c.index(n)])
    record = {
        "cell": name, "mesh": list(shape), "ecut_Ry": ecut, "orbits": len(ks), "E_low_Ry_per_atom": low, "miss_Ry_per_atom": miss,
        "largest_residual": worst, "top_Ry": top, "next_Ry": gap, "steps": step + 1, "start": source,
        "cpu_s": round(time.process_time() - clock, 1), "peak_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024,
    }
    out = HERE / "results" / "crystal.json"
    out.parent.mkdir(exist_ok=True)
    table = json.loads(out.read_text()) if out.exists() else {}
    table[f"{name} {'x'.join(map(str, shape))} {ecut}"] = record
    out.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    return record


if __name__ == "__main__":
    os.nice(10)
    for job in " ".join(sys.argv[1:]).split(","):
        name, *numbers = job.split()
        *shape, ecut = map(int, numbers)
        print(run(name, tuple(shape), ecut)["E_low_Ry_per_atom"], flush=True)
