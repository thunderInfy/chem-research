"""Makes the certificates that check.py reads: floats, NOTHING HERE IS A PROOF, and nothing here is trusted.

    uv run python experiments/explicit/make.py MODEL M1 M2 M3 TRIAL T RHO FOLDER

At one k_0 per orbit: eigenvectors X of the Hamiltonian of rho*, correctors Y_j by conjugate gradients on (H - e_b) Y_jb = -2 (1 - P) D_j x_b,
rotated so that <Q> is diagonal, scaled and rounded to integers. A file that exists is kept, so a run that was stopped goes on where it was.
Files are written with another name and then renamed. certificate.json comes last."""
import hashlib
import json
import os
import resource
import sys
import time
import types
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
import numpy as np
import scipy.fft as sf
from scipy.sparse.linalg import LinearOperator, lobpcg

HERE = Path(__file__).resolve().parent
BITS, START = 28, 400
TOL, TOL_Y = 1e-6, 1e-5


def loader():
    """The modules of the checker, loaded as it loads them."""
    path = HERE.parent / "rhfnband" / "load.py"
    data = path.read_bytes()
    module = types.ModuleType("load")
    module.__file__ = str(path)
    exec(compile(data, str(path), "exec", dont_inherit=True), module.__dict__)
    files = tuple(x for x in module.FILES if x not in ("rhfnband/strip.py", "rhfnband/check.py")) + ("explicit/bound.py", "explicit/check.py")
    return module.Loader(files=files, read={"rhfnband/load.py": data})


def conjugate_gradients(apply, project, T, rhs, tol):
    """Columns b of (H - e_b) Y = rhs, all orthogonal to X."""
    pre = lambda r: project(r / (T[:, None] + 3))
    x, r = np.zeros_like(rhs), rhs.copy()
    z = pre(r)
    p, rz = z.copy(), (r * z).sum(0)
    for _ in range(300):
        if np.linalg.norm(r, axis=0).max() < tol:
            return x
        q = project(apply(p))
        step = rz / (p * q).sum(0)
        x += step * p
        r -= step * q
        z = pre(r)
        rz, old = (r * z).sum(0), rz
        p = z + rz / old * p
    raise RuntimeError("conjugate gradients: no convergence")


class Solver:
    """Floats, scaled units."""

    def __init__(self, model, cell, trial):
        self.model, self.cell, self.trial = model, cell, trial
        self.nW, self.W = model.crystal.primitive(model.pot.G), np.array([float(x) for x in model.pot.W]) / 2.0**44

    def columns(self, z):
        """The 4N columns as rows, floats, for the k with coordinates z."""
        crystal, N = self.model.crystal, self.model.N
        j, m, _ = crystal.point(z)
        waves, t = crystal.lattice.waves(j, m, self.trial)
        n, T = crystal.primitive(waves), t / m**2
        shape = [sf.next_fast_len(int(s + h + 1)) for s, h in zip(np.ptp(n, axis=0), abs(self.nW).max(0))]
        index = lambda x: np.ravel_multi_index(tuple((x % shape).T), shape)
        at, table = index(n), np.zeros(int(np.prod(shape)), complex)
        np.add.at(table, index(self.nW), self.W)
        W_r = (sf.fftn(table.reshape(shape))).real

        def H(x):
            """Two real columns share one complex transform: W_r is real."""
            x = x.reshape(len(n), -1)
            out = T[:, None] * x
            for i in range(0, x.shape[1], 2):
                f = np.zeros(W_r.size, complex)
                f[at] = x[:, i] if i + 1 == x.shape[1] else x[:, i] + 1j * x[:, i + 1]
                g = sf.ifftn(sf.fftn(f.reshape(shape), overwrite_x=True) * W_r, overwrite_x=True).ravel()[at]
                out[:, i] += g.real
                if i + 1 < x.shape[1]:
                    out[:, i + 1] += g.imag
            return out

        low = np.argsort(T, kind="stable")[:START]                            # start: the eigenvectors on the lowest waves
        lookup = {tuple(g): w for g, w in zip(self.nW.tolist(), self.W)}
        small = self.block(n[low], lookup)
        small[np.diag_indices(len(low))] += T[low]
        guess = np.zeros((len(n), N + 1))
        guess[low] = np.linalg.eigh(small)[1][:, :N + 1]
        op, pre = (LinearOperator((len(n),) * 2, matvec=f, matmat=f, dtype=float)
                   for f in (H, lambda x: (x.reshape(len(n), -1) / (T[:, None] + 3)).reshape(x.shape)))
        e, X = lobpcg(op, guess, M=pre, tol=TOL, maxiter=300, largest=False)
        X = np.linalg.qr(X[:, np.argsort(e)[:N]])[0]
        e, V = np.linalg.eigh(X.T @ H(X))
        X = X @ V
        K, L = crystal.kinetic(waves, t, z)
        A = np.array([[float(x) for x in row] for row in crystal.A])
        frame = np.array([[float(x) for x in row] for row in self.cell.frame])
        D = (np.array(K, float) / float(L)) @ A @ frame.T                     # K . f_j
        project = lambda y: y - X @ (X.T @ y)
        Y = [project(conjugate_gradients(lambda y: H(y) - y * e, project, T, project(-2 * D[:, j:j + 1] * X), TOL_Y)) for j in range(3)]
        Q = sum(float(mu) * y.T @ y for mu, y in zip(self.cell.mu2, Y))
        U = np.linalg.eigh(Q)[1]
        residual = np.linalg.norm(H(X) - X * e, axis=0).max()
        return np.concatenate([(x @ U).T for x in (X, *Y)]), e, residual

    @staticmethod
    def block(n, lookup):
        n = n.tolist()
        return np.array([[lookup.get((a[0] - b[0], a[1] - b[1], a[2] - b[2]), 0.0) for b in n] for a in n])


def integers(Z):
    """One scale for all columns; the entries are far below 2^31."""
    out = np.rint(Z * 2.0**BITS)
    if not np.isfinite(out).all() or abs(out).max() >= 2**31:
        raise RuntimeError("the columns do not fit into 32 bits")
    return out.astype("<i4")


def make(name, m, trial, t, rho, folder, say=print):
    load = loader()
    check, folder = load.get("explicit/check.py"), Path(folder)
    model = check.MODELS[name](Path(rho).read_bytes())
    grid, cell = check.zone.Grid(model.crystal, m), check.voronoi(model.crystal, m)
    solver, listed = Solver(model, cell, trial), []
    folder.mkdir(parents=True, exist_ok=True)
    orbits = grid.find()
    for index, (n, size) in enumerate(orbits):
        path, clock = folder / f"{index}.i4", time.process_time()
        if not path.exists():
            Z, e, residual = solver.columns(grid.z(n))
            new = path.with_suffix(".new")
            new.write_bytes(integers(Z).tobytes())
            new.replace(path)
            say(f"{index} of {len(orbits)}: n {n}, levels {e}, residual {residual:.1e}, {time.process_time() - clock:.1f} CPU s", flush=True)
        listed.append({"n": list(n), "size": size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    raw = {"format": check.FORMAT, "model": name, "grid": list(m), "trial": trial, "t": t, "orbits": listed}
    (folder / "certificate.json").write_text(json.dumps(raw, indent=1) + "\n")
    total = sum((folder / f"{i}.i4").stat().st_size for i in range(len(orbits)))
    say(f"{len(orbits)} orbits, {total / 1e6:.1f} MB; CPU of this run {time.process_time():.0f} s, peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024} MB", flush=True)
    return folder / "certificate.json"


if __name__ == "__main__":
    name, m1, m2, m3, trial, t, rho, folder = sys.argv[1:]
    make(name, (int(m1), int(m2), int(m3)), int(trial), t, rho, folder)
