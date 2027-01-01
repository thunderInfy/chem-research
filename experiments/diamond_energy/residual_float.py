"""R and q of a trial file by wedge, in floats, with enough Gauss points: what energy.py should find. Nothing here is an enclosure.

    sh experiments/diamond_energy/inputs.sh 23
    uv run python experiments/diamond_energy/residual_float.py TRIAL.xz 23 inside 20x15x13 [NU]
    uv run python experiments/diamond_energy/residual_float.py TRIAL.xz 23 outside 13x10x9 [NU]

The operator is that of ../diamond_float (exact projectors, its own transforms and sums over plane waves); from the trial file come the coefficients
of the frame and the number of columns. The columns, the operator reduced to them and the part outside them are those of the float program, where the columns are
not rounded; the trial file has them rounded to 2^-34. So this is close to the residual of the frame that energy.py certifies, and not equal to it. R is
the mean of |(H - nu) U - U X|^2. `outside`: its part outside the span of the columns, for |G| <= K and beyond, which does not depend on X. `inside`:
the rest, for three choices of X: U* (H - nu) U, which energy.py takes cut and rounded; U* H U with nu = 0, which ../diamond_float takes; and the best one, S^-1 U* H U.
"""
import sys
import time

import floats
import make_trial
import numpy as np
from numpy.polynomial import chebyshev, legendre

fl = floats.diamond.fl
SHARES = np.array([3 / 8, 3 / 8, 1 / 4])


def rule(text):
    x, w = zip(*[((1 + a) / 2, b / 2) for a, b in (legendre.leggauss(int(m)) for m in text.split("x"))])
    return fl.cube(*x), np.einsum("a,b,c->abc", *w).ravel()


def main(path, k_max, part, points, nu="2.12"):
    begin, nu, (x, weight) = time.process_time(), float(nu), rule(points)
    data = make_trial.dm.check.load(path)[0]
    frames = [np.asarray(data[f"c{i}"]) for i in range(3)]
    r, n = int(data["columns"]), frames[0].shape[3]
    f = floats.diamond.frame.Columns("c-24-24-g5", float(k_max), 240, 4)
    near, u, far, rows = len(f.s.n), f.U[:, :r], f.far[:r, :r], []
    for wedge, c in zip(f.wedges, frames):
        k, density = fl.place(wedge, x)
        t, got = weight * density, []
        tables = [chebyshev.chebvander(2 * x[:, i] - 1, c.shape[i] - 1) for i in range(3)]
        for y, z in zip(k, np.einsum("pa,pb,pc,abcnr->prn", *tables, c, optimize=True)):
            if part == "outside":
                hu = f.full(y, z)
                got.append([(hu[:near]**2).sum() - ((u.T @ hu[:near])**2).sum(), (hu[near:]**2).sum() + np.trace(z.T @ far @ z)])
            else:
                hz, s = f.reduced(y, r) @ z, z.T @ z
                m = (z.T @ hz + hz.T @ z) / 2
                rest = hz - nu * z - z @ (m - nu * s), hz - z @ m, hz - z @ np.linalg.solve(s, m), s - np.eye(n)
                got.append([(a**2).sum() for a in rest])
        rows.append(t @ np.array(got) / t.sum())
    print("|G| <= K, beyond" if part == "outside" else "X of energy.py, X = M with nu = 0, best X, q")
    for name, row in [*((f"wedge {i}", row) for i, row in enumerate(rows)), ("mean", SHARES @ np.array(rows))]:
        print(name, *[f"{v:.4e}" for v in row])
    print(f"{time.process_time() - begin:.0f} s CPU")


if __name__ == "__main__":
    main(*sys.argv[1:])
