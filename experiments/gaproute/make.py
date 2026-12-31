"""Makes a certificate for check.py. Not trusted: floats throughout; the checker proves whatever interval the numbers give.

    uv run experiments/gaproute/make.py fcc BLIND_DIR OUT.xz --radius 37 --columns 46 --degrees 10 8 6 [--cache grams.npz]

BLIND_DIR holds the solution of the blind run in floats: {f,h}3.npz (g, rho: self-consistent density), {f,h}basis.npy (orthonormal
columns on |G| < 39, a prefix of which is a good smaller basis) and {f,h}C.npy (the mean of c c* over the zone in that basis; its
diagonal says how many bits a column deserves). These files are large (54 and 208 MB) and not in the repo.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check  # noqa: E402
import core  # noqa: E402
import numpy as np  # noqa: E402


def blind_order(cr, radius, extra):
    """The g of the blind run's basis rows: a box in C order, |G|^2 < radius^2 + 1e-8."""
    kappa = float(cr.kappa.mid())
    g, _ = core.lattice(cr, int((radius + 1)**2 / kappa))
    g = g[np.lexsort((g[:, 2], g[:, 1], g[:, 0]))]
    x = kappa * np.einsum("ij,jk,ik->i", g, cr.m, g)
    return g[x < radius**2 + extra]


def lobatto(m):
    return np.cos(np.arange(m + 1) * np.pi / m)


def coefficients(y):
    """Chebyshev coefficients from values at the Lobatto points in the first three directions."""
    for axis in range(3):
        n = y.shape[axis] - 1
        half = np.ones(n + 1)
        half[[0, -1]] = 0.5
        i = np.arange(n + 1)
        t = 2 / n * np.outer(half, half) * np.cos(np.pi * np.outer(i, i) / n)
        y = np.moveaxis(np.tensordot(t, y, (1, axis)), 0, axis)
    return y


def frame(cr, wedge, degrees, k0, a, s):
    """The lowest vectors at the Lobatto points, turned to the frame at the middle, as a polynomial."""
    kappa, metric, n = float(cr.kappa.mid()), cr.m.astype(float), cr.atoms
    w = np.array([[float(x) for x in p] for p in wedge])
    low = np.linalg.inv(np.linalg.cholesky(s))

    def solve(t):
        u, v, q = (1 + np.array(t)) / 2
        if cr.top is None:
            xi = u * ((1 - v) * w[1] + v * ((1 - q) * w[2] + q * w[3]))
        else:
            xi = u * ((1 - v) * w[1] + v * w[2]) + q * np.array([float(x) for x in cr.top])
        z = 2 * kappa * xi @ metric
        h = k0 + sum(z[i] * a[i] for i in range(3))
        return (low.T @ np.linalg.eigh(low @ ((h + h.T) / 2) @ low.T)[1][:, :n]).T
    ref = solve((0, 0, 0))
    out = []
    for t in np.stack(np.meshgrid(*[lobatto(m) for m in degrees], indexing="ij"), -1).reshape(-1, 3):
        x = solve(t)
        p, _, q = np.linalg.svd(ref @ s @ x.T)
        out.append(p @ q @ x)
    c = coefficients(np.array(out).reshape(*(m + 1 for m in degrees), n, -1))
    return np.ldexp(np.rint(np.ldexp(c, 46)), -46)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("crystal", choices=core.CRYSTALS)
    p.add_argument("blind", type=Path)
    p.add_argument("out")
    p.add_argument("--radius", type=float, default=28)
    p.add_argument("--cutoff", type=float, default=40, help="v and s are kept for |G| <= cutoff")
    p.add_argument("--hartree", type=int, default=1, help="2 makes the frame for a wrong Hartree factor; for the tests")
    p.add_argument("--columns", type=int, required=True)
    p.add_argument("--degrees", type=int, nargs=3, required=True)
    p.add_argument("--noise", type=float, default=3e-10, help="what the rounding of the columns may add to R, about")
    p.add_argument("--cache")
    x = p.parse_args()
    cr, c = core.CRYSTALS[x.crystal], x.crystal[0]
    kappa = float(cr.kappa.mid())
    nk, nq = int(x.radius**2 / kappa), int(x.cutoff**2 / kappa)
    # the density, one value for each star
    d = np.load(x.blind / f"{c}3.npz")
    gq, _ = core.lattice(cr, nq)
    gq = gq[1:]
    box = core.Box(np.maximum(np.abs(gq).max(0), np.abs(d["g"]).max(0)))
    rho = np.zeros(int(np.prod(box.shape)))
    rho[box.index(d["g"])] = d["rho"]
    place = np.zeros(len(rho), dtype=np.int64)
    place[box.index(gq)] = np.arange(len(gq))
    first = np.min([place[box.index(gq @ t)] for t in core.group(cr)], axis=0)
    stars = rho[box.index(gq[first == np.arange(len(gq))])]
    stars = np.rint(np.ldexp(np.where(np.abs(stars) < 1e-15, 0, stars), core.V_BITS)).astype(np.int64)
    # the columns, cut to the smaller sphere and made orthonormal again
    rows = blind_order(cr, 39, 1e-8)
    basis = np.load(x.blind / f"{c}basis.npy", mmap_mode="r")
    assert basis.shape[1] == len(rows)
    g, n = core.lattice(cr, nk)
    box = core.Box(np.abs(rows).max(0))
    place = np.zeros(int(np.prod(box.shape)), dtype=np.int64)
    place[box.index(rows)] = np.arange(len(rows))
    cut = np.array(basis[:x.columns])[:, place[box.index(g)]]
    q, _ = np.linalg.qr(cut.T)
    # an error e of column j adds |G|^4 e^2 C_jj to R: bits by that weight
    weight = np.diag(np.load(x.blind / f"{c}C.npy"))[:x.columns] * ((kappa * n)**2).sum() / 12 * x.columns / x.noise
    bits = np.clip(np.ceil(np.log2(weight) / 2), 12, core.U_BITS).astype(np.int64)
    shift = core.U_BITS - bits
    small = np.rint(np.ldexp(q.T, bits[:, None])).astype(np.int64)
    u = small << shift[:, None]
    if x.cache and Path(x.cache).exists():
        z = np.load(x.cache)
        k0, a, s = z["k0"], z["a"], z["s"]
    else:
        pot = core.potential(cr, nq, stars, x.hartree)
        gr = core.grams(cr, pot, g, n, u, log=check.log)

        def floats(m):
            return np.array([float(y.mid()) for y in m.entries()]).reshape(m.nrows(), -1)
        k0, a, s = floats(gr.k0), np.array([floats(m) for m in gr.a]), floats(gr.s)
        if x.cache:
            np.savez(x.cache, k0=k0, a=a, s=s)
    data = {"crystal": np.array(cr.name), "nk": nk, "nq": nq, "columns": len(u), "beta1024": 51, "s": check.shuffle(stars), "shift": shift, "u": check.shuffle(small)}
    for i, w in enumerate(cr.wedges):
        data[f"c{i}"] = frame(cr, w, x.degrees, k0, a, s)
        check.log(f"wedge {i}")
    check.save(x.out, data)
    check.log(f"{x.out}: {Path(x.out).stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
