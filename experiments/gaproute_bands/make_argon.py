"""Makes trial data for energy.py, in floats: nothing here is an enclosure, and nothing here is trusted by energy.py.

    uv run experiments/gaproute_bands/make_argon.py DENSITY.npz COLUMNS.npz OUT.xz --columns 80 --degrees 8-6-4

DENSITY and COLUMNS are files of the float study of argon (density `rho` on its grid; orthonormal columns `U` on |G| <= K). small() makes a
crude case with few waves from a model density, for the tests.
"""
import argparse
import hashlib
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import check as helium  # noqa: E402
import core  # noqa: E402
import energy  # noqa: E402
import numpy as np  # noqa: E402
import scipy.fft as sf  # noqa: E402
import taylor  # noqa: E402
from flint import ctx  # noqa: E402

_spec = importlib.util.spec_from_file_location("gaproute_general_floats", HERE.parent / "gaproute_general" / "floats.py")
fl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fl)
nl = fl.nl
AR = energy.AR
UNIT = 2 * np.pi / float(energy.A)
OMEGA = float(AR.omega)
CHANNELS = nl.CRYSTALS["ar"][1]
CHANNELS = CHANNELS[next(iter(CHANNELS))]


def projectors(q):
    """The five columns and h (Ry) at the Cartesian vectors q, by the older float program."""
    return nl.projectors(CHANNELS, q, OMEGA)


def waves(bound):
    """g, N and the Cartesian G for N <= bound."""
    g, n = core.lattice(AR, bound)
    return g, n, UNIT * (g @ taylor.RECIPROCAL)


def convolve(g, u, target, g_v, v):
    """sum_G' v(G - G') u(G') at the rows target; u: rows of g by columns."""
    reach = np.abs(g).max(0) + np.maximum(np.abs(g_v).max(0), np.abs(target).max(0)) + 1
    shape = [sf.next_fast_len(int(2 * x + 1), real=True) for x in reach]

    def grid(x, f):
        out = np.zeros(shape)
        out[tuple((x % shape).T)] = f
        return sf.rfftn(out)
    fv = grid(g_v, v)
    return np.stack([sf.irfftn(grid(g, u[:, j]) * fv, shape)[tuple((target % shape).T)] for j in range(u.shape[1])], 1)


class Reduced:
    """H(k) in the span of the columns u (rows: waves g, orthonormal)."""

    def __init__(self, g, cart, u, pot):
        self.cart, self.u = cart, u
        self.v = np.ldexp(pot.v.astype(float), -core.V_BITS)
        self.h0 = u.T @ (convolve(g, u, g, pot.g, self.v) + (cart**2).sum(1)[:, None] * u)
        self.h1 = [2 * u.T @ (cart[:, a, None] * u) for a in range(3)]

    def h(self, k):
        p, h = projectors(self.cart + k)
        p = self.u.T @ p
        out = self.h0 + sum(k[a] * self.h1[a] for a in range(3)) + (k @ k) * np.eye(len(self.h0)) + p @ h @ p.T
        return (out + out.T) / 2


def place(wedge, x):
    """Cartesian k at the point x of the unit cube, as core.wedge_point."""
    (_, a, b, c), (u, v, w) = [np.array([[float(y) for y in p] for p in wedge])][0], x
    return UNIT * ((u * (1 - v) * a + u * v * (1 - w) * b + u * v * w * c) @ taylor.RECIPROCAL)


def frame(reduced, wedge, degrees, bands=4):
    """The lowest vectors at the Lobatto points, turned to those at one point inside, as a polynomial."""
    def lowest(x):
        return np.linalg.eigh(reduced.h(place(wedge, x)))[1][:, :bands]
    ref, out = lowest((0.6, 0.6, 0.5)), []
    for x in fl.cube(*[(1 + np.cos(np.arange(m + 1) * np.pi / m)) / 2 for m in degrees]):
        y = lowest(x)
        a, _, b = np.linalg.svd(y.T @ ref)
        out.append((y @ (a @ b)).T)
    spec = importlib.util.spec_from_file_location("gaproute_make", HERE.parent / "gaproute" / "make.py")
    make = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(make)
    c = make.coefficients(np.array(out).reshape(*(m + 1 for m in degrees), bands, -1))
    return np.ldexp(np.rint(np.ldexp(c, 46)), -46)


def representatives(bound):
    """The rows of core.lattice (without 0) that stand for their star, in the order of core.potential."""
    g = core.lattice(AR, bound)[0][1:]
    box = core.Box.of(g)
    place_ = box.fill(g, np.arange(len(g))).ravel()
    first = np.min([place_[box.index(g @ t)] for t in core.group(AR)], axis=0)
    return np.flatnonzero(first == np.arange(len(g)))


def trial(nk, nq, stars, u, degrees, log=print):
    """The arrays of a trial file. stars: integers times 2^-V_BITS; u: orthonormal columns in the order of core.lattice(AR, nk)."""
    ctx.prec = energy.PREC
    weight = np.abs(u).max(0)
    # integers of at most U_BITS bits: 2^-(U_BITS+1) on each entry
    bits = np.full(u.shape[1], core.U_BITS)
    assert weight.max() < 1.5
    small = np.rint(np.ldexp(u.T, bits[:, None])).astype(np.int64)
    pot = energy.potential(AR, energy.ARGON, nq, stars)
    g, _, cart = waves(nk)
    reduced = Reduced(g, cart, u, pot)
    data = {"crystal": np.array("ar"), "nk": nk, "nq": nq, "columns": u.shape[1], "s": helium.shuffle(stars),
            "shift": np.zeros(u.shape[1], dtype=np.int64), "u": helium.shuffle(small)}
    for i, w in enumerate(AR.wedges):
        data[f"c{i}"] = frame(reduced, w, degrees)
        log(f"frame of wedge {i}")
    return {k: np.asarray(x) for k, x in data.items()}


def small(nk=40, nq=30, r=24, degrees=(2, 2, 1), width=0.9):
    """A crude case: a Gaussian density of 8 electrons, and columns from dense eigenvectors at a few points of the wedges."""
    ctx.prec = energy.PREC
    g_v, n_v, cart_v = waves(nq)
    reps = representatives(nq)
    stars = np.rint(np.ldexp(8 * np.exp(-(cart_v[1:][reps]**2).sum(1) * width**2 / 2), core.V_BITS)).astype(np.int64)
    pot = energy.potential(AR, energy.ARGON, nq, stars)
    g, _, cart = waves(nk)
    dense = Reduced(g, cart, np.eye(len(g)), pot)
    shots = []
    for w in AR.wedges:
        for x in fl.cube((0.0, 0.5, 1.0), (0.0, 1.0), (0.0, 1.0)):
            shots.append(np.linalg.eigh(dense.h(place(w, x)))[1][:, :4])
    u = np.linalg.svd(np.concatenate(shots, 1), full_matrices=False)[0][:, :r]
    return trial(nk, nq, stars, u, degrees, log=lambda *_: None)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("density")
    p.add_argument("columns_file")
    p.add_argument("out")
    p.add_argument("--columns", type=int, default=80)
    p.add_argument("--degrees", default="8-6-4")
    args = p.parse_args()
    for path in (args.density, args.columns_file):
        print(path, hashlib.sha256(Path(path).read_bytes()).hexdigest())
    rho, z = np.load(args.density)["rho"], np.load(args.columns_file)
    reach = float(args.density.split("-")[-2])                       # ar-21-21-8.npz: |G| <= 21
    make, table = nl.CRYSTALS["ar"]
    c = fl.Crystal(*make(), reach**2 / 4, reach**2, table)
    assert c.shape == rho.shape

    def own(n):
        """Integer coordinates of the float study -> those of core, by the Cartesian vector."""
        cart = np.rint(n @ c.B / UNIT)
        assert np.abs(n @ c.B / UNIT - cart).max() < 1e-9
        g = np.rint(cart @ np.linalg.inv(taylor.RECIPROCAL)).astype(np.int64)
        assert np.array_equal(g @ taylor.RECIPROCAL, cart.astype(np.int64))
        return g
    nq = int(reach**2 / UNIT**2)
    g_q = core.lattice(AR, nq)[0]
    values = {tuple(a): b for a, b in zip(own(c.ball(reach**2)[0]).tolist(), rho.ravel()[c.index(c.ball(reach**2)[0])], strict=True)}
    assert len(values) == len(g_q)
    stars = np.rint(np.ldexp([values[tuple(x)] for x in g_q[1:][representatives(nq)].tolist()], core.V_BITS)).astype(np.int64)
    k_max = float(z["K"])
    nk = int(k_max**2 / UNIT**2)
    g_k = core.lattice(AR, nk)[0]
    n = np.asarray(z["waves"])
    order = {tuple(x): i for i, x in enumerate(own(n).tolist())}
    u = z["U"][[order[tuple(x)] for x in g_k.tolist()], :args.columns]
    print(f"{len(g_q)} coefficients of the density, {len(g_k)} waves, {u.shape[1]} columns, rho(0) = {values[0, 0, 0]}")
    helium.save(args.out, trial(nk, nq, stars, u, tuple(map(int, args.degrees.split("-")))))
    print(args.out, hashlib.sha256(Path(args.out).read_bytes()).hexdigest())
    return 0


if __name__ == "__main__":
    sys.exit(main())
