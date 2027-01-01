"""Makes trial data for energy.py and join.py, in floats: nothing here is an enclosure, and nothing here is trusted by them.

    sh experiments/diamond_energy/inputs.sh 23
    uv run python experiments/diamond_energy/make_trial.py DENSITY COLUMNS.npz OUT.xz --columns 110 --degrees 12-8-6

DENSITY: a density of ../diamond_float (.npz, by the code of ../diamond_gap/make_diamond.py) or a trial file (.xz), from which the integers s are
copied. COLUMNS: a file of ../diamond_float (orthonormal columns `U` on |G| <= K). small() makes a crude case with few waves from a model density, for
the tests. A changed copy of ../gaproute_bands/make_argon.py.
"""
import argparse
import hashlib
import os
import sys
from pathlib import Path

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_name, "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import columns  # noqa: E402
import core  # noqa: E402
import diamond_model as dm  # noqa: E402
import energy  # noqa: E402
import make_diamond as md  # noqa: E402
import numpy as np  # noqa: E402
import scipy.fft as sf  # noqa: E402
from flint import ctx  # noqa: E402

fl = md.floats()
coefficients = dm.gm.program("gaproute_make", HERE.parent / "gaproute" / "make.py").coefficients
CR, UNIT = energy.CR, md.UNIT
R, H, OMEGA = float(dm.proj.R), float(dm.H), float(CR.omega)


def projectors(cart, k):
    """The two columns, rows G = cart."""
    q2 = ((cart + k)**2).sum(1)
    size = np.sqrt(16 / OMEGA) * np.pi**0.75 * R**1.5 * np.exp(-R * R * q2 / 2)
    angle = np.pi / 4 * np.rint(cart / UNIT).sum(1)
    return np.stack((size * np.cos(angle), size * np.sin(angle)), 1)


def waves(bound):
    """g, N and the Cartesian G for N <= bound."""
    g, n = core.lattice(CR, bound)
    return g, n, UNIT * (g @ columns.RECIPROCAL)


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
        p = self.u.T @ projectors(self.cart, k)
        out = self.h0 + sum(k[a] * self.h1[a] for a in range(3)) + (k @ k) * np.eye(len(self.h0)) + H * p @ p.T
        return (out + out.T) / 2


def place(wedge, x):
    """Cartesian k at the point x of the unit cube, as core.wedge_point."""
    (_, a, b, c), (u, v, w) = np.array([[float(y) for y in p] for p in wedge]), x
    return UNIT * ((u * (1 - v) * a + u * v * (1 - w) * b + u * v * w * c) @ columns.RECIPROCAL)


def frame(reduced, wedge, degrees, bands=dm.BANDS):
    """The lowest vectors at the Lobatto points, turned to those at one point inside, as a polynomial."""
    def lowest(x):
        return np.linalg.eigh(reduced.h(place(wedge, x)))[1][:, :bands]
    ref, out = lowest((0.6, 0.6, 0.5)), []
    for x in fl.cube(*[(1 + np.cos(np.arange(m + 1) * np.pi / m)) / 2 for m in degrees]):
        y = lowest(x)
        a, _, b = np.linalg.svd(y.T @ ref)
        out.append((y @ (a @ b)).T)
    c = coefficients(np.array(out).reshape(*(m + 1 for m in degrees), bands, -1))
    return np.ldexp(np.rint(np.ldexp(c, 46)), -46)


def trial(nk, density, u, degrees, log=print):
    """The arrays of a trial file. density: those of a file without columns; u: orthonormal columns in the order of core.lattice(CR, nk)."""
    ctx.prec = energy.PREC
    dm.need(np.abs(u).max() < 1.5, "the columns are not orthonormal")
    small_u = np.rint(np.ldexp(u.T, core.U_BITS)).astype(np.int64)
    stars = density["stars"]
    pot = energy.potential(dm.Trial(int(density["nq"]), stars, dm.check.unshuffle(density["s"], (len(stars),)), ""))
    g, _, cart = waves(nk)
    reduced = Reduced(g, cart, u, pot)
    data = {"crystal": np.array("diamond"), "nq": density["nq"], "stars": stars, "s": density["s"], "nk": nk, "columns": u.shape[1],
            "shift": np.zeros(u.shape[1], dtype=np.int64), "u": dm.check.shuffle(small_u)}
    for i, w in enumerate(CR.wedges):
        data[f"c{i}"] = frame(reduced, w, degrees)
        log(f"frame of wedge {i}")
    return {k: np.asarray(x) for k, x in data.items()}


def small(nk=40, nq=30, r=24, degrees=(2, 2, 1), **model):
    """A crude case: the model density of ../diamond_gap/make_diamond.py, and columns from dense eigenvectors at a few points of the wedges."""
    ctx.prec = energy.PREC
    density = md.small(nq, **model)
    pot = energy.potential(dm.Trial(nq, density["stars"], dm.check.unshuffle(density["s"], (len(density["stars"]),)), ""))
    g, _, cart = waves(nk)
    dense = Reduced(g, cart, np.eye(len(g)), pot)
    shots = [np.linalg.eigh(dense.h(place(w, x)))[1][:, :dm.BANDS] for w in CR.wedges for x in fl.cube((0.0, 0.5, 1.0), (0.0, 1.0), (0.0, 1.0))]
    u = np.linalg.svd(np.concatenate(shots, 1), full_matrices=False)[0][:, :r]
    return trial(nk, density, u, degrees, log=lambda *_: None)


def own(n, basis):
    """Integer coordinates of the float study -> those of core, by the Cartesian vector."""
    cart = np.rint(n @ basis / UNIT)
    dm.need(np.abs(n @ basis / UNIT - cart).max() < 1e-9, "the lattice of the float study is another one")
    g = np.rint(cart @ np.linalg.inv(columns.RECIPROCAL)).astype(np.int64)
    dm.need(np.array_equal(g @ columns.RECIPROCAL, cart.astype(np.int64)), "a vector outside the lattice")
    return g


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("density")
    p.add_argument("columns_file")
    p.add_argument("out")
    p.add_argument("--columns", type=int, default=110)
    p.add_argument("--degrees", default="12-8-6")
    a = p.parse_args()
    for path in (a.density, a.columns_file):
        print(path, hashlib.sha256(Path(path).read_bytes()).hexdigest())
    density = dm.check.load(a.density)[0] if a.density.endswith(".xz") else md.from_density(a.density)
    z = np.load(a.columns_file)
    (size, atoms, count), k_max = fl.DIAMOND, float(z["K"])
    basis = fl.Crystal(size, atoms, count, k_max**2 / 4, k_max**2, {fl.C: fl.C_NL}).B
    nk = int(k_max**2 / UNIT**2)
    g = core.lattice(CR, nk)[0]
    order = {tuple(x): i for i, x in enumerate(own(np.asarray(z["waves"]), basis).tolist())}
    dm.need(len(order) == len(g), "the spheres of the columns differ")
    u = z["U"][[order[tuple(x)] for x in g.tolist()], :a.columns]
    print(f"{len(g)} waves, {u.shape[1]} columns", flush=True)
    dm.check.save(a.out, trial(nk, density, u, tuple(map(int, a.degrees.split("-")))))
    t = dm.read_trial(a.out)
    print(f"{a.out}: {Path(a.out).stat().st_size} bytes, sha256 {t.sha}\ntrial density {t.digest}, nq = {t.nq}, {len(t.s)} stars")
    return 0


if __name__ == "__main__":
    sys.exit(main())
