"""Makes the trial file of diamond from a float density. Floats: nothing here is an enclosure, and nothing here is trusted by diamond_gap.py.

    uv run python experiments/diamond_gap/make_diamond.py DENSITY.npz OUT.xz

DENSITY.npz is a state of the float study ../diamond_float (`rho` on its grid; its name c-K-Q-GRID.npz has the cut |G| <= Q of the density). The
fields of the energy half are written empty. small() is a model density with few stars, for the tests.
"""
import argparse
import hashlib
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import diamond_model as dm  # noqa: E402

import numpy as np  # noqa: E402

UNIT = float(dm.unit().mid())


def floats():
    """The float program of the general note, which has the crystal of the float study."""
    spec = importlib.util.spec_from_file_location("gaproute_general_floats", HERE.parent / "gaproute_general" / "floats.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def trial(nq, values):
    """The arrays of a trial file with the float values (electrons) at the representatives, and no columns."""
    stars = dm.representatives(nq)
    s = np.rint(np.ldexp(np.asarray(values, float), dm.RHO_BITS)).astype(np.int64)
    empty = np.zeros((1, 1, 1, dm.BANDS, 0))
    data = {"crystal": np.array("diamond"), "nq": nq, "nk": 0, "columns": 0, "stars": stars, "s": dm.check.shuffle(s),
            "shift": np.zeros(0, np.int64), "u": dm.check.shuffle(np.zeros((0, 0), np.int64)), "c0": empty, "c1": empty, "c2": empty}
    return {k: np.asarray(x) for k, x in data.items()}


def small(nq=30, atom=0.9, bond=0.8, share=0.4):
    """A model density: Gaussians on the two atoms and on the middles of the four bonds of the cell, 8 electrons. The phases are those of these
    places, not the sign rule. It is not 0 on the star of 222."""
    m = dm.representatives(nq)
    q2 = UNIT**2 * (m * m).sum(1)
    atoms = 2 * np.cos(np.pi * m.sum(1) / 4)
    bonds = 1 + sum(np.cos(np.pi * (m[:, i] + m[:, j]) / 2) for i, j in ((1, 2), (0, 2), (0, 1)))
    values = 8 * ((1 - share) * atoms / 2 * np.exp(-q2 * atom**2 / 2) + share * bonds / 4 * np.exp(-q2 * bond**2 / 2))
    return trial(nq, np.where(dm.killed(m), 0, values))


def from_density(path, log=print):
    path = Path(path)
    fl, reach = floats(), float(path.stem.split("-")[2])                     # c-24-24-g5.npz: |G| <= 24
    (A, atoms, N), rho = fl.DIAMOND, np.load(path)["rho"]
    c = fl.Crystal(A, atoms, N, reach**2 / 4, reach**2, {fl.C: fl.C_NL})
    need = dm.need
    need(c.shape == rho.shape, "the grid of the density is not that of its name")
    n = c.ball(reach**2)[0]
    cart = n @ c.B / UNIT
    m = np.rint(cart).astype(np.int64)
    need(np.abs(cart - m).max() < 1e-9, "the lattice of the float study is another one")
    nq = int(reach**2 / UNIT**2)
    need(len(m) == len(dm.lattice(nq)), "the two spheres differ")
    where, names = dm.gm.stars(m)
    raw = rho.ravel()[c.index(n)] * dm.sign(m)                               # equal on each star if the sign rule is right
    mean = np.bincount(where, raw.real) / np.bincount(where)
    dead = dm.killed(names)
    log(f"{len(m)} coefficients in {len(names)} stars, rho(0) = {mean[(names == 0).all(1)][0]:.12f}; largest imaginary part {np.abs(raw.imag).max():.1e}, "
        f"difference inside a star after the sign rule {np.abs(raw - mean[where]).max():.1e}, value on the {dead.sum()} stars set to 0 "
        f"{np.abs(mean[dead]).max():.1e}; value at 222: {mean[(names == 2).all(1)][0]:.6f}")
    table = {tuple(x): 0.0 if k else y for x, y, k in zip(names.tolist(), mean.tolist(), dead, strict=True)}
    return trial(nq, [table[tuple(x)] for x in dm.representatives(nq).tolist()])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("density")
    p.add_argument("out")
    a = p.parse_args()
    print(Path(a.density).name, hashlib.sha256(Path(a.density).read_bytes()).hexdigest())
    dm.check.save(a.out, from_density(a.density))
    t = dm.read_trial(a.out)
    print(f"{a.out}: {Path(a.out).stat().st_size} bytes, sha256 {t.sha}\ntrial density {t.digest}, nq = {t.nq}, {len(t.s)} stars")
    return 0


if __name__ == "__main__":
    sys.exit(main())
