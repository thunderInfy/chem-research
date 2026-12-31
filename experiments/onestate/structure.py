"""The same physical situation described in two ways, and the constant that all programs leave out. A test in floating point, not a proof.

    uv run python experiments/onestate/structure.py

1. `stackings`: fcc and hcp are the same close-packed layers in another order. A function whose waves do not notice a sideways shift of a layer
   sees the same potential in both. So the fcc programs and the hcp programs must give it the same energy per atom, though the units, the axes,
   the cell and the structure factor differ. No program is edited: such functions are input that each of them takes.
2. `cells`: one crystal in a primitive and in a larger cell. No program takes another cell (it is a constant in each), so this is a check of
   evaluator.py alone.
3. `constant`: what is left out at G = 0, per atom in both crystals, and what decide.py makes of it.
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as cmp  # noqa: E402

ev, ROOT = cmp.ev, cmp.ROOT
AXES = np.array([[1 / 2, -1 / 2, 0], [0, 1 / 2, -1 / 2], [2 / 3, 2 / 3, 2 / 3]])      # rows: a_1, a_2, c of hcp in units of the fcc a, on the fcc axes


def miller(q):
    """hcp indices (h, k, l) of a momentum q in units of 2 pi/a on the fcc axes: p.a_1/2 pi, p.a_2/2 pi, p.c/2 pi."""
    return np.asarray(q, float) @ AXES.T


def whole(x):
    out = np.rint(x).astype(np.int64)
    assert abs(out - x).max(initial=0) < 1e-9
    return out


# --- 1. one function in two stackings -------------------------------------------------------------------------------------------------------------

def atom_density(g2):
    """The transform of a density of 2 electrons around one atom, a smooth function of |G|^2 in bohr^-2: no program made it."""
    return 2 * np.exp(-.31 * g2) * (1 + .12 * g2)


def sigma(name, pot):
    """The sum of that density over the atoms, as the program wants it: one fraction for each of its orbits of G."""
    crystal, G = getattr(ev, name)(), np.array(pot.orbits)
    p = cmp.cartesian(crystal, G)
    values = atom_density((p**2).sum(1)) * np.cos(p @ crystal.atoms.T).sum(1)
    zero = getattr(pot, "zero", set())
    return {tuple(g): Fr(round(v * 2**60), 2**60) for g, v in zip(G.tolist(), values) if tuple(g) not in zero}


def potentials():
    """The programs' own operators with this density: that of fcc is used by fcclower and explicit, that of hcp by rhfnband and explicit."""
    out = {}
    for name in "fcc", "hcp":
        pot = cmp.model("explicit", name).pot
        out[name] = type(pot)(sigma(name, pot), g2=pot.g2, far=0)             # far = 0: without the tail, our state has nothing beyond the cutoff
    return out


def functions(name, q0, m):
    """[(z, j, m, waves, X)]: k as z for explicit and as j/m for the others, and the columns. fcc: one k-point for each parity of l, that is q0/m and
    q0/m + (1/2, 1/2, 1/2); hcp: one k-point with two columns. The coefficients are one formula of the momentum. The origin is an atom in fcc and
    midway between two layers in hcp: in hcp a factor e^(-i pi l/2), a sign once a phase common to the column is dropped."""
    crystals, C, cut, start = cmp.explicit().crystals, cmp.model("explicit", name).crystal, cmp.CUT[name], np.array(q0) / m

    def value(q):
        p = q * 2 * np.pi / ev.A_FCC
        f = np.exp(-.35 * (p**2).sum(1)) * (1 + p @ ev.E1 / 4 + (p @ ev.E2) * (p @ ev.E3) / 10)
        return np.rint(2**28 * f).astype(np.int64)

    if name == "hcp":
        z = tuple(Fr(int(x), 12 * m) for x in whole(12 * m * miller(start)))
        j, M, _ = C.point(z)
        G, _ = C.lattice.waves(j, M, cut)
        h, k, l = G.T
        v = value((G + np.array(j) / M) @ np.linalg.inv(AXES).T) * np.where(l % 4 < 2, 1, -1) * ((h - k) % 3 == 0)
        return [(z, j, M, G, np.stack([v * (l % 2 == i) for i in (0, 1)], 1))]
    out, inverse = [], crystals.inverse(C.B)
    for i in 0, 1:
        j, M = tuple(whole((start + i / 2) * 2 * m).tolist()), 2 * m
        G, _ = cmp.fcclower().kpoint.waves(j, M, cut)
        l = miller(G + i / 2)[:, 2]
        z = tuple(sum(Fr(j[a], M) * inverse[a][b] for a in range(3)) for b in range(3))
        out.append((z, j, M, G, (value(G + np.array(j) / M) * (abs(l - np.rint(l)) < 1e-9))[:, None]))
    return out


def exactly(name, pot, z, G, X):
    """2 Tr H P and 2 Tr T P in Ry by the exact integer products of explicit/check.py."""
    check, mod = cmp.explicit(), cmp.model("explicit", name)
    N, C = mod.N, mod.crystal
    j, m, _ = C.point(z)
    waves, t = C.lattice.waves(j, m, cmp.CUT[name])
    row = {tuple(g): x for g, x in zip(G.tolist(), X)}
    assert len(row) == len(waves)
    Z = np.zeros((4 * N, len(waves)), np.int64)
    Z[:N] = np.array([row[tuple(g)] for g in waves.tolist()]).T
    gram, H, T, _ = check.grams(C, pot, check.voronoi(C, (2, 2, 2)), waves, t, z, m**2, Z)
    part = lambda M: np.array([[float(M[a, b].mid()) for b in range(N)] for a in range(N)])
    return [2 * np.trace(np.linalg.solve(part(gram), part(M))) * float(pot.unit) for M in (H, T)]


def stackings(q0=(1, 0, 2), m=2):
    """{programs: (fcc, hcp)} in Ry per atom: the mean of 2 <H> over the two fcc functions, and half of 2 Tr H P in hcp."""
    pots, rows, C = potentials(), {}, cmp.model("explicit", "hcp").crystal
    state = {name: functions(name, q0, m) for name in pots}
    lower = 0.
    for _, j, M, G, X in state["fcc"]:                                        # the function of fcclower
        energy = cmp.fcclower().kpoint.residual(pots["fcc"], j, M, G, ((M * G + np.array(j))**2).sum(1), X[:, 0])[1]
        lower += float(energy) * float(pots["fcc"].unit)
    (_, j, M, G, X), = state["hcp"]
    _, _, v, y = C.block.products(pots["hcp"], C.lattice, j, M, G, X)         # and those of rhfnband
    gamma, ritz = C.block.ritz(v, y, M * M * 2**44)
    rows["fcclower: residual; rhfnband: products, ritz"] = lower, float(C.block.trace(C.block.inverse(gamma), ritz)) * float(pots["hcp"].unit)
    f = [exactly("fcc", pots["fcc"], z, G, X) for z, _, _, G, X in state["fcc"]]
    h, = [exactly("hcp", pots["hcp"], z, G, X) for z, _, _, G, X in state["hcp"]]
    rows["explicit: grams"] = (f[0][0] + f[1][0]) / 2, h[0] / 2
    rows["explicit: grams, the kinetic part"] = (f[0][1] + f[1][1]) / 2, h[1] / 2
    mine = {}
    for name in pots:                                                         # not averaged over a group: then the whole energy is the same as well
        crystal = getattr(ev, name)()
        blocks = [cmp.block(crystal, 1 / len(state[name]), j, M, G, X) for _, j, M, G, X in state[name]]
        rho = ev.density(crystal, blocks)
        p = ev.box(rho.shape) @ crystal.b
        s = (atom_density((p**2).sum(1)) * np.exp(-1j * p @ crystal.atoms.T).sum(1)).reshape(rho.shape)
        e = ev.kinetic(crystal, blocks) + ev.local(crystal, rho)
        mine[name] = [x / len(crystal.atoms) for x in (e + ev.D(crystal, s, rho), e + ev.D(crystal, rho) / 2)]
    rows["evaluator: 2 Tr H P"] = mine["fcc"][0], mine["hcp"][0]
    rows["evaluator: the whole energy of this state"] = mine["fcc"][1], mine["hcp"][1]
    return rows


# --- 2. one crystal in two cells ------------------------------------------------------------------------------------------------------------------

CELLS = {"fcc": {"2 atoms": [[1, 0, 0], [0, 1, 0], [0, 0, 2]], "hexagonal, layers ABC, 3 atoms": [[-1, 1, 0], [0, -1, 1], [1, 1, 1]],
                 "cubic, 4 atoms": [[-1, 1, 1], [1, -1, 1], [1, 1, -1]]},
         "hcp": {"4 atoms": [[1, 0, 0], [0, 1, 0], [0, 0, 2]], "6 atoms": [[2, 1, 0], [-1, 1, 0], [0, 0, 1]]}}


def cells():
    """Rows (crystal and cell, energy per atom, difference from the primitive cell). The density is carried over; in the cubic cell, which keeps
    the whole group, it is also made again from the state."""
    rows = []
    for name, (_, state) in ("fcc", cmp.run_fcclower()), ("hcp", cmp.run_nband()):
        crystal = getattr(ev, name)()
        blocks = [cmp.block(crystal, *b) for b in state.blocks]
        e, rho = ev.energy(crystal, blocks)
        atoms = len(crystal.atoms)
        rows.append((f"{name}, primitive", e["total"] / atoms, 0.))
        G, values = ev.box(rho.shape), rho.ravel()
        keep = abs(values) > 1e-15
        for what, S in CELLS[name].items():
            S = np.array(S)
            big = ev.larger(crystal, S)
            n = len(big.atoms) // atoms
            more = [(n * w, k, H @ S.T, C) for w, k, H, C in blocks]          # n times as many bands
            moved = G[keep] @ S.T
            wide = np.zeros(tuple((2 * abs(moved).max(0) + 2).tolist()), complex)
            wide[tuple(moved.T)] = n * values[keep]
            total = (ev.kinetic(big, more) + ev.local(big, wide) + ev.D(big, wide) / 2) / (n * atoms)
            rows.append((f"{name}, {what}", total, total - e["total"] / atoms))
            if what.startswith("cubic"):
                assert len(ev.group(big)) == 192                              # 48 with each of the 4 translations
                again = ev.energy(big, more)[0]["total"] / n
                rows.append((f"{name}, {what}, density made again", again, again - e["total"]))
    return rows


# --- 3. the constant ------------------------------------------------------------------------------------------------------------------------------

def constant():
    """The constant per atom in both crystals by two routes, and the two ends of decide.py in micro-Ry per atom: as it is, with the constant
    added to all four bounds, and to those of one crystal only."""
    decide = cmp.load("onestate_decide", ROOT / "fcchcp/decide.py")
    found = {name: ev.omitted(getattr(ev, name)()) for name in ("fcc", "hcp")}
    records = {place: decide.read(place, files) for place, (_, _, files) in decide.PLACES.items()}
    ions = decide.ion_balls.enclose()

    def ends(inside):
        moved = {place: SimpleNamespace(atoms=r.atoms, ends={side: x + r.atoms * Fr(found[r.crystal][0]) * (r.crystal in inside) for side, x in r.ends.items()})
                 for place, r in records.items()}
        return [float(10**6 * x) for x in decide.differences(moved, ions)]
    return found, {"as in decide.py": ends(()), "constant in both": ends(("fcc", "hcp")), "constant in fcc only": ends(("fcc",)), "constant in hcp only": ends(("hcp",))}


def main():
    worst = []
    print("one function in two stackings, Ry per atom: fcc, hcp, difference")
    for name, (x, y) in stackings().items():
        print(f"  {name:50} {x:17.12f} {y:17.12f} {x - y:9.1e}")
        worst.append(abs(x - y))
    print("one crystal in two cells, evaluator only, Ry per atom")
    for name, x, d in cells():
        print(f"  {name:50} {x:17.12f} {d:27.1e}")
        worst.append(abs(d))
    found, ends = constant()
    for name, x in found.items():
        print(f"left out at G = 0 in {name}: {1e6 * x[0]:.6f} by quadrature, {1e6 * x[1]:.6f} from a small G, micro-Ry per atom")
    for name, (low, high) in ends.items():
        print(f"  E_fcc - E_hcp, {name:22} from {low:12.6f} to {high:12.6f} micro-Ry per atom")
    worst.append(abs(found["fcc"][0] - found["hcp"][0]))
    return 0 if max(worst) < cmp.TOLERANCE else 1


if __name__ == "__main__":
    sys.exit(main())
