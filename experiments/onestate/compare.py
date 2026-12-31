"""One explicit state in the four crystal programs, term by term against evaluator.py. A test in floating point, not a proof.

    uv run python experiments/onestate/compare.py
    uv run python experiments/onestate/compare.py real        the evaluator alone: Fourier sums against real space

The programs are called, not copied, and not edited: the functions below are those of the certified runs. Exit code 0: all agree within TOLERANCE.
"""
import copy
import importlib.util
import sys
from fractions import Fraction as Fr
from functools import cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TOLERANCE = 1e-9                                                              # Ry per atom
CUT = {"fcc": 60, "hcp": 30}                                                  # both 43.256 Ry: the two units differ by a factor 2
CERTIFICATE = {"fcc": ROOT / "rhfpsp/certificates/helium-40.json", "hcp": ROOT / "rhfhcp/rho.json"}
FCC_LOWER = ROOT / "fcclower/certificates/helium-26.json"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ev = load("onestate_evaluator", HERE / "evaluator.py")


@cache
def explicit():
    check = load("onestate_explicit_make", ROOT / "explicit/make.py").loader().get("explicit/check.py")
    check.ctx.prec = check.core.PREC
    return check


@cache
def nband():
    return load("onestate_nband_load", ROOT / "rhfnband/load.py").Loader().get("check")


@cache
def fcclower():
    return load("onestate_fcclower", ROOT / "fcclower/check.py")


@cache
def model(program, name):
    data = CERTIFICATE[name].read_bytes()
    if program == "rhfnband":
        return nband().helium_hcp(data)
    return (explicit().helium_fcc if name == "fcc" else explicit().helium_hcp)(data)


# --- from the coordinates of the programs to ours -------------------------------------------------------------------------------------------------

def cartesian(crystal, triples):
    """fcc programs: triples in units of 2 pi/a. hcp programs: Miller indices."""
    x = np.asarray(triples, float)
    return x * (2 * np.pi / ev.A_FCC) if len(crystal.atoms) == 1 else x @ crystal.b


def right(crystal):
    """Labels and symmetry are read with the unchanged crystal, also when mutations.py puts a wrong length or atom into `crystal`."""
    return getattr(ev, crystal.name)()


def indices(crystal, triples):
    """Integer coordinates on our b."""
    x = cartesian(right(crystal), triples) @ right(crystal).a.T / (2 * np.pi)
    out = np.rint(x).astype(int)
    assert abs(x - out).max(initial=0) < 1e-9
    return out


def integers(crystal, k, G):
    """The state as the programs get it: the formula, its bands made orthonormal, rounded to 2^-28. `explicit` leaves the overlap of two columns
    out of its density and bounds it (`rest`); with the bare formula, not orthogonal in hcp, its upper bound is 2.3e-4 Ry per atom higher."""
    return np.rint(2**28 * ev.orthonormal(ev.formula(crystal, k + cartesian(crystal, G)))).astype(np.int64)


def block(crystal, weight, j, m, G, X):
    k = cartesian(right(crystal), np.array(j) / m) @ right(crystal).a.T / (2 * np.pi) @ crystal.b
    return weight, k, indices(crystal, G), ev.orthonormal(X)


def full(crystal, orbits, values, shape):
    """The function with one value per orbit, on all G, by OUR group."""
    rho = np.zeros(shape, complex)
    G = indices(crystal, np.array(orbits))
    M = np.array([M for M, _ in ev.group(right(crystal))])
    for g, v in zip(G, values):
        rho[tuple(g)] = float(v) * len(np.unique(g @ M, axis=0))
    return ev.symmetrised(right(crystal), rho)


def pad(rho, shape):
    out, G = np.zeros(shape, complex), ev.box(rho.shape)
    keep = (2 * abs(G) < np.array(shape)).all(1)
    assert abs(rho.ravel()[~keep]).max(initial=0) < 1e-12
    out[tuple(G[keep].T)] = rho.ravel()[keep]
    return out


# --- what the programs make of the state ------------------------------------------------------------------------------------------------------------
# Each function returns (rows, state): rows of (quantity, value of the program in Ry per cell, key in `ours`), state for `ours`.

def table_of(pot, orbits, rho):
    return SimpleNamespace(pot=pot, G=pot.G, W=pot.W * 2.**-44 * float(pot.unit), orbits=orbits, sigma=[float(x) for x in rho])


@cache
def run_explicit(name):
    """experiments/explicit: U_fcc and U_hcp of decide.py. Its state here: the same periodic functions in the whole cell of a grid point (Y = 0)."""
    check, mod, crystal = explicit(), model("explicit", name), getattr(ev, name)()
    zone, C = check.zone, mod.crystal
    grid, cell, cutoff = zone.Grid(C, (2, 2, 2)), check.voronoi(C, (2, 2, 2)), zone.Cutoff(C, mod.pot.g2, mod.rho)
    orbits = grid.orbits(grid.find())
    rows, blocks = [], []
    for at, size in orbits:
        j, m, _ = C.point(grid.z(at))
        waves, _ = C.lattice.waves(j, m, CUT[name])
        X = integers(crystal, cartesian(crystal, np.array(j) / m), waves)
        blocks.append((size / grid.total, j, m, waves, X))
        Z = np.concatenate([X.T, np.zeros((3 * mod.N, len(waves)), np.int64)])
        rows.append(check.one_orbit(mod, cell, grid, cutoff, at, Z, CUT[name], Fr(3, 2) if name == "fcc" else Fr(3, 4)))
    upper, part, norms = check.combine(mod, grid, cutoff, orbits, rows)
    near = check.ball(norms["|rho_2 - rho*|"])**2 / 2 * mod.unit
    overlap = part["density"] - near
    more = overlap + part["rounding of W"] + part["tail of V"]
    state = table_of(mod.pot, cutoff.orbits, cutoff.rho)
    state.blocks, state.m, state.allowed = blocks, (2, 2, 2), more
    state.rho = np.array([sum(size * r["values"][i] for r, (_, size) in zip(rows, orbits)) / grid.total / 2**60 for i in range(len(cutoff.orbits))])
    return [("combine: 2 <Tr H P>", part["levels"] + part["second order"] + part["fourth order"], "2 Tr H"),
            ("combine: - D(s, s)/2", part["- D(rho*, rho*)/2"], "- D(s, s)/2"),
            ("combine: D(rho - s, rho - s)/2, without `rest`", near, "D(rho - s)/2"),
            ("combine: E, without the allowances", check.ball(upper) - more, "total")], state


@cache
def run_fcclower():
    """experiments/fcclower: L_fcc. lower_end is given the Rayleigh quotients and densities of our state in place of the lowest levels."""
    check, crystal = fcclower(), ev.fcc()
    work = check.Work(check.read(FCC_LOWER))
    pot, kp, p = work.pot, check.kpoint, copy.copy(work.p)
    grid = explicit().zone.Grid(model("explicit", "fcc").crystal, (2, 2, 2))
    p.m, p.U, p.orbits, blocks, results = 2, Fr(10**6), [], [], []
    for at, size in grid.orbits(grid.find()):
        j = tuple(int(2 * sum(x * row[i] for x, row in zip(grid.z(at), grid.crystal.B))) for i in range(3))
        G, t = kp.waves(j, 2, CUT["fcc"])
        X = integers(crystal, cartesian(crystal, np.array(j) / 2), G)
        blocks.append((size / 8, j, 2, G, X))
        norm, energy, _, _ = kp.residual(pot, j, 2, G, t, X[:, 0])
        values, far = kp.density(pot, G, X[:, 0], norm)
        level = str(energy * kp.fraction(pot.unit.mid()))                      # residual is in units of u; `check` of the program multiplies too
        results.append({"l": level, "top": level, "margin": "0", "far": str(check.above(far.sqrt())), "density": values, "slack": []})
        p.orbits.append(SimpleNamespace(j=j, size=size, strip=work.p.orbits[0].strip))
    low, part = check.lower_end(p, pot, results)
    state = table_of(pot, pot.orbits, [p.rho.get(G, Fr(0)) for G in pot.orbits])
    state.blocks, state.m, state.allowed = blocks, None, part["2A_f"] + part["2 tau"]
    state.rho = np.array([sum(o.size * r["density"][i] for r, o in zip(results, p.orbits)) / 8 / 2**60 for i in range(len(pot.orbits))])
    whole = check.ball(low) + part["2A_f"] + part["2 tau"] + part["|rho~-rho|^2/2 (not used)"]
    return [("residual, lower_end: 2 <l>", part["2<l>"], "2 Tr H"), ("lower_end: - D(s, s)/2", -part["D/2"], "- D(s, s)/2"),
            ("density, lower_end: D(rho - s, rho - s)/2", part["|rho~-rho|^2/2 (not used)"], "D(rho - s)/2"),
            ("lower_end: L + 2 A_f + 2 tau + D(rho - s, rho - s)/2", whole, "total")], state


@cache
def run_nband():
    """experiments/rhfnband: L_hcp (and the upper end of the same record, which decide.py does not use)."""
    check, mod, crystal = nband(), model("rhfnband", "hcp"), ev.hcp()
    zone, C, pot, N, ball, up = check.zone, mod.crystal, mod.pot, mod.N, check.ball, check.up
    grid, cutoff = zone.Grid(C, (2, 2, 2)), zone.Cutoff(C, pot.g2, model("explicit", "hcp").rho)
    blocks, total, level, second, far = [], np.zeros(len(cutoff.orbits), object), Fr(0), Fr(0), Fr(0)
    for at, size in grid.orbits(grid.find()):
        j, m, _ = C.point(grid.z(at))
        waves, t = C.lattice.waves(j, m, CUT["hcp"])
        X = zone.columns(integers(crystal, cartesian(crystal, np.array(j) / m), waves), N, waves)
        blocks.append((size / grid.total, j, m, waves, X))
        inverse = C.block.inverse([[Fr(x) for x in row] for row in C.block.gram(X.astype(object), X.astype(object))])
        rho = zone.density(cutoff, C.block, waves, X, inverse, pot)
        T, w = t.astype(object), Fr(size, grid.total)
        M = [[Fr(rho["P"][i][k], 2**44) + Fr(int((X[:, i].astype(object) * T * X[:, k]).sum()), m * m) for k in range(N)] for i in range(N)]      # as in one_k
        level += w * C.block.trace(inverse, M)
        _, _, v, y = C.block.products(pot, C.lattice, j, m, waves, X)         # the other way of the program, that of the levels
        gamma, ritz = C.block.ritz(v, y, m * m * 2**44)
        second += w * C.block.trace(C.block.inverse(gamma), ritz)
        total = total + np.array([size * x for x in rho["values"]], object)
        far += w * Fr(up(zone.root(ball(mod.kappa) * ball(rho["far"]))))
    values = [Fr(int(x), grid.total * 2**60) for x in total]
    error, D, unit = zone.distance(cutoff, values, far, mod.kappa), zone.self_energy(cutoff, mod.kappa), mod.unit
    low, high = zone.enclosure(N, level, level + N * mod.delta, Fr(0), D, mod.tau, error, Fr(0), Fr(0), unit)
    tail = 2 * N * ball(mod.tau) * unit                                       # what the ends allow for V beyond the cutoff, where our state has nothing
    wide = 2 * N * ball(mod.delta) * unit                                     # and for the rounding of W, in the upper end
    state = table_of(pot, cutoff.orbits, cutoff.rho)
    state.blocks, state.m, state.allowed, state.rho = blocks, None, tail + wide, np.array([float(x) for x in values])
    return [("density: 2 Tr C M", 2 * ball(level) * unit, "2 Tr H"), ("products, ritz: 2 Tr Gamma^-1 M", 2 * ball(second) * unit, "2 Tr H"),
            ("self_energy: - D(s, s)/2", -D * unit / 2, "- D(s, s)/2"), ("distance: D(rho - s, rho - s)/2", ball(error)**2 / 2 * unit, "D(rho - s)/2"),
            ("enclosure: low + 2 N tau", ball(low) + tail, "low"), ("enclosure: high - 2 N tau - 2 N delta", ball(high) - tail - wide, "total")], state


# --- the comparison ---------------------------------------------------------------------------------------------------------------------------------

def energy(crystal, state):
    return ev.energy(crystal, [block(crystal, *b) for b in state.blocks], state.m)


def allowances():
    """What the bounds add on their safe side, Ry per atom: no part of the functional, taken off before the comparison."""
    runs = {"fcc fcclower": run_fcclower(), "fcc explicit": run_explicit("fcc"), "hcp explicit": run_explicit("hcp"), "hcp rhfnband": run_nband()}
    return {name: float(state.allowed) / (1 + name.startswith("hcp")) for name, (_, state) in runs.items()}


def compare(crystal, program, found):
    """`crystal` is the evaluator's, possibly with a wrong factor. Values in Ry per cell, `off` in Ry per atom."""
    found, state = found
    n, G = len(crystal.atoms), indices(crystal, state.G)
    shape = tuple(int(2 * abs(x).max() + 2) for x in G.T)
    sigma = full(crystal, state.orbits, state.sigma, shape)
    e, rho = energy(crystal, state)
    rho = pad(rho, shape)
    rest = rho - sigma
    rest.flat[0] = 0
    e |= {"2 Tr H": e["kinetic"] + e["local"] + ev.D(crystal, sigma, rho), "- D(s, s)/2": -ev.D(crystal, sigma) / 2, "D(rho - s)/2": ev.D(crystal, rest) / 2}
    e["low"] = e["2 Tr H"] + e["- D(s, s)/2"]
    W, mine = crystal.V(G) + crystal.W(G, sigma[tuple(G.T)]), rho[tuple(indices(crystal, np.array(state.orbits)).T)]
    i, k = abs(state.W - W).argmax(), abs(state.rho - mine).argmax()
    rows = [(f"V_G + W_G, the worst of {len(G)}", state.W[i], W[i]), (f"rho_G, the worst of {len(mine)} orbits (electrons)", state.rho[k], mine[k]),
            *((name, value, e[key]) for name, value, key in found)]
    return [SimpleNamespace(crystal=crystal.name, program=program, quantity=name, theirs=float(x), ours=float(np.real(y)), off=abs(float(x) - y) / n) for name, x, y in rows]


def everything(change=lambda crystal: crystal):
    fcc, hcp = change(ev.fcc()), change(ev.hcp())
    return [*compare(fcc, "fcclower", run_fcclower()), *compare(fcc, "explicit", run_explicit("fcc")),
            *compare(hcp, "explicit", run_explicit("hcp")), *compare(hcp, "rhfnband", run_nband())]


def show(rows):
    for r in rows:
        print(f"{r.crystal} {r.program:8} {r.quantity:54} {r.theirs:18.12f} {r.ours:18.12f} {r.off:9.1e}")
    w = max(rows, key=lambda r: r.off)
    print(f"largest difference {w.off:.1e} Ry per atom: {w.crystal}, {w.program}, {w.quantity}")
    return w.off


def real(name, terms=("local", "Hartree")):
    """{term: (Fourier, real space)} of evaluator.py for one state, Ry per atom."""
    crystal = getattr(ev, name)()
    e, rho = energy(crystal, (run_fcclower if name == "fcc" else run_nband)()[1])
    return {x: (e[x] / crystal.N, {"local": ev.local_real, "Hartree": ev.hartree_real}[x](crystal, rho) / crystal.N) for x in terms}


if __name__ == "__main__":
    if sys.argv[1:] == ["real"]:
        both = {(name, term): x for name in ("fcc", "hcp") for term, x in real(name).items()}
        for name, (x, y) in both.items():
            print(*name, f"{x:.12f} {y:.12f} {y - x:.1e}")
        sys.exit(0 if max(abs(x - y) for x, y in both.values()) < TOLERANCE else 1)
    worst = show(everything())
    print("allowances of the bounds, Ry per atom, taken off above:", {name: float(f"{x:.2e}") for name, x in allowances().items()})
    sys.exit(0 if worst < TOLERANCE else 1)
