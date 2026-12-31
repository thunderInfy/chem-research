"""Checks a certificate for the upper bound (8) of notes/explicit-trial-state.md: E_inf <= E_high, reduced Hartree-Fock with N bands.

    uv run python experiments/explicit/check.py CERTIFICATE --rho RHO --log LOG [--resume] [--only INDEX ...]

The certificate names a model, a grid, one k_0 per orbit, and for each k_0 a file with 4N integer columns, X and then Y_1, Y_2, Y_3 (int32,
little endian, one column after the other, on the plane waves in the order of the wave list). The files INDEX.i4 lie next to it. The columns may
be anything: a poor choice gives a poor bound. There is no lower bound here and nothing about a spectrum. `--only` prints no energy.
`--resume` takes over the results in the log. A bound for which one was used rests on the log too and is not called proven.

Exit codes: 0 proven: a bound, every orbit computed in this run; 1 not: no bound, also with --only and for a file that is missing or malformed, or a
bound with results from the log; 2 usage; 3 internal error: nothing proven.
"""
import os
import sys
import traceback


def internal_error(error):
    """An error of the program, not an answer: the traceback, then one line, on stderr. Returns the exit code of all our checkers for it.
    The same text as in our other programs that load nothing from src/chemcert/source.py; tests/test_exit_codes.py compares them."""
    traceback.print_exception(error)
    print(f"INTERNAL ERROR, nothing proven: {error!r}".replace("\n", "\\n"), file=sys.stderr)
    try:
        sys.stdout.flush()
    except OSError:                                                           # stdout is what failed: at the end Python would make 120 of the code
        os.dup2(os.open(os.devnull, os.O_WRONLY), 1)
    return 3


if "LOADER" not in globals():                                                 # started as a program, or imported by a test: everything through the loader
    if __name__ != "__main__":
        raise ImportError("explicit/check.py is loaded by rhfnband/load.py")
    try:
        os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        import types
        from pathlib import Path
        _path = Path(__file__).resolve().parents[1] / "rhfnband" / "load.py"
        _bytes = _path.read_bytes()
        _module = types.ModuleType("load")
        _module.__file__ = str(_path)
        exec(compile(_bytes, str(_path), "exec", dont_inherit=True), _module.__dict__)
        _own = "explicit/bound.py", "explicit/check.py"
        _files = tuple(x for x in _module.FILES if x not in ("rhfnband/strip.py", "rhfnband/check.py")) + _own
        _code = _module.Loader(files=_files, read={"rhfnband/load.py": _bytes}).get("explicit/check.py").main()
        sys.stdout.flush()
    except Exception as error:
        _code = internal_error(error)
    sys.exit(_code)

import argparse
import fcntl
import hashlib
import json
import re
import resource
import time
from dataclasses import dataclass
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx, fmpz_mat, fmpz_poly

crystals, zone, core = LOADER.get("crystal"), LOADER.get("zone"), LOADER.get("explicit/bound.py")
need, up, ball = crystals.need, zone.up, zone.ball
NotProven = crystals.NotProven, core.NotProven                                # and those of the module of the potential, see `Job`

FORMAT = "explicit-upper/1"
WBITS, DENSITY_BITS = 44, zone.DENSITY_BITS
LAMBDA_BITS = 128                                                             # the weights of the columns are multiples of 2^-128; |z|^2 is about 2^56
G0, R2 = 4, 400                                                               # of (Z24), for c_w

ASSUMES = """What is assumed, not proven:
  - the model: reduced Hartree-Fock (no exchange, no correlation), a local pseudopotential, clamped nuclei; the G = 0 terms are dropped;
  - the energy is that of states with the period of the lattice, per cell, in the limit of the full zone;
  - theorem 3 of notes/explicit-trial-state.md, numpy's integer arithmetic, python-flint, Python;
  - with --resume: every result taken from the log was computed by this program. The key and the checksums find damage and mixed runs, not a
    forgery; so a bound with such results is given as UNKNOWN.
This is a model. It is not the energy of the real crystal."""


def shown(text):
    """Text that may hold something from outside (a file name, an argument), in one line: what cannot be printed is escaped as in Python."""
    return "".join(c if c.isprintable() else repr(c)[1:-1] for c in str(text))


# --- strict reading, as in ../rhfnband/check.py ---------------------------------------------------------------------------------------------

def _pairs(items):
    out = dict(items)
    need(len(out) == len(items), "cert", "a name occurs twice in a JSON object")
    return out


def _refuse(text):
    raise crystals.NotProven(f"(cert) {text} is not an exact number")


def read_json(data):
    try:
        return json.loads(data, object_pairs_hook=_pairs, parse_float=_refuse, parse_constant=_refuse)
    except (ValueError, RecursionError) as e:
        raise crystals.NotProven(f"(cert) not JSON: {e}") from None


def number(x, name):
    need(type(x) is str and len(x) < 100 and re.fullmatch(r"-?[0-9]+(/[0-9]*[1-9][0-9]*|\.[0-9]+)?", x) is not None, "cert", f"{name}: not an exact number in a string")
    return Fr(x)


def whole(x, name, low, high):
    need(type(x) is int and low <= x <= high, "cert", f"{name}: not an integer from {low} to {high}")
    return x


def fields(x, name, wanted):
    need(type(x) is dict and set(x) == set(wanted.split()), "cert", f"{name}: the fields must be exactly {wanted}")
    return x


def items(x, name, size=None):
    need(type(x) is list and (size is None or len(x) == size), "cert", f"{name}: not a list" + (f" of {size}" if size else ""))
    return x


def coefficients(bits, table):
    need(type(table) is dict, "cert", "rho: not an object")
    bits, out = whole(bits, "bits", 1, 200), {}
    for name, x in table.items():
        need(re.fullmatch(r"-?[0-9]{1,6} -?[0-9]{1,6} -?[0-9]{1,6}", name) is not None, "cert", "rho: a name is not three integers")
        G = tuple(map(int, name.split()))
        need(G not in out, "cert", "rho: a coefficient twice")
        out[G] = Fr(whole(x, "rho", -2**(bits + 8), 2**(bits + 8)), 2**bits)
    return out


# --- the model ------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Model:
    name: str
    N: int
    crystal: object
    pot: object                                                               # .G .W .delta .tau .unit .kappa .g2: W cut at |G|^2 <= g2 and rounded
    rho: dict
    about: str

    def __post_init__(self):
        self.crystal.symmetric(self.pot.G, self.pot.W, "W")
        need(self.pot.delta >= 0 and ball(self.pot.unit) > 0, "model", "delta >= 0 and u > 0 fail")

    unit = property(lambda self: self.pot.unit)
    kappa = property(lambda self: self.pot.kappa / self.pot.unit)             # scaled
    tau = property(lambda self: up(ball(self.pot.tau) / self.pot.unit))       # >= sum over |G|^2 > g2 of |V_G|/u


def same(x, y):
    """Equal as JSON, with the types: in Python True == 1."""
    return json.dumps(x, sort_keys=True) == json.dumps(y, sort_keys=True)


def helium(psp, cell, atoms, used):
    return f"""  - {cell}; per primitive cell {atoms} atom{"s" * (atoms > 1)}, {2 * atoms} electrons, {atoms} doubly occupied band{"s" * (atoms > 1)};
  - E: the energy per primitive cell, in Ry; potential: GTH-PADE-q2 for He, local part, Z = {psp["Z"]}, r_loc = {psp["r"]} bohr, C1 = {psp["C1"]} Ha, C2 = {psp["C2"]} Ha;
  - left out of E: the ion-ion (Ewald) energy, and the finite rest of the local potential at G = 0. E cannot be compared with a total energy;
  - rho*, only a reference density, any one gives an upper bound: {used}; nothing else in that file is looked at."""


def helium_fcc(data):
    """rho* is that of the certificate of ../rhfpsp, whose lower bound is for the same model: its fields are compared with what is computed here."""
    q, raw = LOADER.get("rhfpsp/kpoint.py"), read_json(data)
    need(type(raw) is dict and type(raw.get("proof")) is dict and type(raw["proof"].get("rho")) is dict, "cert", "rho: not a certificate of rhfpsp")
    wanted = {"kind": "rhf-3d", "lattice": "fcc", "k": "full zone", "a_bohr": q.A_HE, "pairs_per_cell": 1, "pseudopotential": q.HELIUM}
    need(same(raw.get("model"), wanted), "model", "rho: a certificate of another model")
    need(same(raw["proof"].get("g2"), q.G2), "model", "rho: a certificate with another cutoff of W")
    table = fields(raw["proof"]["rho"], "rho", "bits coefficients")
    rho = coefficients(table["bits"], table["coefficients"])
    return Model("fcc-helium", 1, crystals.fcc(), q.Potential(rho), rho, helium(q.HELIUM, f"fcc helium, a = {q.A_HE} bohr", 1,
                 "the coefficients in the file of --rho, whose `model` and `g2` agree with the above"))


def helium_hcp(data):
    kp, raw = LOADER.get("rhfhcp/kpoint.py"), fields(read_json(data), "rho", "bits description rho")
    rho, crystal = coefficients(raw["bits"], raw["rho"]), crystals.hcp()
    return Model("hcp-helium", 2, crystal, kp.Potential(rho, g2=kp.G2, far=kp.G2_FAR), rho,
                 helium(kp.q.HELIUM, f"hcp helium, a^2 = {float(kp.A2)} bohr^2, (c/a)^2 = {1 / crystal.A[2][2]}", 2,
                        "the coefficients in the file of --rho. It names no model, only a `description`, which is not checked"))


MODELS = {"fcc-helium": helium_fcc, "hcp-helium": helium_hcp}


# --- the cell of the grid -------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Cell:
    """Orthogonal vectors f_j (rows, coordinates on the primitive vectors of Lambda*), |f_j|^2, and the means of s_i^2 and s_i^2 s_j^2 over the
    Voronoi cell of the grid at 0, for a displacement sum s_j f_j."""
    frame: tuple
    metric: tuple
    mu2: tuple
    mu4: dict

    def __post_init__(self):
        need(len(self.frame) == len(self.metric) == len(self.mu2) == 3, "moments", "three axes are needed")


def frame_metric(crystal, frame):
    P = crystals.times(crystals.times(frame, crystal.A), crystals.turn(frame))
    need(all(P[i][k] == 0 for i in range(3) for k in range(3) if i != k), "moments", "the axes of the cell are not orthogonal")
    return tuple(Fr(P[i][i]) for i in range(3))


def voronoi(crystal, m):
    """The moments of section 2 of the note. Only the two shapes of cells that are derived there."""
    if crystal.name == "fcc":
        need(m[0] == m[1] == m[2], "moments", "fcc: the cell is a truncated octahedron only for m1 = m2 = m3")
        frame = crystals.inverse(crystal.B)                                   # the Cartesian axes of the triples
        metric = frame_metric(crystal, frame)
        need(crystals.times(crystal.B, crystals.turn(crystal.B)) == crystal.A and metric == (1, 1, 1), "moments", "fcc: A = B B' fails")
        # |x_i| <= 1, |x| + |y| + |z| <= 3/2: means of x^2, x^4 and x^2 y^2; tests/test_explicit_check.py integrates them
        second, fourth, mixed = Fr(19, 96), Fr(89, 960), Fr(71, 2880)
        return Cell(frame, metric, (second / m[0]**2,) * 3, {(i, k): (fourth if i == k else mixed) / m[0]**4 for i in range(3) for k in range(3)})
    need(crystal.name == "hcp" and m[0] == m[1], "moments", "no moments are known for the cell of this grid")
    A, frame = crystal.A, ((1, 0, 0), (-1, 2, 0), (0, 0, 1))
    metric = frame_metric(crystal, frame)
    need(A[0][0] == A[1][1] == 2 * A[0][1] and A[0][2] == A[1][2] == 0, "moments", "hcp: the two vectors of the plane are not at 60 degrees")
    side2, height2 = A[0][0] / (3 * m[0]**2), A[2][2] / m[2]**2               # hexagon of the lattice with the shortest vectors sqrt(A00)/m
    xx, zz = Fr(5, 24) * side2, height2 / 12
    second = xx, xx, zz
    fourth = {(i, k): second[i] * second[k] for i in range(3) for k in range(3)}                  # z does not depend on x, y
    fourth.update({(0, 0): Fr(7, 80) * side2**2, (1, 1): Fr(7, 80) * side2**2, (0, 1): Fr(7, 240) * side2**2, (1, 0): Fr(7, 240) * side2**2, (2, 2): height2**2 / 80})
    return Cell(frame, metric, tuple(x / g for x, g in zip(second, metric)), {(i, k): x / metric[i] / metric[k] for (i, k), x in fourth.items()})


# --- exact products -------------------------------------------------------------------------------------------------------------------------

def dense(at, values, size):
    out = np.zeros(size, np.int64)
    out[at] = values
    return fmpz_poly(out.tolist())


def digits(n, base):
    return (n[:, 0] * base[1] + n[:, 1]) * base[2] + n[:, 2]


def times_W(n, Z, nW, W):
    """The coefficients of W z at the waves n, for every row z of Z. n, nW: primitive coordinates. A product of polynomials: the digits of an
    exponent are the coordinates counted from their lowest values; the base is above the largest sum, so different sums have different exponents."""
    low, top, h = n.min(0), n.max(0), abs(nW).max(0)
    base = (top - low + 2 * h + 1).tolist()
    size = base[0] * base[1] * base[2]
    w, at, wanted = dense(digits(nW + h, base), W, size), digits(n - low, base), digits(n - low + h, base).tolist()
    out = []
    for z in Z:
        product = w * dense(at, z, size)
        out.append([product[i] for i in wanted])
    return out


def autocorrelation(n, Z, weights):
    """D and sum_c weights[c] sum_K z_c(K + D) z_c(K), integers, for every D at which the sum is not 0."""
    low, top = n.min(0), n.max(0)
    base = (2 * (top - low) + 1).tolist()
    size, total = base[0] * base[1] * base[2], fmpz_poly([])
    a, b = digits(n - low, base), digits(top - n, base)
    for z, weight in zip(Z, weights):
        total += weight * (dense(a, z, size) * dense(b, z, size))
    values = np.array([int(x) for x in total.coeffs()], object)
    at = np.flatnonzero(values != 0)
    D = np.stack([at // base[2] // base[1], at // base[2] % base[1], at % base[2]], 1) - (top - low)
    return D, values[at]


def grams(crystal, pot, cell, waves, t, z, m2, Z):
    """(G, H, T, D) of bound.Averages for the integer columns Z, one per row, all without error."""
    c, n, N = len(Z), len(waves), len(Z) // 4
    exact = lambda rows: fmpz_mat(len(rows), n, [int(x) for row in rows for x in row])
    small = int(abs(Z).max(initial=0))

    def scaled(rows, diagonal):
        need(small * int(abs(diagonal).max()) < 2**62, "X-N", "the entries of the columns are too large")
        return exact((rows * diagonal).tolist())

    M = exact(Z.tolist()).transpose()
    G = exact(Z.tolist()) * M
    common = gcd(m2, int(np.gcd.reduce(t)))                                   # |K|^2 = t/m2
    T = arb_mat(scaled(Z, t // common) * M) * ball(Fr(common, m2))
    P = crystal.primitive(waves)
    WZ = times_W(P, Z, crystal.primitive(pot.G), pot.W)
    V = fmpz_mat(c, n, [x for row in WZ for x in row]) * M
    need(V == V.transpose(), "Z'WZ", "Z'WZ is not symmetric")
    K, L = crystal.kinetic(waves, t, z)                                       # z_K = K/L, and T is z_K A z_K'
    D = []
    for f in cell.frame:
        row = [sum(Fr(f[i]) * crystal.A[i][k] for i in range(3)) for k in range(3)]
        d = np.lcm.reduce([x.denominator for x in row]).item()
        D.append(arb_mat(scaled(Z[:N], K @ np.array([int(x * d) for x in row], np.int64)) * M) * ball(Fr(1, L * d)))
    return arb_mat(G), T + arb_mat(V) * ball(Fr(1, 2**WBITS)), T, D


# --- one orbit ------------------------------------------------------------------------------------------------------------------------------

def one_orbit(model, cell, grid, cutoff, n, Z, trial, t):
    """What (8) needs from the cell of k_0 = n/m, scaled: upper bounds as Fractions, and the density in units of 2^-60.
    level + second + fourth >= <Tr H P> with the W that is cut and rounded; rest >= |rho_P - rho_2~|_C; far >= the part of |rho_2~|_C beyond the
    cutoff; tail: |sum over |G| > R of V_G rho_G| <= tau tail. All norms are of densities averaged over the group, so c_w is needed only for
    potentials with the symmetry of the crystal, as (Z24) takes them."""
    crystal, N, z = model.crystal, model.N, grid.z(n)
    j, m, _ = crystal.point(z)
    waves, t2 = crystal.lattice.waves(j, m, trial)
    need(type(Z) is np.ndarray and Z.dtype == np.int64 and Z.shape == (4 * N, len(waves)), "X-N", f"4 N = {4 * N} columns on {len(waves)} waves are needed")
    G, H, T, D = grams(crystal, model.pot, cell, waves, t2, z, m * m, Z)
    mean = core.Averages(N, G, H, T, D, cell.metric, cell.mu2, cell.mu4)
    level, second, fourth = mean.energy()
    S = mean.matrix()
    weights = [nearest(S[c, c]) for c in range(4 * N)]
    need(core.trace(S, G).contains(N), "X-N", "Tr P_2 = N fails")
    heavy, plain = core.off_diagonal(S, [Fr(x, 2**LAMBDA_BITS) for x in weights], G, T, t)
    c_w = zone.weight(grid, n, [t], G0, R2, model.kappa)[t]
    rest = 2 * ball(c_w) * (mean.remainder(ball(t)) + heavy)

    moved, total = autocorrelation(crystal.primitive(waves), Z, weights)
    total = 2 * total                                                         # spin
    triples = moved @ np.array(crystal.B, np.int64)
    at = zone.locate(cutoff.G, triples)
    inside, outside = at >= 0, (at < 0) & (moved != 0).any(1)
    values = [round(x * 2**DENSITY_BITS / 2**LAMBDA_BITS) for x in cutoff.fold(at[inside], total[inside])]
    norms, d = crystal.norms(triples[outside])
    x = [-(-abs(int(v)) >> (LAMBDA_BITS - DENSITY_BITS)) for v in total[outside]]                  # up
    far = sum(-(-v * v * d // p) for v, p in zip(x, norms.tolist()))                               # up
    tail = 4 * mean.square() + 2 * plain + ball(Fr(max(x, default=0), 2**DENSITY_BITS))
    out = {"level": level, "second": second, "fourth": fourth, "rest": rest, "far": zone.root(model.kappa * ball(Fr(far, 4**DENSITY_BITS))), "tail": tail}
    need(all(y.is_finite() for y in out.values()), "ball", "a result is not finite")
    return {"n": list(n), "waves": len(waves), **{name: str(up(y)) for name, y in out.items()}, "c_w": str(c_w), "values": values}


def nearest(x):
    """An integer near 2^LAMBDA_BITS x. Any integer would do: `off_diagonal` measures against it."""
    m, e = x.mid().man_exp()
    e = int(e) + LAMBDA_BITS
    return int(m) << e if e >= 0 else (int(m) + (1 << (-e - 1))) >> -e


ROW = {"level", "second", "fourth", "rest", "far", "tail"}


def combine(model, grid, cutoff, orbits, rows):
    """(8), an upper bound in Ry, and its parts."""
    need(len(rows) == len(orbits) and sum(size for _, size in orbits) == grid.total, "orbit-4", "a result is missing, or the weights do not add up to 1")
    need(all(row["n"] == list(n) and len(row["values"]) == len(cutoff.orbits) for row, (n, _) in zip(rows, orbits)), "orbit-4", "a result of another orbit")
    mean = lambda f: sum((size * f(row) for row, (_, size) in zip(rows, orbits)), Fr(0)) / grid.total
    part = {name: mean(lambda row: Fr(row[name])) for name in sorted(ROW)}
    values = [Fr(sum(size * v[i] for v, (_, size) in zip([row["values"] for row in rows], orbits)), grid.total * 2**DENSITY_BITS) for i in range(len(cutoff.orbits))]
    distance = zone.distance(cutoff, values, part["far"], model.kappa)
    out = {"levels": 2 * ball(part["level"]), "second order": 2 * ball(part["second"]), "fourth order": 2 * ball(part["fourth"]),
           "rounding of W": 2 * model.N * ball(model.pot.delta), "- D(rho*, rho*)/2": -zone.self_energy(cutoff, model.kappa) / 2,
           "density": (ball(distance) + ball(part["rest"]))**2 / 2, "tail of V": ball(model.tau) * ball(part["tail"])}
    norms = {"|rho_2 - rho*|": distance, "2 c_w theta": part["rest"]}
    return up(sum(out.values(), arb(0)) * model.unit), {name: x * model.unit for name, x in out.items()}, norms


# --- the certificate and the log ------------------------------------------------------------------------------------------------------------

class Job:
    def __init__(self, certificate, rho):
        ctx.prec = core.PREC
        path, data, density = Path(certificate), Path(certificate).read_bytes(), Path(rho).read_bytes()
        raw = fields(read_json(data), "certificate", "format model grid trial t orbits")
        need(raw["format"] == FORMAT, "cert", f"the format is not {FORMAT}")
        need(type(raw["model"]) is str and raw["model"] in MODELS, "cert", "unknown model")
        m = tuple(whole(x, "grid", 1, 200) for x in items(raw["grid"], "grid", 3))
        self.trial, self.t = whole(raw["trial"], "trial", 1, 5000), number(raw["t"], "t")
        need(self.t > 0, "t>0", "t > 0 fails")
        listed = [fields(x, "orbit", "n size sha256") for x in items(raw["orbits"], "orbits")]
        self.sha = [x["sha256"] for x in listed]
        need(all(type(x) is str and re.fullmatch("[0-9a-f]{64}", x) for x in self.sha), "cert", "sha256: not 64 hexadecimal digits")
        self.model = MODELS[raw["model"]](density)
        self.grid = zone.Grid(self.model.crystal, m)
        self.orbits = self.grid.orbits([(tuple(whole(x, "n", 0, 199) for x in items(o["n"], "n", 3)), whole(o["size"], "size", 1, 1000)) for o in listed])
        self.cell = voronoi(self.model.crystal, m)
        self.cutoff = zone.Cutoff(self.model.crystal, self.model.pot.g2, self.model.rho)
        self.folder = path.parent
        self.key = LOADER.key(certificate=hashlib.sha256(data).hexdigest(), rho=hashlib.sha256(density).hexdigest())

    def columns(self, index):
        try:
            data = (self.folder / f"{index}.i4").read_bytes()
        except FileNotFoundError:
            raise crystals.NotProven(f"(file) {index}.i4 is missing next to the certificate; see the README of the run for the command that makes it") from None
        need(hashlib.sha256(data).hexdigest() == self.sha[index], "file", f"{index}.i4 is not the file of the certificate: another sha256")
        rows = 4 * self.model.N
        need(len(data) > 0 and len(data) % (4 * rows) == 0, "X-N", f"{index}.i4 does not hold {rows} columns")
        return np.frombuffer(data, "<i4").reshape(rows, -1).astype(np.int64)

    def do(self, index):
        return one_orbit(self.model, self.cell, self.grid, self.cutoff, self.orbits[index][0], self.columns(index), self.trial, self.t)


def seal(line):
    return hashlib.sha256(json.dumps(line, sort_keys=True).encode()).hexdigest()[:16]


class Log:
    """Append-only, one JSON object per line, bound to `key`, one writer, as in ../rhfnband/check.py. A torn last line is cut off."""

    def __init__(self, path, key, resume):
        self.key, self.done, self.unused, self.file = key, {}, 0, open(path, "a+b")
        try:
            fcntl.flock(self.file, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise crystals.NotProven(f"(log) {path} is in use by another run") from None
        self.file.seek(0)
        data = self.file.read()
        need(resume or not data, "log", f"{path} is not empty: use --resume to take over its results, or give a new file")
        end = data.rfind(b"\n") + 1
        for raw in data[:end].splitlines():
            try:
                line = read_json(raw)
                good = line.pop("seal") == seal(line) and line["key"] == key and set(line) == {"key", "task", "out", "cpu_ms", "memory_mb"}
                good = good and type(line["out"]) is dict and all(type(line[x]) is int for x in ("task", "cpu_ms", "memory_mb"))
            except (crystals.NotProven, KeyError, TypeError, AttributeError):
                good = False
            if good:
                self.keep(line)
            else:
                self.unused += 1
        self.file.truncate(end)                                               # only now: a refusal leaves the file as it was

    def keep(self, line):
        old = self.done.setdefault(line["task"], line)
        need(old["out"] == line["out"], "log", f"two different results for the orbit {line['task']}: none of this log is used")

    def add(self, task, out, cpu, memory):
        line = {"key": self.key, "task": task, "out": out, "cpu_ms": round(1000 * cpu), "memory_mb": memory}
        self.keep(line)
        self.file.write((json.dumps({**line, "seal": seal(line)}) + "\n").encode())
        self.file.flush()
        os.fsync(self.file.fileno())


def decimal(x):
    """The exact number x with 8 decimals, rounded up, in integers."""
    x = 10**8 * Fr(x)
    n = -(-x.numerator // x.denominator)
    a, b = divmod(abs(n), 10**8)
    return ("-" if n < 0 else "") + f"{a}.{b:08d}"


def run(args, say):
    job = Job(args.certificate, args.rho)
    tasks = list(range(len(job.orbits))) if args.only is None else sorted(set(args.only))
    need(all(0 <= i < len(job.orbits) for i in tasks), "cert", "--only: no such orbit")
    say(f"What is computed: {job.model.name}, an upper bound; grid {job.grid.m}, {len(tasks)} of {len(job.orbits)} orbits, trial cutoff |K|^2 <= {job.trial} u, "
        f"W cut at |G|^2 <= {job.model.pot.g2} u, u = {float(job.model.unit.mid()):.10g} Ry (rounded)\n{job.model.about}")
    say("  - versions, part of the key: " + ", ".join(f"{name} {x}" for name, x in LOADER.versions.items()))
    say(f"{ASSUMES}\nkey {job.key}")
    log = Log(args.log, job.key, args.resume)
    old = sum(i in log.done for i in tasks)
    if log.unused:
        say(f"{log.unused} lines of the log are of another certificate, rho or code, or damaged: not used")
    for i in tasks:
        if i not in log.done:
            clock = time.process_time()
            out = job.do(i)
            log.add(i, out, time.process_time() - clock, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024)
            say(f"orbit {i} n {job.orbits[i][0]} size {job.orbits[i][1]}: {out['waves']} waves, {log.done[i]['cpu_ms'] / 1000:.1f} CPU s")
    if args.only is not None:
        say(f"UNKNOWN: only {len(tasks)} of {len(job.orbits)} orbits was asked for ({len(tasks) - old} computed in this run, {old} taken from the log): no bound")
        return 1
    high, parts, norms = combine(job.model, job.grid, job.cutoff, job.orbits, [log.done[i]["out"] for i in tasks])
    say("Parts of the bound in Ry, for information only: rounded to nearest, NOT bounds.")
    for name, x in (*parts.items(), *norms.items()):
        say(f"  {name:18s} {float(x):+.10e}" + (" (scaled)" if name in norms else ""))
    say(f"orbits from an existing log, not computed again: {old}; computed in this run: {len(tasks) - old}")
    say(f"CPU time of all orbits {sum(log.done[i]['cpu_ms'] for i in tasks) / 1000:.0f} s, peak memory {max(log.done[i]['memory_mb'] for i in tasks)} MB")
    if old:
        say(f"the bound below exactly: {high}\nUNKNOWN: {old} of {len(tasks)} orbits were taken from the log, not computed in this run. Given the assumptions above "
            f"E <= {decimal(high)} Ry per cell, but this rests on the log too: a changed result with a new checksum is not found")
        return 1
    say(f"PROVEN, given the assumptions above: E <= {decimal(high)} Ry per cell\n  exactly: {high}")
    return 0


class Parser(argparse.ArgumentParser):
    def error(self, message):
        super().error(shown(message))


def main(argv=None):
    parser = Parser(description=__doc__.splitlines()[0])
    parser.add_argument("certificate")
    parser.add_argument("--rho", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--only", nargs="+", type=int, metavar="INDEX", help="these orbits; no energy is printed")
    args = parser.parse_args(argv)
    say = lambda text: print(text, flush=True)
    try:
        return run(args, say)
    except Exception as e:
        if isinstance(e, NotProven) or type(e).__name__ == "NotProven":       # each module of a potential has its own class of this name
            say(f"UNKNOWN: {shown(e)}")
            return 1
        if isinstance(e, OSError) and e.filename is not None and Path(e.filename) in map(Path, (args.certificate, args.rho, args.log)):
            print(f"{shown(e.filename)}: {e.strerror}", file=sys.stderr)
            return 1
        raise
