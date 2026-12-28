# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check E_low <= E_min <= E_high for reduced Hartree-Fock in a 3D model crystal.

    uv run experiments/rhf3/check.py experiments/rhf3/certificates/*.json

Model: fcc lattice, cubic lattice constant a in bohr, energies in Ry, m x m x m Gamma-centred k-grid, N electron pairs per
cell. gamma = (gamma_k) with 0 <= gamma_k <= 1 and (1/n) sum_k Tr gamma_k = N, n = m^3, and

    E(gamma) = (2/n) sum_k Tr[(-Laplacian + V) gamma_k] + (kappa/2) sum_{G != 0} |rho_G|^2 / |G|^2,   kappa = 8/(pi a),
    rho_G = integral over the cell of rho(x) exp(-iGx) dx.

G and k are in units of 2 pi/a; the components of G are all even or all odd. V has finitely many coefficients, V_0 = 0, and
is invariant under the 12 symmetries "permute the coordinates, times +-1". E_min is the infimum of E over all such gamma.
The proof is in notes/rhf-3d.md, and "step" below refers to its section 3.

Rational arithmetic is exact; pi and the inertia counts use Arb balls. No float, no eigensolver, nothing imported from the
search code; the width is printed with src/chemcert/outward.py. `negatives` and the number parsers are
those of ../band1/check.py. Exit status 0 only if both bounds of every certificate are VERIFIED.
"""
import importlib.util
import json
import sys
from fractions import Fraction
from itertools import permutations, product
from math import isqrt
from multiprocessing import get_context
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq, fmpz_mat, fmpz_poly

_spec = importlib.util.spec_from_file_location("band1_check", Path(__file__).parents[1] / "band1" / "check.py")
band1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(band1)
_spec = importlib.util.spec_from_file_location("outward", Path(__file__).parents[2] / "src" / "chemcert" / "outward.py")
outward = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(outward)
exact, integer, q, norm2 = band1.exact, band1.integer, band1.q, band1.norm2

JOBS = 2            # processes; the k-points are independent
COLUMNS = 1024      # columns of W handled at once, to bound the memory
SYMMETRIES = [(p, s) for p in permutations(range(3)) for s in (1, -1)]
FIXED = {"kind": "rhf-3d", "lattice": "fcc", "kinetic": "-Laplacian", "spin_factor": 2,
         "symmetry": "coordinate permutations and inversion"}


def fields(d, names):
    if type(d) is not dict or set(d) != set(names):
        raise ValueError(f"expected exactly the fields {sorted(names)}")


def orbit(v):
    return {tuple(s * v[i] for i in p) for p, s in SYMMETRIES}


def in_lattice(G):
    return len({x % 2 for x in G}) == 1


def coefficients(d):
    """{G: value} on all G, from {"h k l": value} on one member of each symmetry orbit."""
    out = {}
    for name, value in d.items():
        G = tuple(int(x) for x in name.split(" "))
        if " ".join(map(str, G)) != name or len(G) != 3 or not in_lattice(G) or not any(G) or max(map(abs, G)) > 100:
            raise ValueError(f"not a nonzero reciprocal lattice vector: {name!r}")
        if G in out:
            raise ValueError(f"two members of one symmetry orbit: {name!r}")
        out.update(dict.fromkeys(orbit(G), q(exact(value))))
    return out


def plane_waves(k, ecut):
    """All G with |k+G|^2 <= ecut, in lexicographic order."""
    r = isqrt(int(ecut)) + 2 + int(max(abs(x) for x in k))
    ranges = [[g for g in range(-r, r + 1) if (x + g) ** 2 <= ecut] for x in k]
    return [G for G in product(*ranges) if in_lattice(G) and norm2(k, G) <= ecut]


class Model:
    def __init__(self, m):
        fields(m, [*FIXED, "a_bohr", "grid", "pairs_per_cell", "V_ry"])
        for key, value in FIXED.items():
            if m[key] != value or type(m[key]) is not type(value):
                raise ValueError(f"{key} must be {value!r}")
        a = exact(m["a_bohr"])
        if a <= 0:
            raise ValueError("a_bohr must be positive")
        self.m, self.pairs = integer(m["grid"], 1, 100), integer(m["pairs_per_cell"], 1, 10**4)
        self.V = coefficients(m["V_ry"])
        self.unit, self.kappa = (2 * arb.pi() / q(a)) ** 2, 8 / (arb.pi() * q(a))

    def orbit_sizes(self, ks):
        """The number of grid points in the orbit of each k; the orbits must fill the grid exactly once (step 4)."""
        def place(k):       # coefficients in the primitive reciprocal basis, modulo 1
            return tuple((k[i] + k[j]) / 2 % 1 for i, j in ((1, 2), (0, 2), (0, 1)))
        seen, sizes = set(), []
        for k in ks:
            if len(k) != 3 or any((x * self.m).denominator != 1 for x in place(k)):
                raise ValueError("not a k-point of the grid")
            points = {place(g) for g in orbit(k)}
            if points & seen:
                raise ValueError("two k-points in the same orbit")
            seen |= points
            sizes.append(len(points))
        if len(seen) != self.m**3:
            raise ValueError("need every k-point of the grid, one from each orbit")
        return sizes

    def half_d(self, rho):
        """D(rho, rho) / 2, a ball."""
        return self.kappa / 2 * sum((arb(r) ** 2 / norm2(G, (0, 0, 0)) for G, r in rho.items() if any(G)), arb(0))


# --- lower bound ----------------------------------------------------------------------------------------------------------

def reduced(model, F, k, ecut, m):
    """The matrix S = H_PP - W D^-1 W^T of step 3, for the potential coefficients F."""
    P = sorted(plane_waves(k, ecut), key=lambda G: (-norm2(k, G), G))       # large pivots first
    index, n = {G: i for i, G in enumerate(P)}, len(P)
    shift = -sum((abs(v) for v in F.values()), arb(0)) - m
    if not model.unit * q(ecut) + shift > 0:
        raise band1.Undecided("delta <= 0 (or not provably positive): raise ecut")
    A, W = [arb(0)] * (n * n), {}
    for i, G in enumerate(P):
        A[i * n + i] = model.unit * q(norm2(k, G))
        for d, v in F.items():
            H = (G[0] + d[0], G[1] + d[1], G[2] + d[2])
            if H in index:
                A[i * n + index[H]] = v
            else:
                W.setdefault(H, []).append((i, v))
    S, columns = arb_mat(n, n, A), list(W.items())
    for start in range(0, len(columns), COLUMNS):
        part = columns[start:start + COLUMNS]
        w, c = len(part), arb(0)
        L, R = [c] * (n * w), [c] * (n * w)
        for j, (H, column) in enumerate(part):
            inverse = 1 / (model.unit * q(norm2(k, H)) + shift)
            for i, v in column:
                L[i * w + j], R[j * n + i] = v * inverse, v
        S -= arb_mat(n, w, L) * arb_mat(w, n, R)
    return S


def count_levels(task):
    """None if every listed level at one k is proven to be a lower bound, else the reason why not."""
    bits, model, rho, k, ecut, m, levels = task
    ctx.prec = bits
    model, rho = Model(model), coefficients(rho)
    F = {G: arb(model.V.get(G, fmpq(0))) + model.kappa * rho.get(G, fmpq(0)) / norm2(G, (0, 0, 0))
         for G in set(model.V) | set(rho)}
    try:
        S = reduced(model, F, k, ecut, q(m))
        n, entries = S.nrows(), S.entries()
        for mu in sorted(set(levels)):
            A = [entries[i * n:(i + 1) * n] for i in range(n)]
            for i in range(n):
                A[i][i] -= q(mu)
            if band1.negatives(A, arb_mat) > levels.index(mu):
                return f"level {levels.index(mu) + 1} at k=({','.join(map(str, k))}) is not proven to be above {mu}"
    except (band1.Undecided, ZeroDivisionError) as e:
        return str(e) or "singular block"
    return None


def lower_bound(cert, model, ks, sizes, jobs=1):
    """A lower bound on E_min from any trial rho (steps 2 to 4), or raises Undecided."""
    d = cert["lower"]
    fields(d, ["ecut", "level_max", "rho", "levels"])
    rho, ecut, m = coefficients(d["rho"]), exact(d["ecut"]), exact(d["level_max"])
    if ecut < 0:
        raise ValueError("ecut must be >= 0")
    if len(d["levels"]) != len(ks) or any(not ls for ls in d["levels"]):
        raise ValueError("need at least one level at every k-point")
    levels = [[exact(x) for x in ls] for ls in d["levels"]]
    if any(ls != sorted(ls) or ls[-1] > m for ls in levels):
        raise ValueError("levels must be in increasing order and at most level_max")
    tasks = [(ctx.prec, cert["model"], d["rho"], k, ecut, m, ls) for k, ls in zip(ks, levels)]
    if jobs > 1 and len(tasks) > 1:
        with get_context("spawn").Pool(jobs) as pool:
            failed = pool.map(count_levels, tasks, chunksize=1)
    else:
        failed = [count_levels(t) for t in tasks]
    if any(failed):
        raise band1.Undecided(next(filter(None, failed)))
    floor = min(ls[-1] for ls in levels)        # every level that is not listed is at least this
    states, total = model.pairs * model.m**3, Fraction(0)
    for x, size in sorted((x, size) for ls, size in zip(levels, sizes) for x in ls if x < floor):
        total += x * min(size, states)
        states -= min(size, states)
    return fmpq(2, model.m**3) * q(total + states * floor) - model.half_d(rho), rho


# --- upper bound (step 5) -------------------------------------------------------------------------------------------------

def projector_sums(waves, C):
    """For gamma = C (C^T C)^-1 C^T with an integer matrix C: its diagonal and r_G = sum_b gamma_{b+G, b}, exactly."""
    size, rank = C.nrows(), C.ncols()
    A = C.transpose() * C
    det = A.det()
    if det == 0:
        raise ValueError("the columns of C are linearly dependent: wrong electron number")
    adjugate = (A.inv() * det).numer_denom()
    if adjugate[1] != 1:                        # not an assert: python -O drops those
        raise band1.Undecided("the adjugate of an integer matrix is not an integer matrix")
    X = C * adjugate[0]                         # gamma = X C^T / det
    diagonal = [sum(X[b, j] * C[b, j] for j in range(rank)) for b in range(size)]
    if sum(diagonal) != rank * det:
        raise band1.Undecided("the trace of a projector is not its rank")
    # sum_b X_{b+G} C_b is one coefficient of a product of two polynomials, with G written in base M
    R = max(max(map(abs, G)) for G in waves)
    M = 4 * R + 1
    place = [(G[0] * M + G[1]) * M + G[2] for G in waves]
    top, corr = (R * M + R) * M + R, fmpz_poly([0])
    for j in range(rank):
        x, c = [0] * (2 * top + 1), [0] * (2 * top + 1)
        for b, p in enumerate(place):
            x[top + p], c[top - p] = X[b, j], C[b, j]
        corr += fmpz_poly(x) * fmpz_poly(c)
    r = {}
    for G in product(range(-2 * R, 2 * R + 1), repeat=3):
        value = corr[2 * top + (G[0] * M + G[1]) * M + G[2]]
        if value != 0:
            r[G] = fmpq(value, det)
    return [fmpq(x, det) for x in diagonal], r


def upper_bound(d, model, ks, sizes):
    """E(gamma) for the state given by one projector per orbit of k-points, and its density."""
    fields(d, ["ecut", "C"])
    ecut = exact(d["ecut"])
    if not 0 <= ecut <= 10**4 or len(d["C"]) != len(ks):
        raise ValueError("need 0 <= ecut <= 10^4 and a trial state at every k-point")
    kinetic, rho = fmpq(0), {}
    for k, size, columns in zip(ks, sizes, d["C"]):
        waves, weight = plane_waves(k, ecut), fmpq(2 * size, model.m**3)
        if len(columns) != model.pairs:
            raise ValueError(f"wrong electron number: {len(columns)} columns, not {model.pairs}")
        if any(len(c) != len(waves) for c in columns):
            raise ValueError(f"each column needs {len(waves)} entries, one per plane wave")
        C = fmpz_mat(len(waves), len(columns), [integer(x, -10**30, 10**30) for row in zip(*columns) for x in row])
        diagonal, r = projector_sums(waves, C)
        kinetic += weight * sum((x * q(norm2(k, G)) for x, G in zip(diagonal, waves)), fmpq(0))
        done = set()
        for G in r:                             # average over the symmetries
            if G not in done:
                star = orbit(G)
                done |= star
                value = weight * sum((r.get(H, fmpq(0)) for H in star), fmpq(0)) / len(star)
                for H in star:
                    rho[H] = rho.get(H, fmpq(0)) + value
    potential = sum((v * rho.get(G, fmpq(0)) for G, v in model.V.items()), fmpq(0))
    return model.unit * kinetic + potential + model.half_d(rho), rho


# --- verdicts -------------------------------------------------------------------------------------------------------------

def decimal(x, digits=4):
    """An upper bound for display only, rounded up."""
    return outward.above(x, f"#.{digits}g")


def check(cert, out=print, jobs=1):
    """Returns the verdicts on E_low and E_high."""
    if type(cert) is not dict or set(cert) - {"description"} != {"format", "model", "precision_bits", "E_low", "E_high",
                                                                 "kpoints", "lower", "upper"}:
        raise ValueError("missing or unknown field in certificate")
    if cert["format"] != "rhf3/1":
        raise ValueError("unknown format")
    ctx.prec = integer(cert["precision_bits"], 53, 4096)
    model = Model(cert["model"])
    ks = [tuple(exact(x) for x in k) for k in cert["kpoints"]]
    sizes = model.orbit_sizes(ks)
    E_low, E_high = exact(cert["E_low"]), exact(cert["E_high"])
    if E_low > E_high:
        raise ValueError("E_low > E_high")
    E_low, E_high = arb(q(E_low)), arb(q(E_high))
    out(f"model: {json.dumps(cert['model'], sort_keys=True)}")
    out("assumes: the model above, read as exact numbers: no exchange or correlation, G = 0 dropped, this k-grid only; "
        "it is a model crystal, not a real material")
    up, rho_up = upper_bound(cert["upper"], model, ks, sizes)
    low, why = None, ""
    try:
        low, rho = lower_bound(cert, model, ks, sizes, jobs)
    except band1.Undecided as e:
        why = str(e)
    proven = low is not None
    v_low = "VERIFIED" if proven and E_low <= low else "REFUTED" if E_low > up else "UNKNOWN"
    v_high = "VERIFIED" if up <= E_high else "REFUTED" if proven and E_high < low else "UNKNOWN"
    out(f"{v_low:8} E_min >= {cert['E_low']} Ry per cell {why}".rstrip())
    out(f"{v_high:8} E_min <= {cert['E_high']} Ry per cell")
    if proven:
        density = model.half_d({G: rho_up.get(G, fmpq(0)) - rho.get(G, fmpq(0)) for G in set(rho) | set(rho_up)})
        width, density, linear = (decimal(x) for x in (up - low, density, up - low - density))
        out(f"proven width {width} = density {density} + linear problem {linear}")
    return v_low, v_high


def main(paths):
    ok = bool(paths)
    for path in paths:
        print(f"== {path}")
        try:
            with open(path) as f:
                ok &= check(json.load(f), jobs=JOBS) == ("VERIFIED", "VERIFIED")
        except (ValueError, KeyError, TypeError, AttributeError, IndexError, ZeroDivisionError) as e:
            print(f"MALFORMED {type(e).__name__}: {e}")
            ok = False
    print("ALL VERIFIED" if ok else "NOT VERIFIED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
