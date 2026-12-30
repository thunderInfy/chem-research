# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check E_low <= E_min <= E_high for reduced Hartree-Fock in a 1D periodic cell.

    uv run experiments/rhf1/check.py experiments/rhf1/certificates/*.json

Model, for a cell of length 2 pi, n k-points k = shift + i/n and N electron pairs per cell. gamma = (gamma_k) with
0 <= gamma_k <= 1 and (1/n) sum_k Tr gamma_k = N, and

    E(gamma) = (2/n) sum_k Tr[(-d^2/dx^2 + V) gamma_k] + (kappa/2) sum_{G != 0} |rho_G|^2 / G^2,
    rho_G = integral over the cell of rho(x) exp(-iGx) dx,  rho_0 = 2N,  V(x) = 2 sum_{G > 0} V_G cos(Gx).

E_min is the infimum of E over all such gamma. The proof is in notes/rhf-1d.md. Energies are per cell, V_0 = 0.

Everything is exact rational arithmetic, except the inertia of the matrices for the eigenvalue bounds, which uses Arb
balls and the functions `matrix` and `negatives` of ../band1/check.py. No float, no eigensolver, nothing imported from the
search code; the width is printed with src/chemcert/outward.py.

Exit codes: 0 only if both bounds of every certificate are VERIFIED; 1 if not, also for a file that is missing or malformed;
3 for an internal error, with nothing proven.
"""
import importlib.util
import json
import os
import sys
import traceback
from fractions import Fraction
from pathlib import Path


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


try:
    from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

    _spec = importlib.util.spec_from_file_location("band1_check", Path(__file__).parents[1] / "band1" / "check.py")
    band1 = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(band1)
    _spec = importlib.util.spec_from_file_location("outward", Path(__file__).parents[2] / "src" / "chemcert" / "outward.py")
    outward = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(outward)
except Exception as error:
    if __name__ != "__main__":
        raise
    sys.exit(internal_error(error))
exact, integer, q = band1.exact, band1.integer, band1.q

FIXED = {"kind": "rhf-1d", "cell_length": "2*pi", "kinetic": "-d^2/dx^2", "spin_factor": 2}


def fields(d, names):
    if type(d) is not dict or set(d) != set(names):
        raise ValueError(f"expected exactly the fields {sorted(names)}")


def coefficients(d):
    """{G: value} for G = 1, 2, ...; the coefficient of -G is the same (even functions)."""
    out = {integer(int(G), 1, 10**4): q(exact(v)) for G, v in d.items()}
    if {str(G) for G in out} != set(d):
        raise ValueError("G must be written as a plain positive integer")
    return out


class Model:
    def __init__(self, m):
        fields(m, [*FIXED, "grid", "pairs_per_cell", "V", "kappa"])
        for key, value in FIXED.items():
            if m[key] != value or type(m[key]) is not type(value):
                raise ValueError(f"{key} must be {value!r}")
        fields(m["grid"], ["n", "shift"])
        self.n = integer(m["grid"]["n"], 1, 10**4)
        self.k = [exact(m["grid"]["shift"]) + Fraction(i, self.n) for i in range(self.n)]
        self.pairs = integer(m["pairs_per_cell"], 1, 10**4)
        self.V, self.kappa = coefficients(m["V"]), q(exact(m["kappa"]))
        if self.kappa < 0:
            raise ValueError("kappa must be >= 0: the energy must be convex")

    def half_d(self, rho):
        """D(rho, rho) / 2 for an even rho given by its coefficients at G > 0."""
        return sum((self.kappa * r * r / (G * G) for G, r in rho.items()), fmpq(0))


class Linear:
    """-d^2/dx^2 + V + V_rho in the form band1.matrix expects, in Arb balls."""
    dim, mat = 1, arb_mat

    def __init__(self, model, rho):
        self.unit, self.v0, self.V = arb(1), arb(0), {}
        for G in set(model.V) | set(rho):
            v = model.V.get(G, fmpq(0)) + model.kappa * rho.get(G, fmpq(0)) / (G * G)
            self.V[(G,)] = self.V[(-G,)] = arb(v)

    @staticmethod
    def num(x):
        return arb(q(x))

    @staticmethod
    def in_lattice(G):
        return True


def lower_bound(model, d):
    """A lower bound on E_min from any trial rho, or raises Undecided."""
    fields(d, ["ecut", "rho", "levels"])
    rho, ecut = coefficients(d["rho"]), exact(d["ecut"])
    if ecut < 0:
        raise ValueError("ecut must be >= 0")
    if len(d["levels"]) != model.n or any(not ls for ls in d["levels"]):
        raise ValueError("need at least one level at every k-point of the grid")
    linear, bounds, floor = Linear(model, rho), [], None
    for k, levels in zip(model.k, d["levels"]):
        levels = [exact(x) for x in levels]
        if levels != sorted(levels):
            raise ValueError("levels must be in increasing order")
        count = {}
        for j, mu in enumerate(levels, 1):
            if mu not in count:
                count[mu] = band1.negatives(band1.matrix(linear, (k,), ecut, mu, True), arb_mat)
            if count[mu] > j - 1:
                raise band1.Undecided(f"level {j} at k={k} is not proven to be above {mu}")
        bounds += levels
        # every level that is not listed at this k is at least the last one listed
        floor = levels[-1] if floor is None else min(floor, levels[-1])
    states = model.pairs * model.n
    lowest = sorted(x for x in bounds if x < floor)[:states]
    total = sum(lowest, Fraction(0)) + (states - len(lowest)) * floor
    return fmpq(2, model.n) * q(total) - model.half_d(rho), rho


def projector(C):
    """C (C^T C)^-1 C^T for a rational matrix C; fails if the columns are dependent."""
    return C * (C.transpose() * C).solve(C.transpose())


def upper_bound(model, d):
    """E(gamma) for an explicit admissible gamma, and its density. gamma_k is a convex
    combination of orthogonal projectors, so 0 <= gamma_k <= 1 holds by construction."""
    if len(d) != model.n:
        raise ValueError("need a trial state at every k-point of the grid")
    trace, energy, rho = Fraction(0), fmpq(0), {}
    for k, parts in zip(model.k, d):
        if sum((exact(p["weight"]) for p in parts), Fraction(0)) != 1:
            raise ValueError("weights at a k-point must sum to 1")
        for part in parts:
            fields(part, ["weight", "first_G", "C"])
            w, G0, C = exact(part["weight"]), integer(part["first_G"], -10**4, 10**4), part["C"]
            if w < 0:
                raise ValueError("weights must be >= 0")
            if not C:
                continue               # the zero projector
            size, rank = len(C), len(C[0])
            if not 1 <= rank <= size or any(len(row) != rank for row in C):
                raise ValueError("C must be a full rectangular matrix, rows = plane waves")
            P = projector(fmpq_mat(size, rank, [q(exact(x)) for row in C for x in row]))
            trace += w * rank
            f = q(w) * fmpq(2, model.n)
            for a in range(size):
                energy += f * P[a, a] * q((k + G0 + a) ** 2)
            for G in range(1, size):
                rho[G] = rho.get(G, fmpq(0)) + f * sum((P[a + G, a] for a in range(size - G)), fmpq(0))
    if trace != model.pairs * model.n:
        raise ValueError(f"wrong electron number: {trace / model.n} pairs per cell, not {model.pairs}")
    energy += 2 * sum((v * rho.get(G, fmpq(0)) for G, v in model.V.items()), fmpq(0))
    return energy + model.half_d(rho), rho


def decimal(x, digits=6):
    """An upper bound for display only, rounded up."""
    return outward.above(x, f"#.{digits}g")


def check(cert, out=print):
    """Returns the verdicts on E_low and E_high."""
    if type(cert) is not dict or set(cert) - {"description"} != {"format", "model", "precision_bits", "E_low",
                                                                 "E_high", "lower", "upper"}:
        raise ValueError("missing or unknown field in certificate")
    if cert["format"] != "rhf1/1":
        raise ValueError("unknown format")
    ctx.prec = integer(cert["precision_bits"], 53, 4096)
    model = Model(cert["model"])
    E_low, E_high = q(exact(cert["E_low"])), q(exact(cert["E_high"]))
    if E_low > E_high:
        raise ValueError("E_low > E_high")
    out(f"model: {json.dumps(cert['model'], sort_keys=True)}")
    out("assumes: the model above, read as exact numbers: no exchange or correlation, G = 0 dropped, this k-grid only; "
        "nothing about whether it describes a real material")
    up, rho_up = upper_bound(model, cert["upper"])
    low, why = None, ""
    try:
        low, rho = lower_bound(model, cert["lower"])
    except (band1.Undecided, ZeroDivisionError) as e:
        why = str(e) or "singular block"
    if low is None:
        v_low = "REFUTED" if E_low > up else "UNKNOWN"
        v_high = "VERIFIED" if up <= E_high else "UNKNOWN"
    else:
        v_low = "VERIFIED" if E_low <= low else "REFUTED" if E_low > up else "UNKNOWN"
        v_high = "VERIFIED" if up <= E_high else "REFUTED" if E_high < low else "UNKNOWN"
    out(f"{v_low:8} E_min >= {cert['E_low']} {why}".rstrip())
    out(f"{v_high:8} E_min <= {cert['E_high']}")
    if low is not None:
        diff = {G: rho_up.get(G, fmpq(0)) - rho.get(G, fmpq(0)) for G in set(rho) | set(rho_up)}
        density = model.half_d(diff)
        out(f"proven width {decimal(up - low)} = density {decimal(density)} + linear problem {decimal(up - low - density)}")
    return v_low, v_high


def parse(text):
    try:
        return json.loads(text)
    except RecursionError:
        raise ValueError("JSON nested too deeply") from None


def main(paths):
    ok = bool(paths)
    for path in paths:
        print(f"== {path}")
        try:
            text = Path(path).read_text()
        except OSError as e:
            print(f"{path}: {e.strerror}", file=sys.stderr)
            ok = False
            continue
        except ValueError as e:  # not UTF-8
            print(f"MALFORMED {type(e).__name__}: {e}")
            ok = False
            continue
        lines = []  # printed when the check has ended: no verdict before an internal error
        try:
            ok &= check(parse(text), lines.append) == ("VERIFIED", "VERIFIED")
        except (ValueError, KeyError, TypeError, AttributeError, IndexError, ZeroDivisionError) as e:
            lines.append(f"MALFORMED {type(e).__name__}: {e}")
            ok = False
        print(*lines, sep="\n")
    print("ALL VERIFIED" if ok else "NOT VERIFIED")
    return 0 if ok else 1


if __name__ == "__main__":
    try:
        code = main(sys.argv[1:])
        sys.stdout.flush()
    except Exception as error:
        code = internal_error(error)
    sys.exit(code)
