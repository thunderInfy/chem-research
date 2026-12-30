# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check E_low <= E_inf <= E_high for reduced Hartree-Fock in 1D, integrated over the full Brillouin zone.

    uv run experiments/rhf1k/check.py experiments/rhf1k/certificates/*.json

Model, for a cell of length 2 pi and N electron pairs per cell. gamma = (gamma_k), 0 <= k < 1, with 0 <= gamma_k <= 1 and
int Tr gamma_k dk = N, and

    E(gamma) = 2 int Tr[((p+k)^2 + V) gamma_k] dk + (kappa/2) sum_{G != 0} |rho_G|^2 / G^2,  p = -i d/dx on the cell,
    rho_G = 2 int Tr(exp(-iGx) gamma_k) dk,  V(x) = 2 sum_{G > 0} V_G cos(Gx).

E_inf is the infimum of E over all such gamma: the energy per cell of the infinite crystal among the states with the
period of the lattice. The k-grid is not part of the model, it belongs to the certificate. The proof, with the numbers of
the formulas below, is in notes/rhf-kgrid-1d.md. It needs a gap, and the certificate has to prove it for every k.

Rationals are read exactly and all arithmetic is in Arb balls. The matrices and their inertia come from ../band1/check.py,
parsing from ../rhf1/check.py. No float, no eigensolver, nothing from the search code.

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

    _spec = importlib.util.spec_from_file_location("rhf1_check", Path(__file__).parents[1] / "rhf1" / "check.py")
    rhf1 = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(rhf1)
except Exception as error:
    if __name__ != "__main__":
        raise
    sys.exit(internal_error(error))
band1 = rhf1.band1
exact, integer, q, fields = band1.exact, band1.integer, band1.q, rhf1.fields
Undecided = band1.Undecided


class Model:
    """The physical model. Also what rhf1.Linear needs: V and kappa."""

    def __init__(self, m):
        fields(m, [*rhf1.FIXED, "k", "pairs_per_cell", "V", "kappa"])
        for key, value in {**rhf1.FIXED, "k": "full zone"}.items():
            if m[key] != value or type(m[key]) is not type(value):
                raise ValueError(f"{key} must be {value!r}")
        self.pairs = integer(m["pairs_per_cell"], 1, 100)
        self.V, self.kappa = rhf1.coefficients(m["V"]), q(exact(m["kappa"]))
        if self.kappa < 0:
            raise ValueError("kappa must be >= 0: the energy must be convex")

    def half_d(self, rho):
        """D(rho, rho) / 2 for an even rho given by its coefficients at G > 0."""
        return sum((arb(self.kappa) * r * r / (G * G) for G, r in rho.items()), arb(0))


def negatives(linear, k, ecut, mu, reduced):
    return band1.negatives(band1.matrix(linear, (k,), ecut, mu, reduced), arb_mat)


def prove_gap(linear, k, ecut, mu, g, pairs):
    """Exactly `pairs` levels of H(k) lie below mu, and none in (mu-g, mu+g). Section 4, (i) and (ii)."""
    if negatives(linear, k, ecut, mu - g, False) < pairs:
        raise Undecided(f"gap: fewer than {pairs} levels proven below mu-g at k={k}")
    if negatives(linear, k, ecut, mu + g, True) > pairs:
        raise Undecided(f"gap: level {pairs + 1} not proven above mu+g at k={k}")


def aliasing(pairs, n, top, g, eta, r):
    """A(eta, r) of (5), after checking the strip condition (4). top = mu + v."""
    size = (arb(q(Fraction(1, 4 * n * n) + eta * eta))).sqrt()          # largest distance to a grid point
    g, e, r = arb(q(g)), arb(q(eta)), arb(q(r))
    if not g - size * size - 2 * size * (g + top).sqrt() - r > 0:
        raise Undecided(f"strip: condition (4) fails for n={n}, eta={eta}: finer grid or smaller eta needed")
    T = top + e * e + r
    R = ((T / 2) ** 2 + (2 * e * T.sqrt() + r) ** 2).sqrt()
    return 2 * pairs * R / ((2 * arb.pi() * e * n).exp() - 1)


def trial(linear, k, point, pairs):
    """Tr(H(k) P) and {G > 0: Tr(exp(-iGx) P)} for the projector P on the columns of C."""
    G0, C = integer(point["first_G"], -10**4, 10**4), point["C"]
    size = len(C)
    if size < pairs or any(len(row) != pairs for row in C):
        raise ValueError("C must have one column per electron pair, rows = plane waves")
    P = rhf1.projector(fmpq_mat(size, pairs, [q(exact(x)) for row in C for x in row]))
    h = {G: arb(sum((P[a + G, a] for a in range(size - G)), fmpq(0))) for G in range(1, size)}
    energy = arb(sum((P[a, a] * q((k + G0 + a) ** 2) for a in range(size)), fmpq(0)))
    return energy + 2 * sum((v * h[G] for (G,), v in linear.V.items() if G in h), arb(0)), h


def bounds(model, c):
    """Proven lower and upper bound on E_inf and the three parts of their difference, or Undecided."""
    fields(c, ["n", "ecut", "rho", "gap", "eta", "density_strip", "points"])
    fields(c["gap"], ["mu", "g"])
    fields(c["density_strip"], ["eta", "r"])
    n, N, ecut, rho = integer(c["n"], 1, 10**4), model.pairs, exact(c["ecut"]), rhf1.coefficients(c["rho"])
    mu, g, eta = exact(c["gap"]["mu"]), exact(c["gap"]["g"]), exact(c["eta"])
    eta2, r = exact(c["density_strip"]["eta"]), exact(c["density_strip"]["r"])
    if ecut < 0 or min(g, eta, eta2, r) <= 0:
        raise ValueError("need ecut >= 0 and g, eta, r > 0")
    # k = i/n for 0 <= i <= n/2; the point -k has the same levels and the same density
    if type(c["points"]) is not list or len(c["points"]) != n // 2 + 1:
        raise ValueError("need one entry for every k = i/n in [0, 1/2]")

    linear = rhf1.Linear(model, rho)
    v = sum((abs(x) for x in linear.V.values()), arb(0))
    low, linear_gap, root, dens = arb(0), arb(0), arb(0), {}
    for i, point in enumerate(c["points"]):
        fields(point, ["levels", "first_G", "C"])
        k, weight = Fraction(i, n), arb(1 if 2 * i in (0, n) else 2) / n
        prove_gap(linear, k, ecut, mu, g, N)
        levels = [exact(x) for x in point["levels"]]
        if len(levels) != N or levels != sorted(levels):
            raise ValueError("need a lower bound for each of the N lowest levels, in increasing order")
        for j, x in enumerate(levels):
            if negatives(linear, k, ecut, x, True) > j:
                raise Undecided(f"level {j + 1} at k={k} is not proven to be above {x}")
        l = arb(q(sum(levels, Fraction(0))))
        u, h = trial(linear, k, point, N)
        excess = (u - l).upper()                                        # u >= f(k) >= l
        low, linear_gap = low + weight * l, linear_gap + weight * excess
        root += weight * (2 * N * excess / arb(q(g))).sqrt()
        for G, x in h.items():
            dens[G] = dens.get(G, arb(0)) + 2 * weight * x
    top = arb(q(mu)) + v                                                # > 0, as a level lies below mu
    A = aliasing(N, n, top, g, eta, Fraction(0))
    B = aliasing(N, n, top, g, eta2, r) / arb(q(r))
    distance = {G: dens.get(G, arb(0)) - arb(rho.get(G, fmpq(0))) for G in set(dens) | set(rho)}
    far = (2 * model.half_d(distance)).upper().sqrt() + (arb(model.kappa) * arb.pi() ** 2 / 3).sqrt() * (2 * root + 2 * B)
    parts = {"k-grid": 4 * A, "density": far * far / 2, "linear problem": 2 * linear_gap}
    low = 2 * low - 2 * A - model.half_d({G: arb(x) for G, x in rho.items()})
    return low, low + sum(parts.values(), arb(0)), parts


def check(cert, out=print):
    """Returns the verdicts on E_low and E_high."""
    if type(cert) is not dict or set(cert) - {"description"} != {"format", "model", "precision_bits", "E_low", "E_high",
                                                                 "proof"}:
        raise ValueError("missing or unknown field in certificate")
    if cert["format"] != "rhf1k/1":
        raise ValueError("unknown format")
    ctx.prec = integer(cert["precision_bits"], 53, 4096)
    model = Model(cert["model"])
    E_low, E_high = q(exact(cert["E_low"])), q(exact(cert["E_high"]))
    if E_low > E_high:
        raise ValueError("E_low > E_high")
    out(f"model: {json.dumps(cert['model'], sort_keys=True)}")
    out("assumes: the model above, read as exact numbers: no exchange or correlation, G = 0 dropped, states with the period "
        "of the lattice; nothing about whether it describes a real material")
    try:
        low, up, parts = bounds(model, cert["proof"])
    except (Undecided, ZeroDivisionError) as e:
        out(f"UNKNOWN  both bounds: {str(e) or 'singular block'}")
        return "UNKNOWN", "UNKNOWN"
    v_low = "VERIFIED" if E_low <= low else "REFUTED" if E_low > up else "UNKNOWN"
    v_high = "VERIFIED" if up <= E_high else "REFUTED" if E_high < low else "UNKNOWN"
    gap = cert["proof"]["gap"]
    out(f"proven: for every real k exactly {model.pairs} level(s) of -d^2/dx^2 + V + V_rho lie below mu = {gap['mu']}")
    out(f"{v_low:8} E_inf >= {cert['E_low']}")
    out(f"{v_high:8} E_inf <= {cert['E_high']}")
    out(f"proven width {rhf1.decimal(up - low)} = " + " + ".join(f"{name} {rhf1.decimal(x)}" for name, x in parts.items())
        + f"   ({cert['proof']['n']} k-points)")
    return v_low, v_high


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
            ok &= check(rhf1.parse(text), lines.append) == ("VERIFIED", "VERIFIED")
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
