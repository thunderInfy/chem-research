# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check certificates mu_low <= lambda_j(k) <= mu_high for H = |k+G|^2 + V.

    uv run experiments/band1/check.py experiments/band1/certificates/*.json

Rebuilds every matrix from the model printed in the certificate and recomputes
its inertia in exact rationals or Arb balls. No float, no eigensolver, nothing
imported from the search code. The proof is in notes/dft-scoping.md, section 1.

Per claim: VERIFIED, REFUTED (a bound is proven false) or UNKNOWN (these data
decide neither). Exit status 0 only if everything is VERIFIED.
"""
import json
import re
import sys
import time
from fractions import Fraction
from multiprocessing import get_context
from math import isqrt

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

BLOCK = 96
JOBS = 3        # processes; each distinct matrix is an independent job


class Undecided(Exception):
    pass


def exact(s):
    """An exact rational from a string of ASCII characters: an integer, a fraction, or a decimal with an exponent of at most two
    digits. Floats are refused, and so is what Fraction would also read: 1_100, spaces, a newline, the digits of other scripts."""
    if not isinstance(s, str):
        raise ValueError(f"numbers must be strings, got {s!r}")
    if not re.fullmatch(r"[+-]?[0-9]+(/0*[1-9][0-9]*|(\.[0-9]+)?([eE][+-]?[0-9]{1,2})?)", s):
        raise ValueError(f"not an integer, a fraction or a decimal: {s!r}")
    return Fraction(s)


def integer(x, low, high):
    if type(x) is not int or not low <= x <= high:
        raise ValueError(f"expected an integer in [{low}, {high}], got {x!r}")
    return x


def q(x):
    return fmpq(x.numerator, x.denominator)


# --- models: kinetic unit, V_0, {G: V_G for G != 0}, and which G exist --------

class Cosine1D:
    """-d^2/dx^2 + v0 + 2 q cos(2x), period pi. G = 2n, in exact rationals."""
    keys, dim, mat = {"kind", "q", "v0"}, 1, fmpq_mat

    def __init__(self, m):
        self.num, self.unit = q, fmpq(1)
        self.v0 = q(exact(m["v0"]))
        self.V = {(2,): q(exact(m["q"])), (-2,): q(exact(m["q"]))}

    def in_lattice(self, G):
        return G[0] % 2 == 0


class Diamond:
    """Local pseudopotential on the diamond lattice, in Ry, Arb balls.

    G in units of 2 pi/a, all components even or all odd. Origin halfway between
    the two atoms, so V_G = f(|G|^2) cos(pi (h+k+l)/4). Shells not listed are 0.
    """
    keys = {"kind", "a_angstrom", "bohr_angstrom", "form_factors_ry"}
    dim, mat = 3, arb_mat

    def __init__(self, m):
        self.num = lambda x: arb(q(x))
        a = self.num(exact(m["a_angstrom"]) / exact(m["bohr_angstrom"]))
        if not a > 0:
            raise ValueError("lattice constant must be positive")
        self.unit = (2 * arb.pi() / a) ** 2
        f = {integer(int(s), 0, 100): exact(v) for s, v in m["form_factors_ry"].items()}
        if {str(s) for s in f} != set(m["form_factors_ry"]):
            raise ValueError("shells must be written as plain integers")
        self.v0 = self.num(f.pop(0, Fraction(0)))
        r = arb(2).sqrt() / 2
        cosine = [arb(1), r, arb(0), -r, arb(-1), -r, arb(0), r]
        self.V = {}
        for G in box(isqrt(max(f, default=0)), 3):
            s = sum(x * x for x in G)
            if self.in_lattice(G) and s in f and sum(G) % 8 not in (2, 6):
                self.V[G] = self.num(f[s]) * cosine[sum(G) % 8]

    def in_lattice(self, G):
        return len({x % 2 for x in G}) == 1


MODELS = {"cosine-1d": Cosine1D, "diamond-local-pseudopotential": Diamond}


def box(r, dim):
    pts = [()]
    for _ in range(dim):
        pts = [p + (x,) for p in pts for x in range(-r, r + 1)]
    return pts


# --- the two matrices ---------------------------------------------------------

def norm2(k, G):
    return sum((a + b) ** 2 for a, b in zip(k, G))


def matrix(model, k, ecut, mu, reduced):
    """H_PP - mu, or (reduced) H_PP - mu - V_PQ D^-1 V_QP, as rows."""
    r = isqrt(int(ecut)) + 2 + int(max(abs(x) for x in k))
    P = [G for G in box(r, model.dim) if model.in_lattice(G) and norm2(k, G) <= ecut]
    P.sort(key=lambda G: (-norm2(k, G), G))      # large pivots first
    index = {G: i for i, G in enumerate(P)}
    zero, mu = model.num(Fraction(0)), model.num(mu)
    A = [[zero] * len(P) for _ in P]
    outside = {}
    for G, i in index.items():
        A[i][i] = model.unit * model.num(norm2(k, G)) + model.v0 - mu
        for d, v in model.V.items():
            H = tuple(a + b for a, b in zip(G, d))
            if H in index:
                A[i][index[H]] = v
            else:
                outside.setdefault(H, []).append((i, v))
    if reduced:
        shift = model.v0 - sum((abs(v) for v in model.V.values()), zero) - mu
        # H_QQ - mu >= unit*|k+G|^2 + shift > unit*Ecut + shift on all of Q
        if not model.unit * model.num(ecut) + shift > 0:
            raise Undecided("delta <= 0 (or not provably positive): raise Ecut")
        for H, row in outside.items():
            d = model.unit * model.num(norm2(k, H)) + shift
            for i, v in row:
                for j, w in row:
                    A[i][j] -= v * w / d
    return A


def negatives(A, mat):
    """Number of negative eigenvalues of the symmetric matrix A, by block LDL^T.

    Haynsworth: in(A) = in(B) + in(A22 - C^T B^-1 C), B the leading block. Every
    scalar pivot must have a certain sign, so A is also proven nonsingular.
    """
    count = 0
    while A:
        b, n = min(BLOCK, len(A)), len(A)
        L = [row[:b] for row in A[:b]]
        for p in range(b):
            piv = L[p][p]
            if piv < 0:
                count += 1
            elif not piv > 0:
                raise Undecided("a pivot is not provably nonzero")
            for i in range(p + 1, b):
                t = L[p][i] / piv
                for j in range(i, b):
                    L[i][j] -= t * L[p][j]
        if n == b:
            break
        m = n - b
        B = mat(b, b, [x for row in A[:b] for x in row[:b]])
        C = mat(b, m, [x for row in A[:b] for x in row[b:]])
        U = (C.transpose() * B.solve(C)).entries()
        A = [[x - y for x, y in zip(A[b + i][b:], U[i * m:(i + 1) * m])] for i in range(m)]
    return count


# --- claims -------------------------------------------------------------------

class Checker:
    def __init__(self, cert):
        if set(cert) - {"format", "description", "model", "precision_bits",
                        "assumptions", "claims", "gaps"}:
            raise ValueError("unknown field in certificate")
        if cert["format"] != "band1/1":
            raise ValueError("unknown format")
        ctx.prec = integer(cert["precision_bits"], 53, 4096)
        m = cert["model"]
        if m["kind"] not in MODELS or set(m) != MODELS[m["kind"]].keys:
            raise ValueError("unknown model or model fields")
        self.model = MODELS[m["kind"]](m)
        self.cert, self.cache = cert, {}

    def count(self, k, ecut, mu, reduced):
        key = (k, ecut, mu, reduced)
        if key not in self.cache:
            try:
                n = negatives(matrix(self.model, k, ecut, mu, reduced), self.model.mat)
            except (Undecided, ZeroDivisionError) as e:
                n = str(e) or "singular block"
            self.cache[key] = n
        return self.cache[key]

    def above(self, k, ecut, mu, j):
        """True if lambda_j > mu is proven, else the reason it is not."""
        n = self.count(k, ecut, mu, True)
        return n if isinstance(n, str) else n <= j - 1 or f"at most {n} eigenvalues below {mu}"

    def below(self, k, ecut, mu, j):
        """True if lambda_j < mu is proven, else the reason it is not."""
        n = self.count(k, ecut, mu, False)
        return n if isinstance(n, str) else n >= j or f"at least {n} eigenvalues below {mu}"

    def parse(self, c):
        if set(c) != {"k", "j", "mu_low", "mu_high", "ecut"}:
            raise ValueError("bad claim fields")
        k = tuple(exact(x) for x in c["k"])
        if len(k) != self.model.dim:
            raise ValueError("k has the wrong dimension")
        j, ecut = integer(c["j"], 1, 10**6), exact(c["ecut"])
        lo, hi = exact(c["mu_low"]), exact(c["mu_high"])
        if ecut < 0 or lo > hi:
            raise ValueError("need ecut >= 0 and mu_low <= mu_high")
        return k, j, ecut, lo, hi

    def prefill(self):
        """Compute the distinct inertias of all claims in parallel."""
        keys = {}
        for c in self.cert["claims"]:
            k, _, ecut, lo, hi = self.parse(c)
            keys[k, ecut, lo, True] = keys[k, ecut, hi, False] = None
        with get_context("spawn").Pool(JOBS, start_worker, (self.cert,)) as pool:
            self.cache.update(zip(keys, pool.map(work, keys, chunksize=1)))

    def claim(self, c):
        k, j, ecut, lo, hi = self.parse(c)
        low, high = self.above(k, ecut, lo, j), self.below(k, ecut, hi, j)
        if low is True and high is True:
            return "VERIFIED", "", (lo, hi)
        if low is not True and self.below(k, ecut, lo, j) is True:
            return "REFUTED", f"lambda_{j} < mu_low is proven", None
        if high is not True and self.above(k, ecut, hi, j) is True:
            return "REFUTED", f"lambda_{j} > mu_high is proven", None
        return "UNKNOWN", str(low if low is not True else high), None

    def run(self, out=print):
        out(f"model: {json.dumps(self.cert['model'], sort_keys=True)}")
        out("assumes: the model above, read as exact decimals; nothing about whether it "
            "describes a real material; bounds hold at the listed k only")
        ok, proven = True, {}
        if not self.cert["claims"]:
            raise ValueError("no claims")
        for c in self.cert["claims"]:
            verdict, why, bounds = self.claim(c)
            ok &= verdict == "VERIFIED"
            if bounds:
                old = proven.get((tuple(c["k"]), c["j"]), bounds)
                proven[tuple(c["k"]), c["j"]] = max(old[0], bounds[0]), min(old[1], bounds[1])
            out(f"{verdict:8} k=({','.join(c['k'])}) j={c['j']} Ecut={c['ecut']} "
                f"[{c['mu_low']}, {c['mu_high']}] {why}".rstrip())
        for g in self.cert.get("gaps", []):
            up = proven.get((tuple(g["upper"]["k"]), g["upper"]["j"]))
            dn = proven.get((tuple(g["lower"]["k"]), g["lower"]["j"]))
            good = bool(up and dn) and (exact(g["low"]) <= up[0] - dn[1]
                                        and up[1] - dn[0] <= exact(g["high"]))
            ok &= good
            out(f"{'VERIFIED' if good else 'UNKNOWN':8} lambda_{g['upper']['j']}({','.join(g['upper']['k'])})"
                f" - lambda_{g['lower']['j']}({','.join(g['lower']['k'])}) in [{g['low']}, {g['high']}]")
        return ok


def start_worker(cert):
    global WORKER
    WORKER = Checker(cert)


def work(key):
    return WORKER.count(*key)


def main(paths):
    ok = bool(paths)
    for path in paths:
        t = time.time()
        print(f"== {path}")
        try:
            with open(path) as f:
                checker = Checker(json.load(f))
            if len(checker.cert["claims"]) > 1:
                checker.prefill()
            ok &= checker.run()
            print(f"{time.time() - t:.1f}s", flush=True)
        except (ValueError, KeyError, TypeError, AttributeError, ZeroDivisionError) as e:
            print(f"MALFORMED {type(e).__name__}: {e}")
            ok = False
    print("ALL VERIFIED" if ok else "NOT VERIFIED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
