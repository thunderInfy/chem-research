# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Checker for hcp helium (two atoms, N = 2 bands, reduced Hartree-Fock): (3)' at k = 0, and the sum of the 2 lowest levels at ONE k-point.
No energy is certified.

    uv run experiments/rhfhcp/kpoint.py kinetic 0.3            # proves (3)' for this a, with the parameters of KINETIC
    uv run experiments/rhfhcp/kpoint.py check 0,0,0 10,10,0    # k = (j1/41, j2/41, j3/24)
    uv run experiments/rhfhcp/kpoint.py control 1              # one of the controls of PLAN.md
    each writes its numbers to cache/rhfhcp-<command>-<argument>.json

Lattice: a^2 = 27.38 bohr^2, ideal c/a, u = (2 pi/a)^2, atoms at +-(1/3, 2/3, 1/4). G = (h, k, l) in Miller indices and
|K|^2/u = 4/3 (x^2 + x y + y^2) + 3/8 z^2 for K = (x, y, z) = G + j/m. With 12 | m and 12 | j the number t = m^2 |K|^2/u is an integer,
and t is all that the functions of ../rhfblock/kpoint.py ask of a lattice. Notes: notes/hcp-helium-kpoint.md (proofs, and why each import is
allowed), notes/rhf-block-kpoint.md for (6N) and (8N), notes/rhf-kgrid-3d.md for the primed numbers.

Trust base: as in ../rhfblock/kpoint.py. Not trusted: scipy, BLAS, LAPACK, the trial vectors, the weights p and w, the density.

Exit codes: 0 every argument is proven (or its control has run), 1 not, 2 usage, 3 internal error, nothing proven.
"""
import importlib.util
import json
import os
import re
import resource
import sys
import time
import traceback
from fractions import Fraction as Fr
from math import isqrt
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


HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


try:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    block = load("rhfhcp_block", HERE.parent / "rhfblock" / "kpoint.py")      # our own copy of the module: `products` is replaced in it below
    q = block.q

    import numpy as np
    from flint import arb, ctx
except Exception as error:
    if __name__ != "__main__":
        raise
    sys.exit(internal_error(error))

need, within, above, ball, NotProven = q.need, q.within, q.above, q.ball, q.NotProven
WBITS, VBITS = q.WBITS, q.VBITS
A2 = Fr("27.38")                                                              # a^2 = 7.4^2/2
GRID = (41, 41, 24)
G2, G2_FAR, TRIAL = 711, 1400, 485                                            # units of u: |G| <= 32.0 bohr^-1; tail; trial vectors, 699 Ry
DEFAULT = {"pairs": [("0.3", "1.17"), ("0.7", "5.77")], "nu": "0.625", "U": "-0.083", "c": 2, "E": 14, "F": 208}
# (3)' at k = 0, in units of u: E and F, floor = nu', s = decay of the weights p, part = alpha/(1 - a)
KINETIC = {"0.3": {"E": 28, "F": 312, "floor": "-0.14", "c": 2, "s": 3, "part": "0.1"},
           "0.7": {"E": 42, "F": 312, "floor": "-2.1", "c": 3, "s": 2, "part": "0.1"}}


# --- the lattice --------------------------------------------------------------------------------------------------------------

def need_k(j, m):
    q.need_k(j, m)
    need(m % 12 == 0 and all(i % 12 == 0 for i in j), "k = j/m needs 12 | m and 12 | j, so that m^2 |K|^2/u is an integer")


def norm(G, j, m):
    """t = m^2 |G + j/m|^2/u = 6 (32 (p^2 + p q + q^2) + 9 r^2) with (p, q, r) = (m G + j)/12."""
    x, y, z = (((m // 12) * G + np.array(j, G.dtype) // 12)).T
    return 6 * (32 * (x * x + x * y + y * y) + 9 * z * z)


def grid_point(n):
    """(j, m) for k = (n1/41, n2/41, n3/24)."""
    m = 12 * 41 * 24
    return tuple(m // L * i for i, L in zip(n, GRID)), m


class HCP(block.SC):
    """Coordinates are the Miller indices, as in SC; |K|^2 is another quadratic form."""

    @staticmethod
    def reach(j, m, cut):
        """|h + j1/m|, |k + j2/m| <= sqrt(cut), because x^2 + x y + y^2 >= 3/4 x^2; |l + j3/m| <= sqrt(8/3 cut)."""
        far = max(map(abs, j)) // m + 2
        return isqrt((Fr(cut)).__floor__()) + far, isqrt((Fr(cut) * 8 / 3).__floor__()) + far

    @staticmethod
    def count(j, m, cut):
        """Number of K with |K|^2 <= cut u, without listing them: for each h, k an interval of l, by integer square roots."""
        need_k(j, m)
        top, step, (p, q_, r) = (Fr(cut) * m * m).__floor__(), m // 12, (i // 12 for i in j)
        if top < 0:
            return 0
        side, total = HCP.reach(j, m, cut)[0], 0
        for h in range(-side, side + 1):
            for k in range(-side, side + 1):
                x, y = step * h + p, step * k + q_
                rest = top // 6 - 32 * (x * x + x * y + y * y)                # 9 (step l + r)^2 <= rest
                if rest >= 0:
                    s = isqrt(rest // 9)
                    total += (s - r) // step + (s + r) // step + 1
        return total

    @staticmethod
    def fits(largest, j, m):
        """|p|, |q|, |r| <= x gives t <= 6 (96 + 9) x^2 = 630 x^2."""
        need(630 * ((m // 12) * largest + max(map(abs, j)))**2 < 2**62, "|K|^2 may not fit into 64 bits")

    @staticmethod
    def waves(j, m, cut):
        need_k(j, m)
        top = (Fr(cut) * m * m).__floor__()
        need(top >= 0, "a negative cutoff")
        side, height = HCP.reach(j, m, cut)
        HCP.fits(max(side, height), j, m)
        r, z = np.arange(-side, side + 1), np.arange(-height, height + 1)
        G = np.stack(np.meshgrid(r, r, z, indexing="ij"), -1).reshape(-1, 3)
        t = norm(G, j, m)
        G, t = G[t <= top], t[t <= top]
        order = np.argsort(t, kind="stable")
        HCP.check_list(G[order], t[order], j, m, cut)
        return G[order], t[order]

    @staticmethod
    def check_list(G, t, j, m, cut):
        """The list holds every wave up to cut once: different triples, right t, all inside, and as many as `count` says."""
        need_k(j, m)
        need(G.dtype == t.dtype == np.int64 and t.ndim == 1 and G.shape == (len(t), 3), "the waves must be int64 arrays, N x 3 and N")
        need(within(G, 2**40), "a wave in the list is too large")
        HCP.fits(int(abs(G).max()) if len(G) else 0, j, m)
        need(len(np.unique(G, axis=0)) == len(G), "repeated wave")
        need((t == norm(G, j, m)).all() and (t <= (Fr(cut) * m * m).__floor__()).all(), "wrong wave in the list")
        need(len(G) == HCP.count(j, m, cut), "the list of plane waves is not complete")


# --- symmetry and structure factor --------------------------------------------------------------------------------------------------

def _group():
    """The 24 operations on (h, k, l) as (matrix, flip): f(G M) = sign f(G), sign = (-1)^l if flip, for V and for a density of this crystal."""
    make = [(np.array(M), flip) for M, flip in (([[0, -1, 0], [1, -1, 0], [0, 0, 1]], 0), ([[0, 1, 0], [1, 0, 0], [0, 0, -1]], 0),
                                                ([[-1, 0, 0], [0, -1, 0], [0, 0, -1]], 0), ([[1, 0, 0], [0, 1, 0], [0, 0, -1]], 1))]
    found = {(tuple(np.eye(3, dtype=int).ravel().tolist()), 0)}
    while True:
        new = found | {(tuple((np.array(M).reshape(3, 3) @ R).ravel().tolist()), f ^ e) for M, f in found for R, e in make}
        if new == found:
            return [(np.array(M, np.int64).reshape(3, 3), f) for M, f in sorted(found)]
        found = new


GROUP = _group()
# 2 cos(2 pi n/12) = x + y sqrt(3)
TWO_COS = np.array([(2, 0), (0, 1), (1, 0), (0, 0), (-1, 0), (0, -1), (-2, 0), (0, -1), (-1, 0), (0, 0), (1, 0), (0, 1)])


def structure(G):
    """S_G = 2 cos(2 pi (h/3 + 2k/3 + l/4)) as integers (x, y), S = x + y sqrt(3); the phase is (4h + 8k + 3l)/12."""
    return TWO_COS[(4 * G[:, 0] + 8 * G[:, 1] + 3 * G[:, 2]) % 12]


def symmetry(G):
    """For every G: representative (the largest image in lexicographic order), sign, and whether the symmetry forces the value 0."""
    h = int(abs(G).max()) * 2 + 1
    images = np.stack([G @ M for M, _ in GROUP])
    key = ((images[..., 0] + h) * (2 * h + 1) + images[..., 1] + h) * (2 * h + 1) + images[..., 2] + h
    signs = np.stack([1 - 2 * (flip * (G[:, 2] % 2)) for _, flip in GROUP])
    best, rows = key.argmax(0), np.arange(len(G))
    same = key == key[best, rows]
    zero = (same & (signs != signs[best, rows])).any(0)
    return images[best, rows], signs[best, rows], zero


# --- the operator -----------------------------------------------------------------------------------------------------------------

class Potential:
    """As q.Potential, for this cell. rho: {representative: Fraction}, zero elsewhere and at the orbits that the symmetry forces to 0; rho_0 = 4
    is not used, because W_0 = 0. The attributes are those that ../rhfblock/kpoint.py reads."""

    def __init__(self, rho, g2=G2, far=G2_FAR, rational=None):
        ctx.prec = 128
        self.g2, self.psp = g2, {name: ball(x) for name, x in q.HELIUM.items()}
        self.unit = 4 * arb.pi()**2 / ball(A2)
        self.omega = arb(2).sqrt() * ball(A2) * ball(A2).sqrt()               # sqrt(3)/2 a^2 c with c = sqrt(8/3) a
        self.kappa = 8 * arb.pi() / (self.omega * self.unit)
        self.G, t = HCP.waves((0, 0, 0), 12, g2)
        self.G, t = self.G[1:], t[1:]                                         # without G = 0; t = 144 |G|^2/u
        rep, self.sign, zero = symmetry(self.G)
        orbits, first, self.orbit, self.sizes = np.unique(rep, axis=0, return_index=True, return_inverse=True, return_counts=True)
        self.orbit, self.orbits, zero = self.orbit.ravel(), [tuple(x) for x in orbits.tolist()], zero[first]
        S = structure(orbits)
        need((structure(self.G) == self.sign[:, None] * S[self.orbit]).all(), "the structure factor does not have the symmetry")
        need((t == norm(orbits, (0, 0, 0), 12)[self.orbit]).all(), "|G|^2 does not have the symmetry")
        need((S[zero] == 0).all(), "an orbit that must vanish has a structure factor")
        self.zero = {G for G, z in zip(self.orbits, zero) if z}
        need(set(rho) <= set(self.orbits) - self.zero, "rho has a coefficient beyond the cutoff, not at a representative, or at a forced zero")
        root, v, W = arb(3).sqrt(), {}, []
        for G, n, (x, y) in zip(self.orbits, t[first].tolist(), S.tolist()):
            if n not in v:
                v[n] = self.v(n)
            W.append((v[n] * (x + y * root) + self.kappa * ball(rho.get(G, 0)) * 144 / n) / self.unit)
        self.W_ball = W
        rational = [round(q.fraction(x.mid()) * 2**WBITS) for x in W] if rational is None else [int(i) for i in rational]
        need(len(rational) == len(W) and max(map(abs, rational)) < 2**(WBITS + 4), "`rational` needs one integer per orbit, below 2^48")
        self.rational = rational
        self.delta = above(sum((int(s) * abs(x - ball(Fr(i, 2**WBITS))) for x, i, s in zip(W, rational, self.sizes)), arb(0)))
        self.radius = max(float(x.rad()) for x in W)
        self.W = np.array(rational, np.int64)[self.orbit] * self.sign
        self.square = sum(int(s) * x * x for s, x in zip(self.sizes, rational))
        self.modulus = Fr(sum(int(s) * abs(x) for s, x in zip(self.sizes, rational)), 2**WBITS)
        self.rho = rho
        if far:
            self.tau_direct, self.tau_far = self.tail(far)
            self.tau = (self.tau_direct + self.tau_far).upper()

    def v(self, n):
        """(1) for ONE atom in a cell of this volume, at |G|^2 = u n/144, in Ry."""
        return q.Potential.v(self, ball(Fr(n, 144)))

    def tail(self, far):
        """sum |V_G| over g2 < |G|^2/u <= far, and beyond with |S_G| <= 2 and (2). (2) bounds the sum of |v| over |G| > R, v of one atom, and does
        not depend on the volume; it uses c = sqrt(5 u)/2, valid here because the covering radius of this lattice is smaller."""
        G, t = HCP.waves((0, 0, 0), 12, far)
        S = np.abs(structure(G))                                              # (2,0), (1,0), (0,1) or (0,0)
        direct, root = arb(0), arb(3).sqrt()
        beyond = t > self.g2 * 144
        for n in np.unique(t[beyond]).tolist():
            x, y = S[t == n].sum(0).tolist()
            direct += abs(self.v(n)) * (x + y * root)
        return direct, 2 * q.tail_integral(self.psp, self.unit, (self.unit * far).sqrt())


def read_rho(path=HERE / "rho.json"):
    z = json.loads(Path(path).read_text())
    return {tuple(map(int, G.split())): Fr(x, 2**z["bits"]) for G, x in z["rho"].items()}


# --- (6N) and (8N) -----------------------------------------------------------------------------------------------------------------

_products = block.products


def products(pot, lattice, j, m, G, X):
    """`products` of ../rhfblock adds the cubic m^2 |K|^2 to the exact W X. It is replaced here by t of this lattice, exactly."""
    G, cubic, v, y = _products(pot, lattice, j, m, G, X)
    t = norm(G.astype(object), j, m)
    return G, t, v, y + (t - cubic)[:, None] * v * 2**WBITS


block.products = products                                                     # used by block.check


def check(pot, n, X, **options):
    """block.check at the grid point n, with the parameters of this crystal."""
    j, m = grid_point(n)
    return block.check(pot, HCP, j, m, X, trial=TRIAL, **{**DEFAULT, **options})


# --- (3)' at k = 0 ------------------------------------------------------------------------------------------------------------------

PBITS, CBITS, RBITS = 20, 28, 40


def off_diagonal(pot, G, t, m, n, F, p, last):
    """The weighted Schur test. For the waves K with |K|^2 > E (rows n.. of the list, and all beyond F) and any p_K > 0,
    W_QQ >= -diag(r_K), r_K = sum over K' in Q of |W_(K-K')| p_K'/p_K. p: positive integers for the list, `last` beyond F.
    Returns integers r_K 2^RBITS for the rows of the list, and one that holds for all K beyond F. All rounded up."""
    need(type(last) is int, "`last` must be a Python integer: with a numpy one the sum for K beyond F could wrap in 64 bits")
    need(p.dtype == np.int64 and p.shape == (len(G) - n,) and len(p) and p.min() > 0 and p.max() <= 2**PBITS and 0 < last <= 2**PBITS, "bad weights p")
    size = (np.abs(pot.W) + 2**(WBITS - CBITS) - 1) >> (WBITS - CBITS)        # |W_G/u| rounded up to multiples of 2^-CBITS
    whole = int(size.sum())
    need(whole < 2**42, "the row sums may not fit into 64 bits")
    box = block.Box(HCP, 2 * G, pot.G)
    table, at, r = box.table(pot.G, size), box.at(G), []
    for start in range(n, len(G), 500):
        W = table[at[start:start + 500, None] - at[None] + box.zero]
        up = W[:, n:] @ p + last * (whole - W.sum(1))                         # what is not in the list lies beyond F, with weight `last`
        r += [-((-int(x) << (RBITS - CBITS)) // int(y)) for x, y in zip(up, p[start - n:start - n + 500])]
    # |K| > sqrt(F), K' = K + G: |K'|^2 > (sqrt(F) - |G|)^2, a lower bound of it in integers; the largest p there
    q1, largest = t[n:], np.maximum.accumulate(p[::-1])[::-1]
    top, total = (Fr(F) * m * m).__floor__(), 0
    tg = norm(pot.G, (0, 0, 0), m)
    for g in np.unique(tg).tolist():
        low = top + g - isqrt(4 * (top + 1) * g) - 1 if g < top else 0
        i = int(np.searchsorted(q1, low, side="right"))
        total += int(size[tg == g].sum()) * max(last, int(largest[i]) if i < len(p) else 0)
    return r, -((-total << (RBITS - CBITS)) // last)


def kinetic(pot, a, X, E, F, floor, c, s, part, trial=TRIAL, claim=None, clock=None):
    """Proves (1 - a) D^2 + W >= -b at k = 0, hence at every k, and returns b (Ry). X: N columns near the lowest states of this operator.

    1. On Q (|K|^2 > E): W_QQ >= -diag(r), so the operator is there at least alpha |K|^2 - beta, alpha = part (1 - a).
    2. (8N) with that: the operator + c' X X^T >= floor =: nu' in the full space, so it is >= nu' on the complement of X in L^2.
    3. With f = `first`, proven to be below every Ritz value, f < nu', and R' the residual block: lowest level >= f - Tr Gamma^-1 R'^T R'/(nu' - f).
    1 to 3 are for the operator with W_rat; delta, the norm of W - W_rat, enters once, in b."""
    a, floor, part, m, j, clock, start = Fr(a), Fr(floor), Fr(part), 12, (0, 0, 0), clock if clock is not None else {}, time.process_time()
    need(0 < a < 1 and 0 < part < 1, "need 0 < a < 1 and 0 < part < 1")
    slope = 1 - a

    def lap(name):
        nonlocal start
        clock[name], start = time.process_time() - start, time.process_time()

    Gx, _ = HCP.waves(j, m, trial)
    need(X.dtype == np.int64 and X.ndim == 2 and len(X) == len(Gx) and within(X, 2**VBITS), "bad trial vectors")
    _, tr, v, y = products(pot, HCP, j, m, Gx, X)
    y = y * slope.denominator - (tr[:, None] * v * 2**WBITS) * (slope.denominator - slope.numerator)
    scale = m * m * 2**WBITS * slope.denominator
    g, k = block.ritz(v, y, scale)
    first = -block.top_of(g, [[-x for x in row] for row in k])[0]             # at most every Ritz value
    form, den = block.quadratic(block.inverse(g), v, y, scale)
    residual = Fr(int(form.sum()), den)
    need(floor > first, "nu' is not above the proven lower bound of the Ritz values")
    lowest = first - residual / (floor - first)
    lap("Ritz values")

    G, t = HCP.waves(j, m, F)
    n = int((t <= (Fr(E) * m * m).__floor__()).sum())
    need(0 < n < len(G), "need waves between E and F")
    p = np.rint(2.0**PBITS * (t[n] / t[n:])**(s / 2)).astype(np.int64)        # any positive integers are allowed
    r, far = off_diagonal(pot, G, t, m, n, F, p, max(1, int(p[-1])))
    alpha = slope * part
    beta = max(Fr(far, 2**RBITS) - (slope - alpha) * Fr(F), *(Fr(x, 2**RBITS) - (slope - alpha) * Fr(int(z), m * m) for x, z in zip(r, t[n:])))
    beta = above(beta)
    lap("Schur test")
    out = block.positive(pot, HCP, j, m, E, F, slope, floor, alpha, beta, (Gx, X), c, (G, t))
    lap("matrix")
    b = (pot.unit * (ball(-lowest) + ball(pot.delta))).upper()
    if claim is not None:
        need(b <= ball(claim), f"b = {claim} is not proven, only {q.show(b, 8, up=True)}")
    return {"a": a, "b": b, "residual term": residual / (floor - first), "alpha": alpha, "beta": beta, "r": (max(r), far), **out}


# --- drivers: nothing below is trusted ----------------------------------------------------------------------------------------------

class Solver:
    """Float eigenvectors of the operator `pot`, by the plane-wave code of ../rhfscreen, as integers in the order of HCP.waves."""

    def __init__(self, pot, trial=TRIAL):
        self.e = load("rhfscreen_estimate", HERE.parent / "rhfscreen" / "estimate.py")
        A, atoms, N = self.e.CRYSTALS["he-hcp"]()
        self.unit, self.trial = float(pot.unit.mid()), trial
        reach = (trial * self.unit)**0.5 + (pot.g2 * self.unit)**0.5 + 0.1
        self.d = self.e.Crystal(A, atoms, N, trial * self.unit * (1 + 1e-12), reach**2)
        box = np.zeros(self.d.shape)
        box.ravel()[self.d.index(pot.G)] = pot.W / 2.0**WBITS * self.unit
        self.W_r = self.d.real_space(box)

    def __call__(self, j, m, count=2, kinetic=1.0, tol=1e-6):
        """Integer vectors, float levels in Ry."""
        G, _, e, U = self.d.solve(tuple(i / m for i in j), self.W_r, count, None, tol, kinetic)
        wanted, _ = HCP.waves(j, m, self.trial)
        box = block.Box(HCP, wanted, G)
        X = box.table(G, np.linalg.qr(U[:, :count])[0])[box.at(wanted)]
        return np.rint(X * 2.0**VBITS).astype(np.int64), e


def save(name, data):
    path = HERE.parents[1] / "cache" / f"rhfhcp-{name}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps({k: float(x) if isinstance(x, (arb, Fr)) else x for k, x in data.items()}, indent=1, default=str) + "\n")


def footer(clock):
    return ("   CPU s: " + ", ".join(f"{name} {x:.1f}" for name, x in clock.items()) + f", all {sum(clock.values()):.1f}; peak memory "
            f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20:.2f} GB; load {os.getloadavg()[0]:.1f}")


def run_kinetic(pot, solver, a, **change):
    clock, start = {}, time.process_time()
    X, e = solver((0, 0, 0), 12, 2, 1 - float(a))
    clock["solve"] = time.process_time() - start
    out = kinetic(pot, a, X, **{**KINETIC[a], **change}, clock=clock)
    u = pot.unit
    print(f"(3)' PROVEN for a = {a}, b = {q.show(out['b'], 7, up=True)} Ry at k = 0, so at every k. Float levels {np.round(e[:3], 6)}; residual term "
          f"{q.show(u * ball(out['residual term']), up=True)}\n   n {out['n']}, Q_1 {out['q']}, margin above nu' {q.show(u * ball(out['margin']), up=False)}, "
          f"lambda {q.show(u * ball(out['lambda']), up=True)}; largest r {float(max(out['r'])) / 2**RBITS * solver.unit:.1f}, beta {float(out['beta']) * solver.unit:.2f} Ry\n"
          + footer(clock), flush=True)
    return {"b": out["b"], "level": float(e[0]), "n": out["n"], "q": out["q"], "margin": u * ball(out["margin"]), "clock": clock}


def run_check(pot, solver, n, X=None, **options):
    (j, m), clock, start = grid_point(n), {}, time.process_time()
    if X is None:
        X, e = solver(j, m)
        print(f"k {n}: float levels {np.round(e[:3], 6)}", flush=True)
        clock["solve"] = time.process_time() - start
        G, start = HCP.waves(j, m, TRIAL)[0], time.process_time()
        for x in X.T:
            block.convolve(HCP, G[x != 0], x[x != 0], -G[x != 0], x[x != 0])  # for the time only: the full run needs the density
        clock["density"] = time.process_time() - start
    out = check(pot, n, X, clock=clock, **options)
    need(q.above(out["l"]) <= q.above(out["ubar"]), "empty enclosure")
    print(f"k = ({n[0]}/41, {n[1]}/41, {n[2]}/24): PROVEN under (3)': exactly {out['N']} levels below the gap, none in ({out['U']}, {out['nu']}); their sum is in "
          f"[{q.show(out['l'], 10, up=False)}, {q.show(out['ubar'], 10, up=True)}], width {q.show(out['width'], up=True)} Ry\n"
          f"   largest Ritz value <= {q.show(out['highest'], 9, up=True)}; (6N) a, sigma = {', '.join(map(str, out['a, sigma']))}; (8N) a = {out['a of (8)']}, n {out['n']}, "
          f"Q_1 {out['q']}, margin {q.show(pot.unit * ball(out['margin']), up=False)}, lambda {q.show(pot.unit * ball(out['lambda']), up=True)}\n" + footer(clock), flush=True)
    return {"l": q.show(out["l"], 12, up=False), "ubar": q.show(out["ubar"], 12, up=True), "width": out["width"], "margin": pot.unit * ball(out["margin"]),
            "n": out["n"], "q": out["q"], "clock": clock}


def refused(name, call):
    try:
        call()
    except NotProven as e:
        print(f"{name}: refused: {e}", flush=True)
        return {"refused": True, "message": str(e)}
    print(f"{name}: ACCEPTED", flush=True)
    return {"refused": False}


def control(pot, which):
    """The controls of PLAN.md."""
    gamma, (j, m) = (0, 0, 0), grid_point((0, 0, 0))
    if which in "12345":
        solver = Solver(pot)
    if which == "1":
        return refused("1. one occupied vector left out at Gamma", lambda: check(pot, gamma, solver(j, m)[0][:, :1]))
    if which == "2":
        X, e = solver(j, m)
        return refused(f"2. nu 0.002 Ry above level 3 = {e[2]:.6f}", lambda: check(pot, gamma, X, nu=f"{e[2] + 0.002:.6f}"))
    if which in "345":
        X, e = solver((0, 0, 0), 12, 2, 0.7)
        case = {"3": ("3. b = -(level) - 1e-4, false", X, {"claim": f"{-e[0] - 1e-4:.6f}"}), "4": ("4. (3)' with one vector left out", X[:, :1], {}),
                "5": (f"5. nu' 0.03 Ry above the third level {e[2]:.6f} of (3)'", X, {"floor": str(Fr(round((e[2] + 0.03) / solver.unit * 2**20), 2**20))})}[which]
        return refused(case[0], lambda: kinetic(pot, "0.3", case[1], **{**KINETIC["0.3"], **case[2]}))
    change, rho = {"6": Fr(1, 10**5), "7": Fr(1, 10**6)}[which], read_rho()
    G = min((G for G in rho if structure(np.array([G]))[0][1] != 0), key=lambda G: norm(np.array([G]), (0, 0, 0), 12)[0])
    rho[G] += change
    other = Potential(rho)
    size = other.unit * sum((int(s) * abs(a - b) for a, b, s in zip(other.W_ball, pot.W_ball, pot.sizes)), arb(0))
    need(size < ball("1e-4"), "the change of the operator is not below 1e-4 Ry")
    print(f"{which}. rho{G} + {float(change):.0e}: norm of the change <= {q.show(size, up=True)} Ry; pairs with b + 1e-4", flush=True)
    out = run_check(other, Solver(pot), gamma, pairs=[(a, str(Fr(b) + Fr(1, 10**4))) for a, b in DEFAULT["pairs"]])
    return {**out, "size": size}


USAGE = "usage: kpoint.py kinetic A ... | check J1,J2,J3 ... | control N ..., with A in 0.3, 0.7; k = (J1/41, J2/41, J3/24), integers; N from 1 to 7"
ASSUMES = """Assumed, not proven: the model. Reduced Hartree-Fock (no exchange, no correlation), a local pseudopotential, the G = 0 term of the
potential set to zero, and the density of rho.json, which defines the operator. Of the real crystal nothing is said."""


def known(what, x):
    """Is x an argument of this command?"""
    if what == "check":
        return re.fullmatch(r"-?[0-9]{1,9}(,-?[0-9]{1,9}){2}", x) is not None
    return x in {"kinetic": KINETIC, "control": tuple("1234567")}.get(what, ())


def main():
    what, *rest = sys.argv[1:] or [""]
    if not rest or not all(known(what, x) for x in rest):
        print(USAGE, file=sys.stderr)
        return 2
    print(ASSUMES)
    if what != "kinetic":
        print("Also taken as given: (3)' for a, b = " + "; ".join(", ".join(x) for x in DEFAULT["pairs"]) + ". The command `kinetic` proves it.", flush=True)
    start = time.process_time()
    pot = Potential(read_rho())
    print(f"operator: {len(pot.G)} coefficients, {len(pot.orbits)} orbits; delta {q.show(pot.unit * ball(pot.delta), up=True)} Ry, tau {q.show(pot.tau, up=True)} Ry (direct "
          f"{q.show(pot.tau_direct, up=True)}); sum |W_G| {float(pot.modulus) * float(pot.unit.mid()):.3f} Ry; {time.process_time() - start:.1f} CPU s", flush=True)
    save("operator", {"tau": pot.tau, "delta": pot.unit * ball(pot.delta)})
    failed, solver = 0, None if what == "control" else Solver(pot)
    for x in rest:
        try:
            if what == "kinetic":
                out = run_kinetic(pot, solver, x)
            elif what == "check":
                out = run_check(pot, solver, tuple(map(int, x.split(","))))
            else:
                out = control(pot, x)
            save(f"{what}-{x}", out)
        except NotProven as e:
            failed += 1
            print(f"{what} {x}: NOT PROVEN: {e}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        code = main()
        sys.stdout.flush()
    except Exception as error:
        code = internal_error(error)
    sys.exit(code)
