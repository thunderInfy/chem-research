# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "mpmath==1.3.0"]
# ///
"""Search for certificates. Nothing here is trusted: check.py decides.

    uv run experiments/rhf1/make.py            # all certificates
    uv run experiments/rhf1/make.py NAME ...   # some of them

1. Damped SCF in double precision. The occupations of the nested trial states are fixed; if a case
   has a free occupation t (a level pinned at the Fermi level), t is found from "the two levels are equal".
2. Refinement to about 35 digits: Newton steps with the Jacobian from double precision.
3. Lower bounds on the levels: the fixed point mu = lambda_j(S(mu)) as in band1, rounded down.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, getcontext
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp
import numpy as np

OUT = Path(__file__).parent / "certificates"
getcontext().prec = 80
mp.mp.dps = 45


def m(x):
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator


def text(x, digits, rounding=None):
    """mpf to a decimal string with this many decimals."""
    d = Decimal(mp.nstr(mp.mpf(x), 44, strip_zeros=False)).quantize(Decimal(1).scaleb(-digits), rounding)
    return f"{d:f}" if d else "0"


class Case:
    """occ[i] lists (weight, states) at k-point i. `states` is a number n (the n lowest levels), or "+" or "-": the lowest
    even or odd state in x, at k = 1/2 only. Then the weights are "t" and "1-t", and t is an unknown."""

    def __init__(self, V, kappa, pairs=1, n=4, shift="0", occ=None, damping=0.5):
        self.V, self.kappa, self.pairs, self.n, self.shift, self.damping = V, kappa, pairs, n, shift, damping
        self.k = [Fr(shift) + Fr(i, n) for i in range(n)]
        self.occ = occ or [[("1", pairs)]] * n
        self.free = any(w == "t" for parts in self.occ for w, _ in parts)

    def model(self):
        return {"kind": "rhf-1d", "cell_length": "2*pi", "kinetic": "-d^2/dx^2", "spin_factor": 2,
                "grid": {"n": self.n, "shift": self.shift}, "pairs_per_cell": self.pairs,
                "V": {str(G): v for G, v in self.V.items()}, "kappa": self.kappa}


def waves(k, ecut):
    r = int(float(ecut) ** 0.5) + 3
    return [G for G in range(-r, r + 1) if (k + G) ** 2 <= ecut]


def potential(case, rho, M):
    """Effective V_G for G = 1..M as a list indexed by G (entry 0 unused)."""
    zero = mp.mpf(0)
    return [zero] + [m(case.V.get(G, 0)) + m(case.kappa) * rho[G - 1] / G ** 2 for G in range(1, M + 1)]


def eigh(A, exactly, count=None):
    """Eigenvalues and eigenvectors (as a list of columns) of a symmetric list of rows; with `count`, the lowest
    ones only. exactly: about 40 digits, by Rayleigh quotient steps from the double-precision vectors, or by a full
    solver if two levels are close."""
    n = len(A)
    count = min(count or n, n)
    e, U = np.linalg.eigh(np.array(A, float))
    if not exactly:
        return [mp.mpf(x) for x in e[:count]], [[mp.mpf(x) for x in c] for c in U.T[:count]]
    A = mp.matrix(A)
    if min(np.diff(e[:count + 1]), default=1) < 1e-4:
        e, U = mp.eigsy(A)
        return list(e)[:count], [[U[a, j] for a in range(n)] for j in range(count)]
    values, vectors = [], []
    for j in range(count):
        u, mu = mp.matrix(U[:, j].tolist()), mp.mpf(e[j])
        for _ in range(3):                       # errors 1e-15, then cubic
            try:
                u = mp.lu_solve(A - (mu + mp.mpf(10) ** -43) * mp.eye(n), u)
            except ZeroDivisionError:
                break
            u /= mp.norm(u)
            mu = mp.fdot(u, A * u)
        values.append(mu)
        vectors.append(list(u))
    return values, vectors


def states(case, i, ecut, v, t, exactly=False):
    """Trial state at k-point i: plane waves, [(weight, orbitals)], eigenvalues in order."""
    k, Gs = case.k[i], waves(case.k[i], ecut)
    n = len(Gs)
    get = lambda d: v[d] if 0 < d < len(v) else mp.mpf(0)
    A = [[get(abs(a - b)) if a != b else m((k + Gs[a]) ** 2) for b in range(n)] for a in range(n)]
    if case.occ[i][0][0] != "t":
        e, U = eigh(A, exactly, case.pairs + 1)
        return Gs, [(m(w), U[:count]) for w, count in case.occ[i]], e
    # k = 1/2: x -> -x swaps a and n-1-a. Even and odd levels may cross, so treat them apart.
    assert k == Fr(1, 2) and n % 2 == 0
    found, h, r = {}, n // 2, 1 / mp.sqrt(2)
    for name, sign in (("+", 1), ("-", -1)):
        e, U = eigh([[A[a][b] + sign * A[a][n - 1 - b] for b in range(h)] for a in range(h)], exactly, 1)
        found[name] = e, [r * x for x in U[0]] + [sign * r * x for x in reversed(U[0])]
    parts = [({"t": t, "1-t": 1 - t}[w], [found[name][1]]) for w, name in case.occ[i]]
    return Gs, parts, [found["+"][0], found["-"][0]]


def output(case, ecut, rho, t, exactly=False):
    """Residual of the self-consistency equations at (rho, t): density, then the signed splitting."""
    M, gap = len(rho), []
    v, new = potential(case, rho, M), [mp.mpf(0)] * M
    for i in range(case.n):
        mirror = [j for j in range(i) if (case.k[i] + case.k[j]) % 1 == 0]     # same density at -k
        if mirror:
            for G in range(M):
                new[G] += saved[mirror[0]][G]
            continue
        Gs, parts, e = states(case, i, ecut, v, t, exactly)
        mine = [mp.mpf(0)] * M
        for w, U in parts:
            for c in U:
                for G in range(1, min(M, len(Gs) - 1) + 1):
                    mine[G - 1] += 2 * w * mp.fdot(c[G:], c[:len(Gs) - G]) / case.n
        if i == 0:
            saved = {}
        saved[i] = mine
        new = [a + b for a, b in zip(new, mine)]
        if case.occ[i][0][0] == "t":
            gap = [e[0][0] - e[1][0]]
    return [a - b for a, b in zip(new, rho)] + gap


def scf(case, ecut, iterations=None, damping=None, log=None):
    """Damped SCF from rho = 0 (at t = 1/2). Then Newton steps to 36 digits, unless `iterations` is given."""
    M, damping = 2 * (len(waves(Fr(0), ecut)) - 1), damping or case.damping
    rho, t = [mp.mpf(0)] * M, mp.mpf(1) / 2
    for _ in range(300 if iterations is None else iterations):
        r = output(case, ecut, rho, t)[:M]
        error = float(mp.norm(r))
        if log is not None:
            log.append(error)
        if iterations is None and error < 1e-6:
            break
        rho = [a + damping * b for a, b in zip(rho, r)]
    if iterations is not None:
        return rho, t
    x = rho + ([t] if case.free else [])
    residual = lambda x, exactly: output(case, ecut, x[:M], x[M] if case.free else t, exactly)
    for exactly, tol in ((False, 1e-13), (True, mp.mpf(10) ** -36)):
        inv = np.linalg.inv(jacobian(residual, x))
        for _ in range(15):
            r = residual(x, exactly)
            size = max(abs(y) for y in r)
            if size < tol:
                break
            x = [a - size * mp.mpf(d) for a, d in zip(x, inv @ np.array([float(y / size) for y in r]))]
    if size >= tol:
        print(f"    WARNING: Newton residual {mp.nstr(size, 3)}", flush=True)
    return x[:M], x[M] if case.free else t


def jacobian(residual, x, h=1e-5):
    J = np.empty((len(x), len(x)))
    for c in range(len(x)):
        up, dn = list(x), list(x)
        up[c] += h
        dn[c] -= h
        J[:, c] = [float(a - b) / (2 * h) for a, b in zip(residual(up, False), residual(dn, False))]
    return J


def low_level(case, k, ecut, v, j, start):
    """Fixed point mu = lambda_j(H_PP - V_PQ D(mu)^-1 V_QP): the best lower bound at this Ecut."""
    Gs, total = waves(k, ecut), 2 * sum(abs(x) for x in v[1:])
    M, n = len(v) - 1, len(Gs)
    outside = [G for G in range(Gs[0] - M, Gs[-1] + M + 1) if G < Gs[0] or G > Gs[-1]]
    get = lambda d: v[d] if 0 < d <= M else mp.mpf(0)
    W = [[get(abs(G - H)) for H in outside] for G in Gs]

    def level(mu, exactly):
        if not m(ecut) - total - mu > 0:
            raise RuntimeError("delta <= 0: Ecut too small")
        D = [m((k + H) ** 2) - total - mu for H in outside]
        A = [[0] * n for _ in range(n)]
        for a in range(n):
            for b in range(a, n):
                x = get(b - a) if b > a else m((k + Gs[a]) ** 2)
                A[a][b] = A[b][a] = x - mp.fsum(p * q / d for p, q, d in zip(W[a], W[b], D) if p and q)
        return eigh(A, exactly, j)[0][j - 1]

    mu = start
    for exactly, tol in ((False, 1e-13), (True, mp.mpf(10) ** -36)):
        for _ in range(60):
            new = level(mu, exactly)
            done = abs(new - mu) < tol
            mu = new
            if done:
                break
    return mu


def certificate(case, ecut, rho, t, description="", ecut_up=None, digits_rho=34, digits_C=34, digits=32, bits=192):
    """Lower bound from rho, upper bound from the aufbau state of H_rho, everything rounded."""
    ecut_up = ecut_up or ecut
    rho_text = {str(G): text(r, digits_rho) for G, r in enumerate(rho, 1)}
    rho_text = {G: r for G, r in rho_text.items() if r != "0"}
    short = [m(rho_text.get(str(G), 0)) for G in range(1, len(rho) + 1)]
    v = potential(case, short, max([int(G) for G in rho_text] + list(case.V)))

    # upper bound
    upper, energy, dens, start = [], mp.mpf(0), {}, []
    for i, k in enumerate(case.k):
        Gs, parts, e = states(case, i, ecut_up, v, t, True)
        start.append(sorted([e[0][0], e[1][0]]) if case.occ[i][0][0] == "t" else e)
        weights = [str(Fr(w)) for w, _ in case.occ[i]] if case.occ[i][0][0] != "t" else [text(parts[0][0], digits_C)]
        if len(weights) < len(parts):
            weights.append(f"{Decimal(1) - Decimal(weights[0]):f}")
        upper.append([])
        for w, (_, U) in zip(weights, parts):
            C = [[text(c[a], digits_C) for c in U] for a in range(len(Gs))]
            upper[-1].append({"weight": w, "first_G": Gs[0], "C": C})
            C = mp.matrix([[m(x) for x in row] for row in C])
            P = C * mp.inverse(C.T * C) * C.T
            f = 2 * m(w) / case.n
            for a in range(len(Gs)):
                energy += f * P[a, a] * m((k + Gs[a]) ** 2)
                for b in range(a):
                    dens[a - b] = dens.get(a - b, 0) + f * P[a, b]
    half_d = lambda r: sum(m(case.kappa) * x * x / G ** 2 for G, x in r.items())
    energy += 2 * sum(m(x) * dens.get(G, 0) for G, x in case.V.items()) + half_d(dens)

    # lower bound: occupied levels and one more
    levels, seen = [], {}
    for i, k in enumerate(case.k):
        key = min((k % 1, -k % 1))
        if key not in seen:
            J = case.pairs + 1
            seen[key] = [low_level(case, k, ecut, v, j, start[i][j - 1]) for j in range(1, J + 1)]
        levels.append([text(x - mp.mpf(10) ** -digits, digits, ROUND_FLOOR) for x in seen[key]])
    floor = min(m(ls[-1]) for ls in levels)
    M = case.pairs * case.n
    lowest = sorted(min(m(x), floor) for ls in levels for x in ls)[:M]
    lowest += [floor] * (M - len(lowest))
    low = 2 * mp.fsum(lowest) / case.n - half_d(dict(enumerate(short, 1)))
    margin = mp.mpf(10) ** -digits
    return {"format": "rhf1/1", "description": description, "model": case.model(), "precision_bits": bits,
            "E_low": text(low - margin, digits, ROUND_FLOOR), "E_high": text(energy + margin, digits, ROUND_CEILING),
            "lower": {"ecut": str(ecut), "rho": rho_text, "levels": levels}, "upper": upper}


def width(cert):
    return Fr(cert["E_high"]) - Fr(cert["E_low"])


INSULATOR = Case({1: "-1", 2: "1/5"}, "1/4")
STRONG = Case({1: "-10", 2: "1/5"}, "10", damping=0.1)
HALF = [[("1", 1)], [("1", 1)], [("t", "+"), ("1-t", "-")], [("1", 1)]]
METAL = Case({2: "-1/2"}, "1", occ=HALF, damping=0.2)
PINNED = Case({1: "-1/20", 2: "-1/2"}, "1", occ=HALF, damping=0.2)
CASES = {
    "insulator": (INSULATOR, 100, "One pair per cell, weak interaction, gap on the grid"),
    "strong": (STRONG, 196, "Interaction 40 times stronger: SCF without damping does not converge"),
    "metal": (METAL, 100, "No gap: V has period pi, so the levels 1 and 2 at k = 1/2 are equal and half filled"),
    "pinned": (PINNED, 100, "Weak period-2pi potential: screening closes the gap at k = 1/2, occupations are fractional"),
}


def make(name):
    start = time.time()
    case, ecut, description = CASES[name]
    cert = certificate(case, ecut, *scf(case, ecut), description)
    (OUT / f"{name}.json").write_text(json.dumps(cert, indent=1) + "\n")
    return f"wrote {name}.json: width {float(width(cert)):.1e}, {time.time() - start:.0f}s"


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(3) as pool:
        for line in pool.map(make, sys.argv[1:] or CASES):
            print(line, flush=True)
