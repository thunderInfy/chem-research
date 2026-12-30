"""Float estimate for two electrons and two fixed nuclei with charges ZA, ZB (HeH+: 2, 1): E, tau and the width of the interval.

Trial functions exp(-a (x1 + x2) - b (y1 + y2)) x1^m x2^n y1^j y2^k r12^p + (1 <-> 2) with m + n + j + k + p <= omega, all parities
of j + k, x = (rA + rB)/R, y = (rA - rB)/R. The coefficients are fitted by sampling, as in h2.py. For b = 0 the numbers E and tau
of the rounded vector are then computed with the integrals of chemcert.twoel.h2_check, which need only two changes for unequal charges:
the terms of H in `hamiltonian`, and `even`. For b != 0 there is only the sampling. e0 and rho are floats from heh_one.py: no proof.

    uv run python experiments/twoel/heh_two.py check               charges (1,1) against notes/h2-exact.md, and 1/r12 switched off
    uv run python experiments/twoel/heh_two.py exact 2 3 4         E, tau, width, CPU time, b = 0
    uv run python experiments/twoel/heh_two.py sample 0 2 3 4      the same by sampling, exponent b as the first number
"""

import importlib.util
import json
import sys
import time
from pathlib import Path

import heh_one
import numpy as np
from chemcert.twoel import h2_check as hc
from flint import ctx, fmpq

DIR = Path(__file__).resolve().parent
HEHP = fmpq(73, 50)                                                               # 1.46, a distance in the table of arXiv:1203.3927
EXPONENTS = {False: [1.3, 1.4, 1.5, 1.6, 1.7], True: [1.5, 1.6]}                  # the best a does not move for omega >= 5


def sampler(R, za, zb, start):
    """A private copy of h2.py for these charges, with the factor exp(-b y) for each electron (`module.shift`)."""
    spec = importlib.util.spec_from_file_location("h2_charges", DIR / "h2.py")
    h2 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(h2)
    h2.R, h2.EXACT, h2.shift = R, start, 0.0
    h2.NUCLEI = np.array([[0, 0, -R / 2], [0, 0, R / 2]])

    class Electron(h2.Electron):
        def __init__(self, r, d, a, top):
            super().__init__(r, d, a, top)
            ra, rb = (np.linalg.norm(r - A, axis=1) for A in h2.NUCLEI)
            self.nuclear = -za / ra - zb / rb + (za * zb - 1) / (2 * R)           # h2.evaluate adds 1/R
            self.b, self.factor = h2.shift, np.exp(-h2.shift * (ra - rb) / R)

        def orbital(self, m, j):
            f, lap, slope = super().orbital(m, j)
            if self.b:                                                            # derivatives of y^j exp(-b y)
                b, X, G = self.b, self.x[m], self.e[j]
                dG = j * self.e[max(j - 1, 0)]
                lap = lap + X * ((b * b * G - 2 * b * dG) * self.ge - b * G * self.le)
                slope = slope - b * X * G * self.de
            return f * self.factor, lap * self.factor, slope * self.factor

    h2.Electron = Electron
    return h2


def basis(omega):
    return [(m, n, j, k, p) for m in range(omega + 1) for n in range(omega + 1 - m) for j in range(omega + 1 - m - n)
            for k in range(omega + 1 - m - n - j) if (m, j) >= (n, k) for p in range(omega + 1 - m - n - j - k)]


def fit(h2, terms, exponents, log2n):
    """The exponent and vector with the smallest tau on other points than those of the fit."""
    train, other = h2.sample(log2n, 1), h2.sample(log2n - 1, 2)
    found = []
    for a in exponents:
        c, _ = h2.fit(train, a, terms, True)
        f, hf, r12 = h2.evaluate(*other[:2], a, terms, c)
        w, norm = other[2], (other[2] * f[0] ** 2).sum()
        e = (w * f[0] * hf[0]).sum() / norm
        found.append(((w * r12 * (hf[0] - e * f[0]) ** 2).sum() / norm, a, c / np.sqrt(norm)))
    return min(found, key=lambda t: t[0])[1:]


# ---- E and tau from exact integrals ----

def hamiltonian(U, a, h, za, zb, repulsion=1):
    """h2_check.hamiltonian is for charges 1, 1. Here ZA/rA + ZB/rB = ((ZA + ZB) x - (ZA - ZB) y)/(h D), h = R/2."""
    P = hc.hamiltonian(U, a, h, repulsion)
    for p, g in U.items():
        hc.put(P, p, ((2 - za - zb) * hc.X1 + (za - zb) * hc.Y1) * g / h + (za * zb - 1) * hc.D1 * g / (4 * h))
    return {q: v for q, v in P.items() if v != 0}


def even(F):
    """Drops the monomials odd in (y1, y2). Their integrals are 0: D1, D2, rho and the volume do not change under y -> -y."""
    return {q: hc.RING.from_dict({k: v for k, v in p.to_dict().items() if (k[1] + k[3]) % 2 == 0}) for q, p in F.items()}


def energy_and_tau(terms, c, a, R, za, zb, repulsion=1):
    """E and tau of the vector, coefficients rounded to 1e-12, as balls."""
    h = R / 2
    with ctx.workprec(hc.PREC):
        U = hc.trial({t: fmpq(round(x * 10 ** 12), 10 ** 12) for t, x in zip(terms, c, strict=True)}, h)
        P = hamiltonian(U, a, h, za, zb, repulsion)
        I = {name: hc.enclose(hc.reduce([(even(F), over) for F, over in parts], 2 * a), 2 * a)
             for name, parts in hc.integrands(U, P).items()}
        E = I["uHu"] / I["uu"]
        return E, hc.arb(h) * (I["r HuHu"] - 2 * E * I["r uHu"] + E ** 2 * I["r uu"]) / I["uu"]


# ---- checks on known cases ----

def h2_vector(omega):
    """E and tau of a stored H2 vector (R = 7/5, charges 1, 1) with the code for general charges."""
    data = json.loads((DIR / "vectors" / f"h2-omega{omega}.json").read_text())
    terms = [tuple(t) for t in data["terms"]]
    a = fmpq(*map(int, data["a"].split("/")))
    return tuple(map(float, energy_and_tau(terms, [float(x) for x in data["coefficients"]], a, fmpq(7, 5), 1, 1)))


def without_repulsion(R, za, zb, p, M, K):
    """E for g(1) g(2) without 1/r12, g the lowest Ritz vector of one electron, and 2 (Ritz value of g) + ZA ZB/R."""
    r = float(R)
    S, H, _, scale = heh_one.matrices(r, za, zb, float(p), M, K)
    e, c = heh_one.eigh(H, S)
    g = dict(zip([(m, k) for m in range(M + 1) for k in range(K + 1)], c[:, 0] * scale, strict=True))
    vector = {(m, n, j, k, 0): g[m, j] * g[n, k] / (2 if (m, j) == (n, k) else 1) for m, j in g for n, k in g if (m, j) >= (n, k)}
    E, _ = energy_and_tau(list(vector), list(vector.values()), p, R, za, zb, repulsion=0)
    return float(E), 2 * e[0] + za * zb / r


def check():
    print("H2 at 7/5, notes/h2-exact.md: E = -1.173419271715, tau = 7.80453947587e-3 (9 functions);"
          " -1.174266203310, 2.33897633770e-3 (20)")
    for omega in (2, 3):
        print("  here: E = %.12f, tau = %.11e" % h2_vector(omega))
    for za, zb in ((1, 1), (2, 1)):
        E, twice = without_repulsion(HEHP, za, zb, fmpq(7, 5), 1, 2)
        print(f"charges {za}, {zb}, R = {HEHP}, no 1/r12: E = {E:.10f}, 2 g + ZA ZB/R = {twice:.10f}")


# ---- the runs for HeH+ ----

def shifts(R, p=1.6, M=5, K=8):
    """e0 and rho from (M + 1)(K + 1) functions for one electron"""
    low = heh_one.levels(R, 2, 1, p, M, K)[2]
    return 2 * low[0] + 2 / R, low.sum() + 2 / R


def exact(omegas, R=HEHP):
    r = float(R)
    known, (e0, rho), crude = heh_one.ENERGY[r], shifts(r), shifts(r, 1.4, 2, 3)
    h2 = sampler(r, 2, 1, known)
    print(f"HeH+, R = {R}, e0 = {e0:.6f}, rho = {rho:.6f}; from 12 functions for one electron: {crude[0]:.6f}, {crude[1]:.6f}\n"
          "omega    n    a   E                E - literature  tau         width/mHa, with 12 functions  CPU s: fit, E and tau", flush=True)
    for omega in omegas:
        clock = [time.process_time()]
        terms = basis(omega)
        a, c = fit(h2, terms, EXPONENTS[omega > 4], 15 if omega < 5 else 16)
        clock.append(time.process_time())
        E, tau = map(float, energy_and_tau(terms, c, fmpq(round(10 * a), 10), R, 2, 1))
        clock.append(time.process_time())
        print(f"{omega:4d}  {len(terms):4d}  {a:.1f}  {E:.12f}  {E - known:.3e}       {tau:.4e}  "
              f"{1000 * (E - h2.weighted_bound(E, tau, rho, e0)):8.4f}, {1000 * (E - h2.weighted_bound(E, tau, crude[1], crude[0])):8.4f}"
              f"                   {clock[1] - clock[0]:.0f}, {clock[2] - clock[1]:.0f}", flush=True)


def sample(b, omegas, R=1.46):
    e0, rho = shifts(R)
    h2 = sampler(R, 2, 1, heh_one.ENERGY[R])
    h2.shift = b
    print(f"HeH+, R = {R}, b = {b}, by sampling; +- is one standard error", flush=True)
    for omega in omegas:
        terms = basis(omega)
        a, c = fit(h2, terms, EXPONENTS[omega > 4], 15 if omega < 5 else 16)
        (E, _, tau), (dE, _, dtau) = h2.test(c, a, terms, 16, range(10, 16))
        print(f"{omega:4d}  {len(terms):4d}  {a:.1f}  E = {E:.7f} +- {dE:.1e}  tau = {tau:.3e} +- {dtau:.0e}  "
              f"width = {1000 * (E - h2.weighted_bound(E, tau, rho, e0)):.3f} mHa", flush=True)


if __name__ == "__main__":
    mode, rest = sys.argv[1], sys.argv[2:]
    if mode == "exact":
        exact([int(x) for x in rest])
    elif mode == "sample":
        sample(float(rest[0]), [int(x) for x in rest[1:]])
    elif mode == "check":
        check()
    else:
        sys.exit(__doc__)
