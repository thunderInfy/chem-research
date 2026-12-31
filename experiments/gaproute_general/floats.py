"""Float estimates for the gap route beyond helium (notes/gap-route-general.md). Nothing here is an enclosure.

    uv run experiments/gaproute_general/floats.py bands NAME ECUT M          self-consistent field, band edges, indirect gap
    uv run experiments/gaproute_general/floats.py cut NAME ECUT M K1,K2,.. Q  R from the plane waves left out
    uv run experiments/gaproute_general/floats.py frame NAME ECUT M K Q RS DEGREES   R from r columns and from the degrees
    uv run experiments/gaproute_general/floats.py mesh NAME ECUT M SHARES    mesh points for (H1) with beta = top + share * gap, and C2
    uv run experiments/gaproute_general/floats.py projector NAME ECUT M      error of the Taylor polynomials of the projectors

NAME: he-fcc, h2-hcp-half, lih, ar, c (diamond); `bands` takes every crystal of ../rhfscreen too. ECUT in Ry, M the k-grid of the
self-consistent field. RS is a list 40,60,..; DEGREES a list 6-4-2,8-6-4,.. in the coordinates (u, v, w) of the wedge.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "2")

import importlib.util
import json
import math
import sys
import time
from itertools import permutations, product
from pathlib import Path

import numpy as np
import scipy.fft as sf
import scipy.linalg as sl

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("rhfnonlocal_for_general", HERE.parent / "rhfnonlocal" / "estimate.py")
nl = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = nl
spec.loader.exec_module(nl)
base = nl.base

# --- diamond ------------------------------------------------------------------------------------------------------------------
# C GTH-PADE-q4 (Hartree; local r_loc, C1, C2; one s projector r, h; the p channel of the file is empty): see README.md, Sources.
C = (4, 0.34883045, (-8.51377110, 1.22843203, 0.0, 0.0))
C_NL = ((0, 0.30455321, ((9.52284179,),)),)
A_C = 3.566810 / 0.529177210903
DIAMOND = (base.fcc(A_C), [(C, np.full(3, 0.125)), (C, np.full(3, -0.125))], 4)


class Crystal(nl.Crystal):
    """One atom at the origin, as in ../rhfnonlocal, or equal atoms in pairs +-tau: then the projectors of a pair, times
    e^{-+iG.tau}, span the same operator as sqrt(2) beta cos(G.tau) and sqrt(2) beta sin(G.tau), which are real."""

    def __init__(self, A, atoms, N, ecut, rho_cut=None, table=None):
        base.Crystal.__init__(self, A, atoms, N, ecut, rho_cut)
        self.table = table or {}
        self.channels = self.table.get(atoms[0][0], ())
        self.tau = None
        if self.channels and np.any(atoms[0][1]):
            if len(atoms) != 2 or np.abs(atoms[0][1] + atoms[1][1]).max() > 1e-12:
                raise ValueError("projectors: one atom at the origin or one pair +-tau")
            self.tau = np.array(atoms[0][1])

    def beta(self, n, k, zeta=0.0):
        P, h = nl.projectors(self.channels, (n + np.array(k)) @ self.B + zeta, self.omega)
        return self.paired(n, P), h if self.tau is None else sl.block_diag(h, h)

    def paired(self, n, P):
        if self.tau is None:
            return P
        x = 2 * np.pi * (n @ self.tau)
        return 2**0.5 * np.concatenate([P * np.cos(x)[:, None], P * np.sin(x)[:, None]], 1)


def ground(name, ecut, m, log=print):
    """The self-consistent crystal; its density kept in cache/."""
    if name == "c":
        (A, atoms, N), table = DIAMOND, {C: C_NL}
    elif name in nl.CRYSTALS:
        (A, atoms, N), table = nl.CRYSTALS[name][0](), nl.CRYSTALS[name][1]
    else:
        (A, atoms, N), table = base.CRYSTALS[name](), {}
    c = Crystal(A, atoms, N, ecut, table=table)
    path = HERE.parents[1] / "cache" / f"gaproute-general-{name}-{ecut:g}-{m}.npz"
    shape = base.mesh(A, m, base.third(A, m))
    if path.exists():
        z = np.load(path)
        c.rho, c.levels, c.energy = z["rho"], z["levels"], float(z["energy"])
        c.ks, c.sizes = base.grid(c.ops, shape)
    else:
        c.scf(shape, 1e-10, log)
        path.parent.mkdir(exist_ok=True)
        np.savez(path, rho=c.rho, levels=c.levels, energy=c.energy)
    c.name = name
    return c


def edges(c):
    """Top of the occupied bands, bottom of the next one, over the k-grid of the self-consistent field."""
    low, high = c.levels[:, c.N - 1], c.levels[:, c.N]
    return {"energy": c.energy, "top": low.max(), "top at": c.ks[int(low.argmax())], "next": high.min(),
            "next at": c.ks[int(high.argmin())], "indirect gap": high.min() - low.max(), "direct gap": (high - low).min(),
            "bottom": c.levels[:, 0].min()}


# --- wedges --------------------------------------------------------------------------------------------------------------------

def wedges(c):
    """[(kind, corners, share)]: the tetrahedra of Lemma 4 (fcc lattice) or the prism of Lemma 5, Cartesian."""
    if abs(c.A[0, 0]) < 1e-12:                                                # base.fcc
        s = 2 * np.pi / (2 * c.A[0, 1])
        L, X, W, K, U = (s * np.array(v, float) for v in ((.5, .5, .5), (1, 0, 0), (1, .5, 0), (.75, .75, 0), (1, .25, .25)))
        return [("tetrahedron", (L, K, W), 3 / 8), ("tetrahedron", (L, U, W), 3 / 8), ("tetrahedron", (X, U, W), 1 / 4)]
    return [("prism", (c.B[0] / 2, (c.B[0] + c.B[1]) / 3, c.B[2] / 2), 1.0)]


def place(wedge, x):
    """k and the density of the normalised measure at the points x of the unit cube."""
    kind, (P, Q, T), share = wedge
    u, v, w = x.T[:, :, None]
    if kind == "prism":
        return u * ((1 - v) * P + v * Q) + w * T, share * 2 * x[:, 0]
    return u * ((1 - v) * P + v * ((1 - w) * Q + w * T)), share * 6 * x[:, 0]**2 * x[:, 1]


def lobatto(m):
    return (1 - np.cos(np.pi * np.arange(m + 1) / m)) / 2


def cube(*axes):
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)


def gauss(points):
    x, w = np.polynomial.legendre.leggauss(points)
    x, w = (x + 1) / 2, w / 2
    return cube(x, x, x), np.einsum("i,j,k->ijk", w, w, w).ravel()


def interpolation(m, x):
    """Values at x of the Lagrange polynomials of the m + 1 Chebyshev points of [0, 1]: len(x) x (m + 1)."""
    nodes = lobatto(m)
    return np.linalg.solve(np.polynomial.chebyshev.chebvander(2 * nodes - 1, m).T, np.polynomial.chebyshev.chebvander(2 * x - 1, m).T).T


# --- H(k) on a fixed sphere of plane waves --------------------------------------------------------------------------------------

def at(shape, n):
    n = n % np.array(shape)
    return (n[:, 0] * shape[1] + n[:, 1]) * shape[2] + n[:, 2]


class Sphere:
    """The waves |G| <= K, the same for every k, and v cut at Q: the setting of the gap route."""

    def __init__(self, c, K, Q):
        self.c, self.K, self.Q = c, K, Q
        self.n, self.big = c.ball(K * K)[0], c.ball((K + Q)**2)[0]              # |G| <= K comes first in `big`
        self.G = self.n @ c.B
        nv = c.ball(min(Q * Q, c.rho_cut))[0]
        self.rho = c.rho.ravel()[c.index(nv)]
        self.nv, self.box = nv, {}
        for where, n, width in (("near", self.n, 2 * K + Q), ("far", self.big, 2 * (K + Q))):       # exact on `near`, on `far`
            shape = tuple(sf.next_fast_len(int(width * x) + 3, real=True) for x in np.linalg.norm(c.A, axis=1) / (2 * np.pi))
            v = np.zeros(shape)
            v.ravel()[at(shape, nv)] = c.W.ravel()[c.index(nv)]
            self.box[where] = shape, sf.fftn(v, workers=2).real, at(shape, self.n), at(shape, n)
        self.half_dual = 0.5 * c.dual2(np.where(c.G2 <= min(Q * Q, c.rho_cut), c.rho, 0))

    def potential(self, X, where):
        shape, v, source, target = self.box[where]
        out = np.empty((len(target), X.shape[1]))
        for j in range(X.shape[1]):
            f = np.zeros(shape)
            f.ravel()[source] = X[:, j]
            out[:, j] = sf.ifftn(sf.fftn(f, workers=2) * v, workers=2).real.ravel()[target]
        return out

    def beta(self, n, k):
        if not self.c.channels:
            return np.zeros((len(n), 0)), np.zeros((0, 0))
        return self.c.beta(n, k @ self.c.A.T / (2 * np.pi))

    def solve(self, k, count, start=None, tol=1e-7):
        """The lowest levels by block Davidson: the space grows by the preconditioned residuals and restarts from the lowest vectors."""
        T = ((self.G + k)**2).sum(1)
        beta, h = self.beta(self.n, k)

        def apply(X):
            return T[:, None] * X + beta @ (h @ (beta.T @ X)) + self.potential(X, "near")

        size = count + 2                                                        # the 2 guard vectors need not converge
        if start is None:
            start = np.random.default_rng(1).normal(size=(len(T), size)) / (1 + T[:, None])**2
            start[:size, :size] += np.eye(size)
        V = np.linalg.qr(start)[0]
        HV = apply(V)
        for _ in range(150):
            h_V = V.T @ HV
            e, C = np.linalg.eigh((h_V + h_V.T) / 2)
            e, C = e[:size], C[:, :size]
            U, HU = V @ C, HV @ C
            rest = HU - U * e
            size_of_rest = np.linalg.norm(rest, axis=0)
            if size_of_rest[:count].max() < tol:
                return e, U
            if V.shape[1] >= 10 * size:
                V, HV = U, HU
            new = rest[:, size_of_rest > tol / 2] / (T[:, None] + 3)
            for _ in range(2):
                new = np.linalg.qr(new - V @ (V.T @ new))[0]
            V, HV = np.hstack([V, new]), np.hstack([HV, apply(new)])
        raise RuntimeError("the levels did not converge")

    def outside(self, k, U):
        """|| part of HU on waves beyond K ||_F^2."""
        rest = self.potential(U, "far")[len(self.n):]
        if self.c.channels:
            (near, h), (far, _) = self.beta(self.n, k), self.beta(self.big[len(self.n):], k)
            rest += far @ (h @ (near.T @ U))
        return (rest**2).sum()


def cut(c, Ks, Q):
    """Mean over the centres of the wedges of || (1 - P_K) H U ||^2, the part of R that only more waves can lower."""
    out = []
    for K in Ks:
        s, R = Sphere(c, K, Q), 0.0
        for w in wedges(c):
            k, _ = place(w, np.array([[0.7, 0.55, 0.5]]))
            _, U = s.solve(k[0], c.N)
            R += w[2] * s.outside(k[0], U[:, :c.N])
        out.append({"K": K, "waves": len(s.n), "waves K+Q": len(s.big), "R": R})
        print(json.dumps(out[-1]), flush=True)
    return out


# --- r columns and polynomial frames ---------------------------------------------------------------------------------------------

class Columns:
    """Snapshots of the occupied vectors on a Chebyshev grid of every wedge, their principal directions, and H on them."""

    def __init__(self, c, K, Q, top, steps=3, seconds=None):
        self.c, self.s, begin = c, Sphere(c, K, Q), time.time()
        self.wedges, shots, seen, start = wedges(c), [], {}, None
        for w in self.wedges:
            for k in place(w, cube(*[lobatto(steps)] * 3))[0]:
                key = tuple(np.round(k, 9))
                if key not in seen:
                    _, start = self.s.solve(k, c.N, start)
                    seen[key] = True
                    shots.append(start[:, :c.N])
        _, sigma, _ = X = np.linalg.svd(np.concatenate(shots, 1), full_matrices=False)
        self.snapshots, self.sigma = len(shots), sigma / len(shots)**0.5
        self.U = X[0][:, :min(top, X[0].shape[1])]
        VU = self.s.potential(self.U, "far")
        G2 = (self.s.G**2).sum(1)
        VU[:len(G2)] += G2[:, None] * self.U
        self.H0 = VU
        self.h0 = self.U.T @ VU[:len(G2)]
        self.h1 = [2 * self.U.T @ (self.s.G[:, a, None] * self.U) for a in range(3)]
        print(f"   {self.snapshots} snapshots, {self.U.shape[1]} columns, {time.time() - begin:.0f} s", flush=True)

    def reduced(self, k, r):
        H = self.h0[:r, :r] + sum(k[a] * self.h1[a][:r, :r] for a in range(3)) + (k @ k) * np.eye(r)
        if self.c.channels:
            P, h = self.s.beta(self.s.n, k)
            P = self.U[:, :r].T @ P
            H = H + P @ h @ P.T
        return (H + H.T) / 2

    def full(self, k, C):
        """H(k) U C on |G| <= K + Q."""
        near, r = len(self.s.n), len(C)
        out, UC = self.H0[:, :r] @ C, self.U[:, :r] @ C
        out[:near] += (2 * (self.s.G @ k) + k @ k)[:, None] * UC
        if self.c.channels:
            P, h = self.s.beta(self.s.big, k)
            out += P @ (h @ (P[:near].T @ UC))
        return out

    def rehearse(self, r, degrees, points=4):
        """The numbers of the gap route (`R inside`: the part of R on |G| <= K) for r columns and frames of these degrees; degrees None: the exact frames in the columns."""
        N, x, weight, = self.c.N, *gauss(points)
        B, R, near, q, eps, top, low, total = 0.0, 0.0, 0.0, 0.0, 0.0, -np.inf, np.inf, 0.0
        for w in self.wedges:
            middle, _ = place(w, np.array([[0.6, 0.6, 0.5]]))
            ref = np.linalg.eigh(self.reduced(middle[0], r))[1][:, :N]

            def frame(k):
                Y = np.linalg.eigh(self.reduced(k, r))[1][:, :N]
                a, _, b = np.linalg.svd(Y.T @ ref)
                return Y @ (a @ b)

            k, density = place(w, x)
            if degrees is None:
                frames = [frame(y) for y in k]
            else:
                nodes = place(w, cube(*map(lobatto, degrees)))[0]
                values = np.stack([frame(y) for y in nodes]).reshape(*(m + 1 for m in degrees), r, N)
                L = [interpolation(m, x[:, i]) for i, m in enumerate(degrees)]
                frames = np.einsum("pa,pb,pc,abcrn->prn", *L, values, optimize=True)
            for y, t, C in zip(k, weight * density, frames):
                HU, F = self.full(y, C), C.T @ C - np.eye(N)
                UC = self.U[:, :r] @ C
                M = UC.T @ HU[:len(UC)]
                M = (M + M.T) / 2
                rest = HU.copy()
                rest[:len(UC)] -= UC @ M
                e = np.linalg.eigvalsh(M)
                B += t * 2 * np.trace(M - F @ M)
                R += t * (rest**2).sum()
                near += t * (rest[:len(UC)]**2).sum()
                q += t * (F**2).sum()
                total += t
                eps, top, low = max(eps, np.linalg.norm(F)), max(top, e[-1]), min(low, e[0])
        return {"r": r, "degrees": degrees, "B0": B / total - self.s.half_dual, "R": R / total, "R inside": near / total, "q": q / total, "eps": eps,
                "top": top, "bottom": low}


# --- (H1): the mesh ---------------------------------------------------------------------------------------------------------------

def tetrahedra(w):
    kind, (P, Q, T), share = w
    O = np.zeros(3)
    if kind == "tetrahedron":
        return [np.array([O, P, Q, T])]
    return [np.array([O, P, Q, Q + T]), np.array([O, P, P + T, Q + T]), np.array([O, T, P + T, Q + T])]


def cells(corners, m):
    """The Kuhn subdivision of a tetrahedron into m^3 of equal volume."""
    step = np.diff(corners, axis=0) / m
    for x in product(range(m), repeat=3):
        for order in permutations(range(3)):
            path = [np.array(x)]
            for a in order:
                path.append(path[-1] + np.eye(3, dtype=int)[a])
            if all(p[0] >= p[1] >= p[2] for p in path):
                yield corners[0] + np.array(path) @ step


T_GRID = np.array([t for t in product(range(13), repeat=4) if sum(t) == 12]) / 12


def chord(cell):
    """max over the cell of sum t_i |k_i|^2 - |sum t_i k_i|^2."""
    return ((T_GRID @ (cell**2).sum(1)) - ((T_GRID @ cell)**2).sum(1)).max()


def second(c, k, reach=22.0, number=12):
    """max over directions of the largest eigenvalue of the second derivative of V_nl(k)."""
    if not c.channels:
        return 0.0
    n = c.ball(reach**2, k)[0]
    rng, best, s = np.random.default_rng(3), 0.0, 1e-3
    for d in list(np.eye(3)) + list(rng.normal(size=(number, 3))):
        d = d / np.linalg.norm(d)
        (p, h), (o, _), (q, _) = (c.beta(n, k, x * s * d) for x in (1, 0, -1))
        X = np.concatenate([o, (p - q) / (2 * s), (p - 2 * o + q) / s**2], 1)
        Z = np.zeros_like(h)
        R = np.linalg.qr(X, mode="r")
        best = max(best, np.linalg.eigvalsh(R @ np.block([[Z, Z, h], [Z, 2 * h, Z], [h, Z, Z]]) @ R.T)[-1])
    return best


def mesh(c, share=0.5, spare=0.05, energy=None, most=9):
    """Smallest m such that on every cell H(k_i) >= beta + loss on the complement of one n-dimensional space (the occupied space at
    the centre of the cell) at the four corners. beta = top + share * gap; `spare` * gap is kept for the waves treated by a bound."""
    e, C2 = edges(c), 0.0
    beta, gap = e["top"] + share * e["indirect gap"], e["indirect gap"]
    s = Sphere(c, energy or (320 / c.omega * 6 * np.pi**2)**(1 / 3), c.rho_cut**0.5)
    shape = s.box["far"][0]
    box = np.zeros(shape)
    box.ravel()[at(shape, s.nv)] = c.W.ravel()[c.index(s.nv)]
    V = box.ravel()[at(shape, (s.n[:, None] - s.n[None]).reshape(-1, 3))].reshape(len(s.n), -1)

    def H(k):
        P, h = s.beta(s.n, k)
        return V + np.diag(((s.G + k)**2).sum(1)) + P @ h @ P.T

    tets = [t for w in wedges(c) for t in tetrahedra(w)]
    C2 = max(second(c, k @ c.A.T / (2 * np.pi)) for t in tets for k in list(t) + [t.mean(0)])
    lowest = min(np.linalg.eigvalsh(H(k))[c.N] for t in tets for k in t)
    for m in range(1, most + 1):
        worst, count, memo = np.inf, 0, {}
        for t in tets:
            for cell in cells(t, m):
                count += 1
                loss = (1 + C2 / 2) * chord(cell)
                T = np.linalg.eigh(H(cell.mean(0)))[1][:, c.N:]
                for k in cell:
                    key = tuple(np.round(k, 9))
                    if key not in memo:
                        memo[key] = H(k)
                    worst = min(worst, np.linalg.eigvalsh(T.T @ memo[key] @ T)[0] - loss - beta)
                if worst < spare * gap:
                    break
            if worst < spare * gap:
                break
        else:
            break
    return {"share": share, "m": m, "enough": bool(worst >= spare * gap), "cells": count, "points": len(memo), "worst": worst,
            "C2": C2, "waves": len(s.n), "next level at the corners": lowest, "beta": beta}


# --- the projectors as polynomials in k -----------------------------------------------------------------------------------------------

def taylor(c, centre, degree, reach):
    """Taylor polynomials in kappa = k - centre of all projectors, total degree <= `degree`: exponents and coefficients (waves x p x
    monomials). beta = Y_l(q) f(q^2) with f = polynomial times Gaussian; the coefficients come from the product of three series in
    one variable each: exp(-r^2 q_a^2 / 2) = exp(-r^2 q0_a^2 / 2) sum He_j(r q0_a) (-r kappa_a)^j / j!."""
    n = c.ball(reach**2)[0]
    q0 = n @ c.B + centre
    powers = [p for p in product(range(degree + 1), repeat=3) if sum(p) <= degree]
    where = {p: i for i, p in enumerate(powers)}
    columns = []

    def times(series, a, power):
        """series times q_a^power, q_a = q0_a + kappa_a, cut at the degree."""
        for _ in range(power):
            new = series * q0[:, a, None]
            for p, i in where.items():
                if p[a]:
                    new[:, i] += series[:, where[p[:a] + (p[a] - 1,) + p[a + 1:]]]
            series = new
        return series

    for l, r, h in c.channels:
        x = r * q0
        hermite = [np.ones_like(x), x]
        for j in range(1, degree):
            hermite.append(x * hermite[-1] - j * hermite[-2])
        one = [hermite[j] * (-r)**j / math.factorial(j) for j in range(degree + 1)]
        e = np.stack([one[p[0]][:, 0] * one[p[1]][:, 1] * one[p[2]][:, 2] for p in powers], 1) * np.exp(-(x * x).sum(1) / 2)[:, None]
        square = sum(times(e, a, 2) for a in range(3))
        for m in range(2 * l + 1):
            for i in range(len(h)):
                ends = [nl.radial(l, i, r, np.array(y)) * math.exp(y * r * r / 2) for y in (0.0, 1.0)]
                f = ends[0] * e + (ends[1] - ends[0]) * square                    # radial is linear in q^2 times the Gaussian
                f = f * (4 * np.pi)**-0.5 if l == 0 else (3 / (4 * np.pi))**0.5 * times(f, m, 1)
                columns.append(f / c.omega**0.5)
    return n, powers, np.stack(columns, 1)


def projector(c, degrees=(4, 6, 8, 10, 12), reach=None):
    """max over the corners and edge midpoints of the wedges of || V_nl(k) - V~_nl(k) ||, for the Taylor polynomials about the centre of
    each wedge; the tail of the projectors beyond `reach` is left out on both sides and given apart."""
    reach = reach or 7.5 / min(r for _, r, _ in c.channels)
    out = []
    for d in degrees:
        worst = 0.0
        for w in wedges(c):
            for t in tetrahedra(w):
                # Taylor centre: the middle of the longest edge or the centroid, whichever keeps the corners nearer
                options = [t.mean(0)] + [(t[i] + t[j]) / 2 for i in range(4) for j in range(i)]
                centre = min(options, key=lambda y: np.linalg.norm(t - y, axis=1).max())
                n, powers, coefficients = taylor(c, centre, d, reach)
                for k in list(t) + [(t[i] + t[j]) / 2 for i in range(4) for j in range(i)]:
                    y = k - centre
                    P1 = c.paired(n, coefficients @ np.array([np.prod(y**np.array(p)) for p in powers]))
                    P, h = c.beta(n, k @ c.A.T / (2 * np.pi))
                    R = np.linalg.qr(np.concatenate([P, P1], 1), mode="r")
                    worst = max(worst, np.abs(np.linalg.eigvalsh(R @ sl.block_diag(h, -h) @ R.T)).max())
        out.append({"degree": d, "error": worst})
        print(json.dumps(out[-1]), flush=True)
    n = c.ball((reach + 8)**2)[0]
    tail = max(np.linalg.norm(c.beta(n, k @ c.A.T / (2 * np.pi))[0][len(c.ball(reach**2)[0]):], 2)
               for w in wedges(c) for t in tetrahedra(w) for k in t)
    P, h = c.beta(n, (0, 0, 0))
    print(json.dumps({"reach": reach, "waves": len(c.ball(reach**2)[0]), "norm of the tail of the projectors": tail,
                      "norm of the projectors": np.linalg.norm(P, 2), "norm of h": np.linalg.norm(h, 2)}), flush=True)
    return out


def main(words):
    begin, (what, name, ecut, m, *rest) = time.process_time(), words
    c = ground(name, float(ecut), int(m), lambda *a, **b: None)
    if what == "bands":
        print(json.dumps({"crystal": name, "ecut": c.ecut, "grid": int(m), "volume": c.omega, "bands": c.N} | edges(c), default=float))
    elif what == "cut":
        cut(c, [float(x) for x in rest[0].split(",")], float(rest[1]))
    elif what == "frame":
        ranks = [int(x) for x in rest[2].split(",")]
        f = Columns(c, float(rest[0]), float(rest[1]), max(ranks), *map(int, rest[4:]))       # a last argument: snapshot degree, 3 if absent
        for r in ranks:
            print(json.dumps(f.rehearse(r, None)), flush=True)
        for d in rest[3].split(","):
            print(json.dumps(f.rehearse(f.U.shape[1], tuple(map(int, d.split("-"))))), flush=True)
    elif what == "mesh":
        for share in map(float, rest[0].split(",")):
            print(json.dumps(mesh(c, share)), flush=True)
    elif what == "projector":
        projector(c)
    else:
        raise SystemExit(__doc__)
    print(f"CPU {time.process_time() - begin:.0f} s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
