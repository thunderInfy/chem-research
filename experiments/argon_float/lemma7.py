"""Lemma 7 of notes/gap-route-general.md for fcc argon in reduced Hartree-Fock (no exchange, no correlation), in floats: nothing here is
an enclosure.

    uv run python experiments/argon_float/lemma7.py LABEL M P J ETA [SHARE [LOSS [PULL]]]
    uv run python experiments/argon_float/lemma7.py scan LABEL M P1,P2,.. J ETA SHARE LOSS PULL     the cell at Gamma only

LABEL: a run of scf.py. M: the mesh. P: the block, all waves with min over the vertices of the cell |G + k_i|^2 <= P (Ry); J: the same
for the waves that carry T. ETA: the split of the projector term, a list to try on the cell that is worst. SHARE: beta' = top + SHARE * gap.
PULL: a list to try, like ETA. For every cell one T (four columns): the lowest vectors of W at the point centre + PULL (z - centre), z the
vertex nearest to Gamma, where the lowest empty level is (PULL 0: the centre). For every vertex W of the lemma with X = A^-1 B. The margin is the lowest
eigenvalue of W over all cells and vertices. LOSS: note (L = 3/8 of the longest edge squared, 0.0898 Ry at m = 2) or ball (L = rho^2, the
square of the radius of a ball that contains the cell: sum t_i |k_i - k|^2 <= sum t_i |k_i - z|^2 <= rho^2 for its centre z). h >= 0 for argon, so V_- = 0 and zeta does not occur; the program refuses other h.
"""
import json
import sys
import time

import numpy as np
from scipy.linalg import cho_factor, cho_solve

import scf
from scf import fl, sf, sl_eigh

C2 = 1.9124496                                    # proved: Theorem 1 of notes/gap-route-projectors.md; loss = (1 + C2/2) L
HEIGHT = 100.0                                                               # TT*/2 = HEIGHT times a projection


class Block:
    """v, v^2 as convolutions, and the constants of Q."""

    def __init__(self, c, Q, reach):
        """`reach`: |G| of the largest wave of a block."""
        self.c, self.nv = c, c.ball(Q * Q)[0]
        v = c.W.ravel()[c.index(self.nv)]
        self.b = np.abs(v).sum()                                              # >= ||v_QQ||, whatever Q is
        self.shape = tuple(sf.next_fast_len(int((2 * Q + 2 * reach) * x) + 3, real=True) for x in np.linalg.norm(c.A, axis=1) / (2 * np.pi))
        box = np.zeros(self.shape)
        box.ravel()[fl.at(self.shape, self.nv)] = v
        real = sf.rfftn(box).real                                              # v is even, so its transform is real
        self.v, self.v2 = box.ravel(), sf.irfftn(real**2, self.shape).ravel()

    def pair(self, n):
        v, v2 = np.empty((2, len(n), len(n)))
        for i in range(len(n)):
            at = fl.at(self.shape, n[i] - n)
            v[i], v2[i] = self.v[at], self.v2[at]
        return v, v2 - v @ v                                                  # v_PP and E


def tail(c, k, X, inside, reach=22.0):
    """||(V_+)_QQ|| for Q = all waves but `inside` (a set of integer vectors), up to |G| = reach."""
    n = c.ball(reach**2)[0]
    n = n[~np.isin(key(n), key(inside))]
    P, h = c.beta(n, k @ c.A.T / (2 * np.pi))
    root = np.linalg.cholesky(h)                                              # raises unless h > 0
    return np.linalg.eigvalsh(root.T @ (P.T @ P) @ root)[-1]


def key(n):
    return ((n[:, 0] + 512) * 1024 + n[:, 1] + 512) * 1024 + n[:, 2] + 512


def form(c, b, n, J, x, k, X_Q, alpha, eta):
    """W without TT*/2 at the vertex k, and c, the lowest eigenvalue of A (all from the block n, whose first J waves carry T)."""
    G = n @ c.B
    v, E = b.pair(n) if not hasattr(b, "last") or b.last[0] is not n else b.last[1]
    b.last = n, (v, E)
    P, h = c.beta(n, k @ c.A.T / (2 * np.pi))
    r = (1 / eta - 1) * tail(c, k, X_Q, n)
    level = X_Q - b.b - alpha - r
    if level <= 0:
        return None, level, None, r
    M = v + (1 - eta) * P @ h @ P.T - E / level
    kinetic = ((G + k)**2).sum(1)
    kinetic[J:] = x[J:]
    M[np.diag_indices(len(n))] += kinetic - alpha
    A, B = M[J:, J:], M[J:, :J]
    try:
        factor = cho_factor(A)
    except np.linalg.LinAlgError:
        return None, level, None, r
    y = np.ones(len(A))
    for _ in range(40):                                                       # the lowest eigenvalue of A, by inverse iteration
        y = cho_solve(factor, y / np.linalg.norm(y))
    a = 1 / np.linalg.norm(y)
    W = M[:J, :J] - B.T @ cho_solve(factor, B)
    return (W + W.T) / 2, level, a, r


def cell_waves(c, cell, P, J):
    """The block of a cell: integer vectors, the ones of J first, and x_G = min over the vertices of |G + k_i|^2."""
    n = c.ball((P**0.5 + 1.5)**2)[0]
    x = np.min([((n @ c.B + k)**2).sum(1) for k in cell], axis=0)
    order = np.argsort(x, kind="stable")
    n, x = n[order], x[order]
    size = int((x <= P).sum())
    return n[:size], x[:size], int((x <= J).sum()), x[size]                   # the last: X_Q, the lowest wave outside


def longest(cell):
    return max(((x - y)**2).sum() for x in cell for y in cell)


def middle(cell):
    return max(((x + y) / 2 for x in cell for y in cell), key=lambda z: max(((x - y)**2).sum() for x in cell for y in cell if np.allclose((x + y) / 2, z)))


def one_cell(c, b, cell, beta, loss, P, J, eta, pull=0.0):
    """The lowest eigenvalue of W over the vertices of the cell, None if c <= 0 or A is not positive."""
    n, x, j, X_Q = cell_waves(c, cell, P, J)
    alpha = beta + loss
    lowest = cell[(cell**2).sum(1).argmin()]
    centre, level, a, r = form(c, b, n, j, x, cell.mean(0) + pull * (lowest - cell.mean(0)), X_Q, alpha, eta)
    out = {"waves": len(n), "J": j, "X_Q": X_Q, "c": level, "a": a, "r": r}
    if centre is None:
        return out | {"margin": None}
    T = sl_eigh(centre, subset_by_index=[0, c.N - 1])[1]
    T = np.round(T, 6)                                                        # one real matrix for the whole cell
    margins = []
    for k in cell:
        W, level, a, r = form(c, b, n, j, x, k, X_Q, alpha, eta)
        out |= {"c": min(out["c"], level), "r": max(out["r"], r)}
        if W is None:
            return out | {"margin": None}
        out["a"] = min(out["a"], a)
        margins.append(sl_eigh(W + HEIGHT * T @ T.T, eigvals_only=True, subset_by_index=[0, 0])[0])
    return out | {"margin": min(margins)}


def scan(c, b, cell, beta, loss, Ps, J, etas, pulls=(0.0,)):
    """The margin of one cell for several blocks, etas and pulls."""
    for P in Ps:
        for eta in etas:
            for pull in pulls:
                x = one_cell(c, b, cell, beta, loss, P, J, eta, pull)
                yield {"block": P, "waves": x["waves"], "eta": eta, "pull": pull, "loss": loss, "margin": x["margin"], "c": x["c"], "r": x["r"]}


def main(words):
    scanning = words[0] == "scan"
    label, m, P, J, etas, *rest = words[scanning:]
    m, Ps, J, share, kind, pulls = int(m), [float(x) for x in P.split(",")], float(J), *(rest + [0.5, "note", "0"][len(rest):])
    P, share, pulls = max(Ps), float(share), list(map(float, pulls.split(",")))
    begin, c = time.process_time(), scf.load(label, False)
    top = c.levels[:, c.N - 1].max()
    gap = c.levels[:, c.N].min() - top
    beta, b = top + share * gap, Block(c, c.Q, P**0.5 + 1.5)
    cells = scf.mesh_points(c, m)[0]
    L = {"note": lambda x: 3 / 8 * longest(x), "ball": lambda x: longest(x) / 4}[kind]
    if kind == "ball" and max(np.linalg.norm(x - middle(x), axis=1).max()**2 - L(x) for x in cells) > 1e-9:
        raise ValueError("the ball on the longest edge does not contain the cell")
    loss = (1 + C2 / 2) * max(map(L, cells))
    print(json.dumps({"cells": len(cells), "loss": loss, "top": top, "gap": gap, "beta'": beta, "b": b.b}), flush=True)
    if scanning:
        rows = []
        for x in scan(c, b, cells[0], beta, loss, Ps, J, list(map(float, etas.split(","))), pulls):
            rows.append(x)
            print(json.dumps(x, default=float), flush=True)
        return scf.save("lemma7 scan", f"{label}, m = {m}, share {share:g}, loss {kind}, blocks {words[3]}", rows)
    tried = {}
    for e in map(float, etas.split(",")):                                     # on the first cell, which has Gamma as a vertex
        for pull in pulls:
            tried[e, pull] = one_cell(c, b, cells[0], beta, loss, P, J, e, pull)
            print(json.dumps({"eta": e, "pull": pull} | tried[e, pull], default=float), flush=True)
    good = {e: x["margin"] for e, x in tried.items() if x["margin"] is not None}
    result = {"loss": loss, "beta'": beta, "share": share, "gap": gap, "b": b.b, "cells": len(cells)}
    if good:
        eta, pull = max(good, key=good.get)
        every = []
        for i, cell in enumerate(cells):
            every.append(one_cell(c, b, cell, beta, loss, P, J, eta, pull))
            print(json.dumps({"cell": i} | every[-1], default=float), flush=True)
        margins = [x["margin"] for x in every]
        holds = all(x is not None and x > 0 for x in margins)
        result |= {"eta": eta, "pull": pull, "holds": holds, "smallest margin": min(x for x in margins if x is not None), "cells not decided": margins.count(None),
                   "cells that fail": sum(x is not None and x <= 0 for x in margins), "smallest c": min(x["c"] for x in every),
                   "largest r": max(x["r"] for x in every), "largest block": max(x["waves"] for x in every), "largest J": max(x["J"] for x in every),
                   "smallest a": min(x["a"] for x in every if x["a"] is not None)}
    else:
        result |= {"holds": False, "reason": "c <= 0 or A not positive for every eta", "tried": {str(k): v for k, v in tried.items()}}
    scf.save("lemma7", f"{label}, m = {m}, block {P:g} Ry, J {J:g} Ry, share {share:g}, loss {kind}", result | {"CPU s": round(time.process_time() - begin)})


if __name__ == "__main__":
    main(sys.argv[1:])
