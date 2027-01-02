"""Level 2 of T + v at every k, for an even potential v with the symmetry of the cube on the fcc lattice and no projectors.

Lemma 7 of ../../notes/gap-route-general.md with C2 = 0, V_nl = 0 and one band, as in ../gaproute_bands/gap.py: one vector T for each cell of a mesh of the
zone. The lemma, the matrices with an error radius and the cells are those of gaproute_bands, imported and not changed; new here are the potential and the
blocks. check.gap has one fixed T for all cells; for the deep exchange potential that costs about 0.35 Ry.

Units: waves m and points k in 2 pi/a, as in gap_cells.py; energies in Ry. The blocks are binary64 matrices with a proved error radius, so this
step rests on the assumptions (A1) to (A5) of gap_floats.py on the arithmetic of the machine. The level asked for is an exact fraction and is never
a result of a float.
"""
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "gaproute"), str(HERE.parent / "gaproute_bands")]
import check  # noqa: E402
import core  # noqa: E402
import gap_cells  # noqa: E402
import gap_floats as gf  # noqa: E402
import gap_lemma7 as lemma  # noqa: E402
import gap_model as gm  # noqa: E402
import numpy as np  # noqa: E402
from core import Bad, arb, ball, half_power, need  # noqa: E402


class Tables:
    """v and v^2 on all differences m with |m_i| <= reach, as floats with one error radius each."""

    def __init__(self, pot, m, reach):
        g_box = core.Box.of(pot.g)
        small, unit = g_box.fill(pot.g, pot.v), half_power(core.V_BITS)
        d = gm.lattice(3 * reach * reach)
        d = d[np.abs(d).max(axis=1) <= reach]
        # m = g RECIPROCAL, so g = m RECIPROCAL^-1, and the inverse is (1/2) [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
        g = (d @ (np.ones((3, 3), dtype=np.int64) - np.eye(3, dtype=np.int64))) // 2
        need(np.array_equal(g @ np.array(gm.RECIPROCAL), d), "the two bases of the lattice")
        self.box = gm.Box(reach)
        # an int64 goes to the nearest float, so one entry is wrong by at most 2^-53 of the largest
        inside = np.abs(m).max(axis=1) <= reach
        self.v = self.box.fill(m[inside], pot.v[inside]).astype(np.float64) * 2.0**-core.V_BITS
        self.v_radius = gf.up(gf.above(ball(core.largest(pot.v)) * unit * half_power(53)))
        conv = core.Convolver(small, small.shape, words=4)
        big = core.Box(2 * g_box.reach)
        need(np.all(np.abs(g) <= big.reach), "v^2 is asked for outside its table")
        pairs = [gf.nearest(arb(int(x)) * unit * unit) for x in conv.exact(small, big.index(g))]
        self.v2 = np.full(len(self.v), np.nan)                               # a difference that is not in the table spoils the check
        self.v2[self.box.index(d)] = [p[0] for p in pairs]
        self.v2_radius = max(p[1] for p in pairs)


def block(u2, corners, inner, outer):
    """J, I and X_Q for one cell; see Argon.block in ../gaproute_bands/gap.py, whose bounds these are. The choice of the waves is free and made in
    floats; x_G (the smallest |G + k_i|^2 of the vertices) and X_Q are exact, in units of u^2."""
    need(all(sum(x * x for x in k) <= Fr(25, 16) for k in corners), "a vertex too far from Gamma")
    top = math.ceil(math.sqrt(outer / u2) + 2.5) + 1
    m = gm.lattice(top * top)
    den = math.lcm(*(x.denominator for k in corners for x in k))
    need(3 * ((top + 2) * den)**2 < 2**53, "the squares |G + k|^2 as integers")
    norms = np.stack([((m * den + np.array([int(x * den) for x in k]))**2).sum(axis=1) for k in corners])
    x = norms.min(axis=0)
    chosen, j = x * u2 / den**2 < outer, x * u2 / den**2 < inner
    order = np.r_[np.flatnonzero(j), np.flatnonzero(chosen & ~j)]
    need(0 < j.sum() < len(order) < len(m), "the sets J and I")
    x_q = min(Fr(int(x[~chosen].min()), den**2), (top - Fr(5, 4))**2)        # the waves left out, and all with |m| > top
    return m[order], int(j.sum()), norms[:, order].tolist(), x[order].tolist(), den, x_q


def cell(pot, b, tables, u2, corners, loss, level, inner, outer):
    """The hypotheses of Lemma 7 at the four vertices of a cell, with one J, I and T. b is the sum of |v_G|."""
    m, nj, norms, x, den, x_q = block(float(u2.mid()), corners, inner, outer)
    n = len(m)
    where = tables.box.index(m[:, None, :] - m[None, :, :])
    v, v2 = gf.Mat(tables.v[where], gf.up(n * tables.v_radius)), gf.Mat(tables.v2[where], gf.up(n * tables.v2_radius))
    need(np.isfinite(v2.M).all(), "v^2 is missing for a difference of two waves")
    leak = lemma.leak(v, v2)
    alpha = ball(level) + pot.tau + ball(loss) * u2
    c = ball(x_q) * u2 - b - alpha
    near = min(range(4), key=lambda i: sum(y * y for y in corners[i]))
    t, margin = None, math.inf
    for row in [norms[near]] + norms[:near] + norms[near + 1:]:
        f = lemma.form(gf.diagonal([u2 * ball(Fr(row[j] if j < nj else x[j], den**2)) - alpha for j in range(n)]), nj, v, leak, None, None, c)
        t = lemma.frame(f, 1) if t is None else t                            # a free choice, one for the whole cell
        margin = min(margin, lemma.vertex(f, t, 1)["margin"])
    return n, nj, margin


def prove(cr, pot, level, *, mesh=3, inner=12.0, outer=70.0, cells=None):
    """Proves lambda_2(T + w) >= level at every k for every self-adjoint w with |w - v| <= pot.tau, or raises Bad. mesh, inner and outer are free
    choices: they cannot make a false statement pass. cells is for the tests. Returns what was used."""
    need(cr is core.FCC and type(level) is Fr and type(mesh) is int and 0 < mesh < 20 and 0 < inner < outer < math.inf, "the options of the level")
    try:
        cells = gap_cells.mesh(mesh) if cells is None else cells
        loss = gap_cells.check(cells)                                        # the cells cover the zone up to symmetry
        need(np.array_equal(np.array(gm.RECIPROCAL) @ np.array(gm.RECIPROCAL).T, cr.m), "the two bases of the lattice")
        m = pot.g @ np.array(gm.RECIPROCAL)
        where, names = gm.stars(m)
        first = np.zeros(len(names), dtype=np.int64)
        first[where] = pot.v
        members = {1: 1, 2: 3, 3: 6}                                         # of a star: orders of three numbers, times the signs
        size = [2**sum(y > 0 for y in t) * members[len(set(t))] for t in names.tolist()]
        need(np.array_equal(first[where], pot.v) and np.array_equal(np.bincount(where), size), "v has not the symmetry of the cube")
        b = ball(sum(abs(int(y)) for y in pot.v)) * half_power(core.V_BITS)  # from the integers; pot.b is not used
        tables = Tables(pot, m, 2 * (math.isqrt(int(outer / float(cr.kappa.mid()))) + 3))
        done = []
        for name, parts in cells.items():
            done += [cell(pot, b, tables, cr.kappa, corners, loss, level, inner, outer) for corners in parts]
            check.log(f"level: {name} done, lowest margin {min(x[2] for x in done):.4f}")
        need(len(done) == sum(len(x) for x in cells.values()), "a cell is missing")
    except gm.Bad as e:
        raise Bad(f"level 2 >= {float(level)} Ry: {e}") from e
    return {"mesh": mesh, "inner": inner, "outer": outer, "cells": len(done), "vertices": 4 * len(done), "waves": max(x[0] for x in done),
            "J": max(x[1] for x in done), "smallest_margin": min(x[2] for x in done)}
