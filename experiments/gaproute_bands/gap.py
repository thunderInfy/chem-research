"""The gap check: lambda_5(H(k)) >= beta' for all k of the zone. fcc argon, reduced Hartree-Fock WITHOUT exchange and correlation, GTH-PADE
pseudopotential, a = 10.04 bohr, H(k) = |G+k|^2 + w + V_nl(k) with w from one fixed trial density. Lemma 7 of notes/gap-route-general.md on
the cells of gap_cells.py. See GAP.md.

    uv run python experiments/gaproute_bands/gap.py TRIAL.xz [--m 2] [--beta 0.642345] [--c2 1.9124496] [--eta 0.03] [--inner 15]
                                                    [--block 62] [--cells 0,5,..] [--record FILE]

TRIAL.xz: a trial file of the energy checker. --cells: only these cells; unless they are all of them, nothing is proved for the zone.
--record FILE writes parameters, cells and verdict as JSON; no program reads it. Every run computes all its cells.
The last line is PROVED, UNKNOWN with the reason, or PART (only some cells were asked for, and these passed). A run that ends with a verdict has
exit code 0 for PROVED and 1 for the others. --help has exit code 0 too, and a crash has no verdict: read the last line.
"""
import argparse
import hashlib
import json
import math
import resource
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gap_cells  # noqa: E402
import gap_floats as gf  # noqa: E402
import gap_lemma7 as lemma  # noqa: E402
import gap_model as gm  # noqa: E402
import numpy as np  # noqa: E402
from flint import arb, arb_mat  # noqa: E402
from gap_model import Bad, ball, need  # noqa: E402

PROGRAMS = ("gap.py", "gap_cells.py", "gap_floats.py", "gap_lemma7.py", "gap_model.py", "../gaproute_projectors/bounds.py",
            "../gaproute/check.py", "../gaproute/core.py")
ASSUMED = """ASSUMED: binary64 with rounding to nearest and conventional matrix products in numpy and its BLAS (gap_floats.py); python-flint;
   the interpreter; the statements of the notes. The model is the one named above; nothing is said about argon with exchange or correlation."""


class Argon:
    """Everything that does not depend on the cell."""

    def __init__(self, trial, c2=gm.C2):
        gm.ctx.prec = gm.PREC
        self.pot = gm.potential(*gm.spread(trial))
        self.root, self.gram, self.u2 = gm.root_of_h(), gm.gram_of_all_rows(), gm.bounds.unit()**2
        self.c2 = Fr(c2)
        self.proved_c2 = gm.bounds.curvature()
        need(self.proved_c2 <= self.c2, f"C2 >= the curvature of V_nl ({float(self.proved_c2):.8g})")
        self.reach = 0

    def tables(self, reach):
        """v and v^2 on all differences |m| <= reach: exact floats, and floats with one radius for all."""
        if reach <= self.reach:
            return
        m = gm.lattice(reach**2)
        where, names = gm.stars(m)
        self.box = gm.Box(2 * reach)                                         # an index for every difference of two waves with |m_i| <= reach
        v = gm.Box.fill(self.box, *self.within(2 * reach))
        self.v = v * 2.0**-gm.V_BITS                                         # exact: need() in `potential`
        pairs = [gf.nearest(arb(x) * arb(2)**(-2 * gm.V_BITS)) for x in gm.squares(self.pot, names)]
        table = np.full(len(v), np.nan)                                      # a difference that is not in the table spoils the check
        table[self.box.index(m)] = np.array([p[0] for p in pairs])[where]
        self.v2, self.v2_radius, self.reach = table, max(p[1] for p in pairs), reach

    def within(self, reach):
        keep = np.abs(self.pot.m).max(1) <= reach
        return self.pot.m[keep], self.pot.v[keep]

    def block(self, corners, inner, outer):
        """J, I and X_Q for one cell. Returns the waves (J first), |J|, |G + k_i|^2 for each vertex, x_G and X_Q in units of u^2 as fractions
        with one denominator.

        Which waves are in J and I is a free choice (made in floats). x_G is the smallest |G + k_i|^2 of the vertices, exactly. X_Q is the smallest
        x_G of the waves with |m| <= R that were not chosen, and (R - 5/4)^2 for all others: |G + k_i| >= |G| - |k_i| and |k_i| <= 5/4 (checked)."""
        need(all(sum(x * x for x in k) <= Fr(25, 16) for k in corners), "a vertex too far from Gamma")
        u2 = float(self.u2.mid())
        R = math.ceil(math.sqrt(outer / u2) + 2.5) + 1
        m = gm.lattice(R * R)
        den = math.lcm(*(x.denominator for k in corners for x in k))
        need(3 * ((R + 2) * den)**2 < 2**53, "the squares |G + k|^2 as integers")          # exact as floats too; |k_i| <= 5/4
        q = [m * den + np.array([int(x * den) for x in k]) for k in corners]
        norms = np.stack([(x * x).sum(1) for x in q])
        x = norms.min(0)
        value = x * u2 / den**2
        chosen, J = value < outer, value < inner
        order = np.r_[np.flatnonzero(J), np.flatnonzero(chosen & ~J)]
        XQ = min(Fr(int(x[~chosen].min()), den**2), (R - Fr(5, 4))**2)
        return m[order], int(J.sum()), norms[:, order].tolist(), x[order].tolist(), den, XQ

    def cell(self, corners, L, beta, eta, inner, outer):
        """The hypotheses of Lemma 7 at the four vertices of one cell, with one J, I, T. v is the dyadic potential of gap_model.py; H
        with any potential w of (W) there (Hermitian: w_-G = conj(w_G)) differs from H with v by at most tau in norm, so (Weyl)
        lambda_5 >= beta' + tau for the second gives lambda_5 >= beta' for the first."""
        m, J, norms, x, den, XQ = self.block(corners, inner, outer)
        self.tables(2 * int(math.isqrt(int((m * m).sum(1).max())) + 1))
        n = len(m)
        diff = self.box.index(m[:, None, :] - m[None, :, :])
        v, v2 = gf.Mat(self.v[diff]), gf.Mat(self.v2[diff], gf.up(n * self.v2_radius))
        need(np.isfinite(v2.M).all(), "v^2 is missing for a difference of two waves")
        E = lemma.leak(v, v2)
        del v2, diff
        alpha = ball(beta) + self.pot.tau + (1 + ball(self.c2) / 2) * ball(L) * self.u2

        def at(i):
            PC = arb_mat(n, 5, [y for row in gm.rows(m, corners[i]) for y in row]) * self.root
            r = (1 / ball(eta) - 1) * ball(gm.outer_norm(PC, self.root, self.gram))                               # V_- = 0: see root_of_h
            c = ball(XQ) * self.u2 - self.pot.b - alpha - r
            d = [self.u2 * (norms[i][j] if j < J else x[j]) / den**2 - alpha for j in range(n)]
            s = (1 - ball(eta)).sqrt()
            plus = gf.Mat.balls([[PC[a, b] * s for b in range(5)] for a in range(n)])
            return lemma.form(gf.diagonal(d), J, v, E, plus, None, c), r
        near = min(range(4), key=lambda i: sum(y * y for y in corners[i]))
        out = {"waves": n, "J": J, "vertices": []}
        first = at(near)
        T = lemma.frame(first[0], gm.BANDS)                                   # one T for the whole cell
        out["T sha256"] = hashlib.sha256(T.tobytes()).hexdigest()[:16]
        for i in range(4):
            f, r = first if i == near else at(i)
            done = lemma.vertex(f, T, gm.BANDS)
            out["vertices"].append({**done, "c": f.c, "r": gf.above(r)})
        out["margin"] = min(y["margin"] for y in out["vertices"])
        out["c"] = min(y["c"] for y in out["vertices"])
        return out


def show(k):
    return "(" + ", ".join(map(str, k)) + ")"


def decimal(x, digits, up=False):
    """A float or fraction with so many decimals, rounded down (or up): a printed lower bound is a lower bound."""
    if not math.isfinite(x):
        return repr(x)
    n = (math.ceil if up else math.floor)(Fr(x) * 10**digits)
    whole, rest = divmod(abs(n), 10**digits)
    return ("-" if n < 0 else "") + str(whole) + "." + str(rest).zfill(digits)


def limits(m, beta, c2, eta, inner, outer):
    """The sizes a user may choose, so that no integer leaves int64 and no float overflows (`Argon.block` tests its integers again)."""
    need(type(m) is int and 1 <= m <= 12, "1 <= m <= 12")
    need(0 < eta < 1, "0 < eta < 1")
    need(Fr(1, 2**20) <= eta <= 1 - Fr(1, 2**20), "2^-20 <= eta <= 1 - 2^-20")
    need(0 < inner <= outer <= 200, "0 < inner <= block <= 200")
    need(abs(beta) <= 10**6 and 0 <= c2 <= 10**6, "|beta'| and C2 <= 10^6")


def verdict(rows, count, beta, trial):
    """The last line. `rows` are what this process computed. PROVED only if the cells 0 .. count - 1 are all there, once each, none
    failed, and each margin is a number > 0."""
    failed = [y for y in rows if "failed" in y]
    if failed:
        return f"UNKNOWN: {len(failed)} cells failed; cell {failed[0]['cell']}: {failed[0]['failed']}"
    for y in rows:
        if not 0 < y["margin"] < math.inf:
            return f"UNKNOWN: margin > 0 (cell {y['cell']}: {y['margin']!r})"
    found = sorted(y["cell"] for y in rows)
    least = decimal(min((y["margin"] for y in rows), default=0.0), 5)
    if found != list(range(count)):
        return f"PART: {len(set(found))} of {count} cells passed, smallest margin >= {least} Ry; nothing is proved for the zone"
    return (f"PROVED: lambda_5(H(k)) >= {beta} Ry (about {float(beta):.6f}) for all k, H(k) = |G+k|^2 + w + V_nl(k), fcc argon, a = 10.04 bohr, "
            f"reduced Hartree-Fock without exchange and correlation, GTH-PADE-q8, with w_0 = 0 and w the potential of the trial density "
            f"{trial.digest}, exact, or rounded to 2^-56 and cut at |G|^2 <= {trial.nq} (2 pi/a)^2 (GAP.md, (W)); smallest margin >= {least} Ry")


FAULTS = Bad, gm.bounds.Bad, gm.core.Bad, ValueError, OverflowError, ZeroDivisionError, np.linalg.LinAlgError


def run(path, m=2, beta=Fr("0.642345"), c2=gm.C2, eta=Fr("0.03"), inner=15.0, outer=62.0, only=None, log=print, record=None):
    """The verdict ("PROVED", "UNKNOWN: ..." or "PART: ...") and the cells, all computed here."""
    begin = time.process_time()
    try:
        limits(m, beta, c2, eta, inner, outer)
        cells = gap_cells.mesh(m)
        L = gap_cells.check(cells)
        cells = [(name, t) for name, parts in cells.items() for t in parts]
        need(only is None or set(only) <= set(range(len(cells))), f"--cells: numbers from 0 to {len(cells) - 1}")
        trial = gm.read_trial(path)
        argon = Argon(trial, c2)
    except FAULTS as x:
        return f"UNKNOWN: {str(x) or type(x).__name__}", []
    if record:                                                               # a path that cannot be written fails here, not after the last cell
        Path(record).parent.mkdir(parents=True, exist_ok=True)
        Path(record).write_text('{"verdict": "none: the run did not end"}\n')
    loss = (1 + ball(c2) / 2) * ball(L) * argon.u2
    code = hashlib.sha256(b"".join((HERE / x).read_bytes() for x in PROGRAMS)).hexdigest()
    log(__doc__.split("\n\n")[0])
    log(f"trial density {trial.digest}\n   sha256 of nq = {trial.nq} and the {len(trial.s)} integers s_G 2^56; read from a file with sha256 {trial.sha}")
    log(f"programs {code}")
    log(f"m = {m}: {len(cells)} cells, {len({x for _, t in cells for x in t})} points, cover checked; (1 + C2/2) L = {float(loss.mid()):.6f} Ry; "
        f"C2 = {float(c2):.7f} (proved: {float(argon.proved_c2):.8f}); eta = {eta}, J below {inner} Ry, block below {outer} Ry")
    log(f"b = {float(argon.pot.b.mid()):.4f} Ry, tau = {float(argon.pot.tau.mid()):.3e} Ry (local part beyond the density's sphere, rounding of v); "
        f"beta' = {beta}, about {float(beta):.6f} Ry\nbelow, margin and c are rounded down, r up; all other decimals are approximate; beta' is the fraction")
    rows = []
    for i, (name, t) in enumerate(cells):
        if only is not None and i not in only:
            continue
        start = time.process_time()
        try:
            row = argon.cell(t, L, beta, eta, inner, outer)
        except FAULTS as x:
            row = {"failed": str(x) or type(x).__name__}
        row = {"cell": i, "wedge": name, "corners": [show(k) for k in t], **row, "CPU s": round(time.process_time() - start, 1)}
        rows.append(row)
        if "failed" in row:
            log(f"cell {i:3d} {name}: FAILED: {row['failed']}   {' '.join(row['corners'])}")
        else:
            r = max(y["r"] for y in row["vertices"])
            log(f"cell {i:3d} {name}: margin {decimal(row['margin'], 5)}, c {decimal(row['c'], 3)}, r {decimal(r, 3, True)}, "
                f"waves {row['J']} of {row['waves']}, CPU {row['CPU s']} s   {' '.join(row['corners'])}")
    peak, spent = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, time.process_time() - begin
    log(f"CPU {spent:.0f} s; peak memory {peak:.2f} GiB\n{ASSUMED}")
    last = verdict(rows, len(cells), beta, trial)
    if record:
        Path(record).write_text(json.dumps({
            "verdict": last, "trial density": trial.digest, "nq": trial.nq, "file sha256": trial.sha, "programs sha256": code, "m": m, "beta'": str(beta),
            "C2": str(c2), "eta": str(eta), "inner Ry": inner, "block Ry": outer, "b Ry": gf.above(argon.pot.b), "tau Ry": gf.above(argon.pot.tau),
            "CPU s": round(spent, 1), "peak GiB": round(peak, 2), "cells": rows}, indent=1) + "\n")
    return last, rows


def main(words):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trial")
    p.add_argument("--m", type=int, default=2)
    p.add_argument("--beta", type=Fr, default=Fr("0.642345"))
    p.add_argument("--c2", type=Fr, default=gm.C2)
    p.add_argument("--eta", type=Fr, default=Fr("0.03"))
    p.add_argument("--inner", type=float, default=15.0)
    p.add_argument("--block", type=float, default=62.0)
    p.add_argument("--cells", type=lambda s: {int(x) for x in s.split(",")})
    p.add_argument("--record")
    a = p.parse_args(words)
    last, _ = run(a.trial, a.m, a.beta, a.c2, a.eta, a.inner, a.block, a.cells, lambda *x: print(*x, flush=True), a.record)
    print(last)
    return 0 if last.startswith("PROVED") else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
