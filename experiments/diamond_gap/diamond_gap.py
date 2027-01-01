"""The gap check of diamond: lambda_5(H(k)) >= beta' for all k of the zone, so at most four levels are below beta' at every k. Diamond, two atoms in
the fcc cell, reduced Hartree-Fock WITHOUT exchange and correlation, GTH-PADE-q4, a = 3.566810 angstrom, H(k) = |G+k|^2 + w + V_nl(k) with
w from one fixed trial density. Lemma 7 of notes/gap-route-general.md on the cells of ../gaproute_bands/gap_cells.py. See README.md.

    uv run python experiments/diamond_gap/diamond_gap.py TRIAL.xz [--m 4] [--beta 2.2037] [--c2 1.7665430] [--eta 0.03] [--inner 15]
                                                         [--block 60] [--cells 0,5,..] [--record FILE]

TRIAL.xz: a trial file (make_diamond.py). --cells: only these cells; unless they are all of them, nothing is proved for the zone.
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
import diamond_model as dm  # noqa: E402  (puts ../gaproute_bands on sys.path)

import gap as argon  # noqa: E402
import gap_cells  # noqa: E402
import gap_floats as gf  # noqa: E402
import gap_lemma7 as lemma  # noqa: E402
import numpy as np  # noqa: E402
from diamond_model import Bad, ball, gm, need  # noqa: E402
from flint import arb, arb_mat  # noqa: E402
from scipy.linalg import eigh  # noqa: E402

decimal, show, limits = argon.decimal, argon.show, argon.limits
BETA, INNER, OUTER, ETA = Fr("2.2037"), 15.0, 60.0, Fr("0.03")
PROGRAMS = ("diamond_gap.py", "diamond_model.py", "../diamond_projectors/bounds.py",
            *(f"../gaproute_bands/{x}.py" for x in ("gap", "gap_cells", "gap_floats", "gap_lemma7", "gap_model")),
            "../gaproute_projectors/bounds.py", "../gaproute/check.py", "../gaproute/core.py")
ASSUMED = """ASSUMED: binary64 with rounding to nearest and conventional matrix products in numpy and its BLAS (gap_floats.py); python-flint;
   the interpreter; the statements of the notes. The model is the one named above; nothing is said about diamond with exchange or correlation."""


class Diamond(argon.Argon):
    """Everything that does not depend on the cell. `block` (which waves are in J and I, x_G and X_Q) and `within` are the argon ones: they use
    the fcc lattice, |k| <= 5/4 and self.u2, and nothing else of the crystal."""

    def __init__(self, trial, c2=dm.C2):
        gm.ctx.prec = dm.PREC
        self.pot = dm.potential(trial)
        self.gram, self.u2 = dm.gram_of_all_rows(), dm.unit()**2
        need(dm.H > 0, "h > 0")                                              # then V_- = 0 and V_+ = h P P^T
        self.h = ball(dm.H)
        self.c2 = Fr(c2)
        self.proved_c2 = dm.proj.curvature()
        need(self.proved_c2 <= self.c2, f"C2 >= the curvature of V_nl ({float(self.proved_c2):.8g})")
        self.reach = 0

    def tables(self, reach):
        """v and v^2 on all differences |m| <= reach: exact floats, and floats with one radius for all. v^2 is computed at the representatives and
        taken to the star with the sign of v, which is right because the sign is a character (section 2 of the note)."""
        if reach <= self.reach:
            return
        m = gm.lattice(reach**2)
        where, names = gm.stars(m)
        self.box = gm.Box(2 * reach)
        v = gm.Box.fill(self.box, *self.within(2 * reach))
        self.v = v * 2.0**-gm.V_BITS                                         # exact: need() in `potential`
        whole = gm.squares(self.pot, names)
        need(not any(whole[i] for i in np.flatnonzero(dm.killed(names))), "v^2 is not 0 on a star where the symmetry allows 0 only")
        pairs = [gf.nearest(arb(x) * arb(2)**(-2 * gm.V_BITS)) for x in whole]
        table = np.full(len(v), np.nan)                                      # a difference that is not in the table spoils the check
        table[self.box.index(m)] = np.array([p[0] for p in pairs])[where] * dm.sign(m)
        self.v2, self.v2_radius, self.reach = table, max(p[1] for p in pairs), reach

    def cell(self, corners, L, beta, eta, inner, outer):
        """The hypotheses of Lemma 7 at the four vertices of one cell, with one J, I, T. v is the dyadic potential of diamond_model.py; H with
        any potential w of (W) differs from H with v by at most tau in norm, so lambda_5 >= beta' + tau for the second gives lambda_5 >= beta'
        for the first (Weyl)."""
        m, J, norms, x, den, XQ = self.block(corners, inner, outer)
        self.tables(2 * int(math.isqrt(int((m * m).sum(1).max())) + 1))
        n = len(m)
        diff = self.box.index(m[:, None, :] - m[None, :, :])
        v, v2 = gf.Mat(self.v[diff]), gf.Mat(self.v2[diff], gf.up(n * self.v2_radius))
        need(np.isfinite(v2.M).all(), "v^2 is missing for a difference of two waves")
        E = lemma.leak(v, v2)
        del v2, diff
        alpha = ball(beta) + self.pot.tau + (1 + ball(self.c2) / 2) * ball(L) * self.u2

        def at(k, norm):
            P = arb_mat(dm.rows(m, k))
            r = (1 / ball(eta) - 1) * ball(dm.outer_norm(P, self.gram))
            c = ball(XQ) * self.u2 - self.pot.b - alpha - r
            d = [self.u2 * (norm[j] if j < J else x[j]) / den**2 - alpha for j in range(n)]
            s = ((1 - ball(eta)) * self.h).sqrt()
            plus = gf.Mat.balls([[P[a, b] * s for b in range(2)] for a in range(n)])
            return lemma.form(gf.diagonal(d), J, v, E, plus, None, c), r
        forms = [at(k, norm) for k, norm in zip(corners, norms, strict=True)]
        kind, T = self.subspace([f for f, _ in forms])
        out = {"waves": n, "J": J, "T": kind, "T sha256": hashlib.sha256(T.tobytes()).hexdigest()[:16], "vertices": []}
        for f, r in forms:                                                   # the proof: one T for the four vertices
            out["vertices"].append({**lemma.vertex(f, T, dm.BANDS), "c": f.c, "r": gf.above(r)})
        out["margin"] = min(y["margin"] for y in out["vertices"])
        out["c"] = min(y["c"] for y in out["vertices"])
        return out

    def subspace(self, forms):
        """T, in plain floats; nothing that follows trusts it. The four lowest vectors of W at the vertex where its fifth level is lowest, or
        those of the mean of W over the four vertices: the one with the better smallest level. (The float study had the centre of the cell as
        a third choice; W there is close to the mean, and it was left out.)"""
        W = [lemma.schur(f) for f in forms]
        need(all(w is not None for w in W), "A > 0 (at a vertex, before T is made)")
        weak = min(W, key=lambda w: eigh(w, eigvals_only=True, subset_by_index=[0, dm.BANDS])[-1])
        best = None
        for kind, w in (("vertex", weak), ("mean", sum(W) / len(W))):
            low = eigh(w, subset_by_index=[0, dm.BANDS - 1])[1]
            T = np.round(low * np.sqrt(2 * lemma.HEIGHT) * 2.0**20) / 2.0**20
            level = min(float(eigh(y + T @ T.T / 2, eigvals_only=True, subset_by_index=[0, 0])[0]) for y in W)
            if best is None or level > best[0]:
                best = level, kind, T
        return best[1:]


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
    return (f"PROVED: lambda_5(H(k)) >= {beta} Ry (about {float(beta):.6f}) for all k, H(k) = |G+k|^2 + w + V_nl(k), diamond, a = 3.566810 "
            f"angstrom, reduced Hartree-Fock without exchange and correlation, GTH-PADE-q4, with w_0 = 0 and w the potential of the trial density "
            f"{trial.digest}, exact, or rounded to 2^-56 and cut at |G|^2 <= {trial.nq} (2 pi/a)^2 (GAP.md, (W)); smallest margin >= {least} Ry")


FAULTS = *argon.FAULTS, dm.proj.Bad


def run(path, m=4, beta=BETA, c2=dm.C2, eta=ETA, inner=INNER, outer=OUTER, only=None, log=print, record=None):
    """The verdict ("PROVED...", "UNKNOWN: ..." or "PART: ...") and the cells, all computed here."""
    begin = time.process_time()
    try:
        limits(m, beta, c2, eta, inner, outer)
        cells = gap_cells.mesh(m)
        L = gap_cells.check(cells)
        cells = [(name, t) for name, parts in cells.items() for t in parts]
        need(only is None or set(only) <= set(range(len(cells))), f"--cells: numbers from 0 to {len(cells) - 1}")
        trial = dm.read_trial(path)
        diamond = Diamond(trial, c2)
    except FAULTS as x:
        return f"UNKNOWN: {str(x) or type(x).__name__}", []
    if record:                                                               # a path that cannot be written fails here, not after the last cell
        Path(record).parent.mkdir(parents=True, exist_ok=True)
        Path(record).write_text(json.dumps({"verdict": "none: the run did not end"}) + "\n")
    loss = (1 + ball(c2) / 2) * ball(L) * diamond.u2
    codes = {x: hashlib.sha256((HERE / x).read_bytes()).hexdigest() for x in PROGRAMS}
    log(__doc__.split("\n\n")[0])
    log(f"trial density {trial.digest}\n   sha256 of nq = {trial.nq}, the {len(trial.s)} representatives and the integers s_G 2^56; "
        f"read from a file with sha256 {trial.sha}")
    log("programs\n" + "\n".join(f"   {y}  {x}" for x, y in codes.items()))
    log(f"m = {m}: {len(cells)} cells, {len(set(x for _, t in cells for x in t))} points, cover checked; (1 + C2/2) L = {float(loss.mid()):.6f} Ry; "
        f"C2 = {float(c2):.7f} (proved: {float(diamond.proved_c2):.8f}); eta = {eta}, J below {inner} Ry, block below {outer} Ry")
    log(f"b = {float(diamond.pot.b.mid()):.4f} Ry, tau = {float(diamond.pot.tau.mid()):.3e} Ry (local part beyond the density's sphere, rounding of v); "
        f"beta' = {beta}, about {float(beta):.6f} Ry\nbelow, margin and c are rounded down, r up; all other decimals are approximate; beta' is the fraction")
    rows = []
    for i, (name, t) in enumerate(cells):
        if only is not None and i not in only:
            continue
        start = time.process_time()
        try:
            row = diamond.cell(t, L, beta, eta, inner, outer)
        except FAULTS as x:
            row = {"failed": str(x) or type(x).__name__}
        row = {"cell": i, "wedge": name, "corners": [show(k) for k in t], **row, "CPU s": round(time.process_time() - start, 1)}
        rows.append(row)
        if "failed" in row:
            log(f"cell {i:3d} {name}: FAILED: {row['failed']}   {' '.join(row['corners'])}")
        else:
            r = max(y["r"] for y in row["vertices"])
            log(f"cell {i:3d} {name}: margin {decimal(row['margin'], 5)}, c {decimal(row['c'], 3)}, r {decimal(r, 3, True)}, "
                f"waves {row['J']} of {row['waves']}, T {row['T']}, CPU {row['CPU s']} s   {' '.join(row['corners'])}")
    peak, spent = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, time.process_time() - begin
    log(f"CPU {spent:.0f} s; peak memory {peak:.2f} GiB\n{ASSUMED}")
    last = verdict(rows, len(cells), beta, trial)
    if record:
        Path(record).write_text(json.dumps({
            "verdict": last, "trial density": trial.digest, "nq": trial.nq, "file sha256": trial.sha, "programs sha256": codes,
            "m": m, "beta'": str(beta), "C2": str(c2), "eta": str(eta), "inner Ry": inner, "block Ry": outer, "loss Ry": gf.above(loss),
            "b Ry": gf.above(diamond.pot.b), "tau Ry": gf.above(diamond.pot.tau), "CPU s": round(spent, 1), "peak GiB": round(peak, 2), "cells": rows}, indent=1) + "\n")
    return last, rows


def main(words):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trial")
    p.add_argument("--m", type=int, default=4)
    p.add_argument("--beta", type=Fr, default=BETA)
    p.add_argument("--c2", type=Fr, default=dm.C2)
    p.add_argument("--eta", type=Fr, default=ETA)
    p.add_argument("--inner", type=float, default=INNER)
    p.add_argument("--block", type=float, default=OUTER)
    p.add_argument("--cells", type=lambda s: set(int(x) for x in s.split(",")))
    p.add_argument("--record")
    a = p.parse_args(words)
    last, _ = run(a.trial, a.m, a.beta, a.c2, a.eta, a.inner, a.block, a.cells, lambda *x: print(*x, flush=True), a.record)
    print(last)
    return 0 if last.startswith("PROVED") else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
