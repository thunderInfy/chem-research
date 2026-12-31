"""Proves lambda_5(H(k)) >= beta' for all k of the zone: fcc argon, reduced Hartree-Fock WITHOUT exchange and correlation, GTH-PADE
pseudopotential, a = 10.04 bohr, H(k) = |G+k|^2 + v + V_nl(k) with v from one fixed trial density. Lemma 7 of notes/gap-route-general.md on
the cells of gap_cells.py. See GAP.md.

    uv run python experiments/gaproute_bands/gap.py [--density FILE] [--m 2] [--beta 0.642345] [--c2 1.9124496] [--eta 0.03] [--inner 15]
                                                    [--block 62] [--cells 0,5,..] [--state FILE]

--state FILE keeps one line for each finished cell; the same command goes on after it. --cells: only these cells (nothing is proved for the zone).
The last line is PROVED, UNKNOWN with the hypothesis that failed and its number, or PART (some cells only). Exit code 0 only for PROVED.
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

PROGRAMS = ("gap.py", "gap_cells.py", "gap_floats.py", "gap_lemma7.py", "gap_model.py", "../gaproute_projectors/bounds.py")
ASSUMED = """ASSUMED: binary64 with rounding to nearest and conventional matrix products in numpy and its BLAS (gap_floats.py); python-flint;
   the interpreter; the statements of the notes. The model is the one named above; nothing is said about argon with exchange or correlation."""


class Argon:
    """Everything that does not depend on the cell."""

    def __init__(self, density, c2=gm.C2):
        gm.ctx.prec = gm.PREC
        path = Path(density)
        self.sha = hashlib.sha256(path.read_bytes()).hexdigest()
        m, rho = gm.read_density(path)
        where, names, values, self.changed = gm.symmetric_density(m, rho)
        self.pot = gm.potential(m, where, names, values)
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
        q = [m * den + np.array([int(x * den) for x in k]) for k in corners]
        norms = np.stack([(x * x).sum(1) for x in q])
        x = norms.min(0)
        value = x * u2 / den**2
        chosen, J = value < outer, value < inner
        order = np.r_[np.flatnonzero(J), np.flatnonzero(chosen & ~J)]
        XQ = min(Fr(int(x[~chosen].min()), den**2), (R - Fr(5, 4))**2)
        return m[order], int(J.sum()), norms[:, order].tolist(), x[order].tolist(), den, XQ

    def cell(self, corners, L, beta, eta, inner, outer):
        """The hypotheses of Lemma 7 at the four vertices of one cell, with one J, I, T. H differs from the H with the dyadic v by at most tau
        in norm, so (Weyl) lambda_5 >= beta' + tau for the second gives lambda_5 >= beta' for the first."""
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


def run(density, m=2, beta=Fr("0.642345"), c2=gm.C2, eta=Fr("0.03"), inner=15.0, outer=62.0, only=None, state=None, log=print):
    """The verdict ("PROVED", "UNKNOWN: ..." or "PART: ...") and the cells."""
    begin = time.process_time()
    try:
        need(0 < eta < 1, "0 < eta < 1")
        need(0 < inner <= outer, "0 < inner <= block")
        cells = gap_cells.mesh(m)
        L = gap_cells.check(cells)
        argon = Argon(density, c2)
    except (Bad, gm.bounds.Bad) as x:
        return f"UNKNOWN: {x}", []
    cells = [(name, t) for name, parts in cells.items() for t in parts]
    loss = (1 + ball(c2) / 2) * ball(L) * argon.u2
    code = hashlib.sha256(b"".join((HERE / x).read_bytes() for x in PROGRAMS)).hexdigest()
    key = hashlib.sha256(json.dumps([argon.sha, code, m, str(beta), str(c2), str(eta), inner, outer]).encode()).hexdigest()
    log(__doc__.split("\n\n")[0])
    log(f"density {argon.sha}\n   made symmetric: largest change of a coefficient {argon.changed:.1e}; rho_0 = {gm.ZION}")
    log(f"programs {code}")
    log(f"m = {m}: {len(cells)} cells, {len({x for _, t in cells for x in t})} points, cover checked; (1 + C2/2) L = {float(loss.mid()):.6f} Ry; "
        f"C2 = {float(c2):.7f} (proved: {float(argon.proved_c2):.8f})")
    log(f"b = {float(argon.pot.b.mid()):.4f} Ry, tau = {float(argon.pot.tau.mid()):.3e} Ry (local part beyond the density's sphere, rounding of v), "
        f"beta' = {beta} = {float(beta):.6f} Ry")
    old = {}
    if state and Path(state).exists():
        for line in Path(state).read_text().splitlines():
            row = json.loads(line)
            if row["key"] == key:
                old[row["cell"]] = row
        log(f"{len(old)} cells read from {state}")
    rows, failed = [], []
    for i, (name, t) in enumerate(cells):
        if only is not None and i not in only:
            continue
        if i in old:
            row = old[i]
        else:
            start = time.process_time()
            try:
                row = argon.cell(t, L, beta, eta, inner, outer)
            except (Bad, gm.bounds.Bad) as x:
                row = {"failed": str(x)}
            row = {"key": key, "cell": i, "wedge": name, "corners": [show(k) for k in t], **row, "CPU s": round(time.process_time() - start, 1)}
            if state:
                with open(state, "a") as f:
                    f.write(json.dumps(row) + "\n")
        rows.append(row)
        if "failed" in row:
            failed.append(i)
            log(f"cell {i:3d} {name}: FAILED: {row['failed']}   {' '.join(row['corners'])}")
        else:
            log(f"cell {i:3d} {name}: margin {row['margin']:.5f}, c {row['c']:.3f}, r {max(y['r'] for y in row['vertices']):.3f}, waves {row['J']} of {row['waves']}, "
                f"CPU {row['CPU s']} s   {' '.join(row['corners'])}")
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20
    log(f"CPU {time.process_time() - begin:.0f} s here, {sum(y['CPU s'] for y in rows):.0f} s for the cells; peak memory {peak:.2f} GB\n{ASSUMED}")
    if failed:
        return f"UNKNOWN: {len(failed)} cells failed; cell {failed[0]}: {rows[[y['cell'] for y in rows].index(failed[0])]['failed']}", rows
    least = min((y["margin"] for y in rows), default=0.0)
    if len(rows) < len(cells):
        return f"PART: {len(rows)} of {len(cells)} cells passed, smallest margin {least:.5f} Ry; nothing is proved for the zone", rows
    return f"PROVED: lambda_5(H(k)) >= {beta} = {float(beta):.6f} Ry for all k; smallest margin {least:.5f} Ry", rows


def main(words):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--density", default=str(HERE.parents[1] / "scratch-argon" / "ar-21-21-8.npz"))
    p.add_argument("--m", type=int, default=2)
    p.add_argument("--beta", type=Fr, default=Fr("0.642345"))
    p.add_argument("--c2", type=Fr, default=gm.C2)
    p.add_argument("--eta", type=Fr, default=Fr("0.03"))
    p.add_argument("--inner", type=float, default=15.0)
    p.add_argument("--block", type=float, default=62.0)
    p.add_argument("--cells", type=lambda s: {int(x) for x in s.split(",")})
    p.add_argument("--state")
    a = p.parse_args(words)
    verdict, _ = run(a.density, a.m, a.beta, a.c2, a.eta, a.inner, a.block, a.cells, a.state, lambda *x: print(*x, flush=True))
    print(verdict)
    return 0 if verdict.startswith("PROVED") else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
