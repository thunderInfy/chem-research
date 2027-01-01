"""The energy interval of the argon model with its gap hypothesis proved in the same run. fcc argon, reduced Hartree-Fock WITHOUT exchange and
correlation, GTH-PADE pseudopotential, a = 10.04 bohr. The argument is in PROOFS.md, "The join".

    uv run python experiments/gaproute_bands/join.py TRIAL.xz --beta 0.642345 --nu 0.576 [--m 2] [--degree 9] [--reach 28] [--steps 40]
                                                     [--state DIR] [--record FILE]

1. The trial file is read once. 2. gap.py's code proves lambda_5(H(k)) >= beta' on every cell of the zone; the first cell that fails ends the
run, and no record is read. 3. energy.py's code computes the interval. Before its long part, and again at its end, the objects that it used
are compared with those of the gap half: density, constants, projectors, class (W) of GAP.md, beta'. 4. The account of e, nu and tau is made
again from exact ends. 5. An upper bound of lambda_4 follows, and with beta' a gap of H(k) for the trial potential.

An interval is printed, with the exit code 0, only if all of this succeeded; no option switches a test off. If a test fails, the last line is
UNKNOWN with the reason and the exit code is 1. Errors of usage, also a record that cannot be written or is the trial file, end with 2 before
anything is computed. Any other fault ends the run without a verdict.
"""
import argparse
import hashlib
import json
import resource
import sys
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import ROUND_CEILING, Context, Decimal
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import energy  # noqa: E402
import gap  # noqa: E402
import gap_cells  # noqa: E402
import gap_model as gm  # noqa: E402
import numpy as np  # noqa: E402
import taylor  # noqa: E402
from flint import arb  # noqa: E402
from gap_model import Bad, ball, need  # noqa: E402

FAULTS = (*gap.FAULTS, energy.Bad, taylor.bounds.Bad)
SOURCES = sorted({(HERE / x).resolve() for x in ("join.py", "energy.py", "taylor.py", *gap.PROGRAMS)})
PROGRAMS = {f"{f.parent.name}/{f.name}": hashlib.sha256(f.read_bytes()).hexdigest() for f in SOURCES}              # read when this is loaded
UNIT = Fr(1, 2**56)                                              # of s and of the v of the energy half, and the tolerance in (W)
WATCHED = {"read": energy, "potential": energy, "table": taylor, "operator_error": taylor}
PAPER = ("Paper proofs used: Propositions 1 and 3 and Lemma 7 of notes/gap-route-general.md, notes/gap-route-projectors.md, GAP.md and PROOFS.md "
         "of experiments/gaproute_bands.")
ARITHMETIC = ("Arithmetic assumed: (A1)-(A5) at the top of gap_floats.py: binary64 with rounding to nearest and gradual underflow, conventional matrix "
              "products in numpy and its BLAS, the bound of math.fsum, nextafter and exact conversions, int64. For the projectors of the energy "
              "half: squares and sums of numpy are made of binary64 operations. Python-flint, the interpreter and the machine.")


def upward(x, digits=3):
    """A fraction >= 0 as a decimal string that is not below it."""
    up = Context(prec=digits, rounding=ROUND_CEILING).divide(Decimal(x.numerator), Decimal(x.denominator))
    return f"{up:.{digits - 1}e}"


# --- the gap half -------------------------------------------------------------------------------------------------------------------------

@dataclass
class Half:
    """What the gap half used and found. The rows were computed by `gap_half` in this process."""
    trial: gm.Trial
    argon: gap.Argon
    beta: Fr
    m: int
    calls: list              # (wedge, cell, L) as handed to argon.cell, in order
    rows: list
    count: int
    verdict: str


def density(data, sha):
    """The density of the decoded file for the gap half: as gap_model.read_trial, from the arrays in place of the path."""
    need(sys.byteorder == "little", "trial file: it is read on little-endian machines only")
    need(set(data) == gm.FIELDS, "the fields are not those of a trial file of argon")
    need(str(data["crystal"]) == "ar", "crystal: not ar")
    return gm.Trial(int(gm.check.field(data, "nq", np.int64)),
                    gm.check.unshuffle(gm.check.field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,)), sha)


def gap_half(data, sha, beta, m, log):
    """gap.run on decoded data, for all cells, with its usual parameters. A cell that fails ends it: nothing could follow any more."""
    eta, inner, outer = Fr("0.03"), 15.0, 62.0
    gap.limits(m, beta, gm.C2, eta, inner, outer)
    mesh = gap_cells.mesh(m)
    L = gap_cells.check(mesh)
    cells = [(name, t) for name, parts in mesh.items() for t in parts]
    trial = density(data, sha)
    argon = gap.Argon(trial)
    calls, rows = [], []
    for i, (name, t) in enumerate(cells):
        calls.append((name, t, L))
        row = {"cell": i, "wedge": name, "corners": [gap.show(k) for k in t], **argon.cell(t, L, beta, eta, inner, outer)}
        log(f"gap, cell {i + 1} of {len(cells)}: margin {gap.decimal(row['margin'], 5)} Ry")
        rows.append(row)
    return Half(trial, argon, beta, m, calls, rows, len(cells), gap.verdict(rows, len(cells), beta, trial))


def proved(half):
    """The gap half ended with PROVED, and its calls and its rows are the cells of a mesh of the whole region, made again here: each cell
    once, in order, with the L of that mesh."""
    need(half.verdict.startswith("PROVED: "), f"the gap half is not a proof: {half.verdict}")
    mesh = gap_cells.mesh(half.m)
    L = gap_cells.check(mesh)
    cells = [(name, t) for name, parts in mesh.items() for t in parts]
    need(half.count == len(cells) == len(gm.bounds.WEDGES) * half.m**3, "the gap half has not computed every cell")
    need(half.calls == [(name, t, L) for name, t in cells], "the cells handed to the gap proof are not those of the mesh")
    need([(y["cell"], y["wedge"], y["corners"]) for y in half.rows] == [(i, name, [gap.show(k) for k in t]) for i, (name, t) in enumerate(cells)],
         "the rows of the gap half are not every cell once and in order")
    need(all("failed" not in y and 0 < y["margin"] < float("inf") for y in half.rows), "a cell of the gap half has no margin > 0")


# --- what the energy half used ---------------------------------------------------------------------------------------------------------------

@contextmanager
def watch(then):
    """Inside, every result of the functions WATCHED, which energy.check calls, is kept in {name: [(arguments, result)]}; nothing is changed.
    `then` is called after operator_error, the last of them, which comes before the long part of energy.check."""
    seen, old = {name: [] for name in WATCHED}, {name: getattr(module, name) for name, module in WATCHED.items()}

    def wrapped(name):
        def f(*args, **more):
            result = old[name](*args, **more)
            seen[name].append((args, result))
            if name == "operator_error":
                then(seen)
            return result
        return f
    try:
        for name, module in WATCHED.items():
            setattr(module, name, wrapped(name))
        yield seen
    finally:
        for name, module in WATCHED.items():
            setattr(module, name, old[name])


def same_density(half, trial, call, pot):
    """nq, and s_G for every vector G, entry by entry: the integers of the file as both halves decoded them, those handed to
    energy.potential, and the field s on the vectors of the energy half against the integer of the star in the gap half."""
    _, _, bound, stars = call
    need(half.trial.nq == trial.nq == bound, f"the cutoffs nq differ: {half.trial.nq}, {trial.nq}, {bound}")
    for x in (trial.stars, stars):
        need(x.dtype == np.int64 and x.shape == half.trial.s.shape, "the numbers of integers s_G differ")
        bad = np.flatnonzero(x != half.trial.s)
        need(not len(bad), f"the densities differ: {len(bad)} integers, the first for star {bad[0] if len(bad) else None}")
    m, where, _, values = gm.spread(half.trial)
    used = lookup(pot.g @ np.array(gm.RECIPROCAL), pot.s, m)
    need(np.array_equal(used, values[where]), "the integers s_G differ at a vector G")
    return f"nq = {bound}, {len(stars)} integers, {len(m) - 1} vectors"


def lookup(m, values, wanted):
    """The values at the vectors `wanted`, 0 at the zero vector. The vectors m have to be the nonzero ones of `wanted`, each once."""
    need(len(np.unique(m, axis=0)) == len(m) == len(wanted) - 1, "the vectors of the two halves are not the same")
    order, goal = np.lexsort(m.T), np.lexsort(wanted.T)
    zero = np.flatnonzero(~wanted.any(1))
    need(len(zero) == 1, "the zero vector")
    goal = goal[goal != zero[0]]
    need(np.array_equal(m[order], wanted[goal]), "the vectors of the two halves are not the same")
    out = np.zeros(len(wanted), np.int64)
    out[goal] = values[order]
    return out


def same_operator(half, system, call, tab):
    """Lattice, ion, projectors, number of bands, units. Fractions are compared as fractions; the matrix C C^T of the gap half is in balls."""
    cr, ion = call[:2]
    ours, theirs, a = gm.bounds, taylor.bounds, gm.bounds.A
    need(cr is system.crystal and ion is system.ion, "the energy half used another crystal or ion than that of its system")
    need(a == theirs.A and cr.omega == a**3 / 4 and cr.kappa_pi2 == 4 / a**2, f"the lattice constants differ: {a}, {theirs.A}")
    need(bool((half.argon.u2 - cr.kappa).contains(0)), "the units |2 pi / a|^2 differ")
    B = np.array(gm.RECIPROCAL)
    need(np.array_equal(B @ B.T, cr.m) and np.array_equal(B, taylor.RECIPROCAL), "the reciprocal lattices differ")
    need(cr.atoms == 1 and tuple(cr.twelfths) == (0, 0, 0), "the energy half does not have one atom at the origin")
    need((ion.charge, ion.radius, ion.c1, ion.c2) == (gm.ZION, gm.RLOC, gm.CLOC, 0), "the local parts differ: Z, r_loc, C1 or C2")
    need(system.projectors and ours.CHANNELS == theirs.CHANNELS, "the radii of the projectors or the tables h differ")
    h = ours.columns()[1]
    need(all(type(x) is Fr for row in (*h, *tab.h) for x in row) and [list(x) for x in tab.h] == h, "the matrices h differ")
    product = half.argon.root * half.argon.root.transpose()
    need(all(bool((product[i, j] - ball(h[i][j])).contains(0)) for i in range(5) for j in range(5)), "the gap half used another h")
    need(system.bands == gm.BANDS == theirs.BANDS == 4, "the number of bands is not 4 in both halves")
    need(Fr(1, 2**gm.RHO_BITS) == Fr(1, 2**energy.core.V_BITS) == UNIT, "the units of s and v")
    return f"a = {a} bohr, Z = {ion.charge}, r_loc = {ion.radius}, C1 = {ion.c1}, C2 = 0, radii and h of the projectors, 4 bands"


def same_projectors(tab):
    """The columns themselves at k = W/2. There the Taylor polynomial of the energy half is its constant term, whatever its degree, and it has
    to agree with the exact P(k) of the gap half up to the rounding: at most 16 2^-52 16 + 2^-57 < 2^-43 (taylor.table)."""
    exact = gm.rows(tab.g @ np.array(gm.RECIPROCAL), taylor.CENTRE)
    constant = tab.q[:, tab.alpha.index((0, 0, 0))]
    unit, worst = arb(2)**(-taylor.Q_BITS), arb(0)
    need(constant.shape == (5, len(exact)), "the number of projectors or of their rows")
    for c, column in enumerate(constant.tolist()):
        for row, x in zip(exact, column, strict=True):
            worst = worst.max(gm.upper(row[c] - x * unit))
    need(worst < arb(2)**-43, f"the projectors of the two halves differ at k = W/2 by {worst.str(4)}")
    return f"at k = W/2 on {len(exact)} rows the five columns differ by at most {upward(energy.helium.fraction(gm.upper(worst)))}"


def member(half, pot):
    """The v of the energy half is in the class (W) of GAP.md, for which the gap half holds. The conditions of (W) one by one, with V_G, h_G and
    s_G of the gap half. Then, without (W): the sum of |v_G - v'_G|, v' the potential in the cells, is at most the tau in their alpha.
    Last, tau of the energy half is not below the rounding of v plus the cut terms up to 2 nq."""
    need(pot.v.dtype == np.int64 and pot.v.shape == (len(pot.g),), "(W): v is not one integer for each vector")
    m, where, names, s = gm.spread(half.trial)
    nq = half.trial.nq
    need(len(lookup_rows(gm.lattice(nq), m)) == len(gm.lattice(nq)), "(W): the vectors are not all those with |G|^2 <= nq u^2")
    mine = pot.g @ np.array(gm.RECIPROCAL)
    need(mine.any(1).all(), "(W): w_0 = 0 does not hold: v has a coefficient at G = 0")
    need(int((mine * mine).sum(1).max()) <= nq, "(W): v has a coefficient beyond nq")
    v = lookup(mine, pot.v, m)                                       # also: no vector is missing or there twice
    minus = lookup(-mine, pot.v, m)
    need(np.array_equal(v, minus), "(W): v_-G = v_G does not hold")     # integers are real, so this is w_-G = conj(w_G)
    unit = ball(UNIT)
    worst, total = arb(0), arb(0)
    norm = (names * names).sum(1).tolist()
    for (star, x), count in zip(*np.unique(np.stack((where, v), 1), axis=0, return_counts=True), strict=True):
        n = norm[star]
        if n == 0:
            continue
        w0 = gm.local(n) + 8 * arb.pi() / (gm.bounds.omega() * gm.bounds.unit()**2 * n) * int(s[star]) * unit
        off = gm.upper(w0 - int(x) * unit)
        need(off <= unit, f"(W): v is {(off / unit).str(5)} units from V_G + h_G s_G at |G|^2 = {n} u^2")
        worst, total = worst.max(off), total + off * int(count)
    inner = lookup_rows(half.argon.pot.m, m)
    need(len(half.argon.pot.m) == len(m), "the vectors of the potential in the cells")
    apart = sum(abs(x - (y << 56 - gm.V_BITS)) for x, y in zip(v.tolist(), half.argon.pot.v[inner].tolist()))
    need(ball(apart * UNIT) <= half.argon.pot.tau, "the potentials of the two halves are further apart than tau of the gap half")
    far = (gm.lattice(2 * nq)**2).sum(1)
    for n, count in zip(*np.unique(far[far > nq], return_counts=True)):
        total += abs(gm.local(int(n))) * int(count)
    need(total <= pot.tau, "tau of the energy half is below the rounding of v and the cut of w beyond nq")
    return f"largest |v_G - w0_G| = {(worst / unit).str(5)} units; sum |v_G - v'_G| <= {upward(apart * UNIT)}, at most tau of the gap half"


def lookup_rows(table, m):
    """The index in `table` of each vector of m; each has to be there exactly once."""
    at = {tuple(x): i for i, x in enumerate(table.tolist())}
    need(len(at) == len(table) and all(tuple(x) in at for x in m.tolist()), "a vector is missing or there twice")
    return np.array([at[tuple(x)] for x in m.tolist()])


def compare(half, seen):
    """All the tests between the halves that need no result of the long part."""
    need(all(len(x) == 1 for x in seen.values()), "the energy half has not read its data exactly once")
    (_, trial), (call, pot), (_, tab) = (seen[k][0] for k in ("read", "potential", "table"))
    return {"density": same_density(half, trial, call, pot), "operator": same_operator(half, trial.system, call, tab),
            "projectors": same_projectors(tab), "class (W)": member(half, pot)}


def account(half, seen, nu, out):
    """beta' is the same fraction in both halves, beta = beta' - e - nu, and each end holds 2 n e and 2 n tau once.

    The terms, delta and both ends are made again in fractions from the exact ends of B0, R, q, eps, mu, mbar, a, c_K, e and tau, always on
    the safe side. The numbers of the energy half have to be on the safe side of these: a charge that is missing or too small is refused
    whatever its size, if the sum without it is on the wrong side. They also have to be near them, within `slack`: a charge taken twice, or
    hidden by another that is too large, is refused if it is larger than that. The decimals have to enclose the exact ends."""
    prime = Fr(out["beta_prime"])
    need(prime == half.beta, f"beta' differs: {half.beta} in the gap half, {prime} in the energy half")
    need(Fr(out["nu"]) == nu, "nu differs")
    (_, pot), (args, (e, _)), (_, tab) = (seen[k][0] for k in ("potential", "operator_error", "table"))
    need(args == (tab.d, tab.reach, tab.eta) and e > 0, "e is not that of the projectors used")
    x = {k: tuple(map(Fr, pair)) for k, pair in out["exact"].items()}
    need(all(a <= b for a, b in x.values()), "an exact ball without points")
    need(out["exact"]["e"] == energy.exact(e) and out["exact"]["tau"] == energy.exact(pot.tau), "e or tau is not that of the objects used")
    need(list(out["terms"]) == TERMS and out["bands"] == 4, "the terms of the interval")
    low, high = {k: a for k, (a, _) in x.items()}, {k: b for k, (_, b) in x.items()}
    need(low["mu"] > 0 and 0 <= high["eps"] < 1 and min(low[k] for k in ("e", "tau", "R", "q", "mbar", "a", "c_K")) >= 0, "a sign")
    beta = half.beta - high["e"] - nu
    need(beta > 0, "beta = beta' - e - nu is not positive")
    delta, lost = beta + low["mu"] / (1 + high["eps"]), 1 - high["eps"]
    again = dict(zip(TERMS, (2 * high["R"] / (delta * lost), 2 * high["mbar"] * high["q"] / lost, (high["a"] + 2 * high["c_K"] * high["q"])**2 / 2,
                             8 * high["tau"], 8 * high["e"]), strict=True))
    slack = (high["B0"] - low["B0"]) / 2**20 + (1 + abs(high["B0"]) + delta + sum(again.values())) / 2**90
    need(delta - slack <= low["delta"] <= delta, "delta is not beta' - e - nu + mu/(1 + eps)")
    for k, y in again.items():
        need(y <= high[k] <= y + slack, f"a term is not what its parts give: {k}")
    residual, frame, density_term, theta, loss = again.values()
    lowest, highest = low["B0"] - residual - frame - theta - loss, high["B0"] + frame + density_term + theta + loss
    lo, hi = Fr(out["lower"]), Fr(out["upper"])
    need(lowest - slack <= lo <= lowest, "the lower end is not B0 minus its terms")
    need(highest <= hi <= highest + slack and lo <= hi, "the upper end is not B0 plus its terms")
    for end, text, side in ((lo, out["lower_decimal"], 1), (hi, out["upper_decimal"], -1)):
        need(0 <= side * (end - Fr(text)) <= Fr(1, 10**14), "a printed decimal is not its exact end rounded outward")
    return (f"beta = beta' - e - nu >= {energy.helium.decimal(beta, 13, False)} Ry with e <= {upward(high['e'], 5)}; 2 n e and 2 n tau once in each end, "
            f"recomputed in fractions within {upward(slack)} Ry")


TERMS = ["residual 2R/(delta(1-eps)), below", "frame 2 mbar q/(1-eps), each end", "density (a + 2 c_K q)^2/2, above", "potential 2 n tau, each end",
         "projectors 2 n e, each end"]


def trial_gap(beta, nu, exact):
    """Bounds of the fourth level of H(k) = |G + k|^2 + w + P(k) h P(k)*, and the gap above it, for every k: PROOFS.md, section 8.

    On the four-dimensional range of the trial functions H~(k), with the polynomial projectors and w = v, is at most nu - mu/(1 + eps). So
    lambda_4 <= nu - mu/(1 + eps) + e for w = v, by Weyl's inequality, and + tau more for the potential w0, neither cut nor rounded. For both
    lambda_5 >= beta'. Fractions, and decimals rounded to the safe side."""
    e, tau, eps, (mu, _) = Fr(exact["e"][1]), Fr(exact["tau"][1]), Fr(exact["eps"][1]), map(Fr, exact["mu"])
    need(mu > 0 and 0 <= eps < 1 and e >= 0 and tau >= 0, "no bound of lambda_4")
    out = {}
    for name, top in (("v", nu - mu / (1 + eps) + e), ("w0", nu - mu / (1 + eps) + e + tau)):
        need(top < beta, "lambda_4 is not proved to be below beta'")
        out[name] = {"lambda_4_at_most": str(top), "lambda_5_at_least": str(beta), "gap_at_least": str(beta - top),
                     "lambda_4_decimal": energy.helium.decimal(top, 7, True), "gap_decimal": energy.helium.decimal(beta - top, 7, False)}
    return out


# --- all together ------------------------------------------------------------------------------------------------------------------------

def join(path, beta, nu, m=2, degree=9, reach=28, steps=40, state=None, log=energy.log):
    """The dictionary of energy.check with the hypothesis proved, or one of FAULTS."""
    need(type(beta) is Fr and type(nu) is Fr, "beta' and nu have to be fractions")
    data, sha = energy.helium.load(path)
    half = gap_half(data, sha, beta, m, log)
    proved(half)
    log(half.verdict)
    log(f"gap half: {half.count} cells, all computed in this run")
    first = {}

    def early(seen):
        first.update(compare(half, seen))
        for k, x in first.items():
            log(f"same {k}: {x}" if k != "class (W)" else f"v of the energy half is in the class (W): {x}")
    with watch(early) as seen:
        out = energy.check(data, gap=beta, nu=nu, degree=degree, reach=reach, steps=steps, state=state)
    tests = compare(half, seen)                                       # again: the arrays after their use
    need(tests == first, "the objects of the energy half changed while it ran")
    tests["account"] = account(half, seen, nu, out)
    proved(half)
    need(out.pop("assumed", "") == f"ASSUMED, not proved here: lambda_5(H(k)) >= beta' = {beta} for all k",
         "the hypothesis of the energy half is not the gap bound")
    need(out["crystal"] == "ar" and half.trial.digest == out["trial_density_sha256"], "the digests differ")
    return out | {"hypothesis": half.verdict, "tests": tests, "trial_sha256": sha, "nq": half.trial.nq, "trial_gap": trial_gap(beta, nu, out["exact"]),
                  "gap": {"m": m, "cells": half.count, "smallest_margin": min(y["margin"] for y in half.rows), "rows": half.rows}}


def statement(out):
    """The last lines: what is claimed, and what it rests on."""
    parts, v, w0 = out["parts_read_from_state"], out["trial_gap"]["v"], out["trial_gap"]["w0"]
    width = upward(Fr(out["upper"]) - Fr(out["lower"]), 4)
    trust = ", if the parts read from the state directory are right" if parts else ""
    return [
        f"Model: {energy.MODEL}; fcc argon, a = 10.04 bohr, GTH-PADE-q8, 4 bands. It says nothing about real argon.",
        f"{energy.LEFT_OUT}.",
        "H(k) = |G + k|^2 + v + P(k) h P(k)*, in Ry, with the exact projectors P(k). v is the local potential of the trial density s: "
        f"v_G = V_G + h_G s_G, of the ion and of the electrons, for 0 < |G|^2 <= {out['nq']} (2 pi/a)^2, rounded to multiples of 2^-56, and v_G = 0 for "
        "all other G.",
        f"Hypothesis, proved in this run on all {out['gap']['cells']} cells: lambda_5(H(k)) >= beta' = {out['beta_prime']} Ry for all k.",
        f"Also proved, and not used for the interval: lambda_4(H(k)) <= {v['lambda_4_decimal']} Ry for all k, so this H(k) has a gap of at least "
        f"{v['gap_decimal']} Ry above its fourth level. With v neither cut nor rounded: {w0['lambda_4_decimal']} Ry and {w0['gap_decimal']} Ry"
        f"{trust}. This is the gap of the trial operator, not that of a self-consistent minimiser and not that of real argon.",
        f"Trial density sha256 {out['trial_density_sha256']}; trial file sha256 {out['trial_sha256']}.",
        PAPER, ARITHMETIC,
        "Parts of the energy half read from the state directory, trusted and not computed in this run: " + (", ".join(parts) if parts else "none") + ".",
        f"PROVED: {out['lower_decimal']} <= E <= {out['upper_decimal']} Ry per primitive cell; width at most {width} Ry, rounding included"
        + trust]


def main(words):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("trial")
    p.add_argument("--beta", type=Fr, required=True, help="beta', a fraction or decimal, Ry")
    p.add_argument("--nu", type=Fr, required=True)
    p.add_argument("--m", type=int, default=2, help="the mesh of the gap half")
    p.add_argument("--degree", type=int, default=9)
    p.add_argument("--reach", type=int, default=28)
    p.add_argument("--steps", type=int, default=40)
    p.add_argument("--state", help="directory for the parts of the energy half; parts found there are read and named")
    p.add_argument("--record")
    a = p.parse_args(words)
    if not Path(a.trial).is_file():
        p.error(f"no such file: {a.trial}")
    if a.record:
        energy.start_record(p, a.trial, a.record)
    print(__doc__.split("\n\n")[0], flush=True)
    try:
        out = join(a.trial, a.beta, a.nu, a.m, a.degree, a.reach, a.steps, a.state)
        text = statement(out)
    except FAULTS as x:
        text = [f"UNKNOWN: {str(x) or type(x).__name__}"]
        if a.record:
            Path(a.record).write_text(json.dumps({"verdict": text[0]}) + "\n")
        print(text[0])
        return 1
    use = resource.getrusage(resource.RUSAGE_SELF)
    out |= {"verdict": text[-1], "statement": text[:-1], "cpu_seconds_of_this_run": round(use.ru_utime + use.ru_stime),
            "peak_GiB": round(use.ru_maxrss / 2**20, 2), "program_sha256": PROGRAMS}
    if a.record:
        Path(a.record).write_text(json.dumps(out, indent=1) + "\n")
    print(f"{out['cpu_seconds_of_this_run']} s CPU, {out['peak_GiB']} GiB", *text, sep="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
