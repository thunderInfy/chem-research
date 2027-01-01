"""The energy interval of the diamond model with its gap hypothesis proved in the same run. Diamond lattice, a = 3.566810 angstrom, reduced Hartree-Fock
WITHOUT exchange and correlation, GTH-PADE-q4. The result says nothing about real diamond. The argument is in PROOFS.md, section 3.

    uv run python experiments/diamond_energy/join.py TRIAL.xz --nu 2.1175 [--beta 2.2037] [--m 4] [--degree 8] [--reach 36] [--steps 40]
                                                     [--state DIR] [--record FILE]

1. The trial file is read once. 2. The code of ../diamond_gap proves lambda_5(H(k)) >= beta' on every cell of the zone; the first cell that fails ends
the run, and no record of a gap check is read. 3. energy.py computes the interval. Before its long part, and again at its end, the objects that it
used are compared with those of the gap half: density, constants, projectors, class (W) of GAP.md, beta'. 4. The account of e, nu, tau and B0 is made
again from exact ends. 5. An upper bound of lambda_4 follows, and with beta' a gap of H(k) for the trial potential.

An interval is printed, with the exit code 0, only if all of this succeeded; no option switches a test off. If a test fails, the last line is
UNKNOWN with the reason and the exit code is 1. Errors of usage, also a record that cannot be written when the run starts or that is the trial file,
end with 2 before anything is computed. 3: the interval was printed and the record could not be written at the end. Any other fault ends the run
without a verdict. The record is written beside its place and then renamed, so a cut-off write leaves what was there.

A changed copy of ../gaproute_bands/join.py.
"""
import argparse
import hashlib
import resource
import sys
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import ROUND_CEILING, Context, Decimal
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import columns  # noqa: E402
import energy  # noqa: E402  (puts ../diamond_gap, ../gaproute_bands and ../gaproute on sys.path)
import diamond_gap as dg  # noqa: E402  isort: skip
import diamond_model as dm  # noqa: E402  isort: skip
import gap_cells  # noqa: E402  isort: skip
import numpy as np  # noqa: E402
from diamond_model import ball, gm, need  # noqa: E402
from flint import arb  # noqa: E402

FAULTS = (*dg.FAULTS, *energy.FAULTS)
SOURCES = sorted({HERE / "join.py", *energy.SOURCES, *((HERE.parent / "diamond_gap" / x).resolve() for x in dg.PROGRAMS)})
PROGRAMS = {f"{f.parent.name}/{f.name}": hashlib.sha256(f.read_bytes()).hexdigest() for f in SOURCES}              # read when this is loaded
UNIT = Fr(1, 2**56)                                              # of s and of the v of the energy half, and the tolerance in (W)
TERMS, N = energy.TERMS, energy.ELECTRONS
WATCHED = {"read": energy, "potential": energy, "table": columns, "operator_error": columns}
PAPER = ("Paper proofs used: Propositions 1 and 3 and Lemma 7 of notes/gap-route-general.md, notes/gap-route-diamond-symmetry.md, "
         "notes/gap-route-projectors-diamond.md, GAP.md and PROOFS.md of experiments/gaproute_bands, PROOFS.md of experiments/diamond_energy. Nobody "
         "outside the authors has read the last one.")
ARITHMETIC = ("Arithmetic assumed: (A1)-(A5) at the top of ../gaproute_bands/gap_floats.py: binary64 with rounding to nearest and gradual underflow, "
              "conventional matrix products in numpy and its BLAS, the bound of math.fsum, nextafter and exact conversions, int64. For the projectors of "
              "the energy half: squares and sums of numpy are made of binary64 operations. Python-flint, the interpreter and the machine.")
# the model as the statement names it, written out here: lattice constant in bohr; charge, r_loc, C1, C2; h (Ry) and R of the s projector
MODEL = (Fr("3.566810") / Fr("0.529177210903"), (4, Fr("0.34883045"), Fr("-8.51377110"), Fr("1.22843203")), 2 * Fr("9.52284179"), Fr("0.30455321"))


def upward(x, digits=3):
    """A fraction >= 0 as a decimal string that is not below it."""
    up = Context(prec=digits, rounding=ROUND_CEILING).divide(Decimal(x.numerator), Decimal(x.denominator))
    return f"{up:.{digits - 1}e}"


# --- the gap half -------------------------------------------------------------------------------------------------------------------------

@dataclass
class Half:
    """What the gap half used and found. The rows were computed by `gap_half` in this process."""
    trial: dm.Trial
    diamond: dg.Diamond
    beta: Fr
    m: int
    calls: list              # (wedge, cell, L) as handed to diamond.cell, in order
    rows: list
    count: int
    verdict: str


def density(data, sha):
    """The density of the decoded file for the gap half: as dm.read_trial, from the arrays in place of the path."""
    need(sys.byteorder == "little", "trial file: it is read on little-endian machines only")
    need(set(data) == dm.FIELDS, "the fields are not those of a trial file of diamond")
    need(str(data["crystal"]) == "diamond", "crystal: not diamond")
    return dm.Trial(int(dm.check.field(data, "nq", np.int64)), dm.check.field(data, "stars", np.int64, range(1, 1 << 30), 3),
                    dm.check.unshuffle(dm.check.field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,)), sha)


def cells_of(m):
    mesh = gap_cells.mesh(m)
    return gap_cells.check(mesh), [(name, t) for name, parts in mesh.items() for t in parts]


def gap_half(data, sha, beta, m, log):
    """dg.run on decoded data, for all cells, with its usual parameters. A cell that fails ends it: nothing could follow any more."""
    dg.limits(m, beta, dm.C2, dg.ETA, dg.INNER, dg.OUTER)
    L, cells = cells_of(m)
    trial = density(data, sha)
    diamond = dg.Diamond(trial)
    calls, rows = [], []
    for i, (name, t) in enumerate(cells):
        calls.append((name, t, L))
        rows.append({"cell": i, "wedge": name, "corners": [dg.show(k) for k in t], **diamond.cell(t, L, beta, dg.ETA, dg.INNER, dg.OUTER)})
        if (i + 1) % 16 == 0 or i + 1 == len(cells):
            log(f"gap, cell {i + 1} of {len(cells)}: smallest margin so far {dg.decimal(min(y['margin'] for y in rows), 5)} Ry")
    return Half(trial, diamond, beta, m, calls, rows, len(cells), dg.verdict(rows, len(cells), beta, trial))


def proved(half):
    """The gap half ended with PROVED, and its calls and its rows are the cells of a mesh of the whole region, made again here: each cell
    once, in order, with the L of that mesh."""
    need(half.verdict.startswith("PROVED: "), f"the gap half is not a proof: {half.verdict}")
    L, cells = cells_of(half.m)
    need(half.count == len(cells) == len(energy.CR.wedges) * half.m**3, "the gap half has not computed every cell")
    need(half.calls == [(name, t, L) for name, t in cells], "the cells handed to the gap proof are not those of the mesh")
    need([(y["cell"], y["wedge"], y["corners"]) for y in half.rows] == [(i, name, [dg.show(k) for k in t]) for i, (name, t) in enumerate(cells)],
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


def spread(trial):
    """(m, star of each m, representatives, sign of each m, s at each representative), from the gap half's trial."""
    m = gm.lattice(trial.nq)
    where, names = gm.stars(m)
    at = dict(zip(map(tuple, trial.stars.tolist()), trial.s.tolist(), strict=True))
    return m, where, names, dm.sign(m), np.array([at.get(tuple(x), 0) for x in names.tolist()], np.int64)


def same_density(half, trial, call, pot):
    """The digest (nq, representatives, integers), and s_G for every vector G: the field s of the energy half against the integer of the star in the
    gap half times the sign of Lemma D1."""
    ours = half.trial
    need(trial.density is call[0], "the energy half used another density than it read")
    need(ours.nq == call[0].nq, f"the cutoffs nq differ: {ours.nq}, {call[0].nq}")
    need(np.array_equal(ours.stars, call[0].stars), "the representatives differ")
    bad = np.flatnonzero(ours.s != call[0].s)
    need(not len(bad), f"the densities differ: {len(bad)} integers, the first for star {ours.stars[bad[0]].tolist() if len(bad) else None}")
    need(ours.digest == call[0].digest, "the digests of the densities differ")
    m, where, _, sign, s = spread(ours)
    need(np.array_equal(lookup(pot.g @ columns.RECIPROCAL, pot.s, m), sign * s[where]), "the integers s_G differ at a vector G")
    return f"digest {ours.digest}, nq = {ours.nq}, {len(ours.s)} integers, {len(m) - 1} vectors"


def same_operator(half, tab):
    """Lattice, ion, h, number of bands, units: of both halves, and against MODEL, which the statement names. Lattice, ion and h have one source
    (diamond_model.py), so the comparison is with the values that each half holds and with the numbers written here."""
    cr, ion = energy.SYSTEM.crystal, energy.SYSTEM.ion
    a, local, h, radius = MODEL
    need(dm.proj.g.A == columns.bounds.A == a and cr.omega == a**3 / 4 and cr.kappa_pi2 == 4 / a**2, "the lattice constants differ")
    need(bool((half.diamond.u2 - cr.kappa).contains(0)), "the units |2 pi / a|^2 differ")
    need(np.array_equal(columns.RECIPROCAL, np.array(gm.RECIPROCAL)) and np.array_equal(columns.RECIPROCAL @ columns.RECIPROCAL.T, cr.m),
         "the reciprocal lattices differ")
    need(cr.atoms == energy.ATOMS == 2 and N == 2 * local[0] == 8, "not two atoms with 8 electrons")
    need((ion.charge, ion.radius, ion.c1, ion.c2) == (dm.ZION, dm.RLOC, dm.C1LOC, dm.C2LOC) == local, "the local parts differ: Z, r_loc, C1 or C2")
    need(tab.h == dm.H == h and type(tab.h) is Fr and bool((half.diamond.h - ball(h)).contains(0)), "the numbers h differ")
    need(dm.proj.R == radius, "the radii of the projectors differ")
    need(energy.SYSTEM.bands == energy.BANDS == dm.BANDS == gm.BANDS == 4, "the number of bands is not 4 in both halves")
    need(Fr(1, 2**dm.RHO_BITS) == Fr(1, 2**energy.core.V_BITS) == UNIT, "the units of s and v")
    return (f"a = 3.566810 angstrom = {float(a):.9f} bohr, two atoms, Z = {ion.charge}, r_loc = {float(ion.radius)}, C1 = {float(ion.c1)}, "
            f"C2 = {float(ion.c2)} hartree, h = {float(h)} Ry, r_0 = {float(radius)}, 4 bands")


def same_projectors(tab):
    """The two columns themselves at k = W/2. There the Taylor polynomial of the energy half is its constant term, whatever its degree, and it has to
    agree with the exact P(k) of the gap half up to the rounding, 16 2^-52 16 + 2^-57 < 2^-43 (columns.table)."""
    true = dm.rows(tab.g @ columns.RECIPROCAL, columns.CENTRE)
    constant = tab.q[:, tab.alpha.index((0, 0, 0))]
    unit, worst = arb(2)**(-columns.Q_BITS), arb(0)
    need(constant.shape == (2, len(true)), "the number of projectors or of their rows")
    for c, column in enumerate(constant.tolist()):
        for row, x in zip(true, column, strict=True):
            worst = worst.max(gm.upper(row[c] - x * unit))
    need(worst < arb(2)**-43, f"the projectors of the two halves differ at k = W/2 by {worst.str(4)}")
    return f"at k = W/2 on {len(true)} rows the two columns differ by at most {upward(energy.helium.fraction(gm.upper(worst)))}"


def member(half, pot):
    """The v of the energy half is in the class (W) of GAP.md, for which the gap half holds, and has the symmetry (S). The conditions one by one, with
    V_G, h_G and s_G of the gap half and the sign of diamond_model.py. Then, without (W): the sum of |v_G - v'_G|, v' the potential in the cells, is at
    most the tau in their alpha. Last, tau of the energy half is not below the rounding of v plus the cut terms up to 2 nq."""
    need(pot.v.dtype == np.int64 and pot.v.shape == (len(pot.g),), "(W): v is not one integer for each vector")
    m, where, names, sign, s = spread(half.trial)                    # m: every vector with |G|^2 <= nq u^2
    mine = pot.g @ columns.RECIPROCAL
    need(mine.any(1).all(), "(W): w_0 = 0 does not hold: v has a coefficient at G = 0")
    v = lookup(mine, pot.v, m)                                       # also: no vector is missing, there twice or beyond nq
    need(np.array_equal(v, lookup(-mine, pot.v, m)), "(W): v_-G = v_G does not hold")     # integers are real, so this is w_-G = conj(w_G)
    flat = np.zeros(len(names), np.int64)
    flat[where] = v * sign
    need(np.array_equal(flat[where] * sign, v), "(S): v is not one number for each star, times the sign of the two atoms")
    unit, worst, total = ball(UNIT), arb(0), arb(0)
    for name, x, si, count in zip(names.tolist(), flat.tolist(), s.tolist(), np.bincount(where).tolist(), strict=True):
        n = sum(y * y for y in name)
        if n == 0:
            continue
        w0 = 2 * dm.local(n) * dm.eighths(sum(name))[0] + 8 * arb.pi() / (dm.omega() * dm.unit()**2 * n) * si * unit
        off = gm.upper(w0 - x * unit)
        need(off <= unit, f"(W): v is {(off / unit).str(5)} units from V_G + h_G s_G at {name}")
        worst, total = worst.max(off), total + off * count
    other = half.diamond.pot
    need(len(other.m) == len(m) and not other.v[~other.m.any(1)].any(), "the vectors of the potential in the cells")
    there = lookup(other.m[other.m.any(1)], other.v[other.m.any(1)], m)
    apart = sum(abs(x - (y << 56 - dm.V_BITS)) for x, y in zip(v.tolist(), there.tolist(), strict=True))
    need(ball(apart * UNIT) <= other.tau, "the potentials of the two halves are further apart than tau of the gap half")
    far = gm.lattice(2 * half.trial.nq)
    far = far[(far * far).sum(1) > half.trial.nq]
    for (n, sigma), count in zip(*np.unique(np.stack(((far * far).sum(1), far.sum(1) % 8), 1), axis=0, return_counts=True), strict=True):
        total += abs(2 * dm.local(int(n)) * dm.eighths(sigma)[0]) * int(count)
    need(total <= pot.tau, "tau of the energy half is below the rounding of v and the cut of w0 beyond nq")
    return f"largest |v_G - w0_G| = {(worst / unit).str(5)} units; sum |v_G - v'_G| <= {upward(apart * UNIT)}, at most tau of the gap half"


def compare(half, seen):
    """All the tests between the halves that need no result of the long part."""
    need(all(len(x) == 1 for x in seen.values()), "the energy half has not read its data exactly once")
    (_, trial), (call, pot), (_, tab) = (seen[k][0] for k in ("read", "potential", "table"))
    return {"density": same_density(half, trial, call, pot), "operator": same_operator(half, tab), "projectors": same_projectors(tab),
            "class (W)": member(half, pot)}


def account(half, seen, nu, out):
    """beta' is the same fraction in both halves, beta = beta' - e - nu, B0 = 8 nu + trace - |s|_h^2 / 2, and each end holds 8 e and 8 tau once.

    The terms, delta, B0 and both ends are made again in fractions from the exact ends of the trace, |s|_h^2, R, q, eps, mu, mbar, a, c_K, e and
    tau, always on the safe side. The numbers of the energy half have to be on the safe side of these: a charge that is missing or too small is
    refused whatever its size, if the sum without it is on the wrong side. They also have to be near them, within `slack`: a charge taken twice,
    or hidden by another that is too large, is refused if it is larger than that. The decimals have to enclose the exact ends.

    What this does NOT find: a wrong value of the trace, |s|_h^2, R, q, eps, mu, mbar, a or c_K themselves (a factor for spin lost inside the trace
    is such an error), and a mistake in the formulas that both programs share. For these there are the tests against direct.py."""
    prime = Fr(out["beta_prime"])
    need(prime == half.beta, f"beta' differs: {half.beta} in the gap half, {prime} in the energy half")
    need(Fr(out["nu"]) == nu, "nu differs")
    (_, pot), (args, (e, _)), (_, tab) = (seen[k][0] for k in ("potential", "operator_error", "table"))
    need(args == (tab.d, tab.reach, tab.eta) and e > 0, "e is not that of the projectors used")
    x = {k: tuple(map(Fr, pair)) for k, pair in out["exact"].items()}
    need(all(a <= b for a, b in x.values()), "an exact ball without points")
    need(out["exact"]["e"] == energy.exact(e) and out["exact"]["tau"] == energy.exact(pot.tau), "e or tau is not that of the objects used")
    need(out["exact"]["|s|_h^2"] == energy.exact(pot.s_norm2), "|s|_h^2 is not that of the density used")
    need(list(out["terms"]) == TERMS and out["bands"] == 4 and out["electrons"] == N == 8, "the terms of the interval")
    low, high = {k: a for k, (a, _) in x.items()}, {k: b for k, (_, b) in x.items()}
    need(low["mu"] > 0 and 0 <= high["eps"] < 1 and min(low[k] for k in ("e", "tau", "R", "q", "mbar", "a", "c_K")) >= 0, "a sign")
    beta = half.beta - high["e"] - nu
    need(beta > 0, "beta = beta' - e - nu is not positive")
    delta, lost = beta + low["mu"] / (1 + high["eps"]), 1 - high["eps"]
    again = dict(zip(TERMS, (2 * high["R"] / (delta * lost), 2 * high["mbar"] * high["q"] / lost, (high["a"] + 2 * high["c_K"] * high["q"])**2 / 2,
                             N * high["tau"], N * high["e"]), strict=True))
    slack = (high["B0"] - low["B0"]) / 2**20 + (1 + abs(high["B0"]) + delta + sum(again.values())) / 2**90
    trace, square = "trace 2<Tr(1-F)M_nu>", "|s|_h^2"
    bottom, top = N * nu + low[trace] - high[square] / 2, N * nu + high[trace] - low[square] / 2
    need(bottom - slack <= low["B0"] <= bottom and top <= high["B0"] <= top + slack, "B0 is not 8 nu + the trace - |s|_h^2 / 2")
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
    return (f"beta = beta' - e - nu >= {energy.helium.decimal(beta, 13, False)} Ry with e <= {upward(high['e'], 5)}; 8 e and 8 tau once in each end, and "
            f"B0 = 8 nu + trace - |s|_h^2/2, recomputed in fractions within {upward(slack)} Ry")


def trial_gap(beta, nu, exact):
    """Bounds of the fourth level of H(k) = |G + k|^2 + w + P(k) h P(k)*, and the gap above it, for every k: PROOFS.md, section 3.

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

def join(path, beta, nu, m=4, degree=8, reach=36, steps=40, state=None, log=energy.log):
    """The dictionary of energy.check with the hypothesis proved, or one of FAULTS."""
    need(type(beta) is Fr and type(nu) is Fr, "beta' and nu have to be fractions")
    data, sha = energy.helium.load(path)
    energy.read(data, sha)                                            # a file without columns is refused before the gap half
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
        out = energy.check(data, gap=beta, nu=nu, degree=degree, reach=reach, steps=steps, state=state, sha=sha)
    tests = compare(half, seen)                                       # again: the arrays after their use
    need(tests == first, "the objects of the energy half changed while it ran")
    tests["account"] = account(half, seen, nu, out)
    proved(half)
    need(out.pop("assumed", "") == energy.assumption(beta), "the hypothesis of the energy half is not the gap bound")
    need(out["crystal"] == "diamond" and half.trial.digest == out["trial_density_sha256"], "the digests differ")
    return out | {"hypothesis": half.verdict, "tests": tests, "trial_sha256": sha, "nq": half.trial.nq, "trial_gap": trial_gap(beta, nu, out["exact"]),
                  "gap": {"m": m, "cells": half.count, "smallest_margin": min(y["margin"] for y in half.rows), "rows": half.rows}}


def statement(out):
    """The last lines: what is claimed, and what it rests on."""
    parts, v, w0 = out["parts_read_from_state"], out["trial_gap"]["v"], out["trial_gap"]["w0"]
    trust = ", if the parts read from the state directory are right" if parts else ""
    return [
        f"Model: {energy.MODEL}.",
        f"{energy.LEFT_OUT}.",
        "H(k) = |G + k|^2 + v + P(k) h P(k)*, in Ry, with the exact projectors P(k) of both atoms. v is the local potential of the trial density s: "
        f"v_G = V_G + h_G s_G, of the ions and of the electrons, for 0 < |G|^2 <= {out['nq']} (2 pi/a)^2, rounded to multiples of 2^-56, and v_G = 0 for "
        "all other G.",
        f"Hypothesis, proved in this run on all {out['gap']['cells']} cells: lambda_5(H(k)) >= beta' = {out['beta_prime']} Ry for all k.",
        f"Also proved{trust}, and not used for the interval: lambda_4(H(k)) <= {v['lambda_4_decimal']} Ry for all k, so this H(k) has a gap >= "
        f"{v['gap_decimal']} Ry above its fourth level. For w0, which is V + h s neither cut nor rounded, in the place of v: lambda_4 <= "
        f"{w0['lambda_4_decimal']} Ry and gap >= {w0['gap_decimal']} Ry. This is the gap of the trial operator. This does not establish the gap at a "
        "self-consistent minimizer, and it is not the gap of real diamond.",
        f"Trial density sha256 {out['trial_density_sha256']}; trial file sha256 {out['trial_sha256']}.",
        PAPER, ARITHMETIC,
        "Parts of the energy half read from the state directory, trusted and not computed in this run: " + (", ".join(parts) if parts else "none") + ".",
        f"PROVED{trust}: {out['lower_decimal']} <= E <= {out['upper_decimal']} Ry per primitive cell; width {upward(Fr(out['width']), 4)} Ry, rounding "
        "included"]


def main(words):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("trial")
    p.add_argument("--beta", type=Fr, default=dg.BETA, help="beta', a fraction or decimal, Ry")
    p.add_argument("--nu", type=Fr, required=True)
    p.add_argument("--m", type=int, default=4, help="the mesh of the gap half")
    p.add_argument("--degree", type=int, default=8)
    p.add_argument("--reach", type=int, default=36)
    p.add_argument("--steps", type=int, default=40)
    p.add_argument("--state", help="directory for the parts of the energy half; parts found there are read and named")
    p.add_argument("--record")
    a = p.parse_args(words)
    if not Path(a.trial).is_file():
        p.error(f"no such file: {a.trial}")
    if a.record:
        energy.engine.start_record(p, a.trial, a.record)
    print(__doc__.split("\n\n")[0], flush=True)
    try:
        out = join(a.trial, a.beta, a.nu, a.m, a.degree, a.reach, a.steps, a.state)
        text = statement(out)
    except FAULTS as x:
        text = f"UNKNOWN: {str(x) or type(x).__name__}"
        if a.record:
            energy.write_record(a.record, {"verdict": text})
        print(text)
        return 1
    use = resource.getrusage(resource.RUSAGE_SELF)
    out |= {"verdict": text[-1], "statement": text[:-1], "cpu_seconds_of_this_run": round(use.ru_utime + use.ru_stime),
            "peak_GiB": round(use.ru_maxrss / 2**20, 2), "program_sha256": PROGRAMS}
    print(f"{out['cpu_seconds_of_this_run']} s CPU, {out['peak_GiB']} GiB", *text, sep="\n", flush=True)
    return 0 if not a.record or energy.write_record(a.record, out) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
