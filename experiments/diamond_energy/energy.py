"""Checks trial data and prints an interval for the electronic energy per cell of diamond in this model: the restricted Hartree-Fock energy
functional WITHOUT exchange and without correlation, GTH-PADE-q4, a = 3.566810 angstrom, all k of the zone. Rounding is included. The result says
nothing about real diamond.

    uv run python experiments/diamond_energy/energy.py TRIAL --gap 2.2037 --nu 2.1175 [--degree 8] [--reach 36] [--state DIR] [--record out.json]

TRIAL is untrusted: a wrong file may cause a refusal, never a wrong interval. --gap is beta', and lambda_5(H(k)) >= beta' is ASSUMED here; join.py
proves it in the same run. nu is a level in the gap. LEFT_OUT below names the two constants that are not in E.
Exit code 0: an interval. 1: UNKNOWN, with the hypothesis and the number that failed. 2: usage, also a record that cannot be written when the run
starts. 3: the interval was printed and the record could not be written at the end.

The argument is in PROOFS.md. What does not depend on the crystal is the code of ../gaproute_bands/energy.py, run as a module of its own
(`engine`) with columns.py in the place of its projectors.
"""
import argparse
import hashlib
import json
import os
import resource
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "diamond_gap"), str(HERE.parent / "gaproute_bands"), str(HERE.parent / "gaproute")]
import check as helium  # noqa: E402
import columns  # noqa: E402
import core  # noqa: E402
import diamond_model as dm  # noqa: E402
import numpy as np  # noqa: E402
from check import ends, frobenius, guess, identity, log, root  # noqa: E402
from core import ball, half_power, largest, need, upper  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402

engine = dm.gm.program("diamond_energy_engine", HERE.parent / "gaproute_bands" / "energy.py")
engine.taylor = columns
PREC, exact = engine.PREC, engine.exact
ATOMS, BANDS = 2, dm.BANDS
ELECTRONS = 2 * BANDS
CR = columns.CRYSTAL
SYSTEM = engine.System(CR, engine.Ion(dm.ZION, dm.RLOC, dm.C1LOC, dm.C2LOC), BANDS, True)
FAULTS = (core.Bad, dm.Bad, dm.proj.Bad, columns.bounds.Bad)


# --- the operations and their signs: PROOFS.md, section 1 -------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Operation:
    """g -> g t in reduced coordinates, which is m -> m M for the integer triples m = g RECIPROCAL."""
    t: np.ndarray
    w: np.ndarray            # 1 on the set E of Lemma D1, else 0
    delta: int               # the sign of the sine column beyond chi: (-1)^(number of components that change sign)

    def chi(self, cart):
        """chi_T(m) = (-1)^(sum of m_i over E, halved) for each row m. The sum is even: E has 0 or 2 elements and the m_i have one parity."""
        return 1 - (cart @ self.w) % 4


def operations(cr):
    """The 48 operations with the signs of Lemma D1. Everything is in integers and tested."""
    b, out = columns.RECIPROCAL, []
    for t in core.group(cr):
        m = np.rint(np.linalg.solve(b.astype(float), (t @ b).astype(float))).astype(np.int64)
        need(np.array_equal(b @ m, t @ b) and np.array_equal(m @ m.T, np.eye(3, dtype=np.int64)), "Symmetry: an operation is not a signed permutation")
        minus = m.sum(axis=1) == -1
        odd = int(minus.sum()) % 2
        out.append(Operation(t, (~minus if odd else minus).astype(np.int64), 1 - 2 * odd))
    return out


def cosine(sigma):
    """cos(pi sigma / 4) = a + b / sqrt(2) as the integer 2 a + b. With sigma - 2 it is the sine."""
    return np.array([2, 1, 0, -1, -2, -1, 0, 1])[sigma % 8]


def symmetry(pot, tab):
    """The hypotheses of PROOFS.md, section 1, on the data at hand: for each of the 48 operations T and each vector G, |G T| = |G|, v_GT = chi v_G and
    s_GT = chi s_G; on the rows of the projectors the cosine goes to chi cosine and the sine to delta chi sine, with the SAME chi; -1 is an
    operation; h is one number > 0."""
    need(len(pot.chi) == 48 and len({op.t.tobytes() for op in pot.chi}) == 48, "Symmetry: not 48 operations")
    need(any(np.array_equal(op.t, -np.eye(3, dtype=int)) for op in pot.chi), "Symmetry: no inversion")
    need(isinstance(tab.h, Fr) and tab.h > 0 and len(tab.q) == columns.COLUMNS == 2, "Symmetry: h is not a positive multiple of 1 on two columns")
    box = core.Box.of(pot.g)
    place = box.fill(pot.g, np.arange(1, len(pot.g) + 1)).ravel()            # 0: not a vector of v
    cart, rows = pot.g @ columns.RECIPROCAL, tab.g @ columns.RECIPROCAL
    sigma, norm = rows.sum(axis=1), (rows**2).sum(axis=1)
    for op in pot.chi:
        need(op.w.sum() in (0, 2) and abs(op.delta) == 1, "Symmetry: the sign is not a character")
        to = place[box.index(pot.g @ op.t)] - 1
        need((to >= 0).all(), "Symmetry: an image of a vector of v is missing")
        chi = op.chi(cart)
        need(np.array_equal(pot.n[to], pot.n) and np.array_equal(pot.v[to], chi * pot.v) and np.array_equal(pot.s[to], chi * pot.s),
             "Symmetry: v or s does not go to itself with the sign of the two atoms")
        image, chi = tab.g @ op.t @ columns.RECIPROCAL, op.chi(rows)
        need(np.array_equal((image**2).sum(axis=1), norm) and np.array_equal(cosine(image.sum(axis=1)), chi * cosine(sigma))
             and np.array_equal(cosine(image.sum(axis=1) - 2), op.delta * chi * cosine(sigma - 2)),
             "Symmetry: the projectors do not go to themselves with the sign of v")


# --- the potential ------------------------------------------------------------------------------------------------------------------------------

def structure(name):
    """The structure factor at a representative: 2 cos(pi sigma / 4)."""
    return 2 * dm.eighths(sum(name))[0]


def potential(trial):
    """v_G = V_G + h_G s_G rounded to a multiple of 2^-V_BITS for 0 < |G|^2 <= nq u^2, as engine.Potential; `chi` holds the 48 operations.

    V is the local part of both atoms. Each coefficient is made at the representative of its star and taken to the star with the sign of
    Lemma D1, so the error of v is that of the representative at each vector. tau = sum of these errors + the tail of Lemma D3."""
    g, n = core.lattice(CR, trial.nq)
    g, n = g[1:], n[1:]
    cart = g @ columns.RECIPROCAL
    where, names = dm.gm.stars(cart)
    signs = dm.sign(cart)
    dm.check_signs(cart, names[where], signs)
    size = np.bincount(where, minlength=len(names))
    value = dict(zip(map(tuple, trial.stars.tolist()), trial.s.tolist(), strict=True))
    s_rep, v_rep = np.zeros(len(names), dtype=np.int64), np.zeros(len(names), dtype=np.int64)
    tau, s2, most, unit = arb(0), arb(0), arb(0), half_power(core.V_BITS)
    for i, name in enumerate(map(tuple, names.tolist())):
        norm, count = sum(x * x for x in name), int(size[i])
        need(norm > 0 and count == dm.members(*name), "an incomplete star")
        si = value.pop(name)
        h = core.coulomb(CR, norm)
        w = dm.local(norm) * structure(name) + h * si * unit
        v = int((w.mid() / unit + arb("0.5")).floor().unique_fmpz())
        need(max(abs(v), abs(si)) < 1 << 62, "v or s is too large")
        off = upper(w - arb(v) * unit)
        need(off <= unit, f"v is more than one unit from V + h s at {name}: {(off / unit).str(5)} units")
        most, tau, s2 = most.max(off), tau + off * count, s2 + h * (si * unit)**2 * count
        s_rep[i], v_rep[i] = si, v
    need(not value, "a star of the trial density was not used")
    need(not v_rep[dm.killed(names)].any(), "v is not 0 on a star where the symmetry allows 0 only")
    v, s = v_rep[where] * signs, s_rep[where] * signs
    tau += dm.local_tail(trial.nq)
    return engine.Potential(g, n, s, v, operations(CR), upper(tau), s2, arb(sum(abs(x) for x in v.tolist())) * unit, upper(most))


# --- the density of the trial state ---------------------------------------------------------------------------------------------------------

def mean_over_group(total, gd, chi):
    """48 times the mean of the density over the zone: the sum over T of chi_T(G) total(G T), exact integers. PROOFS.md, section 1."""
    lookup = core.Box.of(gd)
    where = np.full(int(np.prod(lookup.shape)), -1, dtype=np.int64)
    where[lookup.index(gd)] = np.arange(len(gd))
    cart = gd @ columns.RECIPROCAL
    high, low = np.zeros(len(gd), dtype=np.int64), np.zeros(len(gd), dtype=np.int64)
    for op in chi:
        to = where[lookup.index(gd @ op.t)]
        need((to >= 0).all(), "an image of a vector of the density is missing")
        x, factor = total[to], op.chi(cart)
        high += (x >> 24) * factor
        low += (x & ((1 << 24) - 1)) * factor
    mean = high.astype(object) * (1 << 24) + low.astype(object)
    # the mean has the symmetry (S) of s: tested with dm.sign, which does not know the operations
    names = -np.sort(-np.abs(cart), axis=1)
    rep = where[lookup.index(np.rint(np.linalg.solve(columns.RECIPROCAL.T.astype(float), names.T.astype(float))).astype(np.int64).T)]
    need(np.array_equal(cart[rep], names), "a representative of the density is missing")
    need(np.array_equal(mean, dm.sign(cart) * mean[rep]) and not mean[dm.killed(names)].any(),
         "Symmetry: the mean of the density over the group has not the signs of the two atoms")
    return mean


def density_distance(pot, g, n, u, c, u_norm, bits=44):
    """(a, c_K): a >= |sigma - s|_h, and c_K^2 >= the sum of h_G over 0 < |G| <= 2K, where the error eta of the coefficients of sigma lives.

    A copy of ../gaproute_bands/energy.py with the signs chi_T(G) in the mean over the group; the bounds are those of section 6 of its
    PROOFS.md, since a sign changes no modulus."""
    cr, r = CR, len(u)
    mid = np.array([float(x.mid()) for x in c.entries()]).reshape(r, r)
    need(np.isfinite(mid).all(), "the density matrix is not finite")
    e, z = guess(np.linalg.eigh, (mid + mid.T) / 2)
    z = np.ldexp(np.rint(np.ldexp(z[:, e > 1e-22] * np.sqrt(e[e > 1e-22]), 62)), -62)
    need(z.size and np.isfinite(z).all() and np.abs(z).max() < 2, "the root of the density matrix is out of range")
    zz = arb_mat(r, z.shape[1], [arb(float(x)) for x in z.ravel()])
    defect = frobenius(c - zz * zz.transpose())
    b = np.ldexp(np.ldexp(u.T.astype(np.float64), -core.U_BITS) @ z, bits)
    need(np.isfinite(b).all() and np.abs(b).max() < 2.0**50, "the orbitals of the density are out of range")
    b = np.rint(b).astype(np.int64)
    err = arb(helium.residual_square(b, u, np.ldexp(z, 62).astype(np.int64), 62 + core.U_BITS - bits)).sqrt() * half_power(62 + core.U_BITS)
    b_f = arb(sum(int(x)**2 for x in b.ravel())).sqrt() * half_power(bits)
    eta = 2 * u_norm**2 * arb(r).sqrt() * defect + 2 * (2 * b_f * err + err**2)
    box = core.Box.of(g)
    big = core.Box(2 * box.reach)
    gd, nd = core.lattice(cr, 4 * int(n.max()))
    hit = np.all(np.abs(gd) <= big.reach, axis=1)          # elsewhere the products are exactly 0
    place = big.index(gd[hit])
    most = [(sum(x * x for x in col.tolist()) + (1 << 31)) >> 32 for col in b.T]
    need(sum(most) < 1 << 62 and len(pot.chi) <= 1 << 10, "the density is too large for its integers")
    total = np.zeros(len(gd), dtype=np.int64)
    for j in range(b.shape[1]):
        x = box.fill(g, b[:, j])
        full = core.Convolver(x, x.shape).rounded(x[::-1, ::-1, ::-1])
        need(np.count_nonzero(full) == np.count_nonzero(full[place]), "a density outside its sphere")
        total[hit] += full[place]
    scale = 2 * bits - 32
    need(scale == core.V_BITS, "scales")
    eta += 2 * b.shape[1] * half_power(scale + 1)
    mean, order = mean_over_group(total, gd, pot.chi), len(pot.chi)
    near = nd <= int(pot.n.max())
    m = int(near.sum())
    need(np.array_equal(gd[1:m], pot.g[:m - 1]) and len(pot.g) >= m - 1, "order of the density")
    diff = 2 * mean[1:]
    diff[:m - 1] -= order * pot.s[:m - 1].astype(object)
    sums = {}
    for k, d in zip(nd[1:], diff, strict=True):
        sums[int(k)] = sums.get(int(k), 0) + int(d)**2
    counts = np.bincount(nd)
    ck2 = sum((core.coulomb(cr, k) * int(counts[k]) for k in sums), arb(0))
    a2 = sum((core.coulomb(cr, k) * x for k, x in sums.items()), arb(0)) * half_power(scale)**2 / order**2
    for k, x in zip(pot.n[m - 1:], pot.s[m - 1:], strict=True):                                       # s beyond 2K
        a2 += core.coulomb(cr, k) * (int(x) * half_power(core.V_BITS))**2
    ck = ck2.sqrt()
    charge = 2 * arb(int(total[0])) * half_power(scale)
    log(f"|sigma - s|_h^2 = {a2.str(6)}, eta = {upper(eta).str(3)}, charge of sigma {charge.str(15)}")
    return upper(root(a2) + ck * eta), upper(ck)


# --- all together -----------------------------------------------------------------------------------------------------------------------

@dataclass
class Trial:
    density: dm.Trial
    g: np.ndarray
    n: np.ndarray
    u: np.ndarray
    frames: list


def read(data, sha=""):
    """The trial data: the density by the tests of dm.Trial, the columns and frames as in ../gaproute_bands/energy.py."""
    field = helium.field
    need(sys.byteorder == "little", "trial file: it is read on little-endian machines only")
    need(set(data) == dm.FIELDS, "the fields are not those of a trial file of diamond")
    name = data["crystal"]
    need(isinstance(name, np.ndarray) and name.dtype.kind == "U" and name.shape == () and str(name) == "diamond", "crystal: not diamond")
    nk, nq, r = (int(field(data, k, np.int64)) for k in ("nk", "nq", "columns"))
    need(0 < nk < 100000 and 0 < nq < dm.NQ and 0 < r < 1000, "sizes: the energy half needs columns")
    density = dm.Trial(nq, field(data, "stars", np.int64, range(1, 1 << 30), 3),
                       helium.unshuffle(field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,)), sha)
    g, n = core.lattice(CR, nk)
    shift = field(data, "shift", np.int64, r)
    need(shift.min() >= 0 and shift.max() <= core.U_BITS, "shift")
    u = helium.unshuffle(field(data, "u", np.uint8, 8, r * len(g)), (r, len(g)))
    need(all(largest(row) << int(k) <= 1 << (core.U_BITS + 1) for row, k in zip(u, shift, strict=True)), "a column is too large")
    frames = [field(data, f"c{i}", np.float64, *[range(1, 65)] * 3, BANDS, r) for i in range(len(CR.wedges))]
    need(all(np.isfinite(c).all() for c in frames), "a frame is not finite")
    return Trial(density, g, n, u << shift[:, None], frames)


WRONG = {"spin", "no e", "no tau", "one end", "a Gauss point fewer"}
TERMS = ["residual 2R/(delta(1-eps)), below", "frame 2 mbar q/(1-eps), each end", "density (a + 2 c_K q)^2/2, above", "potential 2 n tau, each end",
         "projectors 2 n e, each end"]


def assumption(prime):
    return f"ASSUMED, not proved here: lambda_{BANDS + 1}(H(k)) >= beta' = {prime} for all k"


def check(data, *, gap, nu, degree=8, reach=36, steps=40, state=None, sha="", wrong=()):
    """The interval, a dictionary with exact ends "lower" and "upper"; "exact" holds the ends of the balls that they are made of. gap: beta'.
    wrong: names from WRONG that break the program on purpose, for tests: then the dictionary has "test_low" and "test_high" and proves nothing."""
    ctx.prec = PREC
    wrong = set(wrong)
    need(wrong <= WRONG, "no such switch")
    need(isinstance(nu, Fr) and isinstance(gap, Fr), "nu and beta' have to be fractions")
    need(ELECTRONS == ATOMS * dm.ZION == 8, "the number of electrons is not the charge of the two ions")
    trial = read(data, sha)
    cr, r, digest = CR, len(trial.u), trial.density.digest
    pot = potential(trial.density)
    log(f"diamond: {BANDS} bands, {len(pot.g)} coefficients of v, {len(trial.g)} plane waves, {r} columns; tau = {pot.tau.str(4)}, trial density {digest}")
    tab = columns.table(cr, degree, reach)
    symmetry(pot, tab)
    e, parts = columns.operator_error(degree, reach, tab.eta)
    log(f"projectors: |V_nl - V~| <= {e.str(4)}, of which rounding {tab.eta.str(3)}")
    if "no e" in wrong:
        e = arb(0)
    tau = arb(0) if "no tau" in wrong else pot.tau
    beta = ball(gap) - e - ball(nu)
    need(beta > 0, f"beta = beta' - e - nu = {beta.str(5)} is not positive")
    ov = columns.overlaps(cr, pot, trial.g, trial.n, trial.u, tab, log)
    grams = core.grams(cr, pot, trial.g, trial.n, trial.u, False, log)
    op = engine.Operator(SYSTEM, grams, ov, ball(nu), degree)
    log("inner products done")
    store = engine.Store(state, run_key(data, str(nu), degree, reach, steps, sorted(wrong)))
    u_norm = upper(frobenius(grams.s - identity(r)) + 1).sqrt()
    eps, mu, mbar = arb(0), None, arb(0)
    energy, q, res, dens = arb(0), arb(0), arb(0), arb_mat(r, r)
    fewer = (1, 0, 0) if "a Gauss point fewer" in wrong else (0, 0, 0)
    for i, (wedge, share, c) in enumerate(zip(cr.wedges, core.shares(cr), trial.frames, strict=True)):
        frame = core.Frame(c)
        e1, m1, m2, coefficients = engine.frame_bounds(op, wedge, frame, store, f"wedge{i}", steps)
        need(e1 < 1, f"(H2): the frame is far from orthonormal, eps = {e1.str(4)}")
        need(m1 > 0, f"(H3): M_nu is not negative on wedge {i}, mu = {m1.str(5)}")
        eps, mu, mbar = eps.max(e1), m1 if mu is None else mu.min(m1), mbar.max(m2)
        log(f"wedge {i}: eps {e1.str(3)}, M_nu <= -{m1.str(5)}, |M_nu| <= {m2.str(5)}")
        x = engine.integrals(op, wedge, frame, coefficients, store, f"wedge{i}", fewer)
        w = ball(share)
        energy, q, res, dens = energy + w * x[0], q + w * x[1], res + w * x[2], dens + x[3] * w
        log(f"wedge {i}: share {share}, energy {x[0].str(18)}, R {x[2].str(6)}, q {x[1].str(4)}")
    a, ck = density_distance(pot, trial.g, trial.n, trial.u, dens, u_norm)
    trace = (1 if "spin" in wrong else 2) * energy                                    # 2 <Tr (1 - F) M_nu>
    b0 = ELECTRONS * ball(nu) + trace - pot.s_norm2 / 2
    delta = beta + mu / (1 + eps)
    need(delta > 0, "delta is not positive")
    terms = dict(zip(TERMS, (2 * upper(res) / (delta * (1 - eps)), 2 * mbar * upper(q) / (1 - eps), (a + 2 * ck * upper(q))**2 / 2,
                             ELECTRONS * tau, ELECTRONS * e), strict=True))
    residual, frame_loss, density, theta, loss = terms.values()
    low = b0 - residual - frame_loss - theta - loss
    high = b0 + frame_loss + density + theta + (0 if "one end" in wrong else loss)
    need(low.is_finite() and high.is_finite(), "the ends are not finite")
    lo, hi = ends(low)[0], ends(high)[1]
    need(lo <= hi, "an empty interval: the program is wrong")
    out = {"crystal": "diamond", "bands": BANDS, "atoms": ATOMS, "electrons": ELECTRONS, "columns": r, "plane_waves": len(trial.g), "nu": str(nu),
           "beta_prime": str(gap), "assumed": assumption(gap), "degree": degree, "reach": reach, "trial_density_sha256": digest,
           "largest_rounding_of_v": f"{(pot.rounding / half_power(core.V_BITS)).str(5)} units of 2^-{core.V_BITS}; at most 1 is tested",
           "e_parts": {k: x.str(5) for k, x in parts.items()}}
    if wrong:
        out |= {"test_only": "nothing is proved", "test_low": float(lo), "test_high": float(hi)}
    else:
        down, up = helium.decimal(lo, 14, False), helium.decimal(hi, 14, True)
        out |= {"lower": str(lo), "upper": str(hi), "lower_decimal": down, "upper_decimal": up, "width": str(Fr(up) - Fr(down))}
    balls = {**terms, "B0": b0, "trace 2<Tr(1-F)M_nu>": trace, "|s|_h^2": pot.s_norm2, "R": res, "q": q, "eps": eps, "mu": mu, "mbar": mbar,
             "delta": delta, "a": a, "c_K": ck, "e": e, "tau": pot.tau}
    return out | {"terms": {k: x.str(5) for k, x in terms.items()}, "numbers": {k: x.str(18) for k, x in balls.items()},
                  "exact": {k: exact(x) for k, x in balls.items()}, "gauss_points": engine.gauss_orders(cr, trial.frames[0].shape[:3], degree),
                  "parts_read_from_state": store.used}


def run_key(data, *settings):
    """The digest that names the directory of a run: name, type, shape and bytes of every array, the settings and the programs."""
    arrays = [[k, x.dtype.str, list(x.shape), hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()] for k, x in sorted(data.items())]
    return hashlib.sha256(json.dumps([arrays, *settings, PROGRAMS]).encode()).hexdigest()


SOURCES = [HERE / "energy.py", HERE / "columns.py", *(HERE.parent / x for x in (
    "diamond_gap/diamond_model.py", "diamond_projectors/bounds.py", "gaproute_bands/energy.py", "gaproute_bands/taylor.py", "gaproute_bands/gap_model.py",
    "gaproute/check.py", "gaproute/core.py", "gaproute_projectors/bounds.py"))]
PROGRAMS = {f"{f.parent.name}/{f.name}": hashlib.sha256(f.read_bytes()).hexdigest() for f in SOURCES}              # read when this is loaded
MODEL = ("restricted Hartree-Fock energy functional without exchange and without correlation, GTH-PADE-q4, diamond lattice, a = 3.566810 angstrom, "
         "all k of the zone. It says nothing about real diamond")
LEFT_OUT = ("E is the electronic energy per primitive cell (two atoms, 8 electrons) with the G = 0 coefficients of the Hartree potential and of the "
            "local ionic potential set to zero. NOT in it: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential")


def write_record(path, out):
    """A new file beside the record, then a rename: a cut-off write leaves the old record. False if the disk refuses."""
    part = Path(f"{path}.part")
    try:
        part.write_text(json.dumps(out, indent=1) + "\n")
        os.replace(part, path)
    except OSError as x:
        print(f"THE RECORD WAS NOT WRITTEN: {x}", flush=True)
        return False
    return True


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("trial")
    p.add_argument("--gap", type=Fr, required=True, help="beta', a fraction or decimal, Ry")
    p.add_argument("--nu", type=Fr, required=True)
    p.add_argument("--degree", type=int, default=8)
    p.add_argument("--reach", type=int, default=36)
    p.add_argument("--steps", type=int, default=40)
    p.add_argument("--state")
    p.add_argument("--record")
    args = p.parse_args()
    if not Path(args.trial).is_file():
        p.error(f"no such file: {args.trial}")
    if args.record:
        engine.start_record(p, args.trial, args.record)
    try:
        data, sha = helium.load(args.trial)
        out = check(data, gap=args.gap, nu=args.nu, degree=args.degree, reach=args.reach, steps=args.steps, state=args.state, sha=sha)
    except FAULTS as x:
        text = f"UNKNOWN: {str(x) or type(x).__name__}"
        print(text)
        if args.record:
            write_record(args.record, {"verdict": text})
        return 1
    use = resource.getrusage(resource.RUSAGE_SELF)
    out |= {"model": MODEL, "energy": LEFT_OUT, "trial_sha256": sha, "cpu_seconds_of_this_run": round(use.ru_utime + use.ru_stime),
            "peak_GiB": round(use.ru_maxrss / 2**20, 2), "program_sha256": PROGRAMS}
    read_back = out["parts_read_from_state"]
    print(f"Model: {MODEL}.\n{LEFT_OUT}.\n{out['assumed']}.")
    print(f"parts read from the state directory, trusted and not computed in this run: {', '.join(read_back) if read_back else 'none'}")
    print(f"If that holds{' and these parts are right' if read_back else ''}: {out['lower_decimal']} <= E <= {out['upper_decimal']} Ry per primitive cell, "
          f"rounding included; width {float(Fr(out['width'])):.4g} Ry")
    for k, x in (out["terms"] | out["numbers"]).items():
        print(f"  {k:40s} {x}")
    print(f"{out['cpu_seconds_of_this_run']} s CPU in this run, {out['peak_GiB']} GiB; trial density sha256 {out['trial_density_sha256']}")
    return 0 if not args.record or write_record(args.record, out) else 3


if __name__ == "__main__":
    sys.exit(main())
