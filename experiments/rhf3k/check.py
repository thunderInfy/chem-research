# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check E_low <= E_inf <= E_high for reduced Hartree-Fock in a 3D model crystal, integrated over the full Brillouin zone.

    uv run experiments/rhf3k/check.py experiments/rhf3k/certificates/*.json

Model: as in ../rhf3/check.py (fcc, energies in Ry, G and k in units of 2 pi/a, V with the 12 symmetries), but the mean over
the k-grid is replaced by the mean over all k. E_inf is the infimum over all such states: the energy per cell of the infinite
crystal among the states with the period of the lattice. The k-grid is not part of the model, it belongs to the certificate.

The proof is in notes/rhf-kgrid-3d.md; numbers in brackets are the formulas there. It needs a gap at every k, and the
certificate has to prove it. Rationals are read exactly, all other arithmetic is in Arb balls. The matrices, the symmetry and
the trial states come from ../rhf3/check.py, the inertia from ../band1/check.py. No float, no eigensolver, nothing from the
search code. Exit status 0 only if both bounds of every certificate are VERIFIED.
"""
import importlib.util
import json
import sys
import time
from fractions import Fraction
from itertools import product
from multiprocessing import get_context
from pathlib import Path

from flint import arb, ctx, fmpq

_spec = importlib.util.spec_from_file_location("rhf3_check", Path(__file__).parents[1] / "rhf3" / "check.py")
rhf3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rhf3)
exact, integer, q, norm2, fields = rhf3.exact, rhf3.integer, rhf3.q, rhf3.norm2, rhf3.fields
Undecided = rhf3.band1.Undecided

JOBS = 2                    # processes
RADIUS = 14                 # K-sums of (12) are explicit up to this |K|, in units of 2 pi/a
SHELLS = 12                 # R-sums of (14) are explicit up to this |R|, in units of a/2
# one of each pair G, -G with 0 < |G|^2 < 8; every other nonzero G has |G|^2 >= 8
SHORT = [G for G in product(range(-2, 3), repeat=3) if G > (0, 0, 0) and rhf3.in_lattice(G) and norm2(G, (0, 0, 0)) < 8]


def grid_model(model, m):
    """The model of ../rhf3 with the k-grid of the certificate."""
    fields(model, [*rhf3.FIXED, "k", "a_bohr", "pairs_per_cell", "V_ry"])
    if model["k"] != "full zone":
        raise ValueError("k must be 'full zone'")
    return {**{key: x for key, x in model.items() if key != "k"}, "grid": m}


def potential(model, rho):
    """The coefficients of W = V + V_rho."""
    return {G: arb(model.V.get(G, fmpq(0))) + model.kappa * rho.get(G, fmpq(0)) / norm2(G, (0, 0, 0))
            for G in set(model.V) | set(rho)}


# --- lattice sums ---------------------------------------------------------------------------------------------------------

def c_w_squared(model, k, ts):
    """For each t an upper bound on kappa L_k(G)/|G|^2 over ALL G != 0 at this k: (13), with the tail (12)."""
    waves = rhf3.plane_waves(k, RADIUS**2)
    kinetic, out, cover = [model.unit * q(norm2(k, K)) for K in waves], [], arb(5).sqrt() / 2
    for t in ts:
        inverse = {K: 1 / (x + q(t)) for K, x in zip(waves, kinetic)}
        far = {}

        def L(G):
            total = arb(0)
            for K, x in inverse.items():
                H = (K[0] + G[0], K[1] + G[1], K[2] + G[2])
                y = inverse.get(H) or far.get(H)
                if y is None:
                    y = far[H] = 1 / (model.unit * q(norm2(k, H)) + q(t))
                total += x * y
            length = arb(norm2(G, (0, 0, 0))).sqrt()
            s, c = RADIUS - 2 * cover - length, cover + length
            if not s > 0:
                raise Undecided("the tail (12) needs a larger RADIUS")
            return (total + arb.pi() / model.unit**2 * (1 / s + c / s**2 + c**2 / (3 * s**3))).upper()

        worst = L((0, 0, 0)) / 8                            # every G with |G|^2 >= 8
        for G in SHORT:
            worst = worst.max(L(G) / norm2(G, (0, 0, 0)))
        out.append((model.kappa * worst).upper())
    return out


def shell_sum(sigma):
    """An upper bound on the sum of exp(-sigma |n|) over the nonzero integer triples n with even sum: (14)."""
    count = {}
    for n in product(range(-SHELLS, SHELLS + 1), repeat=3):
        d = norm2(n, (0, 0, 0))
        if sum(n) % 2 == 0 and 0 < d <= SHELLS**2:
            count[d] = count.get(d, 0) + 1
    total = sum((c * (-sigma * arb(d).sqrt()).exp() for d, c in count.items()), arb(0))
    r = SHELLS - 1
    return total + 2 * arb.pi() * (-sigma * (r - 1)).exp() * (r**2 / sigma + 2 * r / sigma**2 + 2 / sigma**3)


# --- the bounds of the note -----------------------------------------------------------------------------------------------

def strip_sum(model, mu, g, a, b, eta, t=arb(0), rel=arb(0)):
    """N R_box times the sum over R != 0 of exp(-eta m |R|), after checking the strip condition (5): this is A_f of (7), and
    B of (8) without the factor c_w / rel."""
    h, M = arb(5).sqrt() / 2 * model.unit.sqrt() / model.m, mu + b
    Y, s2 = (g + M) / a, h**2 + eta**2
    if not (M > 0 and g - s2 - 2 * (s2 * Y).sqrt() - rel * (Y + t) > 0):
        raise Undecided("strip: condition (5) fails: finer grid, smaller eta or smaller rel needed")
    A = a - rel
    if not A > 0:
        raise Undecided("strip: a - rel is not positive")
    top = M + eta**2 + rel * t
    root = (h + (h**2 + A * top).sqrt()) / A
    real = mu + b + eta**2 + rel * t + h**2 / A
    imaginary = 2 * eta * root + 2 * h * eta + rel * (root**2 + t)
    box = ((real / 2) ** 2 + imaginary**2).sqrt()
    return model.pairs * box * shell_sum(eta * model.m * arb.pi() / model.unit.sqrt())         # a/2 = pi / (2 pi/a)


def job(task):
    """One unit of work for the pool: ('kinetic', ...) or ('k', ...). Returns a reason for failure (or None) and data."""
    what, bits, raw, rho, *rest = task
    ctx.prec = bits
    if what == "kinetic":                                   # (3) at k = 0, in the full space
        a, b, ecut = rest
        model = rhf3.Model(raw)
        try:
            F = {G: x / q(1 - a) for G, x in potential(model, rhf3.coefficients(rho)).items()}
            m = q(-b / (1 - a))
            S = rhf3.reduced(model, F, (Fraction(0),) * 3, ecut, m)
            n, x = S.nrows(), S.entries()
            rows = [x[i * n:(i + 1) * n] for i in range(n)]
            for i in range(n):
                rows[i][i] -= m
            if rhf3.band1.negatives(rows, rhf3.arb_mat) != 0:
                return f"kinetic bound (3) is not proven for a={a}, b={b}", None
        except (Undecided, ZeroDivisionError) as e:
            return f"kinetic bound (3), a={a}: {str(e) or 'singular block'}", None
        return None, None
    k, ecut, top, levels, ts = rest
    why = rhf3.count_levels((bits, raw, rho, k, ecut, top, [*levels, top]))
    if why:
        return why, None
    try:
        powers = [c.man_exp() for c in c_w_squared(rhf3.Model(raw), k, ts)]                     # exact, and can be pickled
    except Undecided as e:                                  # it cannot be pickled
        return str(e), None
    return None, [Fraction(int(man)) * Fraction(2) ** int(exp) for man, exp in powers]


def run(tasks, jobs):
    """The data of every task, in order; stops at the first failure."""
    def collect(results):
        out = []
        for why, data in results:
            if why:
                raise Undecided(why)
            out.append(data)
        return out
    if jobs > 1 and len(tasks) > 1:
        with get_context("spawn").Pool(jobs) as pool:
            return collect(pool.imap(job, tasks))
    return collect(map(job, tasks))


def trial_states(model, ks, sizes, ecut, C):
    """At every k the kinetic energy of the trial state, in units of (2 pi/a)^2, and its r_G; and the density rho~, averaged
    over the grid and the symmetries."""
    if not 0 <= ecut <= 10**4 or type(C) is not list or len(C) != len(ks):
        raise ValueError("need 0 <= trial_ecut <= 10^4 and a trial state at every k-point")
    parts, rho = [], {}
    for k, size, columns in zip(ks, sizes, C):
        waves = rhf3.plane_waves(k, ecut)
        if len(columns) != model.pairs or any(len(c) != len(waves) for c in columns):
            raise ValueError(f"need {model.pairs} column(s) with {len(waves)} entries at every k-point")
        entries = [integer(x, -10**30, 10**30) for row in zip(*columns) for x in row]
        diagonal, r = rhf3.projector_sums(waves, rhf3.fmpz_mat(len(waves), len(columns), entries))
        parts.append((sum((x * q(norm2(k, G)) for x, G in zip(diagonal, waves)), fmpq(0)), r))
        weight, done = fmpq(2 * size, model.m**3), set()
        for G in r:                                         # average over the symmetries
            if G not in done:
                star = rhf3.orbit(G)
                done |= star
                value = weight * sum((r.get(H, fmpq(0)) for H in star), fmpq(0)) / len(star)
                for H in star:
                    rho[H] = rho.get(H, fmpq(0)) + value
    return parts, rho


def positive(d, names):
    fields(d, names)
    values = {name: exact(d[name]) for name in names}
    if any(x <= 0 for name, x in values.items() if name != "b") or values["a"] >= 1:
        raise ValueError("need 0 < a < 1 and positive eta, t, rel")
    return values


def bounds(raw, c, jobs=1):
    """Proven lower and upper bound on E_inf and the three parts of their difference, or Undecided."""
    fields(c, ["grid", "rho", "ecut", "gap", "kinetic_ecut", "energy", "density", "vectors", "trial_ecut", "kpoints",
               "levels", "C"])
    fields(c["gap"], ["mu", "g"])
    raw = grid_model(raw, c["grid"])
    model, rho = rhf3.Model(raw), rhf3.coefficients(c["rho"])
    N, mu, g = model.pairs, exact(c["gap"]["mu"]), exact(c["gap"]["g"])
    ecut, ecut_b = exact(c["ecut"]), exact(c["kinetic_ecut"])
    if g <= 0 or not 0 <= ecut <= 10**4 or not 0 <= ecut_b <= 10**4:
        raise ValueError("need g > 0 and cutoffs in [0, 10^4]")
    energy = positive(c["energy"], ["a", "b", "eta"])
    density = positive(c["density"], ["a", "b", "eta", "t", "rel"])
    vectors = positive(c["vectors"], ["a", "b", "t"])
    ks = [tuple(exact(x) for x in k) for k in c["kpoints"]]
    sizes = model.orbit_sizes(ks)                           # one k from each orbit, and they fill the grid
    levels = [[exact(x) for x in ls] for ls in c["levels"]]
    if len(levels) != len(ks) or any(len(ls) != N or ls != sorted(ls) or ls[-1] > mu + g for ls in levels):
        raise ValueError("need a lower bound for each of the N lowest levels at every k-point, in increasing order, below mu+g")

    # u at every k, and the gap from below: level N is at most u - (the sum of the others)
    parts, dens = trial_states(model, ks, sizes, exact(c["trial_ecut"]), c["C"])
    F, us = potential(model, rho), []
    for k, ls, (kinetic, r) in zip(ks, levels, parts):
        u = model.unit * kinetic + sum((v * r[G] for G, v in F.items() if G in r), arb(0))
        if not u - q(sum(ls[:-1], Fraction(0))) <= q(mu - g):
            raise Undecided(f"gap: level {N} is not proven to be below mu-g at k=({','.join(map(str, k))})")
        us.append(u)

    # the count at mu+g (at most N levels), the levels, (3) and c_w
    ts = [density["t"], vectors["t"]]
    pairs = sorted({(x["a"], x["b"]) for x in (energy, density, vectors)})
    tasks = [("kinetic", ctx.prec, raw, c["rho"], a, b, ecut_b) for a, b in pairs]
    tasks += [("k", ctx.prec, raw, c["rho"], k, ecut, mu + g, ls, ts) for k, ls in zip(ks, levels)]
    squares = run(tasks, jobs)[len(pairs):]
    c_density, c_vectors = (arb(q(max(x[i] for x in squares))).sqrt() for i in (0, 1))              # over all k of the grid

    ball = lambda d: {name: arb(q(x)) for name, x in d.items()}
    mu, g, energy, density, vectors = arb(q(mu)), arb(q(g)), ball(energy), ball(density), ball(vectors)
    A = strip_sum(model, mu, g, **energy)                                                       # (7)
    B = c_density / density["rel"] * strip_sum(model, mu, g, **density)                         # (8)
    M, a, t = mu + vectors["b"], vectors["a"], vectors["t"]
    beta, tau = ((g + M) / a + t) / g, (M - g) / a + t
    if not tau > 0:
        raise Undecided("tau of (9) is not positive")
    low, excess, alpha = arb(0), arb(0), arb(0)
    for u, ls, size in zip(us, levels, sizes):
        l, weight = arb(q(sum(ls, Fraction(0)))), arb(fmpq(size, model.m**3))
        e = (u - l).upper()                                                                     # u >= f(k) >= l
        low, excess = low + weight * l, excess + weight * e
        alpha += weight * 2 * c_vectors * (beta * e + 2 * (beta * tau * e).sqrt())              # (9)
    mismatch = {G: dens.get(G, fmpq(0)) - rho.get(G, fmpq(0)) for G in set(dens) | set(rho)}
    far = (2 * model.half_d(mismatch)).upper().sqrt() + alpha + 2 * B
    split = {"k-grid": 4 * A, "density": far**2 / 2, "linear problem": 2 * excess}               # (11)
    low = 2 * low - 2 * A - model.half_d(rho)
    return low, low + sum(split.values(), arb(0)), split


def check(cert, out=print, jobs=1):
    """Returns the verdicts on E_low and E_high."""
    if type(cert) is not dict or set(cert) - {"description"} != {"format", "model", "precision_bits", "E_low", "E_high",
                                                                 "proof"}:
        raise ValueError("missing or unknown field in certificate")
    if cert["format"] != "rhf3k/1":
        raise ValueError("unknown format")
    ctx.prec = integer(cert["precision_bits"], 53, 4096)
    E_low, E_high = q(exact(cert["E_low"])), q(exact(cert["E_high"]))
    if E_low > E_high:
        raise ValueError("E_low > E_high")
    start, proof = time.time(), cert["proof"]
    out(f"model: {json.dumps(cert['model'], sort_keys=True)}")
    out("assumes: the model above, read as exact numbers: reduced Hartree-Fock, so no exchange or correlation; G = 0 dropped; "
        "states with the period of the lattice. It is a model crystal, not a real material")
    try:
        low, up, split = bounds(cert["model"], proof, jobs)
    except (Undecided, ZeroDivisionError) as e:
        out(f"UNKNOWN  both bounds: {str(e) or 'singular block'}")
        return "UNKNOWN", "UNKNOWN"
    v_low = "VERIFIED" if E_low <= low else "REFUTED" if E_low > up else "UNKNOWN"
    v_high = "VERIFIED" if up <= E_high else "REFUTED" if E_high < low else "UNKNOWN"
    out(f"proven: for every real k exactly {cert['model']['pairs_per_cell']} level(s) of -Laplacian + V + V_rho lie below mu = "
        f"{proof['gap']['mu']} Ry")
    out(f"{v_low:8} E_inf >= {cert['E_low']} Ry per cell")
    out(f"{v_high:8} E_inf <= {cert['E_high']} Ry per cell")
    out(f"proven width {rhf3.decimal(up - low)} = " + " + ".join(f"{name} {rhf3.decimal(x)}" for name, x in split.items())
        + f"   ({proof['grid']}^3 k-grid, {len(proof['kpoints'])} orbits)")
    out(f"time {time.time() - start:.0f} s with {jobs} process(es)")
    return v_low, v_high


def main(paths):
    ok = bool(paths)
    for path in paths:
        print(f"== {path}")
        try:
            with open(path) as f:
                ok &= check(json.load(f), jobs=JOBS) == ("VERIFIED", "VERIFIED")
        except (ValueError, KeyError, TypeError, AttributeError, IndexError, ZeroDivisionError) as e:
            print(f"MALFORMED {type(e).__name__}: {e}")
            ok = False
    print("ALL VERIFIED" if ok else "NOT VERIFIED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
