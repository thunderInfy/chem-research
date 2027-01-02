"""Condition (1) of notes/lda-certificate.md for fcc helium with LDA exchange and the trial frame of frame_make.py: proved nu, kappa, kappa_P, beta
with, at every k and in the infinite basis,

    QJQ >= kappa on Ran Q,    P (nu - H) P >= kappa_P on Ran P,    J >= T - beta.

    nice -n 10 uv run experiments/lda_certificate/margin.py experiments/lda_certificate/fcc-exchange.xz [-o RECORD.json]

P is the projection on the range of U(k), Q = 1 - P, rho the density of P, H = T + V + V_H[rho] - (4/3) c rho^(1/3) and J = H - nu - (8/9) c rho^(1/3).
Energies are in Ry, lengths in bohr. So c = (3/2)(3/pi)^(1/3) here; the note and cuberoot.py work in Hartree, where c is half of that (`step_to_rho` doubles).
This is a statement about the operators made from the trial frame. It says nothing about the ground state: conditions (2) to (4) are not touched.

What decides is an integer, a fraction or a ball (../gaproute/core.py, check.py, cuberoot.py), except in point 3, where it is a binary64 matrix with a
proved error radius. The frame file is read once: the density is made from what was read, and so is its digest in the record.

1. The operators. With rho~ the density of U(1-F)U* and p the polynomial of cuberoot.py, let
       v_H = V + V_H[rho~] - (4/3) c (p - p_0),  a_H = -(4/3) c p_0,      v_J = V + V_H[rho~] - (20/9) c (p - p_0),  a_J = -(20/9) c p_0.
   v_H and v_J have no mean. They are cut at the cutoff of the frame file and rounded to 2^-56. Then H = T + v_H + a_H + E_H, J = T + v_J + a_J - nu + E_J,
   and |E_H|, |E_J| <= e, the sum of: (rho~, p) -> (rho, rho^(1/3)), section 5 of the note, for J, which is the larger one; the waves of V and V_H beyond
   the cutoff; the rounding; and sup|V_H[x]| <= 8 pi S_0^(1/2) sup|x| for the error x = x(r) of rho~ (Cauchy and Parseval, S_0 = sum |G|^-4).
   Both suprema are over the points r of space.

2. beta = nu - a_J - min v_J + e. min v_J: grid and second derivatives, point 1 of cuberoot.py.

3. Level 2 of T + v_J is >= L at every k: level.py, Lemma 7 of ../../notes/gap-route-general.md for a local potential, with the programs of
   ../gaproute_bands. L is an input; the program proves it or stops.

4. On the frame. S = U*U, M = <U, A U>, N = |A U|^2 are polynomials in the cube coordinates t of a wedge, A = T + v_H or T + v_J. For one band P A P = M/S, and
   |Q A P|^2 = N/S - (M/S)^2 = (S N - M^2)/S^2. S N - M^2 is a polynomial as well. The largest value of a polynomial over the cube: with t_i = cos(theta_i), from
   its values on a grid in theta, and the loss (h^2/8) sum_q |c_q| |q|^2 between the points, c the Chebyshev coefficients (as in check.frame_bounds).
   This bounds |Q (T + v_J) P| at every k, without a residual program. For J itself e is to be added: |QJP| <= sup |Q (T + v_J) P| + e.

5. Lemma 1 for A = T + v_J, with P A P <= top < L: Q A Q >= L - b^2/(L - top), b = sup |Q A P|. Then
       kappa = L - b^2/(L - top_J) + a_J - nu - e,        kappa_P = nu - a_H - top_H - e.
   kappa + kappa_P does not depend on nu. nu is free: it divides the margin. Without --nu, nu is chosen such that kappa is the given share of the margin,
   and then rounded down to six places. So kappa is the share up to 1e-6 Ry. The bounds are computed from the rounded nu, as an exact fraction.
"""
import argparse
import hashlib
import json
import os
import resource
import sys
import tempfile
import time
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import check  # noqa: E402
import core  # noqa: E402
import cuberoot  # noqa: E402
import cuberoot_input  # noqa: E402
import level as level_2  # noqa: E402
import numpy as np  # noqa: E402
from core import Bad, arb, arb_mat, ball, ctx, fmpq, half_power, need, upper  # noqa: E402

LOCAL_H, LOCAL_J = Fr(4, 3), Fr(20, 9)       # times c rho^(1/3): 20/9 = 4/3 + 8/9
SHARE = "4/5"                                # of the margin for kappa; README says why


# --- the one place where cuberoot.py and cuberoot_input.py are used -----------------------------------------------------------------------

def density_of(data, sha):
    """(rho~ of the frame, digest of its file), computed now. data, sha: the one reading of the frame file, by check.load."""
    with tempfile.TemporaryDirectory() as where:
        out = str(Path(where) / "density.json")
        cuberoot_input.frame(out, given=(data, sha, f"density of U(1-F)U* of the frame (sha256 {sha})"))
        return cuberoot.load(out)


def root_of(rho, q2):
    """(waves, integers times 2^-P_BITS) of p: floats, a proposal. q2: |G|^2 <= q2 in 1/bohr^2."""
    g, _ = core.lattice(rho.cr, int(q2 / float(rho.cr.kappa.mid())))
    return g, cuberoot.propose(rho, g)


def step_to_rho(rho, g, a, eps, m):
    """(operator error of J in Ry for (rho~, p) -> (rho, rho^(1/3)), sum of |G|^-4). eps >= sup|F|, a fraction."""
    b = cuberoot.prove(rho, g, a, m)
    return 2 * upper(b.lists(eps)["operator"][1]), upper(b.s0)


def least(pot, m):
    """A lower bound of the potential over the cell, in Ry."""
    low, _ = cuberoot.grid_range(pot.g, pot.v, m)
    return ((low - cuberoot.bend(pot.g, pot.v, m)) * half_power(core.V_BITS)).lower()


# --- 1: the potentials --------------------------------------------------------------------------------------------------------------------

def need_list(cr, g, values, name):
    """g is all waves up to its last one in the order of core.lattice, and the integers are equal on each star. Returns N."""
    need(isinstance(g, np.ndarray) and g.dtype == np.int64 and g.ndim == 2 and g.shape[1] == 3 and len(g) == len(values) > 1, f"{name}: the list of waves")
    last = int(g[-1] @ cr.m @ g[-1])
    full, n = core.lattice(cr, last)
    need(np.array_equal(full, g), f"{name}: the waves are not all waves of a sphere in the fixed order")
    first = first_of_star(cr, g)
    need(all(values[i] == x for i, x in zip(first.tolist(), values, strict=True)), f"{name} has not the symmetry of the crystal")
    return n


def first_of_star(cr, g):
    box = core.Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    return np.min([place[box.index(g @ t)] for t in core.group(cr)], axis=0)


def exchange():
    """c, in Ry."""
    return 3 * (3 / arb.pi()).root(3) / 2


def potential(cr, bound, rho, gp, a, local):
    """(v, mean): v = V + V_H[rho~] - local c (p - p_0) on the waves 0 < N <= bound, rounded, and -local c p_0. v.tau bounds the sum of |coefficients| that
    are missing in v, the rounding included."""
    nr, _ = need_list(cr, rho.g, rho.n, "rho~"), need_list(cr, gp, a, "p")
    g, n = core.lattice(cr, bound)
    need(len(gp) <= len(g) <= len(rho.g), "the cutoffs: p, then the potential, then rho~")
    first, unit, scale = first_of_star(cr, g), half_power(core.V_BITS), ball(local) * exchange() * half_power(cuberoot.P_BITS)
    counts, v, tau = np.bincount(first, minlength=len(g)), np.zeros(len(g), dtype=np.int64), arb(0)
    for i in np.flatnonzero(counts)[1:].tolist():
        exact = core.radial(cr, n[i]) + 8 * arb.pi() / (cr.kappa * int(n[i])) * ball(rho.n[i] * rho.unit)
        if i < len(gp):
            exact -= scale * int(a[i])
        z = int((exact.mid() / unit + arb("0.5")).floor().unique_fmpz())
        need(abs(z) < 1 << 62, "v is too large")
        v[i] = z
        tau += upper(exact - arb(z) * unit) * int(counts[i])
    g, n, v = g[1:], n[1:], v[first][1:]
    far = {}
    for k, x in zip(nr[len(g) + 1:].tolist(), rho.n[len(g) + 1:], strict=True):
        far[k] = far.get(k, 0) + abs(x)
    tau += sum((8 * arb.pi() / (cr.kappa * k) * x for k, x in far.items()), arb(0)) * ball(rho.unit)
    tau += core.tail(cr, bound, int(Fr(56**2) / (cr.kappa_pi2 * 10)) + 1)
    chi = core.characters(cr, g, v)                                          # the symmetry that Lemma 3 of gap-route.md wants, on the final integers
    need(all(c == 1 for _, c in chi), "v has not the symmetry of the crystal")
    need(any(np.array_equal(t, -np.eye(3, dtype=np.int64)) for t, _ in chi), "v is not even")
    return core.Potential(g, n, np.zeros_like(v), v, chi, upper(tau), arb(0), arb(sum(abs(int(x)) for x in v)) * unit), -scale * int(a[0])


# --- 4: the frame -------------------------------------------------------------------------------------------------------------------------

def evaluate(c, sizes, new):
    """Chebyshev coefficients -> values at the points cos(pi j/(size - 1)) of other sizes."""
    now = list(sizes)
    for axis in range(3):
        t = arb_mat(new[axis], now[axis], [arb.cos_pi_fmpq(fmpq(i * k, new[axis] - 1)) for i in range(new[axis]) for k in range(now[axis])])
        c = check.along(c, t, now, axis)
        now[axis] = new[axis]
    return c


def highest(c, sizes, steps):
    """An upper bound of the polynomial with the Chebyshev coefficients c over the cube."""
    values = evaluate(c, sizes, [steps + 1] * 3)
    need(len(values) == (steps + 1)**3, "a grid point is missing")
    j = np.stack(np.unravel_index(np.arange(len(c)), sizes))
    bend = sum((upper(x) * int(y) for x, y in zip(c, (j**2).sum(axis=0), strict=True)), arb(0))
    return (max(check.upper_end(x) for x in values) + (arb.pi() / steps)**2 / 8 * bend).upper()


@dataclass
class OnFrame:
    """Bounds over all k: |S - 1| <= eps, M/S <= top, |Q A P| <= out."""
    eps: arb
    top: arb
    out: arb


def on_frame(cr, pot, g, n, u, frames, steps):
    gr = core.grams(cr, pot, g, n, u)
    eps, top, square = arb(0), None, arb(0)
    for wedge, c in zip(cr.wedges, frames, strict=True):
        frame = core.Frame(c)
        need(frame.shape[3] == 1, "one band only")
        # degrees in each t_i, d = size of the frame: S 2(d-1), M two more, N four more; S N - M^2 twice 2(d-1) + 2
        sizes = [2 * (d - 1) + 5 for d in frame.shape[:3]]
        axes = [[arb.cos_pi_fmpq(fmpq(j, k - 1)) for j in range(k)] for k in sizes]
        s, m, sq = [], [], []
        for i, bands in enumerate(frame.slices(axes)):
            z = [core.momenta(cr, core.wedge_point(cr, wedge, (axes[0][i], b, x))) for b in axes[1] for x in axes[2]]
            _, si, mi = core.small_forms(cr, gr, bands, z)
            s, m, sq = s + si[0, 0], m + mi[0, 0], sq + check.squares(gr, bands, z, si, mi)
        need(len(s) == len(m) == len(sq) == int(np.prod(sizes)), "a point of the grid is missing")
        cs, cm, cn = (check.transform(x, sizes) for x in (s, m, sq))
        wide = [4 * (d - 1) + 5 for d in frame.shape[:3]]
        vs, vm, vn = (evaluate(x, sizes, wide) for x in (cs, cm, cn))
        var = highest(check.transform([a * b - x * x for a, b, x in zip(vs, vn, vm, strict=True)], wide), wide, steps)
        cs[0] -= 1
        e = upper(sum((upper(x) for x in cs), arb(0)))
        need(e < 1, "the frame is far from orthonormal")
        h = highest(cm, sizes, steps)
        h = upper_of(h / (1 - e) if h > 0 else h / (1 + e))
        eps, top, square = eps.max(e), h if top is None else top.max(h), square.max(upper_of(arb(0).max(var) / (1 - e)**2))
    return OnFrame(upper(eps), upper_of(top), check.root(square))


def upper_of(x):
    need(x.is_finite(), "not a number")
    return arb(x.upper())


# --- all together -------------------------------------------------------------------------------------------------------------------------

def value(text, name):
    """A decimal or a fraction in text, exactly."""
    need(isinstance(text, (str, Fr)) and not isinstance(text, bool), f"{name}: give it as text")
    try:
        return Fr(text)
    except (ValueError, ZeroDivisionError) as e:
        raise Bad(f"{name} is not a number: {text}") from e


def divide(lo, hi, nu, share):
    """(nu, kappa, kappa_P) from QJQ + nu >= lo and PHP <= hi, fractions. Without nu: kappa = share times the margin, up to
    the rounding of nu to six places."""
    if nu is None:
        nu = Fr(check.decimal(lo - share * (lo - hi), 6, False))
    nu = value(nu, "nu")
    need(nu < lo, f"kappa = {float(lo - nu):.4g} Ry is not positive")
    need(nu >= hi, f"kappa_P = {float(nu - hi):.4g} Ry is negative")
    return nu, lo - nu, nu - hi


def prove(path, level, *, nu=None, share=SHARE, q2=900, grid=128, steps=40, gap=None, local=LOCAL_J, p=None):
    """The numbers of condition (1), as exact fractions in Ry. level: L, text, measured from the mean of v_J. nu: text; without it the margin is divided,
    kappa = share times the margin. Bad if a step fails.
    The other arguments are for the tests. q2, grid, steps and gap (options of level_2.prove) are free choices: they change what is lost, and the loss is
    bounded. So is p: `need_list` checks it, and cuberoot.prove bounds its distance from rho^(1/3), however it was found. `local` is a wrong factor: with
    it nothing is proved, the result says so, and `record` refuses it."""
    ctx.prec = 128
    data, sha = check.load(path)
    cr, bound, _, g, n, u, _, frames = check.read(data)                      # its stars of the density are not used
    need(cr is core.FCC and len(cr.wedges) == len(frames) == 3, "fcc only")
    core.shares(cr)
    need_list(cr, g, [0] * len(g), "the frame")
    rho, rho_sha = density_of(data, sha)
    need(rho.cr is cr and rho.pairs == 1 and rho.unit > 0 and rho.sup >= 0, "rho~: crystal, pairs, unit or error")
    need(f"(sha256 {sha})" in rho.source, "rho~ was not made from this frame")
    level, share = value(level, "the level"), value(share, "the share")
    need(0 < share < 1, "the share is not between 0 and 1")
    gp, a = p or root_of(rho, q2)
    check.log(f"{len(g)} waves, {len(u)} columns, {len(gp)} waves of p, {len(rho.g)} of rho~")
    pot_h, mean_h = potential(cr, bound, rho, gp, a, LOCAL_H)
    pot_j, mean_j = potential(cr, bound, rho, gp, a, local)
    check.log(f"potentials: {len(pot_j.g)} waves, sum |v_J| = {pot_j.b.str(6)}, missing {pot_h.tau.str(3)} and {pot_j.tau.str(3)} Ry")
    of_h, of_j = (on_frame(cr, pot, g, n, u, frames, steps) for pot in (pot_h, pot_j))
    check.log(f"frame: eps {of_j.eps.str(4)}, top of P(T + v)P {of_h.top.str(6)} for v_H, {of_j.top.str(6)} for v_J, |Q(T + v)P| {of_h.out.str(4)}, "
              f"{of_j.out.str(5)} Ry")
    eps = check.ends(of_h.eps.max(of_j.eps))[1]
    step, s0 = step_to_rho(rho, gp, a, eps, grid)
    tau = pot_h.tau.max(pot_j.tau)
    e = upper(step + tau + 8 * arb.pi() * s0.sqrt() * ball(rho.sup))
    check.log(f"operator error {e.str(4)} Ry")
    low = least(pot_j, grid)
    check.log(f"v_J >= {low.str(6)} Ry")
    need(ball(level) > of_j.top, "the level is not above the top of PJP")
    sizes = level_2.prove(cr, pot_j, level, **(gap or {}))
    lemma1 = upper(of_j.out**2 / (ball(level) - of_j.top))
    above = ball(level) - lemma1 + mean_j - e                                # QJQ + nu is above this
    below = mean_h + of_h.top + e                                            # PHP is below this
    nu, kappa, kappa_p = divide(check.ends(above)[0], check.ends(below)[1], nu, share)
    beta = check.ends(ball(nu) - mean_j - low + e)[1]
    out = {"nu": nu, "kappa": kappa, "kappa_P": kappa_p, "beta": beta, "level": level, "of_h": of_h, "of_j": of_j, "e": e, "step": step, "lemma1": lemma1,
           "mean_h": mean_h, "mean_j": mean_j, "low": low, "tau": tau, "eps": eps, "gap": sizes, "sha": sha, "rho_sha": rho_sha,
           "proved": local == LOCAL_J, "parts": (rho, gp, a, g, u, frames, bound)}
    check.log("condition (1) holds" if out["proved"] else "TEST RUN with a wrong exchange factor: nothing is proved")
    return out


# --- floats, another way ------------------------------------------------------------------------------------------------------------------

def floats(out, radius=150**0.5, mesh=2):
    """The same numbers from dense matrices with |G| <= radius on a k mesh of each wedge. No part of the proof, and no code shared with it beyond the
    input: no error bounds. P is the span of the lowest vector of H here, not the frame."""
    rho, gp, a, _, _, _, bound = out["parts"]
    cr, kappa = core.FCC, 4 * np.pi**2 / 54.76
    metric, half = cr.m, int(2 * radius / np.sqrt(kappa)) + 2
    table = {}
    for key, factor in (("h", 4 / 3), ("j", 20 / 9)):
        t = np.zeros((2 * half + 1,) * 3)
        keep = np.all(np.abs(rho.g) <= half, axis=1)
        gs = rho.g[keep]
        k2 = kappa * np.einsum("ij,jk,ik->i", gs, metric, gs)
        k2[0] = 1
        r, omega = np.array([float(x * rho.unit) for x, y in zip(rho.n, keep, strict=True) if y]), float(cr.omega)
        q = k2 * 0.04
        w = 2 / omega * np.exp(-q / 2) * (-8 * np.pi / k2 + (2 * np.pi)**1.5 * 0.008 * (-9.11202340 + 1.69836797 * (3 - q))) + 8 * np.pi * r / k2
        w[0] = 0
        t[tuple((gs + half).T)] = w
        small = np.all(np.abs(gp) <= half, axis=1)
        t[tuple((gp[small] + half).T)] -= factor * 1.5 * (3 / np.pi)**(1 / 3) * np.ldexp(a[small].astype(float), -44)
        table[key] = t
    g, _ = core.lattice(cr, int(radius**2 / kappa))
    at = g[:, None] - g[None] + half
    vh, vj = (table[k][at[..., 0], at[..., 1], at[..., 2]] for k in ("h", "j"))
    top, qjq, level, off = -np.inf, np.inf, np.inf, 0.0
    points = {tuple(float(x) for x in y) for w in cr.wedges for y in check.mesh(cr, w, mesh, 1)[0]}
    for k in points:
        y = g + np.array(k)
        t = np.diag(kappa * np.einsum("ij,jk,ik->i", y, metric, y))
        e, x = np.linalg.eigh(t + vh)
        j = t + vj
        jp = j @ x[:, 0]
        b = x[:, 1:]
        top, level = max(top, e[0]), min(level, np.linalg.eigvalsh(j)[1])
        qjq, off = min(qjq, np.linalg.eigvalsh(b.T @ j @ b)[0]), max(off, np.linalg.norm(jp - x[:, 0] * (x[:, 0] @ jp)))
    m = 128
    there = np.zeros((m,) * 3)
    gs = gp
    k2 = kappa * np.einsum("ij,jk,ik->i", rho.g, metric, rho.g)
    keep = (k2 > 0) & (k2 <= 1600)
    q, k3, r = k2[keep] * 0.04, k2[keep], np.array([float(x * rho.unit) for x, y in zip(rho.n, keep, strict=True) if y])
    w = 2 / float(cr.omega) * np.exp(-q / 2) * (-8 * np.pi / k3 + (2 * np.pi)**1.5 * 0.008 * (-9.11202340 + 1.69836797 * (3 - q))) + 8 * np.pi * r / k3
    np.add.at(there, tuple((rho.g[keep] % m).T), w)
    np.add.at(there, tuple((gs % m).T), -20 / 9 * 1.5 * (3 / np.pi)**(1 / 3) * np.ldexp(a.astype(float), -44))
    low, nu = float(np.fft.fftn(there).real.min()), float(out["nu"])
    return {"kappa": qjq - nu, "kappa_P": nu - top, "margin": qjq - top, "beta": nu - low, "level 2 of J + nu": level, "top of PHP": top, "|QJP|": off,
            "k points": len(points), "plane waves": len(g)}


# --- output -----------------------------------------------------------------------------------------------------------------------------

BASIS = ("the crystal, the pseudopotential and the units of ../gaproute/core.py: fcc, a = 7.4 bohr",
         "sections 1 and 5 of notes/lda-certificate.md (Lemma 1; (rho~, p) -> (rho, rho^(1/3))) and Lemma 7 of notes/gap-route-general.md",
         "the programs in program_sha256, python-flint, and exact sums of integers in binary64",
         "level L only: binary64 matrices with proved error radii, under the assumptions (A1) to (A5) of ../gaproute_bands/gap_floats.py on the machine")
PROGRAMS = [HERE / x for x in ("margin.py", "level.py", "cuberoot.py", "cuberoot_input.py")] + [HERE.parent / "gaproute" / x for x in ("check.py", "core.py")] + [
    HERE.parent / "gaproute_bands" / f"gap_{x}.py" for x in ("lemma7", "floats", "cells", "model")] + [HERE.parent / "gaproute_projectors" / "bounds.py"]


def number(x, digits, up):
    """A fraction or a ball as text, rounded in the given direction."""
    x = x if isinstance(x, Fr) else check.ends(x)[1 if up else 0]
    return check.decimal(x, digits, up)


def nu_text(nu):
    """nu as a decimal number, all its digits. If it has none with at most 30 places: six places, marked as rounded."""
    for places in range(6, 31):
        if (nu * 10**places).denominator == 1:
            return check.decimal(nu, places, False)
    return check.decimal(nu, 6, False) + " (rounded down)"


def record(out, f):
    """f: the numbers of `floats`, or a text that says why there are none. Bad unless `out` is a proof."""
    need(out.get("proved") is True, "this result proves nothing: no record")
    h, j = out["of_h"], out["of_j"]
    margin = out["kappa"] + out["kappa_P"]
    return {"program": "experiments/lda_certificate/margin.py", "statement": "condition (1) of notes/lda-certificate.md for the operators of this trial frame, at every k, "
            "in the infinite basis; nothing about the ground state", "units": "Ry, bohr", "frame_sha256": out["sha"], "density_sha256": out["rho_sha"],
            "proved": out["proved"], "conditional_on": [], "rests_on": BASIS,
            "proved_Ry": {"nu": str(out["nu"]), "nu_decimal": nu_text(out["nu"]), "kappa_lower": number(out["kappa"], 6, False),
                          "kappa_P_lower": number(out["kappa_P"], 6, False), "beta_upper": number(out["beta"], 4, True), "margin_lower": number(margin, 6, False)},
            "parts_Ry": {"level_L": str(out["level"]), "mean_J_lower": number(out["mean_j"], 6, False), "mean_H_upper": number(out["mean_h"], 6, True),
                         "top_of_P(T+v_H)P_upper": number(h.top, 6, True), "top_of_P(T+v_J)P_upper": number(j.top, 6, True),
                         "norm_QH_pP_upper": number(h.out, 6, True), "norm_QJ_pP_upper": number(j.out, 6, True), "loss_of_Lemma_1_upper": number(out["lemma1"], 6, True),
                         "operator_error_upper": number(out["e"], 6, True), "of_it_rho~_to_rho": number(out["step"], 6, True), "of_it_waves_and_rounding": number(out["tau"], 9, True),
                         "v_J_lower": number(out["low"], 4, False), "eps_upper": number(out["eps"], 8, True)},
            "gap": out["gap"], "float_Ry": f if isinstance(f, str) else {k: v if isinstance(v, int) else round(float(v), 5) for k, v in f.items()}}


def compare(out):
    """`floats`, or a text if it fails: nothing that is proved depends on it."""
    try:
        f = floats(out)
        need(all(np.isfinite(x) for x in f.values()), "not a number")
        return f
    except Exception as e:  # noqa: BLE001
        return f"none, the comparison failed: {type(e).__name__}: {e}"


def finish(out, f):
    """The record with the cost of the run and the hashes of the programs."""
    use = resource.getrusage(resource.RUSAGE_SELF)
    return record(out, f) | {"cpu_seconds": round(use.ru_utime + use.ru_stime), "peak_GiB": round(use.ru_maxrss / 2**20, 2),
                             "program_sha256": {x.name: hashlib.sha256(x.read_bytes()).hexdigest() for x in PROGRAMS}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("frame")
    ap.add_argument("--level", default="0.56", help="L, Ry, decimal: level 2 of T + v_J is proved to be above it")
    ap.add_argument("--nu", help="Ry, decimal; default: from --share")
    ap.add_argument("--share", default=SHARE, help="kappa as a part of the margin")
    ap.add_argument("-o", "--out")
    args = ap.parse_args()
    try:
        out = prove(args.frame, args.level, nu=args.nu, share=args.share)
        r = finish(out, "none, the run ended before the comparison")
    except Bad as e:
        check.log("NOT PROVED:", e)
        return 1
    save = Path(args.out).write_text if args.out else lambda _: None
    save(json.dumps(r, indent=1) + "\n")                                     # what is proved is safe before the floats start
    f = compare(out)
    r = finish(out, f)
    save(json.dumps(r, indent=1) + "\n")
    p, beside = r["proved_Ry"], {} if isinstance(f, str) else f
    print("\nproved at every k, in the infinite basis, for the operators of this frame (Ry)        float")
    print(f"  nu      =  {p['nu']} = {p['nu_decimal']}")
    for name, key, sign in (("kappa", "kappa_lower", ">="), ("kappa_P", "kappa_P_lower", ">="), ("margin", "margin_lower", ">="), ("beta", "beta_upper", "<=")):
        print(f"  {name:7s} {sign} {p[key]:>12s}" + (f"{beside[name]:60.4f}" if beside else ""))
    if not beside:
        print("  floats:", f)
    print("  no condition beyond the programs and the theorems named in the record")
    check.log(f"{r['cpu_seconds']} s CPU, {r['peak_GiB']} GiB, {time.process_time():.0f} s in this process")
    return 0


if __name__ == "__main__":
    sys.exit(main())
