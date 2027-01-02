"""Theorems 1, 2 and 3 of ../../notes/lda-certificate.md for the trial frame of fcc helium: the tests (2), (4) and those of Theorem 3, with proved constants.

    uv run python experiments/lda_certificate/join.py --margin M.json --residual R.json --omega W.json --ratio Q.json --out OUT.json

What it says is LOCAL: about the states with n(gamma) <= n0 around the trial projector P. It says nothing about the ground state.

Where the numbers come from. This program trusts four records as read and computes none of their numbers again:
  margin.py            nu, kappa, kappa_P, beta of (1), and eps with |U*U - 1| <= eps
  residual_bound.py    the interval of E(P) and zeta = sup_k |Q H P|
  residual_bound.py omega   omega, for the kappa and beta of that margin record (their hashes are checked)
  ratio.py             M, rho_min, R, conditional on |U*U - 1| <= 1/10000. The eps of the margin record discharges the condition.
Each file is read once; the hash is that of the bytes that were parsed. Here are computed: Omega, g, S_alpha, S_1, j, and every test.

One direction is enough. The proofs in the note use M, R, beta, omega, zeta, j and S_alpha only as upper bounds and kappa, kappa_P, rho_min, g only as lower
bounds. So the theorems hold with a proved bound in the place of the number itself, and the tests are made with the bounds. omega belongs to the kappa it
was computed with, so kappa and omega must be of one pair of records. n0 and alpha are free: a search proposes them, as exact fractions.

j. (1) gives J >= T - beta >= -beta at every k, so -PJP <= beta: j = beta. The record also says what j = 2 and j = 5 Ha would give.

The lattice sums are over G, not over G + k. S_alpha enters through |u|_4^2 <= (S_alpha/Omega)^(1/2) (alpha^2 |u|^2 + |grad u|^2) for a function u with the period
of the lattice, whose Fourier coefficients sit at the G. In Theorem 2 u = |psi|, psi the periodic part of an orbital at k: u is periodic, and k is only in
|grad |psi|| <= |(grad + ik) psi|, that is |grad u|^2 <= 2<T_k>. In the bound behind L (LB Theorem 2) u = rho_B^(1/2), where the mean over k has been taken, and the
integral of |grad u|^2 is at most 2 x the kinetic energy with its k. So the note is right, for every k. The sum at G + q is for the supercells of Theorem 4.

Units. The records are in Ry, the note in Hartree. inputs() goes to Hartree and report() goes back, with the two functions of residual_bound.py.
"""
import argparse
import hashlib
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import core  # noqa: E402
import cuberoot  # noqa: E402
import numpy as np  # noqa: E402
import residual_bound as rb  # noqa: E402
from core import Bad, arb, ball, need, upper  # noqa: E402

PROGRAM = "experiments/lda_certificate/join.py"
STATEMENT = ("Theorems 1, 2 and 3 of notes/lda-certificate.md for this trial frame: LOCAL statements about the states with n(gamma) <= n0 around the trial projector P. "
             "Nothing about the ground state: a state outside the ball may have a lower energy")
ALPHAS = [Fr(x, 4) for x in (2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 28, 40)]
BALLS = [Fr(m, 10) * Fr(1, 10**e) for e in range(9, 0, -1) for m in range(10, 100, 2)]                 # n0, from 1e-9 to 0.98
OUTER = 3000
N = 1                                                                                            # one pair in the cell
SHARED = ("check.py", "core.py")                 # these fix the crystal, the pseudopotential and the reading of the frame: one version in all records


# --- records ------------------------------------------------------------------------------------------------------------------------------

def read(path):
    """(the record, its name and hash): one read, and the hash is that of the bytes that were parsed."""
    raw = Path(path).read_bytes()
    try:
        data = json.loads(raw, parse_constant=lambda x: None)
    except ValueError as e:
        raise Bad(f"{path} cannot be decoded: {e}") from e
    need(isinstance(data, dict), f"{path} is no record")
    return data, {"name": Path(path).name, "sha256": hashlib.sha256(raw).hexdigest()}


def number(x, name):
    """A number of a record. It must be text: a binary64 number may have been rounded to the wrong side."""
    need(isinstance(x, str), f"{name} is not text")
    return Fr(x)


def programs(record):
    """The hashes of SHARED in a record."""
    said = {Path(k).name: v for k, v in record["program_sha256"].items()}
    return tuple(said[x] for x in SHARED)


def inputs(margin, residual, omega, ratio):
    """The constants in Hartree as exact fractions, from the four pairs of read(). Refuses what is unproved, conditional, or does not belong together."""
    (margin, margin_file), (residual, residual_file), (omega, omega_file), (ratio, ratio_file) = margin, residual, omega, ratio
    try:
        sha = margin["frame_sha256"]
        kappa, kappa_p, beta = rb.from_margin(margin, sha)                        # refuses unproved and conditional ones; to Hartree
        rb.from_residual(residual)                                                # its form, no parts of an earlier run
        nu, eps = number(margin["proved_Ry"]["nu"], "nu"), number(margin["parts_Ry"]["eps_upper"], "eps")
        need(residual["energy"]["conditional"] is False and residual["sup_QHP"]["conditional"] is False, "the residual record is conditional")
        need(residual.get("proved", True) is True, "the residual record says that it is not proved")
        ends = [number(residual["energy"][k], "E(P)") for k in ("lower_exact", "upper_exact")]
        zeta = number(residual["sup_QHP"]["exact"], "sup |QHP|")
        # omega: its condition is (1) with a kappa and a beta. They must be those of this margin record
        need(omega["program"] == "experiments/lda_certificate/residual_bound.py omega" and omega["units"] == rb.UNITS.replace("Ry and bohr", "Ry"),
             "the omega record: program or units")
        need(omega["margin_record"]["sha256"] == margin_file["sha256"], "omega was made with another margin record")
        need(omega["residual_record"]["sha256"] == residual_file["sha256"], "omega was made with another residual record")
        need(omega["condition"] == rb.CONDITION.format(kappa, beta) and Fr(omega["kappa_Ha"]) == kappa and Fr(omega["beta_Ha"]) == beta,
             "the condition of omega is not what the margin record proves")
        need([Fr(omega[k]) for k in ("nu_Ry", "kappa_P_Ry")] == [nu, rb.ry(kappa_p)], "nu or kappa_P of the omega record is not that of the margin record")
        om = number(omega["omega_exact"], "omega")
        need(ratio["program"] == "experiments/lda_certificate/ratio.py" and ratio["units"] == "bohr", "the ratio record: program or units")
        need(ratio["proved"] is True, "the ratio record does not say that its numbers are proved")
        assumed = number(ratio["eps_assumed"], "the eps of the ratio record")
        need(ratio["conditional_on"] == [f"|F| <= {assumed}"], "the ratio record has a condition that is not known here")
        need(0 <= eps <= assumed < 1, "the eps of the margin record does not discharge the condition of the ratio record")
        m, rho_min, root = (number(ratio["bounds"][k], k) for k in ("M_upper", "rho_min_lower", "R_upper"))
        need(sha == residual["frame_sha256"] == omega["frame_sha256"] == ratio["frame_sha256"], "the records are of different frames")
        need(margin["density_sha256"] == ratio["density_sha256"], "the margin and the ratio record are of different densities")
        need(residual["p_sha256"] == ratio["p_sha256"], "the residual and the ratio record are of different polynomials p")
        mine = tuple(hashlib.sha256((HERE.parent / "gaproute" / x).read_bytes()).hexdigest() for x in SHARED)
        need(programs(margin) == programs(residual) == programs(ratio) == mine, "the records were made with different versions of " + " or ".join(SHARED))
    except (AttributeError, KeyError, TypeError, ValueError, ZeroDivisionError) as e:
        raise Bad(f"a record has not the form of its program: {e!r}") from e
    need(om >= 0 and zeta >= 0 and m > 0 and root > 0, "a bound has the wrong sign")
    return {"kappa": kappa, "kappa_P": kappa_p, "beta": beta, "j": beta, "omega": rb.hartree(om), "zeta": rb.hartree(zeta), "M": m, "rho_min": rho_min, "R": root,
            "E": tuple(rb.hartree(x) for x in ends), "nu": rb.hartree(nu), "eps": eps, "frame": sha, "density": margin["density_sha256"],
            "files": {"margin": margin_file, "residual": residual_file, "omega": omega_file, "ratio": ratio_file}}


# --- lattice ----------------------------------------------------------------------------------------------------------------------------------

def shells(cr, outer):
    """The values N <= outer of |G|^2/kappa_g, and how many G have each."""
    return np.unique(core.lattice(cr, outer)[1], return_counts=True)


def lattice_sum(cr, alpha, outer, listed):
    """(partial sum, upper bound) of S_alpha = sum_G (alpha^2 + |G|^2)^-2; listed = shells(cr, outer). The rest, N > outer, is at most that of sum |G|^-4; the tail is derived in
    cuberoot.inverse_fourth: with D the sum of the edges of the cell and t = (kappa_g outer)^(1/2) - 2D, Omega/(2 pi)^3 4 pi (1/t + D/t^2 + D^2/(3 t^3))."""
    need(alpha > 0, "alpha is not positive")
    part = sum((int(c) / (ball(alpha)**2 + cr.kappa * int(v))**2 for v, c in zip(*listed, strict=True)), arb(0))
    d = sum((cr.kappa * cr.metric[i][i]).sqrt() for i in range(3))
    t = (cr.kappa * outer).sqrt() - 2 * d
    need(t > 0, "the shells begin too early")
    return part, part + ball(cr.omega) / (2 * arb.pi())**3 * 4 * arb.pi() * (1 / t + d / t**2 + d**2 / (3 * t**3))


def geometry(cr, outer=OUTER):
    """Omega, g = min |G| over G != 0, and S_alpha for the alphas of the search and for 1."""
    need(cr.atoms == N, "this program is for one pair in the cell")
    need(outer >= max(cr.metric[i][i] for i in range(3)), "no basis vector is in the list")
    listed = shells(cr, outer)
    shortest = int(listed[0][1])                                          # the first N after 0
    return {"omega_cell": ball(cr.omega), "g": (cr.kappa * shortest).sqrt(), "S": {a: upper(lattice_sum(cr, a, outer, listed)[1]) for a in {*ALPHAS, Fr(1)}}}


# --- the theorems -------------------------------------------------------------------------------------------------------------------------------

class Tests:
    """Inequalities between balls. One that the balls cannot decide does not hold."""

    def __init__(self):
        self.rows, self.holds = [], {1: True, 2: True, 3: True}

    def __call__(self, theorem, name, low, high, strict=True):
        """low < high, or low <= high."""
        low, high = (ball(x) if isinstance(x, (Fr, int)) else x for x in (low, high))
        good = bool(low.is_finite() and high.is_finite() and (low < high if strict else low <= high))
        self.rows.append({"theorem": theorem, "test": name, "left": low, "right": high, "holds": good})
        for t in range(theorem, 4):                                       # each theorem has the hypotheses of the one before
            self.holds[t] &= good
        return good


def theorems(x, geo, n0, alpha):
    """Every test of Theorems 1 to 3 with these n0 and alpha, in Hartree. The names are those of the note. It stops where a formula has no meaning any more."""
    test, out, pi, third = Tests(), {"n0": n0, "alpha": alpha}, arb.pi(), lambda y: y.root(3)
    kappa, kappa_p, beta, j, omega, zeta, m, rho_min, root = (ball(x[k]) for k in ("kappa", "kappa_P", "beta", "j", "omega", "zeta", "M", "rho_min", "R"))
    cell, g, s, s1 = geo["omega_cell"], geo["g"], geo["S"][alpha], geo["S"][Fr(1)]
    c = 3 * third(3 / pi) / 4
    cr = 8 * c * root / 9                                                 # (8/9) c R
    out |= {"holds": test.holds, "tests": test.rows}

    # Theorem 1
    for name, value, strict in (("(H1) rho_min > 0", rho_min, True), ("(H1) |U*U - 1| <= eps < 1, so P has rank N", 1 - ball(x["eps"]), True),
                                ("(H2) kappa > 0", kappa, True), ("(H2) kappa_P >= 0", kappa_p, False), ("(H2) beta >= 0", beta, False), ("(H3) n0 > 0", ball(n0), True)):
        if not test(1, name, 0, value, strict):
            return out
    test(1, "E(P): upper end - lower end >= 0", 0, x["E"][1] - x["E"][0], False)
    big = third(arb(4)) * third(s1 / cell)                                # 2^(2/3) (S_1/Omega)^(1/3)
    size = c * big / third(2 * kappa) * third(2 + (1 + 2 * beta) / kappa)**2 * third(ball(n0))
    eta = (m * ball(n0)).sqrt()
    b = kappa * (1 - size) + arb(0).min(kappa_p - cr * (2 * eta + eta * eta))
    out["b"] = b
    test(1, "(2) c L n0^(1/3) <= 1", size, 1, False)
    if not test(1, "(2) b > 0", 0, b) or not test(1, "(2) 2 omega < n0^(1/2) b", 2 * omega, ball(n0).sqrt() * b):
        return out
    n1 = 4 * omega * omega / (b * b)
    out |= {"n1": n1, "drop": 2 * omega * omega / b, "D": n1 * b}
    test(1, "n1 < n0", n1, n0)                                            # the same as the last one; n1 as it is used below

    # Theorem 2
    a = m * n1
    v = (4 * pi * n1 * b).sqrt() / g
    f = (2 * n1).sqrt() / rho_min.root(6) + a * cell.root(6) * third(arb(2 * N))
    w = (s / cell).sqrt() * (v + 4 * c * f / 3)
    w_p = m / 2 * (root * root.sqrt() * arb(2 * N).sqrt() * v + 4 * c * root / 3 * (2 * (N * n1).sqrt() + 2 * N * a))
    weight = ball(alpha)**2 + 2 * beta
    gap = (1 - 2 * w) * kappa - w * weight + kappa_p - w_p
    out |= {"gap": gap, "w": w, "w_P": w_p}
    test(2, "w <= 1/2", w, Fr(1, 2), False)
    if not test(2, "(4) g* > 0", 0, gap):
        return out

    # Theorem 3
    theta = 2 / gap * (zeta + (m / 2).sqrt() * (root * root.sqrt() * v + 4 * c * root / 3 * ((2 * n1).sqrt() + a * arb(2 * N).sqrt())))
    w2 = (s / cell).sqrt() * (v + 3 * c * f)
    y, free = w2 * weight, 1 - 2 * w2
    out |= {"theta": theta, "w'": w2}
    test(3, "theta <= 1/4", theta, Fr(1, 4), False)
    if not test(3, "w' < 1/2", w2, Fr(1, 2)):
        return out
    kappa2 = free * (kappa * (1 - theta * theta / 4) - theta * (zeta + cr) - theta * theta * j / 4) - y - cr * theta
    beta2 = beta + y + cr * theta
    kappa3 = kappa_p - w_p - cr * (theta + theta * theta) - (y + 2 * w2 * w_p) / free
    out |= {"kappa_2": kappa2, "kappa_3": kappa3}
    if not test(3, "kappa_2 > 0", 0, kappa2):
        return out
    size = c * big / third(2 * kappa2) * third((2 + (1 + 2 * beta2) / kappa2) / free)**2 * third(4 * n1)
    out["bracket"] = kappa2 * (1 - size) + kappa3
    test(3, "c L_2 (4 n1)^(1/3) <= 1", size, 1, False)
    test(3, "kappa_2 (1 - c L_2 (4 n1)^(1/3)) + kappa_3 > 0", 0, out["bracket"])
    return out


def choose(x, geo):
    """(n0, alpha) twice. `small`: the smallest n0 of the list with 4 omega <= n0^(1/2) b, half of what (2) allows. `large`: the largest n0 with which as many theorems
    hold as with any. alpha: the best last bracket, or the best g*. This only proposes: theorems() tests the two pairs."""
    mid = lambda y: float(y.mid())                                        # noqa: E731
    reached = lambda t: sum(t["holds"].values())                          # noqa: E731
    best = lambda n0: max((theorems(x, geo, n0, a) for a in ALPHAS), key=lambda t: (reached(t), mid(t.get("bracket", arb(-9))), mid(t.get("gap", arb(-9)))))  # noqa: E731
    seen = [best(n0) for n0 in BALLS]
    most = max(reached(t) for t in seen)
    good = [t for t in seen if reached(t) == most]
    small = [t for t in good if "n1" in t and 4 * mid(t["n1"]) <= t["n0"]] or good
    return {"small": (small[0]["n0"], small[0]["alpha"]), "large": (good[-1]["n0"], good[-1]["alpha"])}


# --- output -----------------------------------------------------------------------------------------------------------------------------------

def signed(x, digits, way):
    """A bound of a number of any sign as decimal text: way 1 not below it, way -1 not above it."""
    need(x.is_finite(), "not a number")
    edge = x.upper() if way > 0 else x.lower()
    if edge < 0:
        return "-" + (cuberoot.down(-edge, digits) if way > 0 else cuberoot.up(-edge, digits))
    return cuberoot.up(edge, digits) if way > 0 else cuberoot.down(edge, digits)


def fixed(x, digits, way):
    """An exact number with so many decimals, rounded up (way 1) or down (way -1)."""
    whole = x * 10**digits
    k = -((-whole).__floor__()) if way > 0 else whole.__floor__()
    return f"{'-' if k < 0 else ''}{abs(k) // 10**digits}.{abs(k) % 10**digits:0{digits}d}"


def report(x, t):
    """One ball as a record: every test with both sides, and the verdicts."""
    rows = []
    for r in t["tests"]:
        finite = r["left"].is_finite() and r["right"].is_finite()
        say = {"left_at_most": signed(r["left"], 5, 1), "right_at_least": signed(r["right"], 5, -1), "slack_at_least": signed(r["right"] - r["left"], 5, -1)} if finite else {}
        rows.append({"theorem": r["theorem"], "test": r["test"], **say, "holds": r["holds"]})
    failed = {k: next((r["test"] for r in rows if r["theorem"] <= k and not r["holds"]), None) for k in (1, 2, 3)}
    out = {"n0": str(t["n0"]), "alpha": str(t["alpha"]), "verdict": {f"Theorem {k}": "VERIFIED" if t["holds"][k] else f"UNKNOWN: {failed[k]}" for k in (1, 2, 3)}}
    if t["holds"][1]:
        low, high = rb.ry(x["E"][0] - rb.above(t["drop"])), rb.ry(x["E"][1])
        need(low <= high, "the interval of E(gamma*) is reversed")
        out |= {"n1_at_most": signed(t["n1"], 5, 1), "b_Ry_at_least": signed(rb.ry(t["b"]), 5, -1), "E(gamma*)_Ry": [fixed(low, 12, -1), fixed(high, 12, 1)],
                "drop_2omega^2/b_Ry_at_most": signed(rb.ry(t["drop"]), 5, 1), "|gamma*-P|^2_at_most": signed(2 * t["n1"], 5, 1),
                "D(rho*-rho,rho*-rho)_Ry_at_most": signed(rb.ry(t["D"]), 5, 1)}
    if t["holds"][2]:
        out["gap_g*_Ry_at_least"] = signed(rb.ry(t["gap"]), 5, -1)
    if t["holds"][3]:
        out |= {"theta_at_most": signed(t["theta"], 5, 1), "last_bracket_Ry_at_least": signed(rb.ry(t["bracket"]), 5, -1)}
    return out | {"tests, in Hartree and bohr": rows}


def other_j(x, geo, t):
    """The last bracket of Theorem 3 in Ry with other bounds of -PJP. Not used."""
    out = {}
    for j in (Fr(2), Fr(5)):
        new = theorems(x | {"j": j}, geo, t["n0"], t["alpha"])
        out[f"{j} Ha"] = signed(rb.ry(new["bracket"]), 5, -1) if "bracket" in new else "a test before it fails"
    return out


def join(x, geo):
    """The record. x: from inputs(), geo: from geometry()."""
    balls = {k: theorems(x, geo, *pair) for k, pair in choose(x, geo).items()}
    small, large = balls["small"], balls["large"]
    # the minimiser over the large ball lies in the small one: n(gamma*) <= n1(large)
    same = small["holds"][3] and large["holds"][3] and bool(large["n1"] <= ball(small["n0"])) and small["n0"] <= large["n0"]
    texts = {k: str(x[k]) for k in ("kappa", "kappa_P", "beta", "nu", "omega", "zeta", "j")}
    return {"program": PROGRAM, "statement": STATEMENT, "crystal": "fcc helium, a = 7.4 bohr, fixed local pseudopotential, LDA exchange, no correlation, closed shell",
            "frame_sha256": x["frame"], "density_sha256": x["density"], "verdict": report(x, small)["verdict"],
            "trusted": {"what": "the numbers of these records, as read: none is computed again here", **x["files"]},
            "energy": "electronic energy per primitive cell. NOT in it: the ion-ion energy and the finite G = 0 constant of the local pseudopotential; the G = 0 Hartree "
                      "coefficient is set to zero",
            "constants": {"in Hartree": texts, "M": str(x["M"]), "rho_min": str(x["rho_min"]), "R": str(x["R"]), "eps": str(x["eps"]), "Omega": str(core.FCC.omega),
                          "g_at_least": signed(geo["g"], 7, -1), "S_1/Omega_at_most": signed(geo["S"][Fr(1)] / geo["omega_cell"], 6, 1),
                          "S_alpha/Omega_at_most": {str(a): signed(geo["S"][a] / geo["omega_cell"], 6, 1) for a in sorted({small["alpha"], large["alpha"]})}},
            "small ball": report(x, small), "large ball": report(x, large),
            "one minimiser for both": "the minimiser over the large ball has n <= n1(large) <= n0(small), so it is the one in the small ball" if same else "not shown",
            "last bracket in Ry with another j": other_j(x, geo, small),
            "program_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in
                               (Path(__file__), HERE / "residual_bound.py", HERE / "cuberoot.py", HERE.parent / "gaproute" / "core.py")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for name in ("margin", "residual", "omega", "ratio"):
        parser.add_argument(f"--{name}", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = join(inputs(*(read(x) for x in (args.margin, args.residual, args.omega, args.ratio))), geometry(core.FCC))
    text = json.dumps(out, indent=1)
    Path(args.out).write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
