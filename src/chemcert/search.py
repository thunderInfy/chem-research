"""Finds verdicts and witnesses. Untrusted: every certificate goes through chemcert.check.verify before it is returned,
and a witness that fails there becomes UNKNOWN."""
from fractions import Fraction
from itertools import combinations

from flint import fmpq, fmpq_poly
from scipy.optimize import linprog

from chemcert import check
from chemcert.check import ball

UNIT_VECTORS = [[Fraction(i == j) for i in range(3)] for j in range(3)]


def to_fraction(x):
    """Midpoint of a ball as an exact rational."""
    mantissa, exponent = x.mid().man_exp()
    return Fraction(int(mantissa)) * Fraction(2)**int(exponent)


def short(x, digits=12):
    """A nearby rational with few digits."""
    return Fraction(f"{float(x):.{digits - 1}e}")


def enclosure(x):
    """Rational end points around a ball, rounded outward to 24 decimals."""
    scale = 10**24
    low, high = to_fraction(x.lower()) * scale, to_fraction(x.upper()) * scale
    return [f"{low.numerator // low.denominator - 1}e-24", f"{-(-high.numerator // high.denominator) + 1}e-24"]


def _certificate(claim, species, thermo, rounding, **fields):
    return {"claim": claim, "species": species.name if species else None, "verdict": "UNKNOWN", "rounding": rounding,
            "assumptions": check.assumptions(claim, thermo.source, rounding), **fields}


def _emit(certificate, thermo, reactions=None):
    try:
        check.verify(certificate, thermo, reactions)
    except check.Rejected as err:
        kept = {k: v for k, v in certificate.items() if k not in ("witness", "wide_zeros")}
        return {**kept, "verdict": "UNKNOWN", "reason": f"a {certificate['verdict']} witness failed its check: {err}"}
    return certificate


# --- Continuity ---

def _geometry(species, rounding, wide_zeros):
    """Columns of A with a rational ln(Tmid), box centre and radii."""
    rows = check.jump_rows(species.tmid.value)
    log = to_fraction(ball(Fraction(0), Fraction(1), species.tmid.value))
    rows[2][0], rows[2][7] = log, -log
    box = [check.interval(a, rounding, wide_zeros) for a in species.high + species.low]
    return list(zip(*rows)), [(lo + hi) / 2 for lo, hi in box], [(hi - lo) / 2 for lo, hi in box]


def _best_direction(species, rounding, wide_zeros):
    """(factor, y). The box must grow by this factor before some point in it is continuous; above 1 means refuted.

    The reachable jumps form a zonotope in R^3, whose facet normals are cross products of two generators, so trying
    all pairs (and the axes, for degenerate boxes) finds the best y. factor is None if no amount of growth helps."""
    columns, centre, radius = _geometry(species, rounding, wide_zeros)
    jump = [sum(c[k] * x for c, x in zip(columns, centre)) for k in range(3)]
    generators = [[r * x for x in c] for c, r in zip(columns, radius) if r]
    candidates = UNIT_VECTORS + [[a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
                                 for a, b in combinations(generators, 2)]
    best, best_y = Fraction(0), UNIT_VECTORS[0]
    for y in candidates:
        distance = abs(check.dot(y, jump))
        budget = sum(abs(check.dot(y, g)) for g in generators)
        if distance and not budget:
            if any(y) and check.separates(species, y, rounding, wide_zeros):
                return None, y
            continue  # only the error of the rational ln(Tmid)
        if budget and distance / budget > best:
            best, best_y = distance / budget, y
    return best, best_y


def _separating(species, rounding, wide_zeros):
    """(factor, checked y or None)."""
    factor, y = _best_direction(species, rounding, wide_zeros)
    if factor is None or factor > 1:
        largest = max(map(abs, y))
        for candidate in ([short(x / largest) for x in y], y):
            if check.separates(species, candidate, rounding, wide_zeros):
                return factor, [str(x) for x in candidate]
    return factor, None


def _continuous_points(species, rounding, factor):
    """Points of the box with cp and h continuous exactly and s through one a7, best guess first.

    factor is the optimum of the program below; dividing by it keeps the solver's absolute tolerance harmless."""
    factor = factor or Fraction(1)
    columns, centre, radius = _geometry(species, rounding, False)
    jump = [sum(c[k] * x for c, x in zip(columns, centre)) for k in range(3)]
    size = [sum(abs(c[k]) * r for c, r in zip(columns, radius)) or Fraction(1) for k in range(3)]
    # Minimise t subject to A(centre + radius*z) = 0 and |z_i| <= t.
    equations = [[float(columns[i][k] * radius[i] / size[k]) for i in range(14)] + [0.0] for k in range(3)]
    bounds = [[sign * float(i == j) for j in range(14)] + [-1.0] for i in range(14) for sign in (1, -1)]
    result = linprog([0.0] * 14 + [1.0], A_ub=bounds, b_ub=[0.0] * 28, A_eq=equations,
                     b_eq=[float(-jump[k] / size[k] / factor) for k in range(3)], bounds=[(None, None)] * 14 + [(0, None)])
    if result.x is None:
        return
    start = [c + r * factor * short(z, 9) if r else c for c, r, z in zip(centre, radius, result.x)]
    cp, h = (sum(columns[n][k] * start[n] for n in range(14)) for k in (0, 1))
    free = sorted(((6, "a7 high"), (13, "a7 low")), key=lambda item: -radius[item[0]])

    def determinant(pair):
        (a, b), (c, d) = columns[pair[0]][:2], columns[pair[1]][:2]
        return a * d - b * c

    # Rounding left small cp and h errors. Remove them exactly with the two coefficients that can best absorb them.
    pairs = combinations([k for k in range(14) if k not in (6, 13)], 2)
    pairs = sorted(pairs, key=lambda p: abs(determinant(p)) * radius[p[0]] * radius[p[1]], reverse=True)[:5]
    for i, j in pairs:
        point = list(start)
        if cp or h:
            (a, b), (c, d) = columns[i][:2], columns[j][:2]
            if not determinant((i, j)):
                continue
            point[i] -= (d * cp - c * h) / determinant((i, j))
            point[j] -= (a * h - b * cp) / determinant((i, j))
        for index, name in free:
            yield {"free": name, "coefficients": [None if n == index else str(x) for n, x in enumerate(point)]}


def continuity(species, thermo, rounding):
    certificate = _certificate(check.CONTINUITY, species, thermo, rounding)
    factor, y = _separating(species, rounding, False)
    certificate["informational"] = {"box_growth_needed": None if factor is None else float(factor)}
    if y:
        _, wide_y = _separating(species, rounding, True)
        certificate.update(verdict="REFUTED", witness={"y": y},
                           wide_zeros={"verdict": "REFUTED", "y": wide_y} if wide_y else {"verdict": "NOT REFUTED"})
        return _emit(certificate, thermo)
    for witness in _continuous_points(species, rounding, factor):
        attempt = _emit({**certificate, "verdict": "VERIFIED", "witness": witness}, thermo)
        if attempt["verdict"] == "VERIFIED":
            return attempt
    return {**certificate, "reason": "found neither a separating direction nor an exact continuous point"}


# --- cp bounds ---

def _lowest(species, claim, rounding, wide_zeros):
    """(value, T, range) at the lowest point among end points and rationals close to the critical points."""
    found = []
    for side in ("low", "high"):
        polynomial = check.cp_polynomial(species, side, claim, rounding, wide_zeros)
        a, b = check.side_range(species, side)
        slope = [k * c for k, c in enumerate(polynomial)][1:]
        points = {a, b}
        if any(slope):
            flint_slope = fmpq_poly([fmpq(c.numerator, c.denominator) for c in slope])
            for root, _ in flint_slope.numer().complex_roots():
                if root.imag.contains(0):
                    points.add(min(b, max(a, short(to_fraction(root.real), 10))))
        found += [(check.evaluate(polynomial, t), t, side) for t in points]
    return min(found)


def _subdivide(polynomial, a, b, accept, depth=30):
    """Break points of [a, b] such that every piece passes, or None."""
    if accept(min(check.bernstein(polynomial, a, b))):
        return [a, b]
    if depth == 0:
        return None
    middle = (a + b) / 2
    left = _subdivide(polynomial, a, middle, accept, depth - 1)
    right = left and _subdivide(polynomial, middle, b, accept, depth - 1)
    return right and left + right[1:]


def cp_bound(species, claim, thermo, rounding):
    certificate = _certificate(claim, species, thermo, rounding)
    value, t, side = _lowest(species, claim, rounding, False)
    if not check.bound_holds(value, species, side, claim, rounding):
        depth = {"below_bound_by": str(-value)} if value else {"equal_to_bound": True}
        certificate.update(verdict="REFUTED", witness={"T": str(t), "range": side, **depth})
        if claim == check.CP_COMPATIBLE:
            wide, wide_t, wide_side = _lowest(species, claim, rounding, True)
            certificate["wide_zeros"] = ({"verdict": "REFUTED", "T": str(wide_t), "range": wide_side}
                                         if not check.bound_holds(wide, species, wide_side, claim, rounding, True)
                                         else {"verdict": "NOT REFUTED"})
        return _emit(certificate, thermo)
    witness = {}
    for side in ("low", "high"):
        points = _subdivide(check.cp_polynomial(species, side, claim, rounding), *check.side_range(species, side),
                            lambda smallest, side=side: check.bound_holds(smallest, species, side, claim, rounding))
        if points is None:
            return {**certificate, "reason": f"no proof on the {side} range within 30 bisections, and no violation found"}
        witness[side] = [str(p) for p in points]
    return _emit({**certificate, "verdict": "VERIFIED", "witness": witness}, thermo)


# --- Size of the jumps ---

def _sized(value, threshold):
    return {"enclosure": enclosure(value), "exceeds_threshold": check.exceeds(value, threshold)}


def certify(thermo, reactions=None, rounding="nearest", threshold=None):
    """All certificates for a thermo file: one per species and claim, plus one for all reactions."""
    limit = None if threshold is None else str(threshold)
    certificates = []
    for species in thermo.species.values():
        certificates.append(continuity(species, thermo, rounding))
        jump = ball(*check.g_jump(species), species.tmid.value)
        certificate = _certificate(check.G_JUMP, species, thermo, rounding, threshold=limit)
        certificate.update(verdict="VERIFIED", witness=_sized(jump, threshold))
        certificates.append(_emit(certificate, thermo))
        certificates += [cp_bound(species, claim, thermo, rounding)
                         for claim in check.claims_for(species) if claim in check.CP_BOUND]
    if reactions is not None:
        jumps = [{"line": line, "equation": equation, "Tmid": str(t), **_sized(ball(p, q, t), threshold)}
                 for (line, equation, t), (p, q) in check.ln_kc_scope(reactions, thermo).jumps.items()]
        certificate = _certificate(check.LN_KC, None, thermo, rounding, threshold=limit)
        certificate.update(verdict="VERIFIED", witness={"jumps": jumps})
        certificates.append(_emit(certificate, thermo, reactions))
    return certificates
