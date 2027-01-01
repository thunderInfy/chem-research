"""Certificate checker. Re-reads the input files and re-verifies every witness; it never imports the search code.

Usage: python -m chemcert.check CERTIFICATES.json THERMO [--reactions FILE]

Trusted base: this file, chemcert.source, chemcert.reader, chemcert.mechanism (and yaml_reader for YAML input), chemcert.precision,
Python integers and fractions, and python-flint's ball arithmetic. The balls hold ln(Tmid), and also rational numbers wherever one is
compared with a quantity that contains ln(Tmid) or is an end of a printed enclosure.

Coefficients are ordered a1..a7 (high range), then a1..a7 (low range). The jumps at Tmid are J = A c with rows cp/R,
h/R, s/R. Only the a1 entries of the s row are irrational (ln Tmid), so every quantity below has the form p + q*ln(Tmid)
with p and q rational."""
import argparse
import json
import re
from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb

from chemcert.source import Source, imports, run, say

with imports(__name__):
    from flint import arb, ctx, fmpq

    from chemcert.mechanism import blank_phase_lines, condensed, mechanism_of
    from chemcert.precision import own_precision
    from chemcert.reader import ReadError, reactions_of, thermo_of

ctx.prec = 256  # for the search programs, which use ball() and set no precision; verify() and _check() set their own
CONTINUITY, G_JUMP, LN_KC = "compatible with continuity", "g/RT-jump", "ln-Kc-jumps"
CP_POSITIVE, CP_PRINTED, CP_COMPATIBLE = "cp/R>0", "cp/R>=5/2 as printed", "compatible with cp/R>=5/2"
MAX_LENGTH = 4000  # of a number in a certificate; Python itself refuses to convert more than 4300 digits
WIDTH = Fraction(1, 10**20)  # how far the ends of a printed enclosure may lie outside the jump
CP_BOUND = {CP_POSITIVE: Fraction(0), CP_PRINTED: Fraction(5, 2), CP_COMPATIBLE: Fraction(5, 2)}


class Rejected(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Rejected(message)


def exact(text, name):
    """The exact value of a decimal or a fraction n/d. Only plain strings, so that what a checker prints is what it checked.
    An exponent has at most four digits: 1e1000000000 would fill the memory."""
    require(type(text) is not str or len(text) <= MAX_LENGTH, f"{name} has more than {MAX_LENGTH} characters")
    require(type(text) is str and re.fullmatch(r"[+-]?[0-9]+(/[0-9]+|(\.[0-9]+)?([eE][+-]?[0-9]{1,4})?)", text),
            f"{name} is not a string with a decimal or a fraction")
    return Fraction(text)


def listed(value, name, length=None):
    """A value of a certificate that must be a list. The characters of a string can be read as items too: "12" as 1 and 2."""
    require(type(value) is list, f"{name} is not a list")
    require(length in (None, len(value)), f"{name} has not {length} entries")
    return value


# --- Definitions shared with the search ---

def claims_for(species):
    """The per-species claims that apply. The 5/2 bound is for gases only."""
    return [CONTINUITY, G_JUMP, CP_POSITIVE] + ([CP_PRINTED, CP_COMPATIBLE] if species.phase == "G" else [])


def assumptions(claim, source, rounding):
    items = ["Tmid and the range limits are exact as printed."]
    if claim in (CONTINUITY, CP_COMPATIBLE):
        items.append({"nearest": "Coefficients were rounded to nearest: each lies within half a unit in its last "
                                 "printed digit (ties allowed).",
                      "truncate": "Coefficients were truncated towards zero: each lies less than one unit in its last "
                                  "printed digit further from zero."}[rounding])
        items += [ZEROS, "The sign of a printed zero is ignored."]
        if source == "yaml":
            items.append("UNRELIABLE PRECISION: digits come from a YAML conversion that drops trailing zeros, so the "
                         "rounding intervals may be too wide and a VERIFIED verdict may be wrong.")
    else:
        items.append("Coefficients are exact as printed.")
    if claim == CONTINUITY:
        items.append("The file intends cp, h and s to be continuous at Tmid.")
    if claim in CP_BOUND:
        items.append("At Tmid both polynomials are tested.")
    if claim in (CP_PRINTED, CP_COMPATIBLE):
        items.append("Ideal gas with classical translation, so cp/R >= 5/2 is a physical bound.")
    if claim == LN_KC:
        items += ["Ideal gas; Kc follows from the thermo data. Reactions with explicit REV parameters are left out.",
                  "Reactions with a photon, which have no thermal Kc, and reactions that change a species whose phase is neither G nor "
                  "blank are left out.",
                  "A jump is claimed only at a Tmid that lies inside the temperature range of every species that the reaction changes."]
    return items


ZEROS = "A zero printed with an exponent is exactly zero; a zero printed without one keeps its rounding interval."


def interval(number, rounding, wide_zeros):
    """The closed interval of values that print as this number. For truncation the far end is not attained."""
    value, unit = number.value, number.unit
    if value == 0:
        if number.has_exponent and not wide_zeros:
            return value, value
        width = unit / 2 if rounding == "nearest" else unit
        return -width, width
    if rounding == "nearest":
        return value - unit / 2, value + unit / 2
    return (value, value + unit) if value > 0 else (value - unit, value)


def jump_rows(tmid):
    """A as rows cp, h, s of 14 rationals, without the ln(Tmid) in the two a1 entries of the s row."""
    t = tmid
    cp = [1, t, t**2, t**3, t**4, 0, 0]
    h = [t, t**2 / 2, t**3 / 3, t**4 / 4, t**5 / 5, 1, 0]
    s = [0, t, t**2 / 2, t**3 / 3, t**4 / 4, 0, 1]
    return [[Fraction(x) for x in row] + [-Fraction(x) for x in row] for row in (cp, h, s)]


def ball(rational, log_factor=0, tmid=1):
    """Enclosure of rational + log_factor * ln(tmid)."""
    result = arb(fmpq(rational.numerator, rational.denominator))
    if log_factor and tmid != 1:  # ln(1) is exactly 0
        result += (arb(fmpq(log_factor.numerator, log_factor.denominator))
                   * arb(fmpq(tmid.numerator, tmid.denominator)).log())
    return result


def dot(row, values):
    return sum((a * b for a, b in zip(row, values)), Fraction(0))


def g_jump(species):
    """Jump (high minus low) of g/(RT) = h/(RT) - s/R at Tmid, as (p, q) in p + q*ln(Tmid)."""
    tmid = species.tmid.value
    values = [a.value for a in species.high + species.low]
    _, h, s = jump_rows(tmid)
    return dot(h, values) / tmid - dot(s, values), -(values[0] - values[7])


def ln_kc_jumps(reaction, thermo):
    """{Tmid: (p, q)}: the jump of ln Kc at each Tmid among the species, -sum nu_k * jump_k."""
    result = {}
    for name, nu in reaction.nu.items():
        if name not in thermo.species:
            raise ReadError(reaction.line, name, "equation", f"no thermo data for a species of {reaction.equation}")
        species = thermo.species[name]
        p, q = g_jump(species)
        old_p, old_q = result.get(species.tmid.value, (0, 0))
        result[species.tmid.value] = (old_p - nu * p, old_q - nu * q)
    return result


@dataclass
class Scope:
    """The jumps of ln Kc that a certificate must claim, and what it cannot claim, by reason."""
    jumps: dict = field(default_factory=dict)  # (line, equation, Tmid) -> (p, q)
    left_out: dict = field(default_factory=dict)  # (what is counted, reason) -> names

    def lines(self):
        """What is left out, as lines to print."""
        return [f"{len(names)} {what if len(names) == 1 else what + 's'} left out ({reason}): {', '.join(names)}"
                for (what, reason), names in self.left_out.items()]


def ln_kc_scope(reactions, thermo):
    """Reactions that are irreversible or have REV do not use Kc at all, so they are neither claimed nor left out."""
    scope = Scope()

    def leave_out(what, reason, name):
        scope.left_out.setdefault((what, reason), []).append(name)

    for reaction in reactions:
        name = f"{reaction.line}: {reaction.equation}"
        if not reaction.reversible or reaction.explicit_reverse:
            continue
        if reaction.photon:
            leave_out("reaction", "a photon takes part, so there is no thermal Kc", name)
            continue
        jumps = ln_kc_jumps(reaction, thermo)
        if condensed(reaction.nu, thermo):
            leave_out("reaction", "a species is not a gas", name)
            continue
        changed = [thermo.species[species] for species in reaction.nu]
        for t, value in jumps.items():
            if all(species.tlow.value < t < species.thigh.value for species in changed):
                scope.jumps[reaction.line, reaction.equation, t] = value
            else:
                leave_out("temperature", "not every species has thermo data on both sides", f"{name} at {t} K")
    return scope


def gas_line(thermo):
    gases = sum(species.phase == "G" for species in thermo.species.values())
    return f"cp/R >= 5/2: {gases} of {len(thermo.species)} species tested as gases (phase G in the thermo data, not a blank one)"


def cp_polynomial(species, side, claim, rounding, wide_zeros=False):
    """Coefficients of cp/R minus the bound. The 'compatible' claim uses the largest admissible value of each
    coefficient, which dominates every other choice because T > 0."""
    printed = getattr(species, side)[:5]
    if claim == CP_COMPATIBLE:
        coefficients = [interval(a, rounding, wide_zeros)[1] for a in printed]
    else:
        coefficients = [a.value for a in printed]
    coefficients[0] -= CP_BOUND[claim]
    return coefficients


def corner_attained(species, side, rounding, wide_zeros=False):
    """Whether the largest admissible value of each cp coefficient is itself admissible. Truncation leaves an upper end open, unless
    it is the printed number: so for a negative number and for an exact zero. One open end is enough to miss the corner, as T > 0."""
    return rounding == "nearest" or all(interval(a, rounding, wide_zeros)[1] == a.value for a in getattr(species, side)[:5])


def bound_holds(value, species, side, claim, rounding, wide_zeros=False):
    """Whether this value of the polynomial, or of a lower limit of it, meets the bound. Exactly 0 does not for cp/R > 0, nor where the
    upper corner is not attained: every admissible choice then lies below it."""
    equality = claim != CP_POSITIVE and (claim != CP_COMPATIBLE or corner_attained(species, side, rounding, wide_zeros))
    return value > 0 or (value == 0 and equality)


def side_range(species, side):
    return (species.tlow.value, species.tmid.value) if side == "low" else (species.tmid.value, species.thigh.value)


def evaluate(coefficients, t):
    result = Fraction(0)
    for c in reversed(coefficients):
        result = result * t + c
    return result


def bernstein(coefficients, a, b):
    """Bernstein coefficients on [a, b]. The polynomial lies between their minimum and maximum there."""
    n = len(coefficients) - 1
    # power basis in x, where t = a + (b - a) x
    power = [(b - a)**j * sum(comb(i, j) * coefficients[i] * a**(i - j) for i in range(j, n + 1))
             for j in range(n + 1)]
    return [sum(Fraction(comb(k, j), comb(n, j)) * power[j] for j in range(k + 1)) for k in range(n + 1)]


def separates(species, y, rounding, wide_zeros):
    """True if the plane y separates the box from zero jump: |y.J| exceeds what rounding can account for."""
    tmid = species.tmid.value
    rows = jump_rows(tmid)
    box = [interval(a, rounding, wide_zeros) for a in species.high + species.low]
    middle = [(lo + hi) / 2 for lo, hi in box]
    radius = [(hi - lo) / 2 for lo, hi in box]
    column = [sum(y[k] * rows[k][i] for k in range(3)) for i in range(14)]
    jump = ball(dot(column, middle), y[2] * (middle[0] - middle[7]), tmid)
    budget = ball(sum(radius[i] * abs(column[i]) for i in range(14) if i not in (0, 7)))
    budget += abs(ball(column[0], y[2], tmid)) * ball(radius[0] + radius[7])
    return bool(abs(jump) > budget)  # certain for the whole ball, or False


def exceeds(enclosure, threshold):
    if threshold is None:
        return None
    limit = ball(threshold)
    return "YES" if abs(enclosure) > limit else "NO" if abs(enclosure) <= limit else "UNKNOWN"


# --- Verification: each function raises Rejected unless the witness proves the verdict ---

def check_enclosure(entry, enclosure, threshold):
    low, high = (ball(exact(x, "an end of the enclosure")) for x in listed(entry["enclosure"], "the enclosure", 2))
    require(low <= enclosure and enclosure <= high, "could not certify that the stated interval contains the jump")
    require(enclosure - low <= ball(WIDTH) and high - enclosure <= ball(WIDTH), "could not certify that the stated interval is narrow enough")
    require(entry["exceeds_threshold"] == exceeds(enclosure, threshold), "wrong comparison with the threshold")


def check_continuity(cert, species, rounding):
    witness = cert["witness"]
    if cert["verdict"] == "REFUTED":
        require(separates(species, rationals(witness["y"], 3), rounding, False), "could not certify that y separates")
        wide = cert["wide_zeros"]
        require(wide["verdict"] in ("REFUTED", "NOT REFUTED"), "bad wide_zeros verdict")
        if wide["verdict"] == "REFUTED":
            require(separates(species, rationals(wide["y"], 3), rounding, True), "could not certify that the wide-zero y separates")
        return
    tmid = species.tmid.value
    free = {"a7 high": 6, "a7 low": 13}[witness["free"]]
    point = rationals([x for i, x in enumerate(witness["coefficients"]) if i != free], 13)
    require(witness["coefficients"][free] is None, "the free a7 must be null")
    point.insert(free, Fraction(0))
    box = [interval(a, rounding, False) for a in species.high + species.low]

    def inside(i, value):
        number = (species.high + species.low)[i]
        return box[i][0] <= value <= box[i][1] and (rounding == "nearest" or abs(value - number.value) < number.unit)

    for i in range(14):
        require(i == free or inside(i, point[i]), f"coefficient {i} is outside its rounding interval")
    cp, h, s = jump_rows(tmid)
    require(dot(cp, point) == 0, "cp/R is not continuous at the witness")
    require(dot(h, point) == 0, "h/R is not continuous at the witness")
    # With the free a7 set to zero the s jump is r; the a7 that cancels it is -r (high) or r (low).
    sign = -1 if free == 6 else 1
    rational, log_factor = sign * dot(s, point), sign * (point[0] - point[7])
    if log_factor == 0 or tmid == 1:  # a7 is rational, so it can also be compared with an exact zero
        fits = inside(free, rational)
    else:
        a7 = ball(rational, log_factor, tmid)
        fits = a7 > ball(box[free][0]) and a7 < ball(box[free][1])
    require(fits, "the free a7 is not certainly inside its rounding interval")


def check_cp(cert, species, claim, rounding):
    witness = cert["witness"]
    if cert["verdict"] == "REFUTED":
        def value(entry, wide):
            t, side = exact(entry["T"], "T"), entry["range"]
            low, high = side_range(species, side)
            require(low <= t <= high, "T is outside the range")
            found = evaluate(cp_polynomial(species, side, claim, rounding, wide), t)
            require(not bound_holds(found, species, side, claim, rounding, wide),
                    "with wide zeros the bound holds at T" if wide else "the bound holds at T")
            return found
        found = value(witness, False)
        if found == 0:  # missed, but not by an amount
            require(witness.get("equal_to_bound") is True and "below_bound_by" not in witness,
                    "the value at T equals the bound: this needs equal_to_bound = true and no below_bound_by")
        else:
            require("equal_to_bound" not in witness and exact(witness["below_bound_by"], "below_bound_by") == -found, "wrong depth")
        if claim == CP_COMPATIBLE:
            require(cert["wide_zeros"]["verdict"] in ("REFUTED", "NOT REFUTED"), "bad wide_zeros verdict")
            if cert["wide_zeros"]["verdict"] == "REFUTED":
                value(cert["wide_zeros"], True)
        return
    for side in ("low", "high"):
        points = rationals(witness[side])
        require((points[0], points[-1]) == side_range(species, side), "the subdivision misses part of the range")
        polynomial = cp_polynomial(species, side, claim, rounding)
        for a, b in zip(points, points[1:]):
            require(a < b, "the subdivision is not increasing")
            require(bound_holds(min(bernstein(polynomial, a, b)), species, side, claim, rounding),
                    f"Bernstein coefficients on [{a}, {b}] do not prove it")


def check_ln_kc(cert, thermo, reactions, threshold):
    expected = ln_kc_scope(reactions, thermo).jumps
    for entry in listed(cert["witness"]["jumps"], "jumps"):
        require(type(entry["line"]) is int, "the line of a reaction is not an integer")
        key = (entry["line"], entry["equation"], exact(entry["Tmid"], "Tmid"))
        require(key in expected, f"no such reaction and Tmid: {key}")
        check_enclosure(entry, ball(*expected.pop(key), key[2]), threshold)
    require(not expected, f"{len(expected)} reaction jumps are missing")


def rationals(items, length=None):
    require(isinstance(items, list) and len(items) == (length or len(items)) and len(items) > 1, "bad witness shape")
    require(all(isinstance(x, str) for x in items), "rationals must be strings")
    return [exact(x, "a rational") for x in items]


@own_precision()
def verify(cert, thermo, reactions=None):
    """Raise Rejected unless cert proves its verdict. UNKNOWN claims nothing and needs only a reason."""
    claim, verdict = cert["claim"], cert["verdict"]
    rounding = cert["rounding"]
    require(rounding in ("nearest", "truncate"), "unknown rounding rule")
    require(cert["assumptions"] == assumptions(claim, thermo.source, rounding), "the assumptions are not the ones used")
    threshold = exact(cert["threshold"], "the threshold") if cert.get("threshold") is not None else None
    require(threshold is None or threshold >= 0, "the threshold is negative")
    species = thermo.species.get(cert["species"])
    require(claim == LN_KC or (species is not None and claim in claims_for(species)), "claim does not apply")
    if verdict == "UNKNOWN":
        require(type(cert.get("reason")) is str and cert["reason"].strip(), "UNKNOWN without a reason")
        return
    require(verdict in ("VERIFIED", "REFUTED"), "unknown verdict")
    if claim == CONTINUITY:
        check_continuity(cert, species, rounding)
    elif claim in (G_JUMP, LN_KC):
        require(verdict == "VERIFIED", "an enclosure can only be VERIFIED")
        if claim == G_JUMP:
            require(set(cert["witness"]) == {"enclosure", "exceeds_threshold"}, "the witness has other keys than its enclosure")
            check_enclosure(cert["witness"], ball(*g_jump(species), species.tmid.value), threshold)
        else:
            require(reactions is not None, "needs the reaction file")
            check_ln_kc(cert, thermo, reactions, threshold)
    else:
        check_cp(cert, species, claim, rounding)


def sha256(path):
    """For a file that is not parsed. Whoever also parses it reads a Source and takes the hash of that."""
    return Source.read(path).sha256


def read_json(path):
    """The content of a certificate file, a path or a Source. Rejected unless it is JSON in which no object repeats a key
    (Python keeps the last value, another reader may keep the first), without NaN and Infinity (Python reads them, but they are
    not JSON)."""
    def pairs(items):
        found = {}
        for key, value in items:
            require(key not in found, f"the key {key!r} is given twice in one object")
            found[key] = value
        return found

    def constant(name):
        raise Rejected(f"not JSON ({name} is no JSON number)")

    data = Source.read(path).data
    try:
        return json.loads(data.decode("utf-8"), object_pairs_hook=pairs, parse_constant=constant)
    except (ValueError, RecursionError) as err:  # also a number with too many digits, and a value nested too deeply
        raise Rejected(f"not JSON ({err})") from None


def read_certificates(path):
    """The certificates in a file. Rejected unless it is a JSON list of objects."""
    certificates = read_json(path)
    require(type(certificates) is list and all(type(cert) is dict for cert in certificates), "not a list of objects")
    return certificates


def check_file(certificates_path, thermo_path, reactions_path=None):
    """Return (list of (label, verdict), list of problems)."""
    accepted, problems, _ = check_certificates(certificates_path, thermo_path, reactions_path)
    return [(f"{cert['species'] or 'reactions'}: {cert['claim']}", cert["verdict"]) for cert in accepted], problems


def _settings(certificates, key):
    """The different values of a setting. Limits are compared as numbers: "1" and "1.0" are one limit. verify() rejects a
    certificate with a value that cannot be read, so that value does not count here."""
    found = set()
    for cert in certificates:
        try:
            found.add(cert[key] if key == "rounding" else None if cert.get(key) is None else exact(cert[key], key))
        except (Rejected, ZeroDivisionError, KeyError, TypeError):
            pass
    return found


def check_certificates(certificates_path, thermo_path, reactions_path=None):
    """Return (accepted certificates, list of problems, remarks of the readers)."""
    accepted, problems, remarks, *_ = _check(certificates_path, thermo_path, reactions_path)
    return accepted, problems, remarks


@own_precision()
def _check(certificates_path, thermo_path, reactions_path):
    """The same, with lines on what was tested and with the number of jumps of ln Kc in scope."""
    try:
        certificates = read_certificates(certificates_path)
    except Rejected as err:
        return [], [f"certificate file: {err}"], [], [], 0
    thermo_file = Source.read(thermo_path)
    thermo = thermo_of(thermo_file)
    thermo_hash, remarks = thermo_file.sha256, list(thermo.remarks)
    lines, scope = [gas_line(thermo)], Scope()
    reactions = reactions_hash = None
    if reactions_path:
        reactions_file = Source.read(reactions_path)
        mechanism = mechanism_of(reactions_file)
        reactions = reactions_of(mechanism)
        remarks += mechanism.remarks
        reactions_hash = reactions_file.sha256
        with reactions_file.named():  # a reaction may use a species without thermo data
            scope = ln_kc_scope(reactions, thermo)
        lines += scope.lines() + blank_phase_lines(mechanism, thermo, " for Kc")
    # A summary speaks for all certificates of a claim, so with different settings there is none.
    limited = [cert for cert in certificates if cert.get("claim") in (G_JUMP, LN_KC)]
    problems = [f"the certificates mix several {name}" for name, group, key in (
        ("rounding rules", certificates, "rounding"), ("thresholds", limited, "threshold")) if len(_settings(group, key)) > 1]
    if problems:
        return [], problems, remarks, lines, len(scope.jumps)
    accepted, problems = [], []
    missing = {(name, claim) for name, species in thermo.species.items() for claim in claims_for(species)}
    if reactions is not None:
        missing.add((None, LN_KC))
    for cert in certificates:
        label = f"{cert.get('species') or 'reactions'}: {cert.get('claim')}"
        try:
            require(cert["input_sha256"] == thermo_hash, "the thermo file has a different sha256")
            if cert["claim"] == LN_KC:
                require(cert["reactions_sha256"] == reactions_hash, "the reaction file has a different sha256")
            require((cert["species"], cert["claim"]) in missing, "duplicate, or not a claim about this input")
            verify(cert, thermo, reactions)
        except Rejected as err:
            problems.append(f"{label}: {err}")
        except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, AttributeError) as err:
            problems.append(f"{label}: malformed certificate ({type(err).__name__}: {err})")
        else:
            missing.discard((cert["species"], cert["claim"]))
            accepted.append(cert)
    problems += [f"{name or 'reactions'}: {claim}: no accepted certificate" for name, claim in sorted(missing, key=str)]
    return accepted, problems, remarks, lines, len(scope.jumps)


def main():
    parser = argparse.ArgumentParser(description="Check chemcert certificates against their input files.")
    parser.add_argument("certificates")
    parser.add_argument("thermo")
    parser.add_argument("--reactions")
    args = parser.parse_args()
    accepted, problems, remarks, lines, in_scope = _check(args.certificates, args.thermo, args.reactions)
    for problem in problems:
        say(f"REJECTED {problem}")
    for claim in dict.fromkeys(cert["claim"] for cert in accepted):
        same = [cert for cert in accepted if cert["claim"] == claim]
        counts = Counter(cert["verdict"] for cert in same)
        say(f"{claim}: " + ", ".join(f"{counts[v]} {v}" for v in ("VERIFIED", "REFUTED", "UNKNOWN") if counts[v]))
        if claim in (G_JUMP, LN_KC) and same[0].get("threshold") is not None:
            entries = [entry for cert in same if cert["verdict"] == "VERIFIED"
                       for entry in (cert["witness"]["jumps"] if claim == LN_KC else [cert["witness"]])]
            unknown = counts["UNKNOWN"] * (in_scope if claim == LN_KC else 1)
            above = sum(entry["exceeds_threshold"] == "YES" for entry in entries)
            open_ = sum(entry["exceeds_threshold"] == "UNKNOWN" for entry in entries)
            say(f"  {above} of {len(entries)} jumps exceed {same[0]['threshold']} in size"
                + (f", {open_} undecided" if open_ else "") + (f"; {unknown} more UNKNOWN" if unknown else ""))
        for text in same[0]["assumptions"]:
            say(f"  {text}")
    for line in lines:
        say(line)
    for remark in remarks:
        say(f"Reader: {remark}")
    for verdict in ("VERIFIED", "REFUTED", "UNKNOWN"):
        count = sum(cert["verdict"] == verdict for cert in accepted)
        say(f"{count:5d} {verdict}" + (" (no claim made)" if verdict == "UNKNOWN" else " certificates accepted"))
    say("OK: every certificate checks" if not problems else f"FAILED: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    run(main)
