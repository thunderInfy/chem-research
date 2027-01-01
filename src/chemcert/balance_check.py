"""Checker for detailed-balance certificates. Re-reads the input files and never imports the search code.

Usage: python -m chemcert.balance_check CERTIFICATES.json REACTIONS THERMO

Trusted base: this file, chemcert.source, chemcert.mechanism, chemcert.reader (and yaml_reader for YAML input), helpers of
chemcert.check, chemcert.precision, Python integers and fractions, and python-flint's ball arithmetic.

L_r(T) = ln(kf_r/kr_r). For ideal gases and mass action, ln Kc_r = -sum_k nu_rk g_k, where g_k(T) is g/RT of species k
plus a term ln(RT/p0) that is the same for every species. Leaving the g_k free therefore covers every possible thermo.

  size(T) = the smallest, over all g, of max_r |L_r - ln Kc_r|.

If sum_r c_r nu_r = 0, the g_k cancel, so size(T) >= |sum c_r L_r| / sum |c_r|. Any g gives an upper bound. In the
"compatible" claims L_r is replaced by the interval [low_r, high_r] of values that the printed digits allow, and
|L_r - ln Kc_r| by the distance from ln Kc_r to that interval.

At T >= 1 K every end of L_r is p + q ln T + r/T with rational q and r, except where duplicate lines are summed."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache

from chemcert.source import Source, imports, run, say

with imports(__name__):
    from flint import arb, ctx, fmpq

    from chemcert.check import ZEROS, Rejected, exact, interval, listed, read_certificates, require
    from chemcert.mechanism import blank_phase_lines, classify, mechanism_of
    from chemcert.precision import own_precision
    from chemcert.reader import OptionError, read_thermo

ctx.prec = 256  # for the search and survey programs, which use ball() and log_ball() and set no precision; verify() and Problem() set their own
GAS_CONSTANT = Fraction("8.31446261815324")  # J/(mol K), exact in the SI since 2019
CALORIE = Fraction("4.184")  # J, thermochemical
ENERGY_IN_KELVIN = {"cal/mol": CALORIE / GAS_CONSTANT, "kcal/mol": 1000 * CALORIE / GAS_CONSTANT,
                    "J/mol": 1 / GAS_CONSTANT, "kJ/mol": 1000 / GAS_CONSTANT, "K": Fraction(1)}
STANDARD_PRESSURE = Fraction(101325)  # Pa
STRICT = {"duplicates": None, "repair_columns": False, "leave_out": []}  # how to read the files; see load()
LEFT_OUT = "left out by the certificate"
TIGHTNESS = Fraction(1, 10**9)  # how far the ends of a printed enclosure may lie outside the true ones
AT, EVERY, SOME, OWN = ("kf/kr within F of some thermodynamic data at T",
                        "kf/kr within F of some thermodynamic data at every T in the range",
                        "kf/kr within F of some thermodynamic data at some T in the range",
                        "kf/kr within F of the file's thermo data at T")
PRINTED, COMPATIBLE = "as printed", "compatible"
CLAIMS = {**{f"{kind}, as printed": (kind, PRINTED) for kind in (AT, EVERY, SOME, OWN)},
          **{f"compatible with {kind}": (kind, COMPATIBLE) for kind in (AT, EVERY, SOME, OWN)}}


def assumptions(claim, energy_unit):
    kind, mode = CLAIMS[claim]
    items = ["Ideal gas and mass action; every tested reaction with integer coefficients is an elementary step (the file cannot show "
             "otherwise). For an entry with non-integer coefficients the test is formal mass action.",
             f"R = {float(GAS_CONSTANT)} J/(mol K), 1 cal = {float(CALORIE)} J, energies in {energy_unit}."]
    if mode == PRINTED:
        items.append("Rate parameters are exact as printed.")
    else:
        items += ["Rate parameters were rounded to nearest: each lies within half a unit in its last printed digit. "
                  "Trailing zeros count as digits.",
                  ZEROS,
                  "A direction counts as missing if every A in it is printed as zero, with or without an exponent."]
        if kind == EVERY:
            items.append("VERIFIED lets the values within the printed digits differ from one T to the next.")
    if kind == OWN:
        items.append(f"Thermo coefficients are exact as printed; at Tmid the low polynomial is used; standard pressure {STANDARD_PRESSURE} Pa; "
                     "rate constants are for concentrations in mol/cm3.")
    elif kind == AT:
        items.append("The g_k are free numbers at one T, not a fit of thermo data over T.")
    else:
        items.append("The g_k are free functions of T, not a NASA fit; cp, h and s need not be realistic.")
    return items


def ball(x):
    return arb(fmpq(x.numerator, x.denominator))


# --- Functions of T of the form p + q ln T + r/T + sum_i w_i ln(sum_j A_j T^n_j exp(-E_j/RT)) ---

@lru_cache(maxsize=None)
def _log_ball(x, bits):
    """bits: the precision in use, so that a ball kept from another precision is not returned."""
    return ball(x).log()


def log_ball(x):
    return _log_ball(x, ctx.prec)


class Form:
    def __init__(self, p=arb(0), q=Fraction(0), r=Fraction(0), sums=()):
        self.p, self.q, self.r, self.sums = p, q, r, tuple(sums)

    def add(self, other, weight=Fraction(1)):
        """self + weight * other"""
        if weight == 0:
            return self
        return Form(self.p + ball(weight) * other.p, self.q + weight * other.q, self.r + weight * other.r,
                    self.sums + tuple((weight * w, terms) for w, terms in other.sums))

    def at(self, t):
        """Ball around the value at T = t, or None if a sum of rate constants is not certainly positive."""
        log_t = log_ball(t)
        value = self.p + ball(self.q) * log_t + ball(self.r / t)
        for weight, terms in self.sums:
            total = sum((ball(a) * (ball(n) * log_t - ball(e / t)).exp() for a, n, e in terms), arb(0))
            if not total > 0:
                return None
            value += ball(weight) * total.log()
        return value

    def on(self, a, b):
        """Ball containing every value on [a, b], by the mean value theorem, or None as in at()."""
        middle = (a + b) / 2
        centre = self.at(middle)
        if centre is None:
            return None
        t = ball(a).union(ball(b))
        slope = (ball(self.q) - ball(self.r) / t) / t
        for weight, terms in self.sums:
            values = [(ball(k) * (ball(n) * t.log() - ball(e) / t).exp(), (ball(n) + ball(e) / t) / t)
                      for k, n, e in terms]
            total = sum((v for v, _ in values), arb(0))
            if not total > 0:
                return None
            slope += ball(weight) * sum((v * d for v, d in values), arb(0)) / total
        return centre + slope * (t - ball(middle))

    def at_most(self, bound, a, b, depth=12):
        """True only if the value is certainly <= bound on all of [a, b]."""
        limit = ball(bound)
        if a == b:
            value = self.at(a)
            return value is not None and bool(value <= limit)
        if not self.sums:
            # The slope (q T - r)/T^2 changes sign only at T = r/q, so the maximum is at an end or there.
            points = [a, b] + ([self.r / self.q] if self.q and a < self.r / self.q < b else [])
            return all(self.at(t) <= limit for t in points)
        value = self.on(a, b)
        if value is not None and value <= limit:
            return True
        middle = (a + b) / 2
        centre = self.at(middle)
        if depth == 0 or centre is None or centre > limit:
            return False
        return self.at_most(bound, a, middle, depth - 1) and self.at_most(bound, middle, b, depth - 1)


def _rate(channel, end, mode, kelvin):
    """(A, n, E/R) that gives the lowest (end 0) or highest (end 1) k within the digits, at any T >= 1 K."""
    if mode == PRINTED:
        return channel.a.value, channel.n.value, channel.e.value * kelvin
    a = interval(channel.a, "nearest", False)[end]
    other = end if a > 0 else 1 - end  # a negative term is lowest where its size is largest
    n, e = interval(channel.n, "nearest", False), interval(channel.e, "nearest", False)
    return a, n[other], e[1 - other] * kelvin


def _is_zero(number, mode):
    """Whether a printed A adds nothing to a sum. In the compatible mode a zero without an exponent is an interval."""
    return not number.value and (mode == PRINTED or interval(number, "nearest", False) == (0, 0))


def _log_k(channels, end, mode, kelvin):
    terms = tuple(_rate(channel, end, mode, kelvin) for channel in channels if not _is_zero(channel.a, mode))
    if len(terms) == 1 and terms[0][0] > 0:
        a, n, e = terms[0]
        return Form(log_ball(a), n, -e)
    return Form(sums=[(Fraction(1), terms)])


class Problem:
    """The testable reactions, with the two ends of every L_r in both modes. leave_out lists line numbers of reactions
    that the certificates do not want tested; an entry that combines several lines is left out as a whole."""

    @own_precision()
    def __init__(self, mechanism, thermo, leave_out=()):
        self.mechanism, self.thermo, self._g = mechanism, thermo, {}
        self.settings = None  # factor and range of the accepted certificates, see check_file()
        self.entries, self.excluded = classify(mechanism, thermo)
        lines = {entry.name: {int(k) for k in entry.name.split(":")[0].split("+")} for entry in self.entries}
        unknown = set(leave_out).difference(*lines.values())
        if unknown:
            raise OptionError(f"cannot leave out line {min(unknown)}: no tested reaction starts there")
        dropped = {line for found in lines.values() if found & set(leave_out) for line in found}
        self.entries = [entry for entry in self.entries if not lines[entry.name] & dropped]
        self.excluded = sorted(self.excluded + [(r.line, r.equation, LEFT_OUT) for r in mechanism.reactions
                                                if r.line in dropped])
        self.index = {entry.name: i for i, entry in enumerate(self.entries)}
        self.species = sorted({name for entry in self.entries for name in entry.nu})
        kelvin = ENERGY_IN_KELVIN[mechanism.energy_unit]
        self.ends = {mode: [tuple(_log_k(entry.forward, end, mode, kelvin)
                                  .add(_log_k(entry.reverse, 1 - end, mode, kelvin), Fraction(-1)) for end in (0, 1))
                            for entry in self.entries] for mode in (PRINTED, COMPATIBLE)}

    def cycle_form(self, cycle, mode):
        """The lowest value of sum c_r L_r within the digits, as a function of T."""
        total = Form()
        for i, c in cycle.items():
            total = total.add(self.ends[mode][i][0 if c > 0 else 1], c)
        return total

    def temperature_range(self):
        species = [self.thermo.species[name] for name in self.species]
        return max(s.tlow.value for s in species), min(s.thigh.value for s in species)

    def _own_g(self, name, t):
        """h/RT - s/R of a species from the thermo file."""
        key = name, t, ctx.prec
        if key not in self._g:
            species = self.thermo.species[name]
            require(species.tlow.value <= t <= species.thigh.value, f"T is outside the thermo range of {name}")
            a = [x.value for x in (species.low if t <= species.tmid.value else species.high)]
            rational = (a[0] + a[5] / t - a[6]
                        + sum(a[k] * t**k * (Fraction(1, k + 1) - Fraction(1, k)) for k in range(1, 5)))
            self._g[key] = ball(rational) - ball(a[0]) * log_ball(t)
        return self._g[key]

    def own_ln_kc(self, entry, t):
        """ln Kc from the thermo file, concentrations in mol/cm3. The low range is used up to and at Tmid."""
        total = -sum((ball(nu) * self._own_g(name, t) for name, nu in entry.nu.items()), arb(0))
        moles = sum(entry.nu.values())
        return total + ball(moles) * log_ball(STANDARD_PRESSURE / (GAS_CONSTANT * t) / 10**6)


# --- Verification: everything here raises Rejected unless the witness proves the stated bound ---

def temperature(text):
    require(isinstance(text, str), "temperatures must be strings")
    t = exact(text, "a temperature")
    require(t >= 1, "temperatures below 1 K are not supported")
    return t


def read_cycle(problem, items):
    """{entry index: c}, checked to close."""
    cycle, total = {}, {}
    for name, text in items.items():
        require(name in problem.index, f"no such tested reaction: {name}")
        require(isinstance(text, str), "cycle coefficients must be strings")
        c = cycle[problem.index[name]] = exact(text, "a cycle coefficient")
        for species, nu in problem.entries[problem.index[name]].nu.items():
            total[species] = total.get(species, 0) + c * nu
    require(not any(total.values()), "the cycle does not close: some species is left over")
    return cycle


def check_cycle(problem, mode, items, lower, a, b):
    """size(T) >= lower on [a, b]."""
    cycle = read_cycle(problem, items)
    if lower <= 0:
        return
    require(any(cycle.values()), "an empty cycle proves nothing")
    # sum c_r L_r >= lower * sum |c_r|, as an upper bound on its negative
    negative = Form().add(problem.cycle_form(cycle, mode), Fraction(-1))
    require(negative.at_most(-lower * sum(map(abs, cycle.values())), a, b), "could not certify that the cycle proves the lower bound")


def check_potentials(problem, mode, nodes, upper):
    """size(T) <= upper between the first and the last node. nodes: [(T, [g_k])], with g_k in the order of
    problem.species. Between nodes g_k is a + e/T through both of them; a single node proves one T."""
    require(nodes and all(len(g) == len(problem.species) for _, g in nodes), "bad potentials")
    pieces = []
    for (t1, g1), (t2, g2) in zip(nodes, nodes[1:]):
        require(t1 < t2, "the nodes are not increasing")
        e = [(x - y) / (1 / t1 - 1 / t2) for x, y in zip(g1, g2)]
        pieces.append((t1, t2, dict(zip(problem.species, ((x - s / t1, s) for x, s in zip(g1, e))))))
    if len(nodes) == 1:
        t, g = nodes[0]
        pieces.append((t, t, {name: (x, Fraction(0)) for name, x in zip(problem.species, g)}))
    for a, b, potential in pieces:
        for entry, (low, high) in zip(problem.entries, problem.ends[mode]):
            ln_kc = Form(ball(-sum((nu * potential[k][0] for k, nu in entry.nu.items()), Fraction(0))),
                         r=-sum((nu * potential[k][1] for k, nu in entry.nu.items()), Fraction(0)))
            require(ln_kc.add(high, Fraction(-1)).at_most(upper, a, b)
                    and low.add(ln_kc, Fraction(-1)).at_most(upper, a, b),
                    f"could not certify that the potentials keep {entry.name} within the upper bound")


def check_own(problem, mode, table, lower, upper, t):
    """max_r of the distance from ln Kc_r (own thermo) to L_r lies in [lower, upper]. A reaction whose L_r is undefined
    has no enclosure, and then there is no upper bound."""
    require(type(table) is dict and set(table) == set(problem.index), "the table does not list every tested reaction once")
    require((upper is None) == (None in table.values()), "an upper bound is missing, or given without all enclosures")
    reached = lower == 0
    for entry, forms in zip(problem.entries, problem.ends[mode]):
        values = [form.at(t) for form in forms]
        ln_kc = problem.own_ln_kc(entry, t)  # before anything is skipped: it refuses a T outside the thermo data
        if table[entry.name] is None:
            require(None in values, f"the enclosure for {entry.name} is missing")
            continue
        low, high = (exact(x, "an end of an enclosure") for x in listed(table[entry.name], "an enclosure", 2))
        require(None not in values, f"a sum of rate constants may not be positive in {entry.name}")
        below, above = values[0] - ln_kc, values[1] - ln_kc
        for room in (below - ball(low), ball(high) - above):
            require(0 <= room and room <= ball(TIGHTNESS), f"could not certify the enclosure for {entry.name}")
        # The distance is the larger of below and -above, or 0 if ln Kc lies between the ends of L_r.
        if upper is not None:
            require(below <= ball(upper) and -above <= ball(upper), f"could not certify that {entry.name} is within the upper bound")
        reached = reached or bool(below >= ball(lower)) or bool(-above >= ball(lower))
    require(reached, "could not certify that a reaction reaches the lower bound")


def verdict(lower, upper, factor):
    """REFUTED if the size certainly exceeds ln F, VERIFIED if it certainly does not."""
    limit = log_ball(factor)
    if ball(lower) > limit:
        return "REFUTED"
    return "VERIFIED" if upper is not None and ball(upper) <= limit else "UNKNOWN"


@own_precision()
def verify(cert, problem):
    """Raise Rejected unless the certificate proves its bounds and its verdict follows from them. The bounded quantity
    is size(T) for AT, its maximum over the range for EVERY, its minimum for SOME, and for OWN the largest distance
    from the file's own thermo."""
    require(cert["claim"] in CLAIMS, "unknown claim")
    kind, mode = CLAIMS[cert["claim"]]
    require(cert["assumptions"] == assumptions(cert["claim"], problem.mechanism.energy_unit),
            "the assumptions are not the ones used")
    require(problem.entries, "there is no reaction to test")
    lower, factor = exact(cert["lower"], "lower"), exact(cert["factor"], "the factor")
    upper = None if cert["upper"] is None else exact(cert["upper"], "upper")
    require(factor >= 1, "the factor must be at least 1")
    require(lower >= 0 and (upper is None or lower <= upper), "the bounds are not in order")
    witness = cert["witness"]

    def potentials(nodes):
        return [(temperature(node["T"]), [exact(x, "g") for x in listed(node["g"], "g")])
                for node in listed(nodes, "the nodes")]

    first, last = map(temperature, listed(cert["range"], "the range", 2))
    require(first < last, "the range is empty")
    if kind in (AT, OWN):
        t = temperature(cert["T"])
        require(first <= t <= last, "T is outside the range")
        if kind == OWN:
            check_own(problem, mode, witness["ln(kf/kr) - ln Kc"], lower, upper, t)
        else:
            check_cycle(problem, mode, witness["cycle"], lower, t, t)
            if upper is not None:
                check_potentials(problem, mode, [(t, [exact(x, "g") for x in listed(witness["g"], "g")])], upper)
    else:
        if kind == EVERY:  # a lower bound at one T, and potentials for all of them
            t = temperature(witness["T"])
            require(first <= t <= last, "T is outside the range")
            check_cycle(problem, mode, witness["cycle"], lower, t, t)
            if upper is not None:
                nodes = potentials(witness["nodes"])
                require((nodes[0][0], nodes[-1][0]) == (first, last), "the potentials do not cover the range")
                check_potentials(problem, mode, nodes, upper)
        else:  # a cycle for every part of the range, and potentials at one T
            position = first
            for piece in listed(witness["pieces"], "the pieces"):
                end = temperature(piece["to"])
                require(end > position, "the pieces are not increasing")
                check_cycle(problem, mode, piece["cycle"], lower, position, end)
                position = end
            require(position == last or lower == 0, "the pieces do not cover the range")
            if upper is not None:
                (node,) = potentials([witness["node"]])
                require(first <= node[0] <= last, "T is outside the range")
                check_potentials(problem, mode, [node], upper)
    require(cert["verdict"] == verdict(lower, upper, factor), "the verdict does not follow from the bounds")


def load(reactions_path, thermo_path, duplicates=None, repair_columns=False, leave_out=()):
    """The files are paths or Sources. duplicates and repair_columns: see chemcert.reader. leave_out: see Problem."""
    reactions = Source.read(reactions_path)
    mechanism, thermo = mechanism_of(reactions), read_thermo(thermo_path, duplicates, repair_columns)
    with reactions.named():  # it may use a species without thermo data
        return Problem(mechanism, thermo, leave_out)


def check_options(options):
    """The options with the defaults filled in. Rejected unless these are values that `reading` can have, so that load() never sees
    any other. Do this before comparing two of them: Python calls 3.0 and 3 equal, and also True and 1."""
    require(type(options) is dict, "reading: not an object")
    for name in options:
        require(name in STRICT, f"reading: unknown option {name}")
    options = {**STRICT, **options}
    require(options["duplicates"] in (None, "first", "last"), "reading: duplicates is not null, first or last")
    require(type(options["repair_columns"]) is bool, "reading: repair_columns is not true or false")
    lines = options["leave_out"]
    require(type(lines) is list and all(type(line) is int for line in lines), "reading: leave_out is not a list of line numbers")
    return options


def require_same_reading(cert, options):
    """options: those of the first certificate, as check_options() returns them."""
    require(check_options(cert.get("reading", STRICT)) == options, "the certificates read the files in different ways")


def open_files(certificates_path, reactions_path, thermo_path):
    """(certificates, how they read the files, Problem, None), or a complaint as the last item. Only a defect of the
    certificate file is a complaint. Any other error, also a ReadError in the two input files, is raised."""
    try:
        certificates = read_certificates(certificates_path)
    except Rejected as err:
        return None, None, None, f"certificate file: {err}"
    try:
        options = check_options(certificates[0].get("reading", STRICT) if certificates else STRICT)
    except Rejected as err:
        return None, None, None, str(err)
    try:
        problem = load(reactions_path, thermo_path, **options)
    except OptionError as err:
        return None, None, None, f"reading: {err}"
    return certificates, options, problem, None


def _settings(cert):
    """Factor and range of a certificate as numbers, so that "2" and "2.0" are the same."""
    try:
        return exact(cert.get("factor"), "the factor"), *(exact(x, "a temperature") for x in listed(cert.get("range"), "the range", 2))
    except (Rejected, ZeroDivisionError):
        return None  # verify() rejects it


def check_file(certificates_path, reactions_path, thermo_path):
    """Return (list of (certificate label, verdict), list of problems, Problem or None). The labels do not name the factor and
    the range, so certificates with different ones give no verdict at all."""
    reactions, thermo = Source.read(reactions_path), Source.read(thermo_path)
    certificates, options, problem, complaint = open_files(certificates_path, reactions, thermo)
    if complaint:
        return [], [complaint], None
    if len(set(map(_settings, certificates)) - {None}) > 1:
        return [], ["the certificates mix several factors or ranges"], None
    hashes = {"reactions_sha256": reactions.sha256, "input_sha256": thermo.sha256}
    accepted, problems, seen = [], [], set()
    for cert in certificates:
        # Only these two claims are about one T. An extra "T" in another certificate must not hide its verdict.
        single = CLAIMS.get(str(cert.get("claim")), (None,))[0] in (AT, OWN)
        label = f"{cert.get('claim')}" + (f", T = {cert.get('T')} K" if single else "")
        try:
            for field, value in hashes.items():
                require(cert[field] == value, f"different {field}")
            require_same_reading(cert, options)
            key = cert["claim"], temperature(cert["T"]) if single else None
            require(key not in seen, "given twice")
            verify(cert, problem)
        except Rejected as err:
            problems.append(f"{label}: {err}")
        except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, AttributeError) as err:
            problems.append(f"{label}: malformed certificate ({type(err).__name__}: {err})")
        else:
            seen.add(key)
            problem.settings = cert["factor"], *cert["range"]
            accepted.append((label, cert["verdict"]))
    claims = {claim for claim, _ in seen}
    problems += [f"{claim}: no accepted certificate" for claim in CLAIMS if claim not in claims]
    return accepted, problems, problem


def assumed_lines(assumed):
    """assumed: [(mode, texts)]. A text that does not hold for every mode is printed with the one it belongs to."""
    modes, found = {mode for mode, _ in assumed}, {}
    for mode, texts in assumed:
        for text in texts:
            found.setdefault(text, {})[mode] = None
    return [f"Assumed: {text}" if set(where) == modes else f"Assumed ({', '.join(where)}): {text}"
            for text, where in found.items()]


def input_lines(problem, assumed):
    """What the verdicts rest on, and what the claims about "all reactions" leave out. assumed: see assumed_lines()."""
    result = assumed_lines(assumed) + blank_phase_lines(problem.mechanism, problem.thermo)
    result += [f"Reader: {remark}" for remark in problem.mechanism.remarks + problem.thermo.remarks]
    left_out = [f"{line}: {equation}" for line, equation, reason in problem.excluded if reason == LEFT_OUT]
    if left_out:
        result.append(f"{len(left_out)} lines {LEFT_OUT}: {'; '.join(left_out)}")
    reasons = Counter(reason for *_, reason in problem.excluded if reason != LEFT_OUT)
    result += [f"{count} lines excluded: {reason}" for reason, count in reasons.items()]
    fractional = [entry.name for entry in problem.entries if entry.fractional]
    if fractional:
        result.append(f"{len(fractional)} tested entries have non-integer coefficients (lumped or global steps), tested as formal mass action: {'; '.join(fractional)}")
    lines = len(problem.mechanism.reactions)
    result.append(f"{lines - len(problem.excluded)} of {lines} reaction lines tested, as {len(problem.entries)} entries; "
                  f"{len(problem.excluded)} excluded")
    return result


def main():
    parser = argparse.ArgumentParser(description="Check detailed-balance certificates against their input files.")
    parser.add_argument("certificates")
    parser.add_argument("reactions")
    parser.add_argument("thermo")
    args = parser.parse_args()
    accepted, problems, problem = check_file(args.certificates, args.reactions, args.thermo)
    for text in problems:
        say(f"REJECTED {text}")
    if problem is None:
        say(f"FAILED: {len(problems)} problems")
        return 1
    if problem.settings:
        say("F = {}, range {} to {} K".format(*problem.settings))
    for label, result in accepted:
        if ", T = " not in label:
            say(f"{result:<9} {label}")
    single = {}
    for label, result in accepted:
        if ", T = " in label:
            claim, t = label.split(", T = ")
            single.setdefault((claim, result), []).append(t.removesuffix(" K"))
    for (claim, result), found in single.items():
        say(f"{result:<9} {claim}, at {len(found)} T: {', '.join(found)} K")
    for result in ("VERIFIED", "REFUTED", "UNKNOWN"):
        say(f"{sum(v == result for _, v in accepted):5d} {result}")
    claims = {label.split(", T = ")[0] for label, _ in accepted}
    assumed = [(mode, assumptions(claim, problem.mechanism.energy_unit)) for claim, (_, mode) in CLAIMS.items() if claim in claims]
    for line in input_lines(problem, assumed):
        say(line)
    say("OK: every certificate checks" if not problems else f"FAILED: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    run(main)
