"""Checker for collision-limit certificates. Re-reads the input files and never imports the search code.

Usage: python -m chemcert.collision_check CERTIFICATE.json REACTIONS THERMO TRANSPORT

Trusted base: this file, chemcert.source, chemcert.falloff, chemcert.mechanism, chemcert.reader (and yaml_reader for YAML input),
chemcert.transport, chemcert.precision, a few helpers of chemcert.check and chemcert.balance_check, Python integers and fractions, and python-flint's ball arithmetic.

The claim, for two reactant molecules A and B: k(T) <= F k_lim(T) for every T in [Ta, Tb], where

  k_lim = N_A sigma^2 sqrt(8 pi kB T/mu) Omega(T/eps),  sigma = (sA + sB)/2,  eps = sqrt(eA eB) in K,

halved if A = B. Omega is a printed fit of Neufeld, Janzen and Aziz, J. Chem. Phys. 57 (1972) 1100. k is a sum of
channels, each A T^n exp(-E/RT), divided by Kc if the reverse rate comes from the thermo data. So
k = sum_j A_j exp(p_j + q_j ln T + r_j/T + polynomial_j(T)) as long as no species passes its Tmid.

For a falloff line k is the printed high-pressure rate constant kinf(T), in reverse the printed REV rate if there is one,
otherwise kinf/Kc, and nothing else of the line is used; see KINF for what the verdicts then say. The rate formula
kinf Pr/(1 + Pr) F tends to kinf Finf with the pressure, under the conditions named in KINF. That need not equal kinf:
log10 F = log10 Fcent/(1 + (x/(N - 0.14 x))^2) for TROE, and x/(N - 0.14 x) -> -1/0.14 as x = log10 Pr + c -> infinity.

A PLOG line prints k at some pressures P_1 < ... < P_m. Between two of them ln k is linear in ln P, below P_1 and above P_m
it is constant. So at every P and T, k lies between two neighbouring k_i(T), if those are positive, and k_i <= F k_lim for
every i gives k <= F k_lim at every pressure. For DUPLICATE lines take the pressures of all of them: between two
neighbours the ln k of each line is linear in ln P, so each k is convex in ln P, the sum is too, and it is largest at one
of the two. Kc does not depend on P. M on both sides of a PLOG line is taken as a label: see `ways` and
PLOG_LABEL. An item for PLOG lines therefore bounds k at each of these pressures, and shows that
the rates are positive where an A <= 0 leaves that open.

An item proves low <= S <= high, where S is the supremum of k/k_lim on the range (at a Tmid it can jump, so S need not be a
value that it takes): low > 0 at one T, high on a list of pieces that covers the range and is cut at every Tmid. There the data
below Tmid are used up to Tmid, and those above from Tmid on, so both limits count. At T = Tmid itself the data below Tmid count,
also if the range starts there. low = 0 says that nothing is proved from below: the sum of the lines can then be negative.

A second claim, WITNESS_CLAIM, is about the rate k(T, P) of falloff lines in one pure gas. One point (T, P) refutes it. It
can only be REFUTED or UNKNOWN; see `AtPressure`.

A reactant can have several transport entries with different values, and nothing says which one a program reads. Such a direction
is compared with k_lim at the largest sigma and the largest eps among all entries of each reactant, also if they come from different
entries. No choice of entries has a larger k_lim. Proof, for positive sigma and eps and T > 0:
  1. Omega(x) = a x^-b + sum c exp(-d x) falls strictly for every x > 0, in the range of the fit and outside, because a, b, every c
     and every d in OMEGA are positive, so each term falls. There is no other term here: no sine, no dipole, no polarizability.
  2. x = T/eps with eps = sqrt(eA eB) falls as eA or eB grows, so Omega(T/eps) grows with each of them.
  3. sigma^2 = ((sA + sB)/2)^2 grows with sA and with sB. The rest of k_lim, N_A sqrt(8 pi kB T/mu) and the 1/2 for A = B, has no
     transport number in it.
So replacing each of the four numbers by its largest value cannot lower k_lim. A program that takes one entry, or sigma from one and
eps from another, or for A = B one entry for each molecule, makes one of these choices. So k > F k_lim here gives k > F k_lim for every
choice, and REFUTED holds for all. k <= F k_lim here says nothing about an entry with a smaller k_lim: VERIFIED would need the smallest
of both. Such an item therefore has no upper bound and is REFUTED or UNKNOWN; see `Problem.one_sided`, `Ratio.at_most` and
`verify_one_sided`."""
import argparse
import copy
import json
from collections import Counter
from dataclasses import dataclass
from decimal import MAX_EMAX, MAX_PREC, MIN_EMIN, Context, Decimal
from fractions import Fraction

from chemcert.source import InputError, Source, imports, run, say

with imports(__name__):
    from flint import arb

    from chemcert.balance_check import (COMPATIBLE, ENERGY_IN_KELVIN, GAS_CONSTANT, PRINTED, STANDARD_PRESSURE, _is_zero, _rate,
                                        ball, log_ball, temperature)
    from chemcert.check import ZEROS, Rejected, exact, interval, listed, read_json, require
    from chemcert.falloff import NOT_POSITIVE, Falloff, Undefined, Unreadable, concentration, efficiency
    from chemcert.mechanism import (NOT_GAS, ORDERS, OTHER_RATE_FORMS, PRESSURE_KEYWORDS, RATE_FORM, UNBALANCED, Arrhenius,
                                    _mass_action, blank_phase_lines, condensed, imbalance, is_plog, mechanism_of, plog_table, sides)
    from chemcert.precision import own_precision
    from chemcert.reader import read_thermo
    from chemcert.transport import ATOMIC_WEIGHTS, DIFFER, transport_of

AVOGADRO = Fraction("6.02214076e23")
REVERSE = "in reverse the printed REV rate if there is one, otherwise kinf/Kc"  # for a falloff line; the claims use it too
CLAIM = ("k <= F k_lim at every T in the range; for a falloff line k is its printed high-pressure rate constant kinf(T), "
         f"{REVERSE}")
KINF = ("For a falloff line (LOW, alone or with TROE or SRI) k is the printed high-pressure rate constant kinf(T), the first "
        f"three numbers of the line; {REVERSE}. This need not equal the limit of the rate formula at high pressure, which is kinf Finf "
        "at a T where the falloff factor is defined, k0/kinf > 0, a gas of the mixture has an efficiency > 0 and, for SRI, "
        "B = a exp(-b/T) + exp(-T/c) > 0: Finf = 1 for LOW alone, Fcent^(1/(1 + 1/0.14^2)) for TROE, d T^e for SRI (1 without d "
        "and e). With k0 = 0, with B = 0, or in a mixture whose gases all have efficiency 0, the rate is 0 at every finite "
        "pressure. A printed REV rate is a rate of its own, without the falloff factor. Both verdicts are about "
        "the printed constant, not about the rate that the mechanism uses at any pressure. REFUTED: the printed constant is above "
        "F k_lim; the mechanism need not reach that rate. VERIFIED: the printed constant is not above F k_lim; with Finf > 1 the formula can still exceed it at high pressure.")
WITNESS_CLAIM = (
    "k(T, P) <= F k_lim(T) at every T in the range where k is defined, at each listed pressure of this pure gas. "
    "k is the sum over the same lines as for kinf, each with its falloff "
    "formula as printed: k = kinf Pr/(1 + Pr) G, Pr = k0 [M]/kinf, G the broadening factor of TROE or SRI, 1 for LOW alone; in reverse the "
    "printed REV rate if there is one, without a falloff factor, otherwise k/Kc. [M] is P/(RT) times the efficiency of the gas (1 if none is printed; "
    "for a line with (+X) X counts 1 and nothing else does), for a pure ideal gas, also where the "
    "real substance has another density or is not a gas. "
    "If T** = 0, there are two readings (a term 1, no term), and REFUTED holds for both. "
    "REFUTED: this is false, for at the point given k(T, P) > F k_lim(T). UNKNOWN: the certificate supplies no witness, which does not say that there is none. All "
    "numbers are taken as printed; what their rounding allows is not tested, because k(T, P) can rise or fall with each of them.")
NO_GAS = "the gas is not a species of the mechanism"
NO_COLLIDER = "the efficiency of the gas is 0 in every line"
BATH, PRESSURES = "N2", ("1", "100")  # atm; what the search takes unless told otherwise
# Omega(x) = a x^-b + sum c exp(-d x), without the small sine term that the authors add to improve the fit
OMEGA = {"(2,2)*": (Fraction("1.16145"), Fraction("0.14874"), ((Fraction("0.52487"), Fraction("0.7732")),
                                                              (Fraction("2.16178"), Fraction("2.43787")))),
         "(1,1)*": (Fraction("1.06036"), Fraction("0.1561"), ((Fraction("0.193"), Fraction("0.47635")),
                                                             (Fraction("1.03587"), Fraction("1.52996")),
                                                             (Fraction("1.76474"), Fraction("3.89411"))))}
FIT_RANGE = Fraction("0.3"), Fraction(100)  # of T/eps, as given by the authors
DEFINITION = {"integral": "(2,2)*", "half_for_identical": True}
FORWARD, EXPLICIT, THERMAL, HIGH_PRESSURE, MIXED, PLOG = (
    "forward", "explicit reverse", "reverse from thermo", "high-pressure limit", "several kinds", "PLOG")
CLASSES = (FORWARD, EXPLICIT, THERMAL, MIXED, PLOG, HIGH_PRESSURE)
VERDICTS = ("VERIFIED", "REFUTED", "UNKNOWN")

NO_REVERSE = "irreversible: no reverse rate"
ZERO = "A = 0"
PLOG_MIXED = "PLOG together with (+M) or REV"
PLOG_EFFICIENCIES = "PLOG with efficiencies, which have no defined meaning there"
OTHER_PRESSURE = "Chebyshev or another pressure dependence without a printed high-pressure limit"
NO_LOW = "(+M) without LOW: a falloff reaction without its low-pressure limit"
THIRD_BODY = "a third body takes part"
FRACTIONAL = "a reactant coefficient is not an integer"
MOLECULES = "one reactant molecule", "three or more reactant molecules"
CHARGED = "a reactant is charged"
NO_THERMO = "a species has no thermo data"
THERMO_RANGE = "the thermo data do not cover the range"
NO_WEIGHT = "a reactant contains an element without an atomic weight in our table"
NO_MASS = "the mass of a reactant is not positive"
TRANSPORT = "transport data of a reactant: "
ENTRIES_DIFFER = "transport entries differ"  # why an item of Problem.one_sided is UNKNOWN
ONE_SIDED = (
    "k_lim is taken with the largest sigma and the largest eps among all transport entries of each reactant, also if they come from "
    "different entries. It grows with both, so it is at least the k_lim of every entry and of every mix of them. REFUTED therefore holds "
    "for every entry and every mix, and does not depend on which one a program reads. The ratio printed is a lower bound for every one "
    "of them. No upper bound is given and nothing is VERIFIED, because that would need the smallest of both; otherwise the answer is "
    f"UNKNOWN: {ENTRIES_DIFFER}.")


PLOG_LABEL = ("M on both sides of a PLOG line (tested here: {}) is a label, not a factor: k is the table's rate, not multiplied "
              "by [M], and its A has the unit of the equation without M. The CHEMKIN manuals do not say this of such a line; a "
              "reported CHEMKIN run gives the same output with and without the M, and Cantera removes it.")


def assumptions(definition, energy_unit, labelled=()):
    """labelled: Problem.labelled, the tested directions of PLOG lines with M."""
    half = ("k_lim has a factor 1/2 for two identical reactants, because r = k [A]^2 counts reaction events and n "
            "molecules form n^2/2 pairs." if definition["half_for_identical"] else
            "k_lim has NO factor 1/2 for two identical reactants, so for them F stands for 2F.")
    return [f"k_lim = N_A sigma^2 sqrt(8 pi kB T/mu) Omega{definition['integral']}(kB T/eps), with the fit of Neufeld et "
            "al. (1972) without its sine term, taken as exact.",
            half,
            "sigma is the arithmetic mean and eps the geometric mean of the two species, also for polar molecules.",
            "Transport data: a species takes the entries with its exact name, otherwise those of the one name that fits ignoring case. "
            "If several names fit, it has none. If its entries differ in value, no sum over all reactions of a pair is tested, and a single "
            "direction only against an upper bound of k_lim, with the largest sigma and the largest eps of the entries. That gives REFUTED or "
            "UNKNOWN, never VERIFIED. If one of entries that differ is not positive or cannot be read, the species has none. Of several "
            "entries, the widest interval of each number counts within the digits.",
            "k_lim is a model of Lennard-Jones collisions, not a law of nature: a true capture rate can be larger.",
            "k is the sum of the channels listed.",
            KINF,
            "PLOG: ln k is linear in ln P between the printed pressures (atm) and constant beyond the first and the last; "
            "entries of one line at one pressure are summed first; DUPLICATE lines are summed at each P. CHEMKIN also "
            "uses a printed rate unchanged within 1% of its pressure; that is left out here, and matters only for "
            "sums over lines with different pressures. The claim is then for every pressure. A lower bound at a pressure P and a T "
            "needs a positive sum there of the entries that each PLOG line takes at P (beyond its first or last pressure, those of "
            "that one), because ln k has no value otherwise; within the digits, for all values that they allow.",
            "Thermo data: below Tmid and at T = Tmid the coefficients for low T, above Tmid those for high T.",
            f"Reverse rates from thermo data are kf/Kc: ideal gas, mass action, standard pressure {STANDARD_PRESSURE} Pa.",
            "T > 0. Falloff formulas: k = 0 at [M] = 0, and the TROE factor is 1 at the pole of its exponent; both are limits. A forward "
            "rate is tested as printed, also of a line that does not balance; balance and thermo polynomials are required only where a "
            "reverse rate needs Kc. The thermo entries of A and B are always needed: their composition gives the masses in k_lim.",
            "An UNKNOWN without an upper bound (high: null) says that the certificate gives none, not that there is none.",
            "All numbers are exact as printed. within_digits lets the rate, transport and thermo coefficients vary by half "
            f"a unit in their last printed digit; atomic weights, Tmid and PLOG pressures stay exact. {ZEROS}",
            f"R = {float(GAS_CONSTANT)} J/(mol K), 1 cal = 4.184 J, energies in {energy_unit}, A in mol, cm3, s, K.",
            *([PLOG_LABEL.format(", ".join(labelled))] if labelled else [])]


@dataclass(frozen=True)
class Channel:
    """One direction of one reaction line. If nu is given, the rate constant is that of the opposite direction times the
    Kc of this one; nu is the net stoichiometry of this one."""
    name: str  # line number and f or r
    kind: str
    rate: object  # Arrhenius or Blend, or the table of a PLOG line
    nu: dict | None


@dataclass(frozen=True)
class Blend:
    """scale k_1^(1 - w) k_2^w, for a pressure between two printed ones."""
    rates: tuple  # two Arrhenius, with A > 0 unless they are the same
    weight: object  # ball
    scale: object = arb(1)  # ball


@dataclass(frozen=True)
class Direction:
    label: str
    reactants: tuple  # two names
    kind: str
    channels: tuple

    @property
    def name(self):
        return "+".join(channel.name for channel in self.channels)

    def plog(self):
        """The channels with a PLOG table. The others have one rate at every pressure."""
        return [channel for channel in self.channels if isinstance(channel.rate, tuple)]

    def pressures(self):
        """{pressure as first printed: value in atm}, of all PLOG lines, in ascending order."""
        found = {}
        for channel in self.plog():
            for pressure, _ in channel.rate:
                found.setdefault(pressure.value, pressure.text)
        return {found[value]: value for value in sorted(found)}

    def at_pressure(self, pressure):
        """(direction, exact) with plain rates in place of the PLOG tables. If exact is False, its k is an upper bound."""
        channels, exact = [], True
        for c in self.channels:
            rates, is_exact = rates_at(c.rate, pressure) if isinstance(c.rate, tuple) else ((c.rate,), True)
            exact = exact and is_exact
            channels += [Channel(c.name, c.kind, rate, c.nu) for rate in rates]
        return Direction(self.label, self.reactants, self.kind, tuple(channels)), exact

    def slices(self):
        """{printed pressure: at_pressure(...)} if there are PLOG lines, otherwise {None: (itself, True)}. Between
        neighbouring pressures ln k of a PLOG line is linear in ln P, so its k is convex; other rates are constant,
        whatever their sign. So the sum is largest at one of these pressures if every printed PLOG rate is positive."""
        if not self.plog():
            return {None: (self, True)}
        return {text: self.at_pressure(pressure) for text, pressure in self.pressures().items()}

    def doubtful(self):
        """{line and pressure: rates} of the PLOG entries whose sum may not be positive, because an A is not."""
        return {f"{c.name} {pressure.text}": rates for c in self.plog() for pressure, rates in c.rate
                if any(rate.a.value <= 0 for rate in rates)}

    def defined_at(self, pressure, t, kelvin, mode=PRINTED):
        """True only if every PLOG line certainly has a positive sum in the entry that it takes at this pressure and T, which is that of
        its nearest pressure beyond its first and last. Without one it has no ln k there, so no rate of the direction is shown,
        however large the sum with the other lines is. mode COMPATIBLE: for all numbers that round to the printed digits."""
        taken = [rates_at(c.rate, pressure)[0] for c in self.plog()]  # a Blend is of positive rates, or no exact rate
        return all(sum_of_rates(rates, kelvin, t, t, mode) > 0 for rates in taken
                   if any(isinstance(rate, Arrhenius) and rate.a.value <= 0 for rate in rates))


def rates_at(table, pressure):
    """(rates whose sum is k of a PLOG line at this pressure, True), or (rates whose sum is at least k, False)."""
    below = [entry for entry in table if entry[0].value <= pressure]
    above = [entry for entry in table if entry[0].value >= pressure]
    if not below or not above or below[-1] is above[0]:
        return (below[-1] if below else above[0])[1], True
    (p1, first), (p2, second) = below[-1], above[0]
    weight = log_ball(pressure / p1.value) / log_ball(p2.value / p1.value)
    if len(first) == len(second) == 1 and first[0].a.value > 0 and second[0].a.value > 0:
        return (Blend((*first, *second), weight),), True
    # k_1^(1 - w) k_2^w <= (1 - w) k_1 + w k_2 for positive sums k_1 and k_2
    return tuple(Blend((rate, rate), arb(0), scale) for rates, scale in ((first, 1 - weight), (second, weight))
                 for rate in rates), False


def as_ball(x):
    return x if isinstance(x, arb) else ball(x)


def plus(x, y):
    """x + y for a number or ball x and a number y."""
    return x + ball(y) if isinstance(x, arb) else x + y


def rate_numbers(rate, mode, kelvin):
    """(A, n, E/R), the printed ones or those of the lowest k within the digits. They are balls for a Blend."""
    if isinstance(rate, Arrhenius):
        return _rate(rate, 0, mode, kelvin)
    (a1, n1, e1), (a2, n2, e2) = ([ball(x) for x in _rate(r, 0, mode, kelvin)] for r in rate.rates)
    w = rate.weight
    a = a1 if rate.rates[0] is rate.rates[1] else ((1 - w) * a1.log() + w * a2.log()).exp()
    return rate.scale * a, (1 - w) * n1 + w * n2, (1 - w) * e1 + w * e2


def sum_of_rates(rates, kelvin, a, b, mode=PRINTED):
    """Ball around sum k_j / |k_1/A_1| on [a, b] for these printed rates, or for the lowest ones within the digits. It has the sign of
    the sum."""
    numbers = [_rate(rate, 0, mode, kelvin) for rate in rates]
    terms = [Term(x, n - numbers[0][1], numbers[0][2] - e, arb(0)) for x, n, e in numbers]
    middle, t = ball((a + b) / 2), ball(a).union(ball(b))
    centre = sum((term.a * term.exponent(middle, middle.log()).exp() for term in terms), arb(0))
    if a == b:
        return centre
    slope = sum((term.a * term.exponent(t, t.log()).exp() * term.slope(t) for term in terms), arb(0))
    return centre + slope * (t - middle)


# --- ln of k/k_lim ---

def g_weights(t):
    """d g/d a_i of g/RT = h/RT - s/R at T = t, for a1..a7, without the -ln T in the first."""
    return [Fraction(1), *(t**k * (Fraction(1, k + 1) - Fraction(1, k)) for k in range(1, 5)), 1 / t, Fraction(-1)]


class Term:
    """A exp(p + q ln T + r/T + c1 T + ... + c4 T^4)"""

    def __init__(self, a, q, r, p, c=()):
        self.a, self.q, self.r, self.p, self.c = as_ball(a), as_ball(q), as_ball(r), p, [ball(x) for x in c]

    def exponent(self, t, log_t):
        value = arb(0)
        for c in reversed(self.c):
            value = (value + c) * t
        return value + self.p + self.q * log_t + self.r / t

    def slope(self, t):
        value = arb(0)
        for k in range(len(self.c), 0, -1):
            value = value * t + k * self.c[k - 1]
        return value + (self.q - self.r / t) / t


class Limit:
    """k_lim of a pair in cm3/(mol s). sigma in Angstrom, eps (a ball) in K, mass (reduced) in g/mol."""

    def __init__(self, sigma, eps, mass, factor, integral):
        a, b, terms = OMEGA[integral]
        self.eps, self.a, self.b = eps, ball(a), ball(b)
        self.terms = [(ball(c), ball(d)) for c, d in terms]
        # sigma^2 1e-20 m^2 * sqrt(8 pi R T/(mass/1000)) m/s * N_A * 1e6 cm3/m3
        self.log_scale = (ball(factor * AVOGADRO * sigma**2 / 10**14)
                          * (ball(8000 * GAS_CONSTANT / mass) * arb.pi()).sqrt()).log()

    def _omega(self, t):
        """Omega and its derivative in T."""
        x = t / self.eps
        power = self.a * (-self.b * x.log()).exp()
        waves = [(c * (-d * x).exp(), d) for c, d in self.terms]
        return (sum((w for w, _ in waves), power),
                -sum((w * d for w, d in waves), power * self.b / x) / self.eps)

    def log(self, t, log_t):
        return self.log_scale + log_t / 2 + self._omega(t)[0].log()

    def slope(self, t):
        omega, derivative = self._omega(t)
        return 1 / (2 * t) + derivative / omega


class Ratio:
    """k/k_lim of one direction."""

    def __init__(self, direction, problem):
        self.direction, self.problem = direction, problem
        a, b = direction.reactants
        self.entries = [problem.transport.all_of(name)[0] for name in (a, b)]
        self.one_sided = any(problem.transport.entries_of(name)[1] for name in (a, b))  # the values of the entries differ
        masses = [problem.mass(name) for name in (a, b)]
        self.mass = masses[0] * masses[1] / (masses[0] + masses[1])
        self.factor = Fraction(1, 2) if a == b and problem.definition["half_for_identical"] else Fraction(1)
        self.limit = self._limit(*([max(getattr(x, number).value for x in found) for found in self.entries]
                                   for number in ("sigma", "eps")))  # the largest of any choice, see the head of this file
        thermal = {name for channel in direction.channels for name in channel.nu or ()}
        self.tmid = {name: problem.thermo.species[name].tmid.value for name in sorted(thermal)}
        self._terms = {}

    def _limit(self, sigma, eps):
        return Limit(sum(sigma) / 2, ball(eps[0] * eps[1]).sqrt(), self.mass, self.factor,
                     self.problem.definition["integral"])

    def terms(self, a, b):
        """The terms valid on [a, b]. At one T = Tmid the data below Tmid count."""
        for name, tmid in self.tmid.items():
            require(b <= tmid or a >= tmid, f"a piece runs across Tmid of {name}")
        low = frozenset(name for name, tmid in self.tmid.items() if b <= tmid)
        if low not in self._terms:
            self._terms[low] = [self._term(channel, low) for channel in self.direction.channels]
        return self._terms[low]

    def _term(self, channel, low):
        a, n, e = rate_numbers(channel.rate, PRINTED, self.problem.kelvin)
        if channel.nu is None:
            return Term(a, n, -e, arb(0))
        # ln Kc = -sum nu g + moles ln(p0/RT), in mol/cm3
        total = [Fraction(0)] * 7
        for name, nu in channel.nu.items():
            species = self.problem.thermo.species[name]
            for i, x in enumerate(species.low if name in low else species.high):
                total[i] -= nu * x.value
        moles = sum(channel.nu.values())
        p = ball(total[0] - total[6]) + ball(moles) * log_ball(STANDARD_PRESSURE / GAS_CONSTANT / 10**6)
        weights = g_weights(Fraction(1))  # at T = 1 these are the coefficients of the powers of T
        return Term(a, plus(n, -total[0] - moles), plus(-e, total[5]), p, [total[i] * weights[i] for i in range(1, 5)])

    def at(self, t):
        """Ball around ln(k/k_lim) at T = t, or None if k is not certainly positive."""
        return self._log(self.terms(t, t), ball(t), log_ball(t), self.limit)

    def _log(self, terms, t, log_t, limit):
        if len(terms) == 1 and terms[0].a > 0:
            return terms[0].a.log() + terms[0].exponent(t, log_t) - limit.log(t, log_t)
        total = sum((term.a * term.exponent(t, log_t).exp() for term in terms), arb(0))
        return total.log() - limit.log(t, log_t) if total > 0 else None

    def at_most(self, bound, a, b):
        """True only if k/k_lim <= bound certainly holds on all of [a, b], for the data on that side of every Tmid."""
        require(not self.one_sided, f"{ENTRIES_DIFFER}, so no upper bound of k/k_lim can be shown")
        terms, middle, t = self.terms(a, b), (a + b) / 2, ball(a).union(ball(b))
        point, log_middle, step = ball(middle), ball(middle).log(), t - ball(middle)
        limit, limit_slope = self.limit.log(point, log_middle), self.limit.slope(t)
        # Mean value theorem for ln |term/k_lim|, for each term
        slopes = [term.slope(t) - limit_slope for term in terms]
        centres = [term.exponent(point, log_middle) - limit for term in terms]
        if len(terms) == 1 and terms[0].a > 0:
            return bool(terms[0].a.log() + centres[0] + slopes[0] * step <= log_ball(bound))
        parts = [term.a * (centre + slope * step).exp() for term, centre, slope in zip(terms, centres, slopes)]
        if sum(parts, arb(0)) <= ball(bound):
            return True
        # The same theorem for the sum itself, which is sharper where terms of opposite sign cancel
        centre = sum((term.a * c.exp() for term, c in zip(terms, centres)), arb(0))
        slope = sum((part * s for part, s in zip(parts, slopes)), arb(0))
        return bool(centre + slope * step <= ball(bound))

    def within_digits(self, t):
        """Ball whose values are below ln(k/k_lim) at t for all numbers that round to the printed digits, or None.
        k_lim grows with sigma and, because Omega falls with T/eps, with eps. Of several transport entries, with
        equal values or not, each number has the widest interval: whichever entry counts, its numbers are in there."""
        limit = self._limit(*([max(interval(getattr(x, number), "nearest", False)[1] for x in found) for found in self.entries]
                              for number in ("sigma", "eps")))
        point, log_t = ball(t), log_ball(t)
        terms = []
        for channel, term in zip(self.direction.channels, self.terms(t, t)):
            _, n, e = rate_numbers(channel.rate, PRINTED, self.problem.kelvin)
            a, n_low, e_low = rate_numbers(channel.rate, COMPATIBLE, self.problem.kelvin)
            shift = self._kc_rounding(channel, t)
            exponent = term.exponent(point, log_t) + as_ball(n_low - n) * log_t - as_ball(e_low - e) / point
            terms.append(Term(a, Fraction(0), Fraction(0), exponent - shift if a > 0 else exponent + shift))
        return self._log(terms, point, log_t, limit)

    def _kc_rounding(self, channel, t):
        """How far ln Kc can move within the digits of the thermo coefficients."""
        total = arb(0)
        for name, nu in (channel.nu or {}).items():
            species = self.problem.thermo.species[name]
            weights = [ball(w) for w in g_weights(t)]
            weights[0] -= log_ball(t)
            for x, weight in zip(species.low if t <= species.tmid.value else species.high, weights):
                low, high = interval(x, "nearest", False)
                total += ball(abs(nu) * (high - low) / 2) * abs(weight)
        return total


class AtPressure:
    """k(T, P)/k_lim of the falloff lines of one direction, in one pure gas. obstacle: why we accept no witness at any T in the
    range and any P, or None. It need not mean that k(T, P) stays below F k_lim: the data may be of a form that we do not evaluate."""

    def __init__(self, direction, problem, gas):
        self.ratio, self.lines, self.obstacle = Ratio(direction, problem), [], None
        if gas not in problem.mechanism.species:
            self.obstacle = NO_GAS
            return
        of_line = {str(r.line): r for r in problem.mechanism.reactions}
        for channel in direction.channels:
            r = of_line[channel.name[:-1]]
            try:
                line = None if channel.kind == EXPLICIT else Falloff(r, problem.kelvin)
            except (Undefined, Unreadable) as err:
                self.obstacle = f"line {r.line}: {err}"
                return
            if line and line.nowhere_positive(problem.first, problem.last):
                self.obstacle = f"line {r.line}: {NOT_POSITIVE} anywhere in the range"
                return
            self.lines.append((line, efficiency(r, gas)))
        if all(line and not share for line, share in self.lines):
            self.obstacle = NO_COLLIDER

    def at(self, t, pressure):
        """Ball around ln(k/k_lim) at T = t and this pressure in atm, both exact, or None if k is not certainly positive."""
        terms = []
        for (line, share), term in zip(self.lines, self.ratio.terms(t, t)):
            if line and not share:
                continue  # [M] = 0, so k = 0
            term = copy.copy(term)
            if line:
                term.a = term.a * line.share(t, concentration(share, pressure, t, GAS_CONSTANT))
            terms.append(term)
        return self.ratio._log(terms, ball(t), log_ball(t), self.ratio.limit)


# --- The directions to test ---

def ways(r):
    """Both directions of a reaction line: (f or r, reactants, products, class, the printed rate it is computed from)."""
    left, right = sides(r)
    yield "f", left, right, FORWARD, r.forward
    yield "r", right, left, *((EXPLICIT, r.reverse) if r.reverse else (THERMAL, r.forward))


def channel(r, way, kind, rate):
    """rate: the printed one. A PLOG line gets its table instead."""
    rate = plog_table(r)[0] if is_plog(r) else rate
    return Channel(f"{r.line}{way}", kind, rate, {name: -v for name, v in r.nu.items()} if kind == THERMAL else None)


class Problem:
    def __init__(self, mechanism, thermo, transport, first, last, definition=None):
        self.mechanism, self.thermo, self.transport = mechanism, thermo, transport
        self.first, self.last = first, last
        self.definition = dict(DEFINITION if definition is None else definition)
        require(set(self.definition) == set(DEFINITION) and self.definition["integral"] in OMEGA
                and isinstance(self.definition["half_for_identical"], bool), "unknown definition of k_lim")
        self.kelvin = ENERGY_IN_KELVIN[mechanism.energy_unit]
        self.excluded = []  # (line, "f" or "r", equation, reason)
        groups, one_sided = {}, {}
        for r in mechanism.reactions:
            for way, left, right, kind, rate in ways(r):
                reason, chosen = self._reason(r, kind, rate, left), groups
                if reason:
                    self.excluded.append((r.line, way, r.equation, reason))
                    if reason != TRANSPORT + DIFFER or self._reason(r, kind, rate, left, transport.all_of):
                        continue
                    chosen = one_sided
                form = PLOG if is_plog(r) else r.falloff
                key = tuple(sorted(left.items())), tuple(sorted(right.items())), form
                chosen.setdefault(key, []).append(channel(r, way, kind, rate))
        self.directions = self._directions(groups)
        # With a reactant whose transport entries differ. They stay in `excluded`: only an upper bound of their k_lim is known.
        self.one_sided = self._directions(one_sided)

        with_m = {str(r.line) for r in mechanism.reactions if is_plog(r) and "M" in r.left}
        self.labelled = tuple(c.name for d in (*self.directions.values(), *self.one_sided.values()) for c in d.channels
                              if c.name[:-1] in with_m)

    @staticmethod
    def _directions(groups):
        """{name: Direction}. groups: {(left side, right side, form of the rate): channels}."""
        found = {}
        for (left, right, form), channels in groups.items():
            kinds, falloff = {c.kind for c in channels}, form is True
            kind = PLOG if form == PLOG else HIGH_PRESSURE if falloff else kinds.pop() if len(kinds) == 1 else MIXED
            reactants = tuple(name for name, count in left for _ in range(int(count)))
            tail = "(+M)" if falloff else ""
            label = "=>".join("+".join((f"{v} " if v != 1 else "") + n for n, v in side) + tail
                              for side in (left, right))
            direction = Direction(label, reactants, kind, tuple(channels))
            found[direction.name] = direction
        return found

    def _reason(self, r, kind, rate, left, look_up=None):
        """Why this direction is not tested, or None. left: its reactants. look_up: of transport data, if not Transport.find."""
        look_up = look_up or self.transport.find
        if kind == THERMAL and r.arrow == "=>":
            return NO_REVERSE
        keywords = set(r.keywords)
        if keywords & OTHER_RATE_FORMS:
            return RATE_FORM
        if keywords & PRESSURE_KEYWORDS == {PLOG}:
            if r.falloff or r.reverse:
                return PLOG_MIXED
            if r.efficiencies:
                return PLOG_EFFICIENCIES
        elif keywords & PRESSURE_KEYWORDS and (not r.falloff or keywords - {"LOW", "TROE", "SRI"}):
            return OTHER_PRESSURE
        if r.falloff and "LOW" not in keywords:
            return NO_LOW
        if not _mass_action(r):
            return ORDERS
        if "M" in left:
            return THIRD_BODY
        if any(Fraction(count).denominator != 1 for count in left.values()):
            return FRACTIONAL
        molecules = sum(left.values())
        if molecules != 2:
            return MOLECULES[molecules > 2]
        if is_plog(r):
            unusable = plog_table(r)[1]
            if unusable:
                return unusable
        fault = self.kc_fault(r) if kind == THERMAL else None
        if not is_plog(r) and _is_zero(rate.a, COMPATIBLE):  # a zero without an exponent counts within the digits
            return fault or ZERO
        if fault == NO_THERMO or any(name not in self.thermo.species for name in left):
            return NO_THERMO
        if fault == NOT_GAS or condensed(left, self.thermo):
            return NOT_GAS
        for name in left:
            if self.thermo.species[name].composition.get("E"):
                return CHARGED
            mass = self.mass(name)
            if mass is None:
                return NO_WEIGHT
            if mass <= 0:  # a card with negative counts; the reduced mass alone would not show it
                return NO_MASS
            missing = look_up(name)[1]
            if missing:
                return TRANSPORT + missing
        return fault

    def kc_fault(self, r, at=None):
        """Why kf/Kc is no reverse rate constant of this line on the whole range, or only at the exact temperature `at`, or None.
        Where it is None, Kc is defined and positive, so kf/Kc has the sign of kf, is 0 where kf is and vanishes with it. Nothing
        may be said of a reverse rate from thermo data, not even that it is 0, unless this is None."""
        if not _mass_action(r):
            return ORDERS
        if any(name not in self.thermo.species for name in r.nu):
            return NO_THERMO
        if condensed((name for name in {**r.left, **r.right} if name in self.thermo.species), self.thermo):
            return NOT_GAS
        if imbalance(r, self.thermo):
            return UNBALANCED
        species = [self.thermo.species[name] for name in r.nu]
        first, last = (self.first, self.last) if at is None else (at, at)
        if any(s.tlow.value > first or s.thigh.value < last for s in species):
            return THERMO_RANGE
        return None

    def mass(self, name):
        """In g/mol, or None. As the card gives it, so it need not be positive."""
        composition = {k: v for k, v in self.thermo.species[name].composition.items() if v}
        if not composition or not set(composition) <= set(ATOMIC_WEIGHTS):
            return None
        return sum((count * ATOMIC_WEIGHTS[element] for element, count in composition.items()), Fraction(0))

    def falloffs(self):
        """The directions of falloff lines, by name."""
        return {name: d for name, d in self.directions.items() if d.kind == HIGH_PRESSURE}

    def several_colliders(self):
        """{name: colliders} of the sums of printed kinf that add lines with different named colliders."""
        of_line = {str(r.line): r.collider for r in self.mechanism.reactions if r.falloff}
        found = {name: list(dict.fromkeys(of_line[c.name[:-1]] for c in direction.channels))
                 for name, direction in self.falloffs().items()}
        return {name: colliders for name, colliders in found.items() if len(colliders) > 1}

    def only_colliders(self):
        """{channel: X} of the directions of (+X) lines whose rate has [M] = [X]. A printed REV rate has no [M]."""
        of_line = {str(r.line): r.collider for r in self.mechanism.reactions if r.falloff and r.collider != "M"}
        return {c.name: of_line[c.name[:-1]] for direction in self.falloffs().values() for c in direction.channels
                if c.kind != EXPLICIT and c.name[:-1] in of_line}

    def outside_fit(self, directions=None):
        """Names of the directions for which T/eps leaves the range of the fit of Omega somewhere, for one of the entries at least.
        directions: by name, if not those with a k_lim of their own."""
        found = []
        for name, direction in (self.directions if directions is None else directions).items():
            a, b = ([x.eps.value for x in self.transport.all_of(reactant)[0]] for reactant in direction.reactants)
            if self.first**2 < FIT_RANGE[0]**2 * max(a) * max(b) or self.last**2 > FIT_RANGE[1]**2 * min(a) * min(b):
                found.append(name)
        return found


# --- Verification ---

def verdict(low, high, factor):
    """high is None if no upper bound is proved."""
    return "REFUTED" if low > factor else "VERIFIED" if high is not None and high <= factor else "UNKNOWN"


def check_pieces(texts, problem, holds, claim):
    """Raise Rejected unless the nodes cut the range into pieces and holds(a, b) is true on each, and at every node with the
    data that count at that one T. Every bound on the range goes through here."""
    nodes = [temperature(x) for x in listed(texts, "the nodes")]
    require(len(nodes) > 1 and (nodes[0], nodes[-1]) == (problem.first, problem.last), "the pieces miss the range")
    for i, (a, b) in enumerate(zip(nodes, nodes[1:])):
        require(a < b, "the nodes are not increasing")
        if not holds(a, b):  # the message has the nodes as they are written: Python prints no integer of more than 4300 digits
            raise Rejected(f"{claim} is not proved on [{texts[i]}, {texts[i + 1]}] K")
    # At T = Tmid the data below Tmid count (Ratio.terms). A piece that ends at Tmid uses them, so it covers its last node. No
    # piece ends at the first node: if that is a Tmid, the pieces have only used the data above it.
    require(holds(problem.first, problem.first), f"{claim} is not proved at {texts[0]} K, the start of the range")


def check_bound(texts, problem, ratio, high):
    """Raise Rejected unless the nodes prove that the ratio is <= high on the range. Without a bound there are no nodes."""
    if high is None:
        require(texts is None, "pieces without an upper bound")
    else:
        check_pieces(texts, problem, lambda a, b: ratio.at_most(high, a, b), "the upper bound")


def verify(item, direction, problem, factors):
    """Raise Rejected unless the item proves its bounds and its verdicts follow from them."""
    require(item["direction"] == direction.label and item["class"] == direction.kind, "wrong direction or class")
    low, high = exact(item["low"], "low"), None if item["high"] is None else exact(item["high"], "high")
    require(low >= 0 and (high is None or high >= low and high > 0), "the bounds are not in order")
    t = temperature(item["T"])
    require(problem.first <= t <= problem.last, "T is outside the range")
    if direction.plog():
        ratio = verify_pressures(item, direction, problem, high)
    else:
        require(not {"P", "positive", "not_positive"} & set(item), "it speaks of pressures, but has no PLOG line")
        ratio = Ratio(direction, problem)
        check_bound(item["nodes"], problem, ratio, high)
    pressure = direction.pressures()[item["P"]] if direction.plog() else None
    undefined = "at P and T a PLOG line has no positive sum, so no rate"
    if low > 0:
        require(direction.defined_at(pressure, t, problem.kelvin), undefined)
        value = ratio.at(t)
        require(value is not None and value >= log_ball(low), "k/k_lim at T does not reach the lower bound")
    verdicts = {str(f): verdict(low, high, f) for f in factors}
    require(item["verdicts"] == verdicts, "the verdicts do not follow from the bounds")
    digits = item["within_digits"]
    require(digits is not None or "REFUTED" not in verdicts.values(), "within_digits is missing")
    if digits is not None:
        t, low = temperature(digits["T"]), exact(digits["low"], "low within the digits")
        require(problem.first <= t <= problem.last and low >= 0, "bad within_digits")
        if low > 0:
            require(direction.defined_at(pressure, t, problem.kelvin, COMPATIBLE), f"within the digits, {undefined}")
            value = ratio.within_digits(t)
            require(value is not None and value >= log_ball(low), "within the digits k/k_lim can be below the bound")


def entries_text(direction, problem):
    """Every transport entry of each reactant as printed, for an item of Problem.one_sided."""
    return {name: [{"line": x.line, "eps": x.eps.text, "sigma": x.sigma.text} for x in problem.transport.all_of(name)[0]]
            for name in direction.reactants}


def verify_one_sided(item, direction, problem, factors):
    """The same as verify, for a direction with a reactant whose transport entries differ. Its low is for the largest k_lim of any choice
    of entries. An upper bound for that one would not hold for the others, so none is accepted, and with it no VERIFIED."""
    require(item["high"] is None and item["nodes"] is None, f"{ENTRIES_DIFFER}, so there can be no upper bound")
    require("VERIFIED" not in item["verdicts"].values(), f"{ENTRIES_DIFFER}, so nothing can be VERIFIED")
    require(item["entries"] == entries_text(direction, problem), "the transport entries are not those of the file")
    verify(item, direction, problem, factors)
    require(item["reason"] == (ENTRIES_DIFFER if "UNKNOWN" in item["verdicts"].values() else None), "wrong reason for UNKNOWN")


def verify_slices(item, direction, problem, high, ratio=Ratio):
    """Check the upper bound of an item for PLOG lines at each pressure, and that it holds between them. Returns the slices."""
    slices, doubtful = direction.slices(), direction.doubtful()
    for key, text in item["not_positive"].items():
        t = temperature(text)
        require(key in doubtful and problem.first <= t <= problem.last
                and sum_of_rates(doubtful[key], problem.kelvin, t, t) <= 0, f"{key}: the sum is not shown to be <= 0")
    for key, nodes in item["positive"].items():
        require(key in doubtful, f"{key}: not an entry with an A <= 0")
        check_pieces(nodes, problem, lambda a, b: sum_of_rates(doubtful[key], problem.kelvin, a, b) > 0,
                     f"{key}: a positive sum")
    if high is None:
        require(item["nodes"] is None, "pieces without an upper bound")
    else:
        require(set(item["nodes"]) == set(slices), "the pressures are not the printed ones")
        require(set(item["positive"]) == set(doubtful), "it is not shown that every rate is positive")
        for text, nodes in item["nodes"].items():
            bounded = ratio(slices[text][0], problem)
            check_pieces(nodes, problem, lambda a, b: bounded.at_most(high, a, b), f"P = {text} atm: the upper bound")
    return slices


def verify_pressures(item, direction, problem, high):
    """Check what an item for PLOG lines says about each pressure. Returns the Ratio at item["P"], where low is reached."""
    slices = verify_slices(item, direction, problem, high)
    require(item["P"] in slices, "P is not a printed pressure")
    at_p, is_exact = slices[item["P"]]
    require(is_exact, "at P only an upper bound of k is known")
    return Ratio(at_p, problem)


def verify_witness(item, direction, problem, factors, gas, pressures):
    """Raise Rejected unless each point of the item proves k(T, P) > F k_lim, at one of these pressures of this gas."""
    require(item["direction"] == direction.label, "wrong direction")
    rate, points = AtPressure(direction, problem, gas), item["at"]
    require(item["reason"] == rate.obstacle, "the reason for no witness is not the one we find")
    require(set(points) == {str(f) for f in factors}, "the factors are not those of the certificate")
    for f in factors:
        point = points[str(f)]
        if point is None:
            continue
        require(rate.obstacle is None, "a witness where there can be none")
        t, low = temperature(point["T"]), exact(point["low"], "low")
        require(problem.first <= t <= problem.last, "T is outside the range")
        require(point["P"] in pressures, "P is not one of the pressures of the certificate")
        require(low > f, "the lower bound is not above F")
        try:
            value = rate.at(t, exact(point["P"], "P"))
        except Undefined as err:
            raise Rejected(f"no rate at this T and P: {err}") from None
        require(value is not None and value >= log_ball(low), "k(T, P)/k_lim does not reach the lower bound")
    require(item["verdicts"] == {f: "REFUTED" if point else "UNKNOWN" for f, point in points.items()},
            "the verdicts do not follow from the witnesses")


def load(reactions_path, thermo_path, transport_path, first, last, definition=None, **reading):
    """The files are paths or Sources. reading: duplicates, repair_columns, skip_unreadable; see chemcert.reader."""
    mechanism, transport = mechanism_of(Source.read(reactions_path)), transport_of(Source.read(transport_path))
    return Problem(mechanism, read_thermo(thermo_path, **reading), transport, first, last, definition)


def hashes(reactions, thermo, transport):
    """Of three Sources, the ones that `load` gets."""
    return {"reactions_sha256": reactions.sha256, "input_sha256": thermo.sha256, "transport_sha256": transport.sha256}


EXACTLY = Context(prec=MAX_PREC, Emax=MAX_EMAX, Emin=MIN_EMIN)
MALFORMED = KeyError, TypeError, ValueError, ArithmeticError, IndexError, AttributeError
HOTTEST = 100000  # K, no range may end above it. Far above any use, and every number of a range is then a double
SIZES = Fraction(1, 10**100), 10**100  # of a factor and of a pressure in atm, for the same reason


@own_precision()
def check_file(certificate_path, *paths):
    """Return (accepted items, list of problems, Problem or None). paths: reactions, thermo, transport."""
    accepted, _, _, problems, problem = check_all(certificate_path, *paths)
    return accepted, problems, problem


@own_precision()
def check_all(certificate_path, *paths):
    """Return (accepted items, accepted witness items, accepted items of Problem.one_sided, list of problems, Problem or None)."""
    try:
        cert = read_certificate(certificate_path)
        problem, factors = check_header(cert, paths, CLAIM, assumptions)
        items, witnesses, one_sided = (by_channels(cert[name]) for name in ("items", "witnesses", "one_sided"))
        require(cert["witness_claim"] == WITNESS_CLAIM, "unknown claim about falloff lines at a pressure")
        gas, pressures = cert["gas"], cert["pressures"]
        require(type(gas) is str, "the gas is not a string")
        require(gas.split() == [gas], "the gas is not one word")
        for p in listed(pressures, "the pressures"):
            sized(p, "a pressure")
    except InputError:  # the certificate is for this file, and the file cannot be used: exit code 2, see chemcert.source.run
        raise
    except (Rejected, *MALFORMED) as err:
        return [], [], [], [f"certificate: {type(err).__name__}: {err}"], None
    accepted, problems = check_items(items, problem.directions, problem, factors, verify)
    refutable, others = check_items(one_sided, problem.one_sided, problem, factors, verify_one_sided)
    witnessed, more = check_items(witnesses, problem.falloffs(), problem, factors,
                                  lambda *args: verify_witness(*args, gas, pressures))
    problems += [f"{ENTRIES_DIFFER}: {text}" for text in others] + [f"at a pressure: {text}" for text in more]
    return accepted, witnessed, refutable, problems, problem


def read_certificate(path):
    """The certificate in a file. Rejected unless it is a JSON object."""
    cert = read_json(path)
    require(type(cert) is dict, "not an object")
    return cert


def sized(text, name):
    """The exact value of a factor or a pressure."""
    value = exact(text, name)
    require(SIZES[0] <= value <= SIZES[1], f"{name} is not positive, or not between 1e-100 and 1e100")
    return value


def check_header(cert, paths, claim, assumed):
    """(Problem, factors) of a certificate with this claim and the assumptions that `assumed` returns."""
    files = [Source.read(path) for path in paths]
    for field, value in hashes(*files).items():
        require(cert[field] == value, f"different {field}")
    first, last = map(temperature, listed(cert["range"], "the range", 2))
    require(first < last, "the range is empty")
    require(last <= HOTTEST, f"the range ends above {HOTTEST} K")
    factors = [exact(x, "a factor") for x in listed(cert["factors"], "the factors")]
    require(factors and min(factors) > 0, "the factors must be positive")
    for x in cert["factors"]:
        sized(x, "a factor")
    for x in (first, last, *factors):
        str(x)  # a ValueError here if it has too many digits to be printed
    check_reading(cert["reading"])
    require(type(cert["definition"]) is dict, "the definition is not an object")  # dict() would take a list of pairs too
    problem = load(*files, first, last, cert["definition"], **cert["reading"])
    require(cert["claim"] == claim, "unknown claim")
    require(cert["assumptions"] == assumed(problem.definition, problem.mechanism.energy_unit, problem.labelled),
            "the assumptions are not the ones used")
    return problem, factors


def check_reading(reading):
    """Rejected unless these are the three options of `load`, each with a value that the search can give it."""
    require(type(reading) is dict and set(reading) == {"duplicates", "repair_columns", "skip_unreadable"},
            "the options for reading the files are not the three we know")
    require(reading["duplicates"] in (None, "first", "last"), "duplicates is not null, first or last")
    for name in ("repair_columns", "skip_unreadable"):
        require(type(reading[name]) is bool, f"{name} is not true or false")


def by_channels(items):
    """{channels: item}. The key is the list itself: joined, ["1f+2f"] could not be told from ["1f", "2f"]."""
    found = {tuple(listed(item["channels"], "the channels")): item for item in listed(items, "a list of items")}
    require(len(found) == len(items), "a direction is given twice")
    return found


def check_items(items, directions, problem, factors, verify):
    """(accepted, problems) for items from by_channels, which must be those of these directions."""
    accepted, problems = [], []
    known = {tuple(c.name for c in direction.channels): direction for direction in directions.values()}
    for name in items.keys() - known.keys():
        problems.append(f"{', '.join(map(str, name))}: not a direction that is tested")
    for name, direction in known.items():
        label = f"{direction.name}: {direction.label}"
        if name not in items:
            problems.append(f"{label}: no certificate")
            continue
        try:
            verify(items[name], direction, problem, factors)
        except Rejected as err:
            problems.append(f"{label}: {err}")
        except MALFORMED as err:
            problems.append(f"{label}: malformed ({type(err).__name__}: {err})")
        else:
            accepted.append(items[name])
    return accepted, problems


def plain(number):
    """A T of a certificate for a report, never rounded: the decimal number if it has at most 12 places, otherwise as given."""
    places = next((n for n in range(13) if 10**n % Fraction(number).denominator == 0), None)
    return str(number) if places is None else f"{Decimal(int(Fraction(number) * 10**places)).scaleb(-places, EXACTLY):f}"


def columns(rows):
    widths = [max(map(len, column)) for column in zip(*rows)]
    return ["  ".join(text.rjust(width) for text, width in zip(row, widths)) for row in rows]


def count_lines(items, classes=CLASSES):
    """Verdicts by class and F. The last column counts the REFUTED ones that stay so for all values within the digits."""
    rows = [("class", "F", "tested", *VERDICTS, "REFUTED within digits")]
    for kind in classes:
        found = [item for item in items if item["class"] == kind]
        for f in found[0]["verdicts"] if found else ():
            counts = Counter(item["verdicts"][f] for item in found)
            digits = sum(item["verdicts"][f] == "REFUTED" and Fraction(item["within_digits"]["low"]) > Fraction(f)
                         for item in found)
            rows.append((kind, f, str(len(found)), *(str(counts[v]) for v in VERDICTS), str(digits)))
    return columns(rows)


def quoted(name):
    """A name for a report, so that no two names look alike: as it is if it has only visible ASCII characters without a quotation mark
    or a backslash, otherwise as a JSON string in ASCII."""
    plain_name = name and all("!" <= c <= "~" and c not in '"\\' for c in name)
    return name if plain_name else json.dumps(name)


def collider_note(channels, gas, colliders):
    """Which lines of an item count one gas only, for a report. colliders: see Problem.only_colliders."""
    notes = [f"{name}: {quoted(colliders[name])} is the only collider" + ("" if colliders[name] == gas else ", so its rate is 0 here")
             for name in channels if name in colliders]
    return f" ({'; '.join(notes)})" if notes else ""


def witness_lines(witnesses, gas, pressures, colliders):
    """The verdicts on falloff lines at a pressure, each REFUTED with its T, P and gas, and with the collider of a (+X) line."""
    if not witnesses:
        return []
    notes = {id(item): collider_note(item["channels"], gas, colliders) for item in witnesses}
    tried, gas = ", ".join(pressures), quoted(gas)
    lines = [f"Falloff lines at a pressure: {len(witnesses)} directions, in pure {gas} at {tried} atm. {WITNESS_CLAIM}",
             "A value at 100 atm or more is the one for an ideal gas."]
    for f in witnesses[0]["at"]:
        found = [item for item in witnesses if item["at"][f]]
        lines.append(f"  F = {f}: {len(found)} REFUTED, {len(witnesses) - len(found)} UNKNOWN (no witness supplied)")
        for item in found:
            point = item["at"][f]
            lines.append(f"    REFUTED at {plain(point['T'])} K, {point['P']} atm of {gas}: k(T, P) at least "
                         f"{point['low']} k_lim: {'+'.join(item['channels'])}: {item['direction']}{notes[id(item)]}")
    lines += [f"  UNKNOWN, no witness is accepted: {'+'.join(item['channels'])}: {item['direction']}: {item['reason']}{notes[id(item)]}"
              for item in witnesses if item["reason"]]
    return lines


def entries_line(name, transport):
    """All transport entries of a species and the numbers taken from them, for a report."""
    found = transport.all_of(name)[0]
    eps, sigma = (max((getattr(x, number) for x in found), key=lambda x: x.value).text for number in ("eps", "sigma"))
    lines = {}
    for x in found:
        lines.setdefault(f"eps = {x.eps.text}, sigma = {x.sigma.text}", []).append(str(x.line))
    return (f"{quoted(name)}: " + "; ".join(f"line{'s' if len(at) > 1 else ''} {', '.join(at)}: {text}" for text, at in lines.items())
            + f". Taken: eps = {eps} K, sigma = {sigma} Angstrom")


def one_sided_lines(items, problem):
    """The verdicts on directions with a reactant whose transport entries differ."""
    if not items:
        return []
    directions, transport = problem.one_sided, problem.transport
    lines = [f"Directions with a reactant whose transport entries differ: {sum(len(d.channels) for d in directions.values())}, as "
             f"{len(directions)} sums. They also count as not tested, for they have no k_lim of their own. {ONE_SIDED} A falloff line "
             "counts here with its printed kinf(T) only, not at a pressure."]
    outside = problem.outside_fit(directions)
    if outside:
        lines.append(f"  {len(outside)} of these sums use the fit of Omega outside {float(FIT_RANGE[0]):g} <= T/eps <= "
                     f"{float(FIT_RANGE[1]):g} somewhere in the range, for at least one of the entries")
    for f in items[0]["verdicts"]:
        refuted = sum(item["verdicts"][f] == "REFUTED" for item in items)
        lines.append(f"  F = {f}: {refuted} REFUTED, {len(items) - refuted} UNKNOWN ({ENTRIES_DIFFER})")
    for item in sorted(items, key=lambda item: -Fraction(item["low"])):
        factors = [f for f, v in item["verdicts"].items() if v == "REFUTED"]
        if factors:
            digits, pressure = item["within_digits"], f", {item['P']} atm" if "P" in item else ""
            lines.append(f"  REFUTED at F = {', '.join(factors)} for every entry and every mix: {'+'.join(item['channels'])}: "
                         f"{item['direction']} [{item['class']}] at {plain(item['T'])} K{pressure}: k/k_lim at least {item['low']}, within the "
                         f"digits at least {digits['low']}, a lower bound for every one of them")
            lines += [f"    {entries_line(name, transport)}" for name in item["entries"]]
    names = dict.fromkeys(name for d in directions.values() for name in d.reactants if transport.entries_of(name)[1])
    return lines + ["  The species whose entries differ:"] + [f"    {entries_line(name, transport)}" for name in names]


def basis_lines(cert, problem, assumed):
    """What the verdicts rest on: the range, the factors, how the files are read, k_lim and the other assumptions."""
    lines = [f"Range {problem.first} to {problem.last} K, F = {', '.join(str(Fraction(x)) for x in cert['factors'])}",
             "Options for reading the files, as the certificate gives them: "
             + ", ".join(f"{name} = {value}" for name, value in cert["reading"].items())]
    lines += [f"Assumed: {text}" for text in assumed(problem.definition, problem.mechanism.energy_unit, problem.labelled)]
    outside = problem.outside_fit()
    if outside:
        lines.append(f"{len(outside)} of {len(problem.directions)} sums over single directions use the fit of Omega outside "
                     f"{float(FIT_RANGE[0]):g} <= T/eps <= {float(FIT_RANGE[1]):g} somewhere in the range")
    return lines


def reader_lines(problem):
    """The remarks on how the three files are read."""
    remarks = [*problem.mechanism.remarks, *problem.thermo.remarks, *problem.transport.remarks]
    matched = problem.transport.ignoring_case(problem.mechanism.species)
    if matched:
        remarks.append(f"{len(matched)} species have their transport data from the one name that fits ignoring case: "
                       + ", ".join(f"{quoted(name)} from {quoted(other)}" for name, other in matched.items()))
    return blank_phase_lines(problem.mechanism, problem.thermo) + [f"Reader: {remark}" for remark in remarks]


def input_lines(problem):
    """What was read, and what was left out and why."""
    lines = reader_lines(problem)
    tested = sum(len(d.channels) for d in problem.directions.values())
    lines.append(f"{len(problem.mechanism.reactions)} reaction lines, 2 directions each: {tested} directions tested, as "
                 f"{len(problem.directions)} sums; {len(problem.excluded)} not tested:")
    lines += [f"  {count:5d}  {reason}"
              for reason, count in Counter(reason for *_, reason in problem.excluded).most_common()]
    if problem.one_sided:
        lines.append(f"Of these, {sum(len(d.channels) for d in problem.one_sided.values())} directions, as {len(problem.one_sided)} sums, have "
                     f"a reactant with {DIFFER}. The check of single directions can refute them for all entries; a sum over all reactions "
                     "of the pair is not tested")
    lines += [f"{name}: {problem.directions[name].label} adds the lines with the colliders {', '.join(colliders)}"
              for name, colliders in problem.several_colliders().items()]
    return lines


def outcome(problems):
    """The last line of a report. A certificate with a problem gives no verdict, so no count or verdict may stand above it."""
    return (f"FAILED: {len(problems)} problems. The certificate is rejected as a whole and gives no verdict."
            if problems else "OK: every certificate checks")


@own_precision()
def main():
    parser = argparse.ArgumentParser(description="Check a collision-limit certificate against its input files.")
    for name in ("certificate", "reactions", "thermo", "transport"):
        parser.add_argument(name, type=Source.read)
    args = parser.parse_args()
    accepted, witnesses, one_sided, problems, problem = check_all(args.certificate, args.reactions, args.thermo, args.transport)
    for text in problems:
        say(f"REJECTED {text}")
    if not problems:
        cert = read_certificate(args.certificate)
        say(*basis_lines(cert, problem, assumptions), *input_lines(problem), *count_lines(accepted),
            *one_sided_lines(one_sided, problem), *witness_lines(witnesses, cert["gas"], cert["pressures"], problem.only_colliders()))
    say(outcome(problems))
    return 1 if problems else 0


if __name__ == "__main__":
    run(main)
