"""Checker for certificates on all reactions of A + B together. Never imports the search code.

Usage: python -m chemcert.collision_total_check CERTIFICATE.json REACTIONS THERMO TRANSPORT

Trusted base: this file and that of chemcert.collision_check, which defines k_lim and proves the bounds. It
includes chemcert.source, chemcert.falloff and chemcert.precision.

A pair is two reactant molecules {A, B}, in any order. Its sum has every direction with these reactants that
chemcert.collision_check tests, whatever the products, once per line and direction, but no high-pressure limits. What the
sum leaves out decides its class; see MEANING. A second sum, for pairs with A + B (+M), adds the printed kinf(T) of these
lines, in reverse the printed REV rate if there is one, otherwise kinf/Kc.

The first sum is bounded at every pressure, by the argument of chemcert.collision_check applied to all pressures printed
in any of its PLOG lines. At the lowest of these it has its value for P -> 0. The second sum belongs to no pressure: the
printed kinf need not equal the limit of the falloff formula, kinf Finf where there is one (see collision_check.KINF), and each
PLOG line has the rate of its highest printed pressure. No other pressure counts.

A third sum, for pairs in which every direction is a plain rate, PLOG or a falloff line that meets the conditions of
chemcert.falloff, bounds the total itself at every pressure and in every mixture (BOUND_CLAIM). Each falloff line counts
with an upper bound U(T) of its rate that needs no [M]; the plain and PLOG rates count as in the first sum. The proof is
Proposition 3 of notes/falloff-pressure.md, and the tests are the seven points at its end.

Left out without a trace: directions without a rate, which are the reverse of an irreversible line and those whose rate is
proved to be 0 (see no_rate). A rate with A printed as a zero without an exponent, "0.", is not one: it adds nothing to the sum
as printed, but it is an interval within the digits, so it is named like any other. Nor is a falloff line with a printed kinf
of 0: its formula is 0/0. Nor is a reverse rate from thermo data without a Kc (collision_check.Problem.kc_fault): nothing is
proved of it, so it is left out as "anything else".
Listed apart: directions that return their reactants, which are no reactions; pairs without k_lim; and pairs of which every
direction is left out.

A + B (+M) goes to zero as P -> 0 at fixed T and composition. Its [M] is then proportional to P, or 0 at every P, and the rate
goes to zero with [M]: k = kinf Pr/(1 + Pr) Fc with Pr = k0 [M]/kinf, and Fc stays finite as Pr -> 0:
  Lindemann   Fc = 1
  TROE        Fc -> Fcent^(1/(1 + 1/0.14^2)), if Fcent(T) > 0, whether T** = 0 means a term 1 or none
  SRI         Fc -> d T^e, if a exp(-b/T) + exp(-T/c) > 0, because its power 1/(1 + log10(Pr)^2) goes to zero
The conditions on T are proved on the whole range for each line. A line for which that fails counts as "anything else".
So does a line with an auxiliary number that we cannot read, but with a reason of its own.

One thing is decided at a single temperature, the T of the item: refuted_extends, whether what is left out can only add to
the sum there (see not_negative). No class, bound or other verdict depends on it."""
import argparse
import copy
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction

from chemcert.source import InputError, Source, imports, run, say

with imports(__name__):
    from chemcert import collision_check as single
    from chemcert.balance_check import COMPATIBLE, _is_zero, ball, temperature
    from chemcert.check import Rejected, exact, require
    from chemcert.collision_check import (CHARGED, EXPLICIT, HIGH_PRESSURE, NO_LOW, NO_MASS, NO_REVERSE, NO_THERMO, NO_WEIGHT,
                                          THERMAL, TRANSPORT, ZERO, Direction, Ratio, channel, ways)
    from chemcert.falloff import Falloff, Undefined, Unreadable, values
    from chemcert.mechanism import (NOT_GAS, OTHER_RATE_FORMS, PRESSURE_KEYWORDS, _mass_action, condensed, plog_table)
    from chemcert.precision import own_precision

CLAIM = ("the sum of k over the listed channels of A + B is <= F k_lim at every T in the range and every pressure. A sum "
         "with high-pressure limits is about printed constants and not about a pressure: kinf(T) of each falloff line, "
         f"{single.REVERSE}, and each PLOG line at its highest printed pressure")
BOUND_CLAIM = ("the total k(T, P, mixture) of all channels of A + B is <= F k_lim at every T in the range, at every pressure "
               "and in every mixture. Each plain and PLOG rate counts with its value, and each falloff line with an upper "
               "bound: max(0, kinf) for LOW alone, max(0, kinf) max(1, Fcent) for TROE, max(0, kinf d) T^e max(1, B) for "
               "SRI, each divided by Kc if the rate is a reverse one from thermo data. For the printed REV rate of a "
               "falloff line no such bound is certified here, for its forward rate it is")
COMPLETE, LOW_DENSITY, INCOMPLETE, AT_HIGH_PRESSURE = (
    "complete", "complete for P -> 0", "incomplete", "with high-pressure limits")
BOUNDED = "total at every pressure"  # the class of BOUND_CLAIM; it has a list of its own in the certificate
CLASSES = (COMPLETE, LOW_DENSITY, INCOMPLETE, AT_HIGH_PRESSURE)
MEANING = {
    COMPLETE: "No direction with reactants A + B is left out, so the verdict is about their total in this file. "
              "VERIFIED holds at every pressure. REFUTED holds at the T of the item, at P if the item has a P, otherwise at "
              "every pressure.",
    LOW_DENSITY: "Only A + B (+M) with a falloff form and A + B + M (or a named collider) are left out. Both vanish as "
                 "P -> 0 at fixed T and composition. In that limit the total is the sum of the listed channels, with PLOG lines at "
                 "their lowest printed pressure. It is not the limit of a small effective [M]: that is 0 at every pressure in a "
                 "mixture whose gases all have efficiency 0, and the PLOG lines then have their rates at that pressure. VERIFIED holds for the total in that limit and says nothing about the total at any "
                 "other pressure. REFUTED is about the T of the item only. Without a P it holds at T for the total in that "
                 "limit, and for the total at every pressure if refuted_extends is true. With a P it holds at T for the "
                 "listed channels at P, and for the total at P if refuted_extends is true. It says nothing about the limit "
                 "unless P is the lowest pressure printed in these channels; then it holds in the limit.",
    INCOMPLETE: "Something else is left out. VERIFIED holds for the listed channels only, not for the total. REFUTED is about "
                "the T of the item only: at T it holds for the listed channels, and for the total if refuted_extends is "
                "true, at P if the item has a P, otherwise at every pressure.",
    AT_HIGH_PRESSURE: "The sum with the printed high-pressure rate constant kinf(T) of A + B (+M) added, "
                      f"{single.REVERSE}, and PLOG lines at their highest printed pressure (P is the highest of all). "
                      "It mixes the two: kinf need not equal the limit of the rate formula at high pressure, which is kinf "
                      "Finf under the conditions named in the assumptions, and the PLOG rate is that of a finite pressure. Both verdicts are about this sum of printed constants, not about "
                      "the total rate at any pressure. REFUTED: the sum is above F k_lim; the mechanism need not reach that "
                      "rate, whatever the excess, and in a chemically activated system, where the two-product channels vanish at high pressure, "
                      "the same collisions can be counted twice. So its cause is ambiguous. VERIFIED: the sum is not above "
                      "F k_lim; with Finf > 1 the formulas can still exceed it at high pressure.",
    BOUNDED: "No direction with reactants A + B is left out: each is a plain rate, PLOG, or A + B (+M) with LOW, TROE or "
             "SRI. The sum has an upper bound of each falloff rate that holds at every [M], for the formulas as printed "
             "and concentrations that are not negative. VERIFIED: the total is <= F k_lim at every pressure and in every "
             "mixture. UNKNOWN: the certificate shows no bound <= F k_lim, and with nodes: null it gives no "
             "bound. That refutes nothing, because no mixture need reach the bound. All numbers are taken as printed; what their rounding allows is not tested."}
FALLOFF = "falloff, vanishes as P -> 0"
COLLIDER = "third body, vanishes as P -> 0"
FALLOFF_UNKNOWN = "falloff that we read but cannot show to vanish as P -> 0"
UNREADABLE = "falloff with auxiliary data that we cannot read: "  # followed by the keyword and what is wrong
ZERO_KINF = "falloff with a printed kinf of 0"
NOT_TESTED = "falloff, but its kinf is not tested: "  # followed by the reason


def assumptions(definition, energy_unit, labelled=()):
    return [*single.assumptions(definition, energy_unit, labelled),
            "A REFUTED sum is above F k_lim at the T of its item. For the total with more channels to be above it at that T it is "
            "sufficient that every left-out rate constant is >= 0 there. It is not necessary: the excess can be larger than what a "
            "negative one takes away. refuted_extends is true only if every left-out rate constant is proved to be defined and >= 0 "
            "at the T of the item, at every pressure and in every mixture. It says nothing about the total at any other temperature, "
            "also not at the T of within_digits, which can be another one. False says that we do not prove this, not that the total "
            "is below. It is false for data that we cannot read, a rate form or pressure dependence without a formula here, a "
            "reverse rate without thermo data at T, and every sum with high-pressure limits. Every item has refuted_extends, by the "
            "same rule; it means something only for REFUTED.",
            "A + M and A (+M) are not counted as reactions of A + B, although B can be the third body M.",
            "within_digits takes all rate, thermo and transport numbers of the sum at their worst together, so it is "
            "conservative."]


# --- What a left-out direction does ---

def vanishes(r, first, last):
    """True only if the falloff rate constant of this line certainly goes to zero with [M], so with P, at every T in the range.
    Raises Unreadable if a number of its auxiliary lines cannot be read."""
    try:
        return Falloff(r, Fraction(1)).positive(first, last)  # the energy unit makes no difference here
    except Undefined:
        return False


def unreadable(mechanism):
    """What is wrong with the pressure-dependent data of each reaction that has some we cannot read."""
    found = []
    for r in mechanism.reactions:
        for key, text in zip(r.keywords, r.data):
            try:
                if key in PRESSURE_KEYWORDS:
                    values(key, text)
            except Unreadable as err:
                found.append(f"cannot read the auxiliary data of line {r.line}, {r.equation}: {err}")
    return found


def no_rate(r, kind, rate, problem):
    """True only if the rate of this direction is proved to be 0 at every T, at every pressure and in every mixture. A zero printed
    without an exponent does not prove it, because the numbers that round to it are an interval (check.ZEROS). With orders of
    its own (FORD, RORD) it is not: a negative order has no value where the concentration is 0."""
    keywords = set(r.keywords)
    if not _is_zero(rate.a, COMPATIBLE) or keywords & OTHER_RATE_FORMS or not _mass_action(r):
        return False
    if kind == THERMAL and problem.kc_fault(r):
        return False
    if kind == EXPLICIT:  # REV stands alone, also on a falloff line
        return keywords & PRESSURE_KEYWORDS <= {"LOW", "TROE", "SRI"}
    return not r.falloff and not keywords & PRESSURE_KEYWORDS


def not_negative(r, kind, rate, problem, t):
    """True only if the rate constant of this direction is proved to be defined and >= 0 at the exact temperature t, at every
    pressure and in every mixture. What we do not read or have no formula for is not proved.
    With orders of its own (FORD, RORD) a direction has no rate constant of A + B. The reader refuses negative efficiencies."""
    keywords, forms = set(r.keywords), set(r.keywords) & PRESSURE_KEYWORDS
    if keywords & OTHER_RATE_FORMS or not _mass_action(r):
        return False
    try:
        for key, text in zip(r.keywords, r.data):
            values(key, text)
    except Unreadable:
        return False
    if kind == THERMAL and problem.kc_fault(r, at=t):
        return False
    if "PLOG" in forms:
        table, _ = plog_table(r)
        return bool(forms == {"PLOG"} and table and not (r.falloff or r.reverse or r.efficiencies)
                    and all(entry.a.value > 0 for _, entries in table for entry in entries))
    if r.falloff:
        if "LOW" not in forms or not forms <= {"LOW", "TROE", "SRI"}:
            return False
        if kind == EXPLICIT:  # REV stands alone
            return rate.a.value >= 0
        try:
            falloff = Falloff(r, Fraction(1))  # the energy unit makes no difference here
        except Undefined:
            return False
        return falloff.can_be_positive and falloff.positive(t, t)
    return not forms and rate.a.value >= 0


# --- Pairs ---

@dataclass(frozen=True)
class Pair(Direction):
    """A sum over channels with the same reactants. kind is one of CLASSES."""
    left_out: tuple  # (line and f or r, equation, reason)
    left_out_rates: tuple  # (RateLine, kind, rate), in the same order

    def extends(self, problem, t):
        """Whether k > F k_lim for this sum at t proves the same for the total at t: every left-out rate constant is proved to be
        defined and >= 0 there. The sums with printed high-pressure constants say nothing about it."""
        return self.kind in (COMPLETE, LOW_DENSITY, INCOMPLETE) and all(not_negative(*rate, problem, t) for rate in self.left_out_rates)

    def pressures(self):
        """With high-pressure limits only the highest one: every PLOG line has the rate of its highest printed pressure."""
        found = super().pressures()
        return dict(list(found.items())[-1:]) if self.kind == AT_HIGH_PRESSURE else found

    def doubtful(self):
        """At one pressure nothing is interpolated, so no printed rate has to be positive."""
        return {} if self.kind == AT_HIGH_PRESSURE else super().doubtful()


def _pairs_of(left, right):
    """[(pair, whether a third body takes part)] for a direction with these reactants."""
    if any(Fraction(count).denominator != 1 for count in left.values()):
        return []
    if sum(count for name, count in left.items() if name != "M") not in (2, 3):  # before a count becomes a list of names
        return []
    molecules = sorted(name for name, count in left.items() if name != "M" for _ in range(int(count)))
    if len(molecules) == 2 and left.get("M", 0) <= 1:
        return [(tuple(molecules), "M" in left)]
    if len(molecules) != 3 or "M" in left:
        return []
    found = []
    for name in sorted(set(molecules) & set(right)):  # a species on both sides can be the collider
        rest = list(molecules)
        rest.remove(name)
        found.append((tuple(rest), True))
    return found


class Totals:
    """The sums for all pairs of a chemcert.collision_check.Problem."""

    def __init__(self, problem):
        self.problem = problem
        reasons = {(line, way): reason for line, way, _, reason in problem.excluded}
        self.not_reactions, self.no_pair, found = [], [], {}
        for r in problem.mechanism.reactions:
            for way, left, right, kind, rate in ways(r):
                name, reason = f"{r.line}{way}", reasons.get((r.line, way))
                if reason == NO_REVERSE or no_rate(r, kind, rate, problem):
                    continue
                pairs = _pairs_of(left, right)
                if not r.nu:  # the net change decides, not how the sides are written
                    if pairs:
                        self.not_reactions.append((name, r.equation))
                    continue
                if not pairs and [count for species, count in left.items() if species != "M"] != [1]:
                    self.no_pair.append((name, r.equation))
                for pair, collider in pairs:
                    entry = found.setdefault(pair, {"main": [], "high": [], "out": []})
                    if reason is None and not r.falloff:
                        entry["main"].append(channel(r, way, kind, rate))
                        continue
                    if reason is None:
                        entry["high"].append(channel(r, way, kind, rate))
                    entry["out"].append((name, r.equation, self._why(r, kind, rate, collider, reason), (r, kind, rate)))
        self.sums, self.no_limit, self.only_left_out = {}, [], []
        self.bounded, self.not_bounded = {}, []  # not_bounded: (pair, ((direction, why it has no bound), ...))
        for pair, entry in found.items():
            label, missing, out = " + ".join(pair), self._no_limit(pair), entry["out"]
            if missing:
                if entry["main"] or out:
                    self.no_limit.append((label, missing))
                continue
            self._add_bounded(label, pair, entry, reasons)
            if entry["main"]:
                self._add(label, pair, COMPLETE if not out else LOW_DENSITY
                          if all(reason in (FALLOFF, COLLIDER) for _, _, reason, _ in out) else INCOMPLETE,
                          entry["main"], out)
            elif out:
                self.only_left_out.append((label, "+".join(name for name, *_ in out)))
            if entry["high"]:
                added = {c.name for c in entry["high"]}
                self._add(label, pair, AT_HIGH_PRESSURE, entry["main"] + entry["high"],
                          [x for x in out if x[0] not in added])

    def _add_bounded(self, label, pair, entry, reasons):
        """The sum for BOUND_CLAIM, or why there is none. A pair without falloff lines has its verdict in the main sum."""
        tested = {c.name for c in entry["high"]}
        why = [(name, NOT_TESTED + reasons[int(name[:-1]), name[-1]] if reason == FALLOFF else reason)
               for name, _, reason, _ in entry["out"] if reason != FALLOFF or name not in tested]
        if why:
            self.not_bounded.append((label, why))
        elif entry["high"]:
            total = Pair(label, pair, BOUNDED, tuple(entry["main"] + entry["high"]), (), ())
            self.bounded[total.name] = total

    def _add(self, label, pair, kind, channels, out):
        total = Pair(label, pair, kind, tuple(channels), tuple(x[:3] for x in out), tuple(x[3] for x in out))
        self.sums[total.name] = total

    def _why(self, r, kind, rate, collider, reason):
        """Why a direction is not in the main sum. reason: why it is not tested alone, or None."""
        keywords = set(r.keywords)
        if not _mass_action(r) or keywords & OTHER_RATE_FORMS:
            return reason
        fault = self.problem.kc_fault(r) if kind == THERMAL else None  # then there is no rate constant that could vanish
        if collider and not r.falloff and not keywords & PRESSURE_KEYWORDS:
            return fault or COLLIDER
        if reason == NO_LOW:
            return reason
        if reason == ZERO or reason is None and kind != EXPLICIT and rate.a.value == 0:
            return ZERO_KINF
        if not collider and r.falloff and not keywords - {"LOW", "TROE", "SRI"}:
            try:
                shown = vanishes(r, self.problem.first, self.problem.last)
            except Unreadable as err:
                return f"{UNREADABLE}{err}"
            if fault:
                return fault
            return FALLOFF if shown and kind != EXPLICIT else FALLOFF_UNKNOWN
        return reason or HIGH_PRESSURE

    def _no_limit(self, pair):
        """Why this pair has no k_lim, or None."""
        for name in pair:
            if name not in self.problem.thermo.species:
                return NO_THERMO
            if condensed([name], self.problem.thermo):
                return NOT_GAS
            if self.problem.thermo.species[name].composition.get("E"):
                return CHARGED
            mass = self.problem.mass(name)
            if mass is None:
                return NO_WEIGHT
            if mass <= 0:
                return NO_MASS
            missing = self.problem.transport.find(name)[1]
            if missing:
                return TRANSPORT + missing
        return None

    def apart(self):
        """What is in no sum, as the certificate must repeat it."""
        return {**{key: [list(x) for x in getattr(self, key)]
                   for key in ("no_limit", "only_left_out", "not_reactions", "no_pair")},
                "not_bounded": [[label, [list(x) for x in why]] for label, why in self.not_bounded]}


class Ceiling(Ratio):
    """The sum of BOUND_CLAIM over k_lim: a Ratio in which each falloff line has its upper bound over all [M]."""

    def __init__(self, pair, problem):
        super().__init__(pair, problem)
        lines = {str(r.line): r for r in problem.mechanism.reactions if r.falloff}
        self.falloff = {c.name: Falloff(lines[c.name[:-1]], problem.kelvin) for c in pair.channels if c.name[:-1] in lines}

    def terms(self, a, b):
        found = []
        for c, term in zip(self.direction.channels, super().terms(a, b)):
            if c.name in self.falloff:
                factor, power = self.falloff[c.name].ceiling(a, b)
                term = copy.copy(term)
                term.a, term.q = term.a * factor, term.q + ball(power)
            found.append(term)
        return found


def left_out(pair):
    return [list(x) for x in pair.left_out]


# --- Verification ---

def verify(item, pair, problem, factors):
    """Raise Rejected unless the item says what is left out and proves its bounds and verdicts."""
    require(item["left_out"] == left_out(pair), "the left-out directions are not the ones of the file")
    single.verify(item, pair, problem, factors)  # also that T is an exact number in the range
    require(item["refuted_extends"] is pair.extends(problem, temperature(item["T"])), "wrong refuted_extends at the T of the item")


def verify_bounded(item, pair, problem, factors):
    """Raise Rejected unless the item proves its upper bound of the total and its verdicts follow from it."""
    keys = {"channels", "direction", "class", "high", "nodes", "verdicts"}
    require(set(item) == (keys | {"positive", "not_positive"} if pair.plog() else keys), "not the entries of its class")
    require(item["direction"] == pair.label and item["class"] == pair.kind, "wrong pair or class")
    high = None if item["high"] is None else exact(item["high"], "high")
    require(high is None or high > 0, "the upper bound is not positive")
    if pair.plog():
        single.verify_slices(item, pair, problem, high, Ceiling)
    else:
        single.check_bound(item["nodes"], problem, Ceiling(pair, problem), high)
    require(item["verdicts"] == {str(f): "VERIFIED" if high is not None and high <= f else "UNKNOWN" for f in factors},
            "the verdicts do not follow from the bound")


@own_precision()
def check_file(certificate_path, *paths):
    """Return (accepted items, list of problems, Totals or None). paths: reactions, thermo, transport."""
    accepted, _, problems, totals = check_all(certificate_path, *paths)
    return accepted, problems, totals


@own_precision()
def check_all(certificate_path, *paths):
    """Return (accepted items, accepted items of BOUND_CLAIM, list of problems, Totals or None)."""
    try:
        cert = single.read_certificate(certificate_path)
        problem, factors = single.check_header(cert, paths, CLAIM, assumptions)
        require(cert["meaning"] == MEANING, "the meaning of the classes is not the one used")
        require(cert["bound_claim"] == BOUND_CLAIM, "unknown claim about the total at every pressure")
        totals, items, bounds = Totals(problem), single.by_channels(cert["items"]), single.by_channels(cert["bounded"])
        require(cert["apart"] == totals.apart(), "the lists of what is in no sum are not those of the files")
    except InputError:  # the certificate is for this file, and the file cannot be used: exit code 2, see chemcert.source.run
        raise
    except (Rejected, *single.MALFORMED) as err:
        return [], [], [f"certificate: {type(err).__name__}: {err}"], None
    accepted, problems = single.check_items(items, totals.sums, problem, factors, verify)
    bounded, more = single.check_items(bounds, totals.bounded, problem, factors, verify_bounded)
    return accepted, bounded, problems + [f"{BOUNDED}: {text}" for text in more], totals


def input_lines(totals):
    """What was read, how the pairs divide into classes, and what is in no sum."""
    lines = single.reader_lines(totals.problem)
    lines += [f"Reader: {text}" for text in unreadable(totals.problem.mechanism)]
    main = [pair for pair in totals.sums.values() if pair.kind != AT_HIGH_PRESSURE]
    kinds = Counter(pair.kind for pair in main)
    lines.append(f"{len(main)} pairs of reactants with a sum:")
    lines += [f"  {kinds[kind]:5d}  {kind}" for kind in CLASSES[:3]]
    lines.append("Left out of these sums (a named collider can be left out of two pairs):")
    lines += [f"  {count:5d}  {reason}" for reason, count in Counter(
        reason for pair in main for *_, reason in pair.left_out).most_common()]
    lines.append(f"{len(totals.sums) - len(main)} second sums {AT_HIGH_PRESSURE}")
    lines.append(f"{len(totals.bounded)} third sums, {BOUNDED}")
    lines.append(f"{len(totals.not_bounded)} pairs with a channel for which no bound at every pressure is certified here, so "
                 "without a third sum:")
    lines += [f"  {count:5d}  {reason}" for reason, count in Counter(
        reason for _, why in totals.not_bounded for reason in dict.fromkeys(x for _, x in why)).most_common()]
    lines.append(f"{len(totals.only_left_out)} pairs without a main sum, because every direction is left out")
    lines.append(f"{len(totals.no_limit)} pairs without k_lim, so without a verdict:")
    lines += [f"  {count:5d}  {reason}" for reason, count in Counter(x for _, x in totals.no_limit).most_common()]
    for title, found in (("directions return their reactants and are not reactions", totals.not_reactions),
                         ("directions with several reactants belong to no pair", totals.no_pair)):
        lines.append(f"{len(found)} {title}")
        lines += [f"  {name}: {equation}" for name, equation in found]
    return lines


def refuted_lines(items, totals):
    """For each REFUTED sum: where, whether that holds for the total too, and every line that is left out. For checked items."""
    lines = []
    for item in items:
        factors = [f for f, v in item["verdicts"].items() if v == "REFUTED"]
        if not factors:
            continue
        pressure = totals.sums["+".join(item["channels"])].plog() and item["P"]
        there = "at this P" if pressure else "at every pressure"
        if item["class"] == AT_HIGH_PRESSURE:
            scope = "about the sum of these printed constants, not about the total"
        elif item["class"] == COMPLETE:
            scope = f"nothing is left out, so it holds for the total, {there}"
        elif item["refuted_extends"]:
            scope = f"at this T it extends to the total, {there}"
        else:
            scope = f"not shown for the total {there}, because a left-out rate is not proved to be defined and >= 0 at this T"
        lines.append(f"REFUTED at F = {', '.join(factors)}: {item['direction']} [{item['class']}], {single.plain(item['T'])} K"
                     + (f", {pressure} atm" if pressure else "") + f": {scope}")
        lines += [f"  left out  {name}: {equation} ({reason})" for name, equation, reason in item["left_out"]]
    return lines


def meaning_lines():
    return ["What a verdict means:", *(f"  {kind}: {text}" for kind, text in MEANING.items())]


@own_precision()
def main():
    parser = argparse.ArgumentParser(description="Check a certificate on all reactions of A + B together.")
    for name in ("certificate", "reactions", "thermo", "transport"):
        parser.add_argument(name, type=Source.read)
    args = parser.parse_args()
    accepted, bounded, problems, totals = check_all(args.certificate, args.reactions, args.thermo, args.transport)
    for text in problems:
        say(f"REJECTED {text}")
    if not problems:
        say(*single.basis_lines(single.read_certificate(args.certificate), totals.problem, assumptions), *input_lines(totals),
            *single.count_lines(accepted + bounded, (*CLASSES, BOUNDED)), *refuted_lines(accepted, totals), *meaning_lines())
    say(single.outcome(problems))
    return 1 if problems else 0


if __name__ == "__main__":
    run(main)
