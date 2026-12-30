"""Checker for certificates on all reactions of A + B together. Never imports the search code.

Usage: python -m chemcert.collision_total_check CERTIFICATE.json REACTIONS THERMO TRANSPORT

Trusted base: this file and that of chemcert.collision_check, which defines k_lim and proves the bounds.

A pair is two reactant molecules {A, B}, in any order. Its sum has every direction with these reactants that
chemcert.collision_check tests, whatever the products, once per line and direction, but no high-pressure limits. What the
sum leaves out decides its class; see MEANING. A second sum, for pairs with A + B (+M), adds the printed kinf(T) of these
lines, in reverse the printed REV rate if there is one, otherwise kinf/Kc.

The first sum is bounded at every pressure, by the argument of chemcert.collision_check applied to all pressures printed
in any of its PLOG lines. At the lowest of these it has its value for P -> 0. The second sum belongs to no pressure: the
printed kinf is not the limit of the falloff formula, which is kinf Finf (see collision_check.KINF), and each
PLOG line has the rate of its highest printed pressure. No other pressure counts.

Left out without a trace: directions without a rate (irreversible, or A = 0). Listed apart: directions that return
their reactants, which are no reactions; pairs without k_lim; and pairs of which every direction is left out.

A + B (+M) goes to zero with [M] because k = kinf Pr/(1 + Pr) Fc with Pr = k0 [M]/kinf and Fc stays finite as Pr -> 0:
  Lindemann   Fc = 1
  TROE        Fc -> Fcent^(1/(1 + 1/0.14^2)), if Fcent(T) > 0, whether T** = 0 means a term 1 or none
  SRI         Fc -> d T^e, if a exp(-b/T) + exp(-T/c) > 0, because its power 1/(1 + log10(Pr)^2) goes to zero
The conditions on T are proved on the whole range for each line. A line for which that fails counts as "anything else".
So does a line with an auxiliary number that we cannot read, but with a reason of its own."""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction

from chemcert.source import Source, imports, run

with imports(__name__):
    from flint import arb

    from chemcert import collision_check as single
    from chemcert.balance_check import ball
    from chemcert.check import Rejected, require
    from chemcert.collision_check import (CHARGED, EXPLICIT, HIGH_PRESSURE, NO_LOW, NO_REVERSE, NO_THERMO, NO_WEIGHT,
                                          TRANSPORT, ZERO, Direction, channel, ways)
    from chemcert.mechanism import (NOT_GAS, OTHER_RATE_FORMS, PRESSURE_KEYWORDS, _mass_action, blank_phase_lines, condensed,
                                    parse_rate_number)

CLAIM = ("the sum of k over the listed channels of A + B is <= F k_lim at every T in the range and every pressure. A sum "
         "with high-pressure limits is about printed constants and not about a pressure: kinf(T) of each falloff line, "
         f"{single.REVERSE}, and each PLOG line at its highest printed pressure")
COMPLETE, LOW_DENSITY, INCOMPLETE, AT_HIGH_PRESSURE = (
    "complete", "complete for [M] -> 0", "incomplete", "with high-pressure limits")
CLASSES = (COMPLETE, LOW_DENSITY, INCOMPLETE, AT_HIGH_PRESSURE)
MEANING = {
    COMPLETE: "No direction with reactants A + B is left out, so the verdict is about their total in this file. "
              "VERIFIED holds at every pressure. REFUTED holds at P if the item has a P, otherwise at every pressure.",
    LOW_DENSITY: "Only A + B (+M) with a falloff form and A + B + M (or a named collider) are left out. Both vanish as "
                 "[M] -> 0. In that limit the total is the sum of the listed channels, with PLOG lines at their lowest "
                 "printed pressure. VERIFIED holds for the total in that limit and says nothing about the total at any "
                 "other pressure. REFUTED without a P holds for the total in that limit, and at every pressure if "
                 "refuted_extends is true. REFUTED with a P holds for the listed channels at P, and for the total at P if "
                 "refuted_extends is true. It says nothing about the limit unless P is the lowest pressure printed in "
                 "these channels; then it holds in the limit.",
    INCOMPLETE: "Something else is left out. VERIFIED holds for the listed channels only, not for the total. REFUTED holds "
                "for the total if refuted_extends is true, at P if the item has a P, otherwise at every pressure.",
    AT_HIGH_PRESSURE: "The sum with the printed high-pressure rate constant kinf(T) of A + B (+M) added, "
                      f"{single.REVERSE}, and PLOG lines at their highest printed pressure (P is the highest of all). "
                      "It mixes the two: kinf is not the value of the rate formula at infinite pressure, which is kinf Finf, and the PLOG "
                      "rate is that of a finite pressure. Both verdicts are about this sum of printed constants, not about "
                      "the total rate at any pressure. REFUTED: the sum is above F k_lim; the mechanism need not reach that "
                      "rate, and in a chemically activated system, where the two-product channels vanish at high pressure, "
                      "the same collisions can be counted twice. So its cause is ambiguous. VERIFIED: the sum is not above "
                      "F k_lim; with Finf > 1 the formulas can still exceed it at high pressure."}
FALLOFF = "falloff, vanishes as [M] -> 0"
COLLIDER = "third body, vanishes as [M] -> 0"
FALLOFF_UNKNOWN = "falloff that we read but cannot show to vanish as [M] -> 0"
UNREADABLE = "falloff with auxiliary data that we cannot read: "  # followed by the keyword and what is wrong
COUNTS = {"LOW": (3,), "HIGH": (3,), "PLOG": (4,), "TROE": (3, 4), "SRI": (3, 5)}  # how many numbers a keyword takes


def assumptions(definition, energy_unit, labelled=()):
    return [*single.assumptions(definition, energy_unit, labelled),
            "A REFUTED sum extends to a total with more channels only if every left-out rate constant is >= 0. "
            "refuted_extends is true if no printed A of a left-out direction is negative (nor d of SRI) and all are of a "
            "kind that we read, without an unreadable number.",
            "A + M and A (+M) are not counted as reactions of A + B, although B can be the third body M.",
            "within_digits takes all rate, thermo and transport numbers of the sum at their worst together, so it is "
            "conservative."]


# --- What a left-out direction does ---

class Unreadable(ValueError):
    """The numbers of an auxiliary line cannot be read. The text names the keyword and the token."""


def _values(key, text):
    """The numbers between the slashes after this keyword, separated by blanks and by nothing else."""
    values = []
    for token in text.split():
        try:
            values.append(parse_rate_number(token).value)
        except ValueError as err:
            raise Unreadable(f"{key}, {err}") from None
    if key in COUNTS and len(values) not in COUNTS[key]:
        raise Unreadable(f"{key}, expected {' or '.join(map(str, COUNTS[key]))} numbers, found {len(values)}")
    return values


def _positive(function, a, b, depth=30):
    """True only if the function, evaluated on balls, is certainly positive on [a, b]."""
    if function(ball(a).union(ball(b))) > 0:
        return True
    middle = (a + b) / 2
    return depth > 0 and bool(function(ball(middle)) > 0) and all(
        _positive(function, *half, depth - 1) for half in ((a, middle), (middle, b)))


def vanishes(r, first, last):
    """True only if the falloff rate constant of this line certainly goes to zero with [M] at every T in the range.
    Raises Unreadable if a number of its auxiliary lines cannot be read."""
    data = {key: _values(key, text) for key, text in zip(r.keywords, r.data)}
    if len(data) != len(r.keywords) or "LOW" not in data or len(data) > 2 or not set(data) <= {"LOW", "TROE", "SRI"}:
        return False
    if data["LOW"][0] * r.forward.a.value <= 0:
        return False
    try:
        if "TROE" in data:
            a, t3, t1, *t2 = data["TROE"]
            t2 = [x for x in t2 if x]  # T** = 0: a term exp(0) = 1, or none, as programs read it. None is the harder case
            left, middle, rates = ball(1 - a), ball(a), (ball(1 / t3), ball(1 / t1))
            return _positive(lambda t: left * (-t * rates[0]).exp() + middle * (-t * rates[1]).exp()
                             + sum(((-ball(x) / t).exp() for x in t2), arb(0)), first, last)
        if "SRI" in data:
            a, b, c, *_ = data["SRI"]
            a, b, rate = ball(a), ball(b), ball(1 / c)
            return _positive(lambda t: a * (-b / t).exp() + (-t * rate).exp(), first, last)
    except ZeroDivisionError:  # T3, T1 or c is 0: the numbers are read, but the form is not defined
        return False
    return True


def unreadable(mechanism):
    """What is wrong with the pressure-dependent data of each reaction that has some we cannot read."""
    found = []
    for r in mechanism.reactions:
        for key, text in zip(r.keywords, r.data):
            try:
                if key in PRESSURE_KEYWORDS:
                    _values(key, text)
            except Unreadable as err:
                found.append(f"cannot read the auxiliary data of line {r.line}, {r.equation}: {err}")
    return found


def not_negative(r, rate):
    """True only if every auxiliary number is read and none that sets the sign of this rate constant is negative."""
    if set(r.keywords) & OTHER_RATE_FORMS or rate.a.value < 0:
        return False
    try:
        for key, text in zip(r.keywords, r.data):
            values = _values(key, text)
            place = {"LOW": 0, "HIGH": 0, "PLOG": 1, "SRI": 3}.get(key)  # of A, or of d in SRI
            if place is not None and any(value < 0 for value in values[place:place + 1]):
                return False
    except Unreadable:
        return False
    return True


# --- Pairs ---

@dataclass(frozen=True)
class Pair(Direction):
    """A sum over channels with the same reactants. kind is one of CLASSES."""
    left_out: tuple  # (line and f or r, equation, reason)
    extends: bool  # whether no left-out rate constant can be negative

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
                if reason in (NO_REVERSE, ZERO) or rate.a.value == 0 and not r.keywords:
                    continue
                pairs = _pairs_of(left, right)
                if left == right:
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
                    entry["out"].append((name, r.equation, self._why(r, kind, collider, reason), not_negative(r, rate)))
        self.sums, self.no_limit, self.only_left_out = {}, [], []
        for pair, entry in found.items():
            label, missing, out = " + ".join(pair), self._no_limit(pair), entry["out"]
            if missing:
                self.no_limit.append((label, missing))
                continue
            if entry["main"]:
                self._add(label, pair, COMPLETE if not out else LOW_DENSITY
                          if all(reason in (FALLOFF, COLLIDER) for _, _, reason, _ in out) else INCOMPLETE,
                          entry["main"], out)
            else:
                self.only_left_out.append((label, "+".join(name for name, *_ in out)))
            if entry["high"]:
                added = {c.name for c in entry["high"]}
                self._add(label, pair, AT_HIGH_PRESSURE, entry["main"] + entry["high"],
                          [x for x in out if x[0] not in added])

    def _add(self, label, pair, kind, channels, out):
        extends = kind != AT_HIGH_PRESSURE and all(sign for *_, sign in out)
        total = Pair(label, pair, kind, tuple(channels), tuple(x[:3] for x in out), extends)
        self.sums[total.name] = total

    def _why(self, r, kind, collider, reason):
        """Why a direction is not in the main sum. reason: why it is not tested alone, or None."""
        keywords = set(r.keywords)
        if not _mass_action(r) or keywords & OTHER_RATE_FORMS:
            return reason
        if collider and not r.falloff and not keywords & PRESSURE_KEYWORDS:
            return COLLIDER
        if reason == NO_LOW:
            return reason
        if not collider and r.falloff and not keywords - {"LOW", "TROE", "SRI"}:
            try:
                shown = vanishes(r, self.problem.first, self.problem.last)
            except Unreadable as err:
                return f"{UNREADABLE}{err}"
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
            if self.problem.mass(name) is None:
                return NO_WEIGHT
            missing = self.problem.transport.find(name)[1]
            if missing:
                return TRANSPORT + missing
        return None

    def apart(self):
        """What is in no sum, as the certificate must repeat it."""
        return {key: [list(x) for x in getattr(self, key)]
                for key in ("no_limit", "only_left_out", "not_reactions", "no_pair")}


def left_out(pair):
    return [list(x) for x in pair.left_out]


# --- Verification ---

def verify(item, pair, problem, factors):
    """Raise Rejected unless the item says what is left out and proves its bounds and verdicts."""
    require(item["left_out"] == left_out(pair), "the left-out directions are not the ones of the file")
    require(item["refuted_extends"] is pair.extends, "wrong refuted_extends")
    single.verify(item, pair, problem, factors)


def check_file(certificate_path, *paths):
    """Return (accepted items, list of problems, Totals or None). paths: reactions, thermo, transport."""
    try:
        cert = single.read_certificate(certificate_path)
        problem, factors = single.check_header(cert, paths, CLAIM, assumptions)
        require(cert["meaning"] == MEANING, "the meaning of the classes is not the one used")
        totals, items = Totals(problem), single.by_channels(cert["items"])
        require(cert["apart"] == totals.apart(), "the lists of what is in no sum are not those of the files")
    except (Rejected, *single.MALFORMED) as err:
        return [], [f"certificate: {type(err).__name__}: {err}"], None
    return *single.check_items(items, totals.sums, problem, factors, verify), totals


def input_lines(totals):
    """What was read, how the pairs divide into classes, and what is in no sum."""
    parts = totals.problem.mechanism, totals.problem.thermo, totals.problem.transport
    lines = blank_phase_lines(*parts[:2]) + [f"Reader: {remark}" for part in parts for remark in part.remarks]
    lines += [f"Reader: {text}" for text in unreadable(totals.problem.mechanism)]
    main = [pair for pair in totals.sums.values() if pair.kind != AT_HIGH_PRESSURE]
    kinds = Counter(pair.kind for pair in main)
    lines.append(f"{len(main)} pairs of reactants with a sum:")
    lines += [f"  {kinds[kind]:5d}  {kind}" for kind in CLASSES[:3]]
    lines.append("Left out of these sums (a named collider can be left out of two pairs):")
    lines += [f"  {count:5d}  {reason}" for reason, count in Counter(
        reason for pair in main for *_, reason in pair.left_out).most_common()]
    lines.append(f"{len(totals.sums) - len(main)} second sums {AT_HIGH_PRESSURE}")
    lines.append(f"{len(totals.only_left_out)} pairs without a main sum, because every direction is left out")
    lines.append(f"{len(totals.no_limit)} pairs without k_lim, so without a verdict:")
    lines += [f"  {count:5d}  {reason}" for reason, count in Counter(x for _, x in totals.no_limit).most_common()]
    for title, found in (("directions return their reactants and are not reactions", totals.not_reactions),
                         ("directions with several reactants belong to no pair", totals.no_pair)):
        lines.append(f"{len(found)} {title}")
        lines += [f"  {name}: {equation}" for name, equation in found]
    return lines


def meaning_lines():
    return ["What a verdict means:", *(f"  {kind}: {text}" for kind, text in MEANING.items())]


def main():
    parser = argparse.ArgumentParser(description="Check a certificate on all reactions of A + B together.")
    for name in ("certificate", "reactions", "thermo", "transport"):
        parser.add_argument(name, type=Source.read)
    args = parser.parse_args()
    accepted, problems, totals = check_file(args.certificate, args.reactions, args.thermo, args.transport)
    for text in problems:
        print("REJECTED", text)
    if totals:
        factors = [Fraction(x) for x in single.read_certificate(args.certificate)["factors"]]
        print("\n".join([*single.basis_lines(totals.problem, factors, assumptions), *input_lines(totals),
                         *single.count_lines(accepted, CLASSES), *meaning_lines()]))
    print("OK: every certificate checks" if not problems else f"FAILED: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    run(main)
