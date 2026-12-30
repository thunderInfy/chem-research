"""The --total mode of python -m chemcert collision: all reactions of A + B together against the collision limit.

Builds the certificate for chemcert.collision_total_check and prints which pairs exceed F k_lim only as a sum. Not part of
the trusted base."""
from fractions import Fraction

from chemcert import collision_total_check as check
from chemcert.balance_check import ball, log_ball
from chemcert.collision_check import Ratio, columns, count_lines, plain
from chemcert.collision_search import certify, enclose, peak, rounded_down, segments, signs, tolerance_at
from chemcert.outward import above, below
from chemcert.source import say


def certify_total(pair, problem, factors):
    item = certify(pair, problem, factors)
    return {**item, "left_out": check.left_out(pair), "refuted_extends": pair.extends(problem, Fraction(item["T"]))}


def certify_bounded(pair, problem, factors):
    """The item for the total of a pair with falloff lines at every pressure."""
    doubtful = pair.doubtful()
    positive, not_positive = signs(doubtful, problem)
    high, nodes = None, None
    if set(positive) == set(doubtful):
        ratios = {text: check.Ceiling(d, problem) for text, (d, _) in pair.slices().items()}
        parts = segments(next(iter(ratios.values())), problem.first, problem.last)
        found = [Fraction(rounded_down(best[0])) for best in (peak(ratio.at, parts) for ratio in ratios.values()) if best]
        high, nodes = (enclose(ratios, parts, max(found), tolerance_at(max(found), factors), factors, pair.name) if found else
                       enclose(ratios, parts, min(factors) / 2, Fraction(1), (), pair.name))
    item = {"channels": [c.name for c in pair.channels], "direction": pair.label, "class": pair.kind, "high": high,
            "nodes": nodes, "verdicts": {str(f): "VERIFIED" if high and Fraction(high) <= f else "UNKNOWN" for f in factors}}
    if pair.plog():
        return {**item, "positive": positive, "not_positive": not_positive}
    return {**item, "nodes": nodes[None]}


def certificate(totals, factors):
    """The certificate for all pairs, without the hashes of the input files."""
    problem = totals.problem
    return {"claim": check.CLAIM, "range": [str(problem.first), str(problem.last)], "factors": [str(f) for f in factors],
            "definition": problem.definition, "meaning": check.MEANING,
            "assumptions": check.assumptions(problem.definition, problem.mechanism.energy_unit, problem.labelled),
            "apart": totals.apart(),
            "items": [certify_total(pair, problem, factors) for pair in totals.sums.values()],
            "bound_claim": check.BOUND_CLAIM,
            "bounded": [certify_bounded(pair, problem, factors) for pair in totals.bounded.values()]}


def shares(pair, problem, t, pressure=None):
    """[(channel name, its k/k_lim at t)], the largest first. pressure: a printed one, if there are PLOG lines."""
    at, _ = pair.slices()[pressure]
    ratio, point, log_t, found = Ratio(at, problem), ball(t), log_ball(t), {}
    limit = ratio.limit.log(point, log_t)
    for c, term in zip(at.channels, ratio.terms(t, t)):  # a PLOG line can have several rates at one pressure
        found[c.name] = found.get(c.name, 0) + float(term.a * (term.exponent(point, log_t) - limit).exp())
    return sorted(found.items(), key=lambda x: -x[1])


def only_in_total(items, problem, factors):
    """{F: [(item, [items of its single directions])]} for the REFUTED sums none of whose directions is REFUTED at that F.
    A direction is the sum of the lines with the same products, as without --total. One with PLOG lines counts at every
    pressure, also if the sum has the printed kinf of falloff lines."""
    where = {c.name: direction for direction in problem.directions.values() for c in direction.channels}
    found, known = {str(f): [] for f in factors}, {}
    for item in items:
        refuted = [f for f, v in item["verdicts"].items() if v == "REFUTED"]
        directions = {where[name].name: where[name] for name in item["channels"]}
        if not refuted or len(directions) == 1:
            continue
        for name, direction in directions.items():
            if name not in known:
                known[name] = certify(direction, problem, factors)
        for f in refuted:
            if not any(known[name]["verdicts"][f] == "REFUTED" for name in directions):
                found[f].append((item, [known[name] for name in directions]))
    return found


def print_only_in_total(found, totals, top):
    equations = {r.line: r.equation for r in totals.problem.mechanism.reactions}
    for high, title in ((False, "main sums"), (True, f"second sums {check.AT_HIGH_PRESSURE}")):
        say("", f"REFUTED as a sum although no single direction is, {title} (k/k_lim of each line to 4 digits):")
        for f, pairs in found.items():
            pairs = sorted((p for p in pairs if (p[0]["class"] == check.AT_HIGH_PRESSURE) == high),
                           key=lambda p: -Fraction(p[0]["low"]))
            say(f"  F = {f}: {len(pairs)}")
            for item, singles in pairs[:top]:
                largest = None if any(s["high"] is None for s in singles) else max(Fraction(s["high"]) for s in singles)
                where = f"{plain(item['T'])} K" + (f", {item['P']} atm" if "P" in item else "")
                unknown = sum(s["verdicts"][f] == "UNKNOWN" for s in singles)
                say(f"    {item['direction']} [{item['class']}]: at least {below(item['low'], '.5g')} at "
                      f"{where}, within digits {below(item['within_digits']['low'], '.4g')}; "
                      + (f"no single direction above {above(largest, '.4g')}" if largest else
                         "a single direction has no upper bound") + (f", {unknown} UNKNOWN" if unknown else ""))
                pair = totals.sums["+".join(item["channels"])]
                for name, value in shares(pair, totals.problem, Fraction(item["T"]), item.get("P")):
                    say(f"      {value:9.4g}  {name}: {equations[int(name[:-1])]}")
                for name, equation, reason in item["left_out"]:
                    say(f"       left out  {name}: {equation} ({reason})")
            if len(pairs) > top:
                say(f"    and {len(pairs) - top} more; --top lists more")


def print_report(items, bounded, totals, factors, top, print_missed):
    say("", *count_lines(items + bounded, (*check.CLASSES, check.BOUNDED)))
    say("", *check.meaning_lines(), "")
    for item in items:
        for f, v in item["verdicts"].items():
            if v == "UNKNOWN":
                say(f"UNKNOWN at F = {f}: {item['direction']} [{item['class']}]: "
                      + (f"the largest ratio lies between {item['low']} and {item['high']}" if item["high"] else
                         "not every printed PLOG rate is shown to be positive, so the sum has no upper bound"))
    for item in bounded:
        for f, v in item["verdicts"].items():
            if v == "UNKNOWN":
                say(f"UNKNOWN at F = {f}: {item['direction']} [{item['class']}]: "
                      + (f"our upper bound is {above(item['high'], '.5g')}, which refutes nothing" if item["high"] else
                         "not every printed PLOG rate is shown to be positive, so the sum has no upper bound"))
    main = [item for item in items if item["class"] != check.AT_HIGH_PRESSURE]
    fixed = [i["direction"] for i in main if "REFUTED" in i["verdicts"].values() and not i["refuted_extends"]]
    say(f"{len(fixed)} REFUTED main sums do not extend to the total at the T of the item, because a left-out rate is not "
          "proved to be defined and >= 0 there" + (f": {', '.join(fixed)}" if fixed else ""))
    if main:
        print_missed(main, totals.problem, totals.sums)  # names a sum by its channels
    say("", f"Largest main sums over k_lim ({min(top, len(main))} of {len(main)}):")
    rows = [("at least", "at most", "T/K", "P/atm", "channels", "class", "pair")]
    for i in sorted(main, key=lambda i: -Fraction(i["low"]))[:top]:
        rows.append((below(i["low"], ".5g"), above(i["high"], ".5g") if i["high"] else "-",
                     plain(i["T"]), i.get("P", "-"), str(len(i["channels"])), i["class"], i["direction"]))
    say(*("  " + line for line in columns(rows)))
    print_only_in_total(only_in_total(items, totals.problem, factors), totals, top)
