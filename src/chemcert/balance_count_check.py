"""Checker for count certificates: how many entries break detailed balance. Never imports the search code.

Usage: python -m chemcert.balance_count_check CERTIFICATES.json REACTIONS THERMO

Trusted base: this file, chemcert.precision and that of chemcert.balance_check, which also defines L_r, ln Kc_r and the two modes.

  N(T, F) = the smallest number of entries to leave out so that some g bring all others within F at T.

Lower bound: cycles C (sum_r c_r nu_r = 0) with |sum c_r L_r| > ln F sum |c_r|, and weights y_C >= 0 such that the
cycles through any one entry have total weight at most 1. Let S be a set that can be left out. Around a cycle that
misses S, |sum c_r L_r| = |sum c_r (L_r - ln Kc_r)| <= ln F sum |c_r|, so every one of these cycles meets S, and
sum_C y_C <= sum_C y_C |S and C| = sum_(r in S) sum_(C through r) y_C <= |S|. So N >= sum_C y_C, rounded up.
In the "compatible" mode the same holds for every choice of L_r within the printed digits.

Upper bound: a list of entries and g_k that bring every entry outside the list within F."""
import argparse
from fractions import Fraction
from math import ceil

from chemcert.source import Source, imports, run, say

with imports(__name__):
    from chemcert.balance_check import (AT, CLAIMS, COMPATIBLE, PRINTED, assumptions, ball, input_lines, log_ball, open_files,
                                        read_cycle, require_same_reading, temperature)
    from chemcert.check import Rejected, exact, listed, require
    from chemcert.precision import own_precision

FEWEST = "fewest entries to leave out so that kf/kr of all others is within F of some thermodynamic data at T"
COUNT_CLAIMS = {f"{FEWEST}, {mode}": mode for mode in (PRINTED, COMPATIBLE)}


def count_assumptions(claim, energy_unit):
    (same,) = (known for known, value in CLAIMS.items() if value == (AT, COUNT_CLAIMS[claim]))
    return assumptions(same, energy_unit)


def violates(problem, mode, cycle, factor, t):
    """True only if the cycle {entry index: c} certainly cannot have all its entries within F."""
    value = problem.cycle_form(cycle, mode).at(t)
    return value is not None and bool(value > ball(sum(map(abs, cycle.values()), Fraction(0))) * log_ball(factor))


def outside(problem, mode, g, factor, t):
    """Indices of the entries that are not certainly within F of the ln Kc of g, in the order of problem.species."""
    potential, limit, found = dict(zip(problem.species, g)), log_ball(factor), set()
    for i, (entry, forms) in enumerate(zip(problem.entries, problem.ends[mode])):
        low, high = (form.at(t) for form in forms)
        ln_kc = ball(-sum((nu * potential[name] for name, nu in entry.nu.items()), Fraction(0)))
        if low is None or high is None or not (low - ln_kc <= limit and ln_kc - high <= limit):
            found.add(i)
    return found


def verify(cert, problem):
    """Raise Rejected unless the certificate proves lower <= N(T, F) <= upper."""
    require(cert["claim"] in COUNT_CLAIMS, "unknown claim")
    mode = COUNT_CLAIMS[cert["claim"]]
    require(cert["assumptions"] == count_assumptions(cert["claim"], problem.mechanism.energy_unit),
            "the assumptions are not the ones used")
    require(problem.entries, "there is no reaction to test")
    t, factor, witness = temperature(cert["T"]), exact(cert["factor"], "the factor"), cert["witness"]
    require(factor >= 1, "the factor must be at least 1")

    total, used = Fraction(0), {}
    for item in listed(witness["cycles"], "the cycles"):
        require(isinstance(item["weight"], str), "weights must be strings")
        weight, cycle = exact(item["weight"], "a weight"), read_cycle(problem, item["cycle"])
        require(weight >= 0, "a weight is negative")
        require(all(cycle.values()), "a coefficient is zero")
        require(violates(problem, mode, cycle, factor, t), "could not certify that a cycle violates the factor")
        total += weight
        for i in cycle:
            used[i] = used.get(i, 0) + weight
    require(all(weight <= 1 for weight in used.values()), "the weights on one entry add up to more than 1")
    require(type(cert["lower"]) is int and cert["lower"] == ceil(total), "the lower bound is not the sum of the weights")

    names, g = listed(witness["left_out"], "left_out"), [exact(x, "g") for x in listed(witness["g"], "g")]
    require(all(name in problem.index for name in names), "the list names an entry that is not tested")
    require(len(set(names)) == len(names), "the list names an entry twice")
    require(type(cert["upper"]) is int and cert["upper"] == len(names), "the upper bound is not the length of the list")
    require(len(g) == len(problem.species), "bad potentials")
    missed = outside(problem, mode, g, factor, t) - {problem.index[name] for name in names}
    require(not missed, f"could not certify that {len(missed)} entries outside the list are within the factor")


@own_precision()
def check_file(certificates_path, reactions_path, thermo_path, test=None):
    """Return (accepted certificates, list of problems, Problem or None). test: used in place of verify()."""
    reactions, thermo = Source.read(reactions_path), Source.read(thermo_path)
    certificates, options, problem, complaint = open_files(certificates_path, reactions, thermo)
    if complaint:
        return [], [complaint], None
    hashes = {"reactions_sha256": reactions.sha256, "input_sha256": thermo.sha256}
    accepted, problems, seen = [], [], set()
    if not certificates:
        problems.append("there is no certificate")
    for cert in certificates:
        label = f"{cert.get('claim')}, T = {cert.get('T')} K, F = {cert.get('factor')}"
        try:
            for field, value in hashes.items():
                require(cert[field] == value, f"different {field}")
            require_same_reading(cert, options)
            key = cert["claim"], temperature(cert["T"]), exact(cert["factor"], "the factor")
            require(key not in seen, "given twice")
            (test or verify)(cert, problem)
        except Rejected as err:
            problems.append(f"{label}: {err}")
        except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, AttributeError) as err:
            problems.append(f"{label}: malformed certificate ({type(err).__name__}: {err})")
        else:
            seen.add(key)
            accepted.append(cert)
    return accepted, problems, problem


@own_precision()
def main(description="Check count certificates against their input files.", test=None, size=lambda cert: ""):
    """The command. Another checker of the same claims gives its own test in place of verify(), and a text to print after each bound."""
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("certificates")
    parser.add_argument("reactions")
    parser.add_argument("thermo")
    args = parser.parse_args()
    accepted, problems, problem = check_file(args.certificates, args.reactions, args.thermo, test)
    for text in problems:
        say(f"REJECTED {text}")
    if problem is None:
        say(f"FAILED: {len(problems)} problems")
        return 1
    say(f"N(T, F): {FEWEST}; {len(problem.entries)} entries tested.")
    for cert in accepted:
        say(f"  T = {cert['T']} K, F = {cert['factor']}, "
            f"{COUNT_CLAIMS[cert['claim']]}: {cert['lower']} <= N <= {cert['upper']}{size(cert)}")
    claims = {cert["claim"] for cert in accepted}
    assumed = [(mode, count_assumptions(claim, problem.mechanism.energy_unit)) for claim, mode in COUNT_CLAIMS.items() if claim in claims]
    for line in input_lines(problem, assumed):
        say(line)
    say("OK: every certificate checks" if not problems else f"FAILED: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    run(main)
