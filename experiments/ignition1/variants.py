"""The n-heptane mechanism with chosen explicit reverse rates replaced by kf/Kc of its own thermo file, or with the
forward rates of the same reactions replaced by kr*Kc.

    uv run experiments/ignition1/variants.py        # how many reactions each variant changes, and the checks

An entry is one that chemcert.balance_check tests: a reaction for which the file gives both rates, duplicate lines summed.
Its residual is ln(kf/kr) - ln Kc. ck2yaml turns a line with REV into two one-way reactions, a line with REV A = 0 into
one. A swap makes the forward reactions of an entry reversible and deletes its reverse ones, so that kr becomes kf/Kc and
kf stays. In the variants with an f it is the other way round: the forward reactions go, kf becomes kr*Kc and kr stays.

    A    as published
    B10  entries off by more than a factor 10 at some T of GRID are swapped       B2  the same with a factor 2
    C    control: the entries that B2 leaves alone                                D   all entries (B2 and C)
    E    D, and the lines with REV A = 0 made reversible
    B10f the entries of B10, forward rates replaced                               Cf  those of C, forward rates replaced"""
import os
import re
import sys
from math import log
from pathlib import Path

import cantera as ct
import numpy as np
from cantera import ck2yaml

from chemcert import balance_check
from chemcert.mechanism import ZERO_REVERSE

ROOT = Path(__file__).resolve().parents[2]
MECHANISM, THERMO = (ROOT / "cache" / name for name in ("nc7_ver3.1_mech.txt", "n_heptane_v3.1_therm.dat.txt"))
CONVERTED = ROOT / "cache" / "ignition1.yaml"  # git-ignored, like everything in cache/
GRID = np.arange(500, 2001, 25.0)
VARIANTS = ("A", "B10", "B2", "C", "D", "E")
FORWARD = ("B10f", "Cf")  # the entries of B10 and C, but kf is replaced and kr kept


def convert(problem, mechanism=MECHANISM, thermo=THERMO, out=CONVERTED):
    """ck2yaml rejects the original thermo file. It gets a copy with exactly the card repairs that our reader reports,
    and permissive mode, in which the first of several thermo entries counts."""
    if out.exists():
        return out
    lines = thermo.read_text("latin-1").splitlines()
    for remark in problem.thermo.remarks:
        if "REPAIRED" in remark:
            for number, what in re.findall("[(]line ([0-9]+): ([^)]*)[)]", remark):
                card = lines[int(number) - 1]
                lines[int(number) - 1] = card[:43] + " G" + card[45:] if "phase" in what else card[:60].ljust(79) + "4"
    # Two processes of run.py may get here at the same time, so each has its own temporary files
    copy, partial = (out.with_suffix(f".{os.getpid()}.{end}") for end in ("dat", "partial"))
    copy.write_text("\n".join(lines), "latin-1")
    ck2yaml.convert(mechanism, copy, out_name=partial, quiet=True, permissive=True)
    copy.unlink()
    partial.rename(out)
    return out


def channels(mechanism, reactions):
    """{line of the CHEMKIN file: (index of the forward reaction, index of the reverse one or None)}"""
    found, k = {}, 0
    for r in mechanism.reactions:
        two = bool(r.reverse and r.reverse.a.value)
        found[r.line] = k, k + 1 if two else None
        for i, left, right in ((k, r.left, r.right), (k + 1, r.right, r.left))[:1 + two]:
            theirs, spectator = reactions[i], reactions[i].third_body
            for side, ours in ((theirs.reactants, left), (theirs.products, right)):
                side = dict(side)
                if spectator and spectator.name != "M":  # Cantera takes OH in A+OH=B+OH for the third body
                    side[spectator.name] = side.get(spectator.name, 0) + 1
                assert side == {n: float(v) for n, v in ours.items() if n != "M"}, (r.line, r.equation, str(theirs))
            assert theirs.reversible == (not r.reverse and r.arrow != "=>"), (r.line, r.equation, str(theirs))
        k += 1 + two
    assert k == len(reactions)
    return found


class Mechanism:
    def __init__(self, problem, path):
        self.problem, self.path = problem, str(path)
        self.gas = ct.Solution(self.path)
        self.lines = channels(problem.mechanism, self.gas.reactions())
        self.names = [entry.name for entry in problem.entries]
        left = {r.line: r.left for r in problem.mechanism.reactions}
        self.forward, self.reverse = [], []  # reaction indices of each entry, by the direction of its first line
        for name in self.names:
            numbers = [int(n) for n in name.split(":")[0].split("+")]
            ways = [], []
            for n in numbers:
                same = left[n] == left[numbers[0]]
                for i, way in zip(self.lines[n], (0, 1) if same else (1, 0)):
                    if i is not None:
                        ways[way].append(i)
            self.forward.append(ways[0])
            self.reverse.append(ways[1])
        self.zero = [self.lines[line][0] for line, _, reason in problem.excluded if reason == ZERO_REVERSE]

    def residuals(self, temperatures):
        """ln(kf/kr) - ln Kc from Cantera's own rate and equilibrium constants, a row for each T."""
        rows = []
        for t in temperatures:
            self.gas.TP = t, ct.one_atm
            k, ln_kc = self.gas.forward_rate_constants, ln_equilibrium(self.gas)
            rows.append([log(k[f].sum() / k[r].sum()) - ln_kc[f[0]] for f, r in zip(self.forward, self.reverse)])
        return np.array(rows)

    def ways(self, forward=False):
        """(reactions that a swap keeps, reactions that it deletes) of each entry. forward: replace kf, not kr."""
        return (self.reverse, self.forward) if forward else (self.forward, self.reverse)

    def swapped(self, variant, worst):
        """The entries that a variant swaps. worst: largest |residual| of each entry on GRID."""
        chosen = {"A": worst < 0, "B10": worst > log(10), "B2": worst > log(2), "C": worst <= log(2),
                  "D": worst >= 0, "E": worst >= 0}
        return set(np.flatnonzero(chosen[variant.removesuffix("f")]).tolist())

    def build(self, entries, zero=False, forward=False):
        """(Solution, indices of its reactions in the published list). zero: also reverse the lines with REV A = 0.
        forward: replace kf by kr*Kc instead of kr by kf/Kc."""
        reactions = ct.Solution(self.path).reactions()
        keep, delete = self.ways(forward)
        dropped = {i for e in entries for i in delete[e]}
        for i in [i for e in entries for i in keep[e]] + (self.zero if zero else []):
            assert not reactions[i].reversible
            reactions[i].reversible = True
        kept = [i for i in range(len(reactions)) if i not in dropped]
        gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=self.gas.species(),
                          reactions=[reactions[i] for i in kept])
        return gas, kept

    def variant(self, name, worst):
        return self.build(self.swapped(name, worst), zero=name == "E", forward=name in FORWARD)[0]


def ln_equilibrium(gas):
    """ln Kc of every reaction in kmol/m3, from the species' free energies."""
    moles = (gas.product_stoich_coeffs - gas.reactant_stoich_coeffs).sum(axis=0)
    return -gas.delta_standard_gibbs / (ct.gas_constant * gas.T) + moles * log(ct.one_atm / (ct.gas_constant * gas.T))


def load():
    problem = balance_check.load(MECHANISM, THERMO, duplicates="first", repair_columns=True)
    return Mechanism(problem, convert(problem))


def worst_residuals(mechanism):
    return np.abs(mechanism.residuals(GRID)).max(axis=0)


def check_variant(mechanism, entries, zero=False, forward=False, temperatures=(500.0, 1000.0, 2000.0)):
    """Asserts that exactly the intended reactions changed and every other rate constant is the one of A, bit for bit.
    Returns the largest |ln kr - (ln kf - ln Kc)| of the swapped entries, or |ln kf - (ln kr + ln Kc)| if forward (the
    kept rate summed over duplicates), and the Solution."""
    gas, kept = mechanism.build(entries, zero, forward)
    keep, delete = mechanism.ways(forward)
    a, place, error = mechanism.gas, {i: k for k, i in enumerate(kept)}, 0.0
    assert set(range(a.n_reactions)) - set(kept) == {i for e in entries for i in delete[e]}
    changed = {i for e in entries for i in keep[e]} | set(mechanism.zero if zero else [])
    for i, k in place.items():
        assert gas.reaction(k).reversible == (i in changed or a.reaction(i).reversible)
    old = np.array(kept)
    same = np.array([k for i, k in place.items() if i not in changed], dtype=int)
    for t in temperatures:
        a.TP = gas.TP = t, ct.one_atm
        assert (gas.forward_rate_constants == a.forward_rate_constants[old]).all()
        assert (gas.reverse_rate_constants[same] == a.reverse_rate_constants[old[same]]).all()
        # A kept one-way reaction is a "forward" one for Cantera, also where it is the reverse direction of the entry
        ln_kc, printed, computed = ln_equilibrium(a), a.forward_rate_constants, gas.reverse_rate_constants
        for e in entries:
            f = keep[e]
            error = max(error, abs(log(computed[[place[i] for i in f]].sum()) - log(printed[f].sum()) + ln_kc[f[0]]))
    return error, gas


def imbalance_at_equilibrium(gas, t, mixture):
    """|ln of forward over reverse rate of progress| of the reversible reactions at equilibrium at T and 1 atm. This
    includes the concentrations and the third bodies, and is 0 if every reverse rate is kf/Kc."""
    gas.TPX = t, ct.one_atm, mixture
    gas.equilibrate("TP", rtol=1e-12)
    ways = np.array([r.reversible for r in gas.reactions()])
    return np.abs(np.log(gas.forward_rates_of_progress[ways] / gas.reverse_rates_of_progress[ways]))


def fast_rates(mechanism, forward=False, order=2, limit=1e15):
    """(entry, largest new rate constant, T, printed one at that T) of the entries whose replaced direction has this many
    reactants (a third body counts) and gets a rate constant above the limit somewhere on GRID. In mol, cm3 and s."""
    ways, sign, some = mechanism.ways(forward)[1], -1 if forward else 1, []
    for e, r in enumerate(ways):
        reaction = mechanism.gas.reaction(r[0])
        if sum(reaction.reactants.values()) + (reaction.third_body is not None) == order:
            some.append(e)
    top = {}
    for t, row in zip(GRID, mechanism.residuals(GRID)):
        mechanism.gas.TP = t, ct.one_atm
        k = mechanism.gas.forward_rate_constants
        for e in some:
            printed = k[ways[e]].sum() * 1000 ** (order - 1)  # from m3 and kmol to cm3 and mol
            new = printed * np.exp(sign * row[e])
            if new > max(limit, top.get(e, (e, 0))[1]):
                top[e] = e, new, t, printed
    return sorted(top.values(), key=lambda item: -item[1])


FAST_FORWARD = {2: 1e15, 1: 1e16}  # {number of reactants: limit}, in cm3/(mol s) and 1/s


def fast_forward(mechanism):
    """The entries whose kr*Kc is above these limits somewhere on GRID."""
    return {item[0] for order, limit in FAST_FORWARD.items() for item in fast_rates(mechanism, True, order, limit)}


def main():
    mechanism = load()
    at_1000 = np.abs(mechanism.residuals([1000.0])[0])
    counts = [int((at_1000 <= log(f)).sum()) for f in (1.1, 2, 10)]
    print(f"{len(at_1000)} entries; at 1000 K {counts[0]} within 1.1, {counts[1]} within 2, "
          f"{len(at_1000) - counts[2]} off by more than 10")
    assert (len(at_1000), *counts) == (2014, 1092, 1556, 2014 - 187)
    # The same residuals from the CHEMKIN files, without Cantera
    problem, some = mechanism.problem, (500, 1000, 2000)
    ours = np.array([[float(ends[0].at(t) - problem.own_ln_kc(entry, t)) for entry, ends in
                      zip(problem.entries, problem.ends[balance_check.PRINTED])] for t in some])
    print(f"largest difference from the residuals of chemcert: {np.abs(ours - mechanism.residuals(some)).max():.1e}\n")
    worst = worst_residuals(mechanism)
    print("variant | entries swapped | deleted | made reversible | reactions | of these reversible | error of the new ln k")
    for name in VARIANTS + FORWARD:
        entries, zero, forward = mechanism.swapped(name, worst), name == "E", name in FORWARD
        error, gas = check_variant(mechanism, entries, zero, forward)
        keep, delete = mechanism.ways(forward)
        made = sum(len(keep[e]) for e in entries) + zero * len(mechanism.zero)
        print(f"{name} | {len(entries)} | {sum(len(delete[e]) for e in entries)} | {made} | "
              f"{gas.n_reactions} | {sum(r.reversible for r in gas.reactions())} | {error:.1e}")
    # Duplicates and third bodies on their own
    a = mechanism.gas
    pairs = {e for e, f in enumerate(mechanism.forward) if len(f) > 1}
    bodies = {e for e, f in enumerate(mechanism.forward) if a.reaction(f[0]).third_body}
    for what, entries in (("made of duplicate lines", pairs), ("with a third body", bodies)):
        for forward in (False, True):
            error, gas = check_variant(mechanism, entries, forward=forward)
            worst_ratio = imbalance_at_equilibrium(gas, 2000, "NC7H16:1, O2:11, N2:41.36").max()
            print(f"{len(entries)} entries {what}, {'kf' if forward else 'kr'} replaced: error of the new ln k {error:.1e}; "
                  f"largest |ln(forward/reverse rate)| of a reversible reaction at equilibrium, 2000 K: {worst_ratio:.1e}")
    for forward, order, limit in ((False, 2, 1e15), *((True, *item) for item in FAST_FORWARD.items())):
        printed, new = ("kf", "kr*Kc") if forward else ("kr", "kf/Kc")
        print(f"\nEntries with {order} reactants in the replaced direction and {new} above {limit:g} (mol, cm3, s) somewhere "
              f"from 500 to 2000 K:\nline: reaction | largest {new} | at T/K | printed {printed} there | largest residual, "
              f"as a factor")
        for e, value, t, old in fast_rates(mechanism, forward, order, limit):
            print(f"{mechanism.names[e]} | {value:.2e} | {t:g} | {old:.2e} | {np.exp(worst[e]):.3g}")


if __name__ == "__main__":
    sys.exit(main())
