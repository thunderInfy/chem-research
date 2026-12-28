"""The n-heptane mechanism with chosen explicit reverse rates replaced by kf/Kc of its own thermo file.

    uv run experiments/ignition1/variants.py        # how many reactions each variant changes, and the checks

An entry is one that chemcert.balance_check tests: a reaction for which the file gives both rates, duplicate lines summed.
Its residual is ln(kf/kr) - ln Kc. ck2yaml turns a line with REV into two one-way reactions, a line with REV A = 0 into
one. A swap makes the forward reactions of an entry reversible and deletes its reverse ones. Forward rates never change.

    A    as published
    B10  entries off by more than a factor 10 at some T of GRID are swapped       B2  the same with a factor 2
    C    control: the entries that B2 leaves alone                                D   all entries (B2 and C)
    E    D, and the lines with REV A = 0 made reversible"""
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
    copy, partial = out.with_suffix(".dat"), out.with_suffix(".partial")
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

    def swapped(self, variant, worst):
        """The entries that a variant swaps. worst: largest |residual| of each entry on GRID."""
        chosen = {"A": worst < 0, "B10": worst > log(10), "B2": worst > log(2), "C": worst <= log(2),
                  "D": worst >= 0, "E": worst >= 0}
        return set(np.flatnonzero(chosen[variant]).tolist())

    def build(self, entries, zero=False):
        """(Solution, indices of its reactions in the published list). zero: also reverse the lines with REV A = 0."""
        reactions = ct.Solution(self.path).reactions()
        dropped = {i for e in entries for i in self.reverse[e]}
        for i in [i for e in entries for i in self.forward[e]] + (self.zero if zero else []):
            assert not reactions[i].reversible
            reactions[i].reversible = True
        kept = [i for i in range(len(reactions)) if i not in dropped]
        gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=self.gas.species(),
                          reactions=[reactions[i] for i in kept])
        return gas, kept

    def variant(self, name, worst):
        return self.build(self.swapped(name, worst), zero=name == "E")[0]


def ln_equilibrium(gas):
    """ln Kc of every reaction in kmol/m3, from the species' free energies."""
    moles = (gas.product_stoich_coeffs - gas.reactant_stoich_coeffs).sum(axis=0)
    return -gas.delta_standard_gibbs / (ct.gas_constant * gas.T) + moles * log(ct.one_atm / (ct.gas_constant * gas.T))


def load():
    problem = balance_check.load(MECHANISM, THERMO, duplicates="first", repair_columns=True)
    return Mechanism(problem, convert(problem))


def worst_residuals(mechanism):
    return np.abs(mechanism.residuals(GRID)).max(axis=0)


def check_variant(mechanism, entries, zero=False, temperatures=(500.0, 1000.0, 2000.0)):
    """Asserts that exactly the intended reactions changed and every other rate constant is the one of A, bit for bit.
    Returns the largest |ln kr - (ln kf - ln Kc)| of the swapped entries (kf summed over duplicates) and the Solution."""
    gas, kept = mechanism.build(entries, zero)
    a, place, error = mechanism.gas, {i: k for k, i in enumerate(kept)}, 0.0
    assert set(range(a.n_reactions)) - set(kept) == {i for e in entries for i in mechanism.reverse[e]}
    changed = {i for e in entries for i in mechanism.forward[e]} | set(mechanism.zero if zero else [])
    for i, k in place.items():
        assert gas.reaction(k).reversible == (i in changed or a.reaction(i).reversible)
    old = np.array(kept)
    same = np.array([k for i, k in place.items() if i not in changed], dtype=int)
    for t in temperatures:
        a.TP = gas.TP = t, ct.one_atm
        assert (gas.forward_rate_constants == a.forward_rate_constants[old]).all()
        assert (gas.reverse_rate_constants[same] == a.reverse_rate_constants[old[same]]).all()
        ln_kc, forward, reverse = ln_equilibrium(a), a.forward_rate_constants, gas.reverse_rate_constants
        for e in entries:
            f = mechanism.forward[e]
            error = max(error, abs(log(reverse[[place[i] for i in f]].sum()) - log(forward[f].sum()) + ln_kc[f[0]]))
    return error, gas


def imbalance_at_equilibrium(gas, t, mixture):
    """|ln of forward over reverse rate of progress| of the reversible reactions at equilibrium at T and 1 atm. This
    includes the concentrations and the third bodies, and is 0 if every reverse rate is kf/Kc."""
    gas.TPX = t, ct.one_atm, mixture
    gas.equilibrate("TP", rtol=1e-12)
    ways = np.array([r.reversible for r in gas.reactions()])
    return np.abs(np.log(gas.forward_rates_of_progress[ways] / gas.reverse_rates_of_progress[ways]))


def fast_reverse_rates(mechanism, limit=1e15):
    """(entry, largest new kr, T, printed kr at that T) in cm3/(mol s) of the entries with a bimolecular reverse
    direction whose kf/Kc is above the limit somewhere on GRID."""
    two = []
    for e, r in enumerate(mechanism.reverse):
        reaction = mechanism.gas.reaction(r[0])
        if sum(reaction.reactants.values()) + (reaction.third_body is not None) == 2:
            two.append(e)
    top = {}
    for t, row in zip(GRID, mechanism.residuals(GRID)):
        mechanism.gas.TP = t, ct.one_atm
        k = mechanism.gas.forward_rate_constants
        for e in two:
            printed = k[mechanism.reverse[e]].sum() * 1000  # from m3/kmol to cm3/mol
            new = printed * np.exp(row[e])
            if new > max(limit, top.get(e, (e, 0))[1]):
                top[e] = e, new, t, printed
    return sorted(top.values(), key=lambda item: -item[1])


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
    print("variant | entries swapped | deleted | made reversible | reactions | of these reversible | error of ln kr")
    for name in VARIANTS:
        entries, zero = mechanism.swapped(name, worst), name == "E"
        error, gas = check_variant(mechanism, entries, zero)
        made = sum(len(mechanism.forward[e]) for e in entries) + zero * len(mechanism.zero)
        print(f"{name} | {len(entries)} | {sum(len(mechanism.reverse[e]) for e in entries)} | {made} | "
              f"{gas.n_reactions} | {sum(r.reversible for r in gas.reactions())} | {error:.1e}")
    # Duplicates and third bodies on their own
    a = mechanism.gas
    pairs = {e for e, f in enumerate(mechanism.forward) if len(f) > 1}
    bodies = {e for e, f in enumerate(mechanism.forward) if a.reaction(f[0]).third_body}
    for what, entries in (("made of duplicate lines", pairs), ("with a third body", bodies)):
        error, gas = check_variant(mechanism, entries)
        worst_ratio = imbalance_at_equilibrium(gas, 2000, "NC7H16:1, O2:11, N2:41.36").max()
        print(f"{len(entries)} entries {what}, swapped alone: error of ln kr {error:.1e}; largest |ln(forward/reverse "
              f"rate)| of a reversible reaction at equilibrium, 2000 K: {worst_ratio:.1e}")
    print("\nEntries with a bimolecular reverse rate kf/Kc above 1e15 cm3/(mol s) somewhere from 500 to 2000 K:")
    print("line: reaction | largest kf/Kc | at T/K | printed kr there | largest residual, as a factor")
    for e, new, t, printed in fast_reverse_rates(mechanism):
        print(f"{mechanism.names[e]} | {new:.2e} | {t:g} | {printed:.2e} | {np.exp(worst[e]):.3g}")


if __name__ == "__main__":
    sys.exit(main())
