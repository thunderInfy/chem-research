"""The counts and reference values of notes/ignition-model.md, recomputed.

    uv run python tests/test_ignition_model.py            prints them
    uv run python tests/test_ignition_model.py lines      prints the code lines of the trusted files
    uv run python tests/test_ignition_model.py cantera    prints f for GRI-Mech 3.0 against Cantera, species by species
    uv run python tests/test_ignition_model.py reactions  prints the rates of its 325 reactions against Cantera, one by one

`plain` is a second evaluation, written from the formulas of the note and not from reactor.py: all species and T, no elimination.
It shares with reactor.py only the file readers and the number type."""
import ast
import io
import sys
import tokenize
from collections import Counter
from fractions import Fraction
from pathlib import Path

import cantera as ct
import numpy as np
import pytest
from flint import arb, ctx, fmpq

from chemcert.mechanism import mechanism_of
from chemcert.reader import thermo_of
from chemcert.source import Source

ROOT = Path(__file__).resolve().parents[1]
HERE, CACHE, NOTE = ROOT / "experiments" / "vign1", ROOT / "cache", ROOT / "notes" / "ignition-model.md"
_before = sys.modules.pop("reactor", None)  # the name may be used by another experiment
sys.path.insert(0, str(HERE))
try:
    from reactor import Reactor
finally:
    sys.path.remove(str(HERE))
    del sys.modules["reactor"]
    if _before is not None:
        sys.modules["reactor"] = _before

H2, GRI = ("h2_v1b_mech.txt", "h2_v1a_therm.txt"), ("grimech30.dat", "thermo30.dat")
H2_BASE, GRI_BASE = ["h2", "o2", "h2o"], ["CH4", "O2", "H2O", "N2", "CO2"]
AIR = {"h2": "2", "o2": "1", "n2": "3.76"}, {"CH4": "1", "O2": "2", "N2": "7.52"}
CASES = {"hydrogen": (H2, "1100", 101325, AIR[0], H2_BASE), "methane, 1 atm": (GRI, "1500", 101325, AIR[1], GRI_BASE),
         "methane, 10 atm": (GRI, "1500", 1013250, AIR[1], GRI_BASE)}
# State A: T, and the concentration of the k-th species of the reactor is k (k = 1, 2, ... in the order of SPECIES) times a unit.
STATE_A = {"hydrogen": ("1200", "1e-7"), "methane, 1 atm": ("1600", "1e-8")}
# State B: a point of the reduced system of the case: T, and the concentration of every free species.
STATE_B = {"hydrogen": ("1200", "1e-8"), "methane, 1 atm": ("1600", "1e-10")}
SHOWN = {"hydrogen": ["h", "o", "oh", "ho2", "h2o2"], "methane, 1 atm": ["H", "OH", "CH3", "CO", "NO"]}

needs_files = pytest.mark.skipif(not all((CACHE / name).exists() for name in H2 + GRI), reason="mechanism not downloaded")


@pytest.fixture(autouse=True)
def precision():
    saved, ctx.prec = ctx.prec, 256
    yield
    ctx.prec = saved


def q(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def read(files):
    return mechanism_of(Source.read(CACHE / files[0])), thermo_of(Source.read(CACHE / files[1]))


def reactor(case):
    files, t0, pressure, moles, base = CASES[case]
    return Reactor(*read(files), Fraction(t0), pressure, {n: Fraction(v) for n, v in moles.items()}, base)


def state_a(case):
    """The reactor that starts in state A: the relative amounts are the concentrations, and the pressure is that of the state."""
    files, *_, base = CASES[case]
    t, unit = map(Fraction, STATE_A[case])
    c = {n: k * unit for k, n in enumerate((n for n in read(files)[0].species if n != "ar"), 1)}
    pressure = sum(c.values()) * Fraction("8.31446261815324") * t * 10**6
    made = Reactor(*read(files), t, pressure, c, base)
    assert made.start == c
    return made, [t, *(c[n] for n in made.free)]


def state_b(case):
    made = reactor(case)
    t, amount = map(Fraction, STATE_B[case])
    return made, [t, *(amount for _ in made.free)]


def values(made, x):
    """dT/dt, the rates of the free species, and all concentrations, by reactor.py."""
    at = made.at(q)
    dt, *rates = at.f([q(v) for v in x])
    return dt, dict(zip(made.free, rates)), at.amounts([q(v) for v in x])[0]


def plain(files, t, c, each=None):
    """dT/dt and omega of every species, from the formulas of the note. t: exact; c: species -> concentration (others: 0).
    each: a list that gets [forward, reverse] rate of every reaction, in the order of the file."""
    mechanism, thermo = read(files)
    gas, atm, cal = q("8.31446261815324"), q(101325), q("4.184")
    t_exact, t = Fraction(t), q(t)
    u, cv, g = {}, {}, {}
    for n in c:
        s = thermo.species[n]
        a1, a2, a3, a4, a5, a6, a7 = (q(a.value) for a in (s.high if t_exact >= s.tmid.value else s.low))
        h = a1 + a2 * t / 2 + a3 * t**2 / 3 + a4 * t**3 / 4 + a5 * t**4 / 5 + a6 / t  # h/(R T)
        entropy = a1 * t.log() + a2 * t + a3 * t**2 / 2 + a4 * t**3 / 3 + a5 * t**4 / 4 + a7  # s/R
        u[n], g[n], cv[n] = (h - 1) * t, h - entropy, a1 + a2 * t + a3 * t**2 + a4 * t**3 + a5 * t**4 - 1

    def arrhenius(a, b, e):
        return q(a) * (q(b) * t.log() - q(e) * cal / (gas * t)).exp()

    omega = {n: arb(0) for n in c}
    for r in mechanism.reactions:
        words = {k: [Fraction(v) for v in text.split()] for k, text in zip(r.keywords, r.data)}
        k = arrhenius(r.forward.a.value, r.forward.n.value, r.forward.e.value)
        m = sum((q(r.efficiencies.get(n, 1)) * v for n, v in c.items()), arb(0)) if r.falloff or "M" in r.left else arb(1)
        if r.falloff:
            pr = arrhenius(*words["LOW"]) * m / k
            k = k * pr / (1 + pr)
            if "TROE" in words:
                a, t3, t1, *t2 = map(q, words["TROE"])
                centre = (1 - a) * (-t / t3).exp() + a * (-t / t1).exp() + sum(((-v / t).exp() for v in t2), arb(0))
                lf, lp = centre.log() / arb(10).log(), pr.log() / arb(10).log()
                y = lp - q("0.4") - q("0.67") * lf
                k = k * (arb(10).log() * lf / (1 + (y / (q("0.75") - q("1.27") * lf - q("0.14") * y))**2)).exp()
            m = arb(1)
        back = arb(0)
        if r.reverse:
            back = arrhenius(r.reverse.a.value, r.reverse.n.value, r.reverse.e.value)
        elif r.arrow != "=>":
            dg, dn = arb(0), 0
            for n, v in r.nu.items():
                dg, dn = dg + q(v) * g[n], dn + v
            back = k / ((-dg).exp() * (atm / (gas * t) / 10**6)**int(dn))
        rate = [k * m, back * m]
        for i, side in enumerate((r.left, r.right)):
            for n, v in side.items():
                if n != "M":
                    rate[i] = rate[i] * c[n]**int(v)
        if each is not None:
            each.append(rate)
        for n, v in r.nu.items():
            omega[n] += q(v) * (rate[0] - rate[1])
    return -sum((u[n] * omega[n] for n in c), arb(0)) / sum((v * cv[n] for n, v in c.items()), arb(0)), omega


def digits(x, n=25):
    return x.str(n, radius=False)


def counts(case):
    """The row of the case in the table of the note."""
    made = reactor(case)
    mechanism, _ = read(CASES[case][0])
    kinds = Counter()
    for r, x in zip(mechanism.reactions, made.reactions):
        kinds["falloff, Lindemann" if x["low"] and not x["troe"] else f"falloff, Troe with {len(x['troe'])} parameters" if x["low"]
              else "third body +M" if x["third"] is not None else "no third body"] += 1
        kinds["reverse from REV" if x["reverse"] else "reverse from equilibrium" if x["thermal"] else "no reverse"] += 1
        kinds["marked DUPLICATE"] += bool(r.duplicate)
        kinds["a species on both sides"] += bool(set(x["left"]) & set(x["right"]))
        kinds["an efficiency 0"] += x["third"] is not None and 0 in x["third"].values()
    return dict(declared=len(mechanism.species), kept=len(made.names), active=len(made.active), inert=" ".join(made.inert) or "none",
                reactions=len(made.reactions), **dict(sorted(kinds.items())), variables=len(made.variables), base=" ".join(made.base),
                range=f"{made.t_low}-{made.t_high} K")


def shown():
    """Everything the note quotes, as lines."""
    for case in CASES:
        yield f"{case}: " + ", ".join(f"{k} {v}" for k, v in counts(case).items())
        made = reactor(case)
        yield from (f"  c_{n}(0) = {digits(q(v))}" for n, v in made.start.items() if v)
    for name, state in (("A", state_a), ("B", state_b)):
        for case, species in SHOWN.items():
            made, x = state(case)
            dt, rates, c = values(made, x)
            yield f"state {name}, {case}"
            if name == "B":
                yield from (f"  c_{n} = {digits(c[n])}" for n in made.base)
            yield f"  dT/dt = {digits(dt)}"
            yield from (f"  omega_{n} = {digits(rates[n])}" for n in species)


@needs_files
def test_the_numbers_in_the_note():
    text = NOTE.read_text()
    for line in shown():
        if " = " in line:
            assert line.split(" = ")[1] in text, line
    table = {row[0].strip(): [v.strip() for v in row[1:]] for row in (line.strip("|").split("|") for line in text.splitlines()
                                                                         if line.startswith("|"))}
    rows = [counts(case) for case in CASES]
    for key in set().union(*rows):
        assert table[key] == [str(row.get(key, 0)) for row in rows], key


@needs_files
@pytest.mark.parametrize("state", [state_a, state_b])
@pytest.mark.parametrize("case", SHOWN)
def test_the_formulas_of_the_note_give_the_same(case, state):
    made, x = state(case)
    dt, rates, c = values(made, x)
    again, omega = plain(CASES[case][0], x[0], c)
    pairs = [(dt, again), *((rates[n], omega[n]) for n in made.free)]
    for one, other in pairs:
        assert one.overlaps(other) and abs(one - other) < abs(one) * arb("1e-40")


@needs_files
@pytest.mark.parametrize("case", SHOWN)
def test_the_reduced_system_keeps_elements_and_energy(case):
    """State B: the base concentrations hold the atoms and the energy of the start."""
    made, x = state_b(case)
    c = values(made, x)[2]
    thermo = read(CASES[case][0])[1]
    for e in {e for n in made.names for e in thermo.species[n].composition}:
        now, start = (sum((q(thermo.species[n].composition.get(e, 0)) * v for n, v in amounts), arb(0))
                      for amounts in (c.items(), [(n, q(v)) for n, v in made.start.items()]))
        assert (now - start).contains(0) and abs(now - start) < arb("1e-60")
    at = made.at(q)
    energy = sum((v * at._u(n, q(x[0])) for n, v in c.items()), arb(0))
    assert (energy - at.energy).contains(0) and abs(energy - at.energy) < arb("1e-50")


@needs_files
@pytest.mark.parametrize("case", SHOWN)
def test_the_jacobian_is_the_derivative(case):
    """State B, every entry of J against a central difference of f with steps of 1e-20 of the variable."""
    made, x = state_b(case)
    at, x = made.at(q), [q(v) for v in x]
    _, jacobian = at.f(x, True)
    for j, v in enumerate(x):
        h = v * arb("1e-20")
        up, down = (at.f([w + sign * h if i == j else w for i, w in enumerate(x)]) for sign in (1, -1))
        column = [(a - b) / (2 * h) for a, b in zip(up, down)]
        size = max(float(abs(c)) for c in column)
        for c, row in zip(column, jacobian):
            assert abs(c - row[j]) < arb("1e-30") * size


def our_f(state):
    """T, the concentrations, dT/dt and omega of all 53 species of GRI-Mech 3.0 in that state, by `plain`, as floats (mol, cm3, s, K)."""
    made, x = state("methane, 1 atm")
    c = values(made, x)[2]
    c = {n: c.get(n, arb(0)) for n in read(GRI)[0].species}
    dt, omega = plain(GRI, x[0], c)
    return float(x[0]), *({n: float(v) for n, v in d.items()} for d in (c, {"dT/dt": dt} | omega))


def cantera_gaps(gas, t, c, ours):
    """(Cantera - ours) / |ours| for dT/dt and the omega of every species. The text of the names is the same up to the case of the letters."""
    names = [n.upper() for n in gas.species_names]
    assert sorted(names) == sorted(c)
    gas.TD = t, 1
    gas.concentrations = [c[n] * 1e3 for n in names]  # kmol/m3; this sets the density too
    rates = gas.net_production_rates
    slope = -(gas.partial_molar_int_energies @ rates) / (gas.density * gas.cv_mass)
    theirs = {"dT/dt": slope} | dict(zip(names, rates * 1e-3))
    return {n: (theirs[n] - v) / abs(v) if v else 0.0 if theirs[n] == 0 else np.inf for n, v in ours.items()}


@needs_files
@pytest.mark.parametrize("state", [state_a, state_b])
def test_gri_agrees_with_the_mechanism_that_comes_with_cantera(state):
    """Cantera's own gri30.yaml, its own constants, in doubles. The largest gap we saw is 1.7e-14."""
    gas = ct.Solution("gri30.yaml")
    assert (gas.n_species, gas.n_reactions) == (53, 325)
    t, c, ours = our_f(state)
    gaps = cantera_gaps(gas, t, c, ours)
    assert len(gaps) == 54 and max(map(abs, gaps.values())) < 1e-12, gaps
    assert [n for n, v in ours.items() if v == 0] == ["AR"]
    # The bound can fail: one rate of 325 changed by 1e-6 (H + O2 <=> O + OH).
    gas.set_multiplier(1 + 1e-6, next(i for i, r in enumerate(gas.reactions()) if r.equation == "H + O2 <=> O + OH"))
    assert max(map(abs, cantera_gaps(gas, t, c, ours).values())) > 1e-9


# HIDDEN: the reactions (numbers in the order of the file, from 1) that the test of f does not see: if one of these rates changes by
# 1e-6, nothing in f moves by more than 1e-12 at state A or B. TEMPERATURES: three, because k = A T^b exp(-E/(R T)) has three constants.
HIDDEN, TEMPERATURES = [2, 31, 39, 40, 41, 42, 242, 243, 263], ["1200", "1600", "2400"]


def our_rates(t):
    """Forward and reverse rate of each reaction of GRI-Mech 3.0 at temperature t and the concentrations of state A (mol, cm3, s)."""
    made, each = state_a("methane, 1 atm")[0], []
    plain(GRI, t, {n: q(v) for n, v in made.start.items()}, each)
    return {n: float(v) for n, v in made.start.items()}, np.array([[float(v) for v in rate] for rate in each])


def rate_gaps(gas, t, c, ours):
    """|Cantera - ours| / ours, forward and reverse, of each reaction. A rate that is 0 for us (no reverse) must be 0 there too."""
    gas.TD = float(t), 1
    gas.concentrations = [c[n.upper()] * 1e3 for n in gas.species_names]
    theirs = np.array([gas.forward_rates_of_progress, gas.reverse_rates_of_progress]).T * 1e-3  # from kmol/(m3 s)
    assert theirs.shape == ours.shape and ((theirs == 0) == (ours == 0)).all()
    return abs(theirs - ours) / np.where(ours == 0, 1, ours)


@needs_files
@pytest.mark.parametrize("t", TEMPERATURES)
def test_every_gri_reaction_agrees_with_cantera(t):
    """One by one, so that no reaction can hide in a sum. No rate is a difference, so there is no cancellation either."""
    gas = ct.Solution("gri30.yaml")
    c, ours = our_rates(t)
    assert ours.shape == (325, 2) and (ours[:, 0] > 0).all()
    assert (ours[:, 1] == 0).tolist() == [not r.reversible for r in gas.reactions()] and (ours[:, 1] == 0).sum() == 16
    for r, mine in zip(gas.reactions(), read(GRI)[0].reactions):  # the same reaction in the same place
        # Cantera takes a species on both sides, as in H + O2 + O2 <=> HO2 + O2, for a collider and leaves it out of both.
        collider = Counter([r.third_body.name.upper()] if r.third_body and r.third_body.name != "M" else [])
        for side, words in ((r.reactants, mine.left), (r.products, mine.right)):
            assert Counter({n.upper(): v for n, v in side.items()}) + collider == {n: v for n, v in words.items() if n != "M"}, r.equation
    assert rate_gaps(gas, t, c, ours).max() < 1e-12
    # The bound can fail, for each reaction that is hidden in the sums: its rate constant changed by 1e-6.
    for number in HIDDEN:
        gas.set_multiplier(1 + 1e-6, number - 1)
        gaps = rate_gaps(gas, t, c, ours).max(axis=1)
        assert gaps[number - 1] > 0.9e-6 and np.delete(gaps, number - 1).max() < 1e-12
        gas.set_multiplier(1, number - 1)


TRUSTED = [*(f"experiments/vign1/{n}.py" for n in ("reactor", "check", "check_frame")),
           *(f"src/chemcert/{n}.py" for n in ("source", "reader", "mechanism", "check", "balance_check", "outward"))]


def code_lines(text):
    """The number of lines that hold something other than blanks, comments and docstrings."""
    skip = {tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT, tokenize.ENDMARKER}
    lines = {n for t in tokenize.generate_tokens(io.StringIO(text).readline) if t.type not in skip for n in range(t.start[0], t.end[0] + 1)}
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef)) and ast.get_docstring(node) is not None:
            lines -= set(range(node.body[0].lineno, node.body[0].end_lineno + 1))
    return len(lines)


def test_code_lines():
    assert code_lines('"""Text."""\nx = 1  # one\n\n# two\ndef f():\n    """More\n    text."""\n    return """a\nb"""\n') == 4


if __name__ == "__main__":
    ctx.prec = 256
    if sys.argv[1:] == ["lines"]:
        print("\n".join(f"{code_lines((ROOT / name).read_text())} {name}" for name in TRUSTED))
    elif sys.argv[1:] == ["cantera"]:
        for name, state in (("A", state_a), ("B", state_b)):
            t, c, ours = our_f(state)
            for n, gap in cantera_gaps(ct.Solution("gri30.yaml"), t, c, ours).items():
                print(f"{name} {n:7} {ours[n]: .10e} relative difference {gap: .1e}")
    elif sys.argv[1:] == ["reactions"]:
        for t in TEMPERATURES:
            gas = ct.Solution("gri30.yaml")
            c, ours = our_rates(t)
            for i, (gap, rate) in enumerate(zip(rate_gaps(gas, t, c, ours), ours)):
                print(f"{t} K {i + 1:3} {gas.reaction(i).equation:38} forward {rate[0]:.10e} {gap[0]:.1e}  reverse {rate[1]:.10e} {gap[1]:.1e}")
    else:
        print("\n".join(shown()))
