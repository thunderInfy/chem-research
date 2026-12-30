"""What each checker does with each field that our readers parse.

A field that a reader parses and a checker drops can make a wrong verdict without a message: the ignition checkers once took a liquid
for an ideal gas, although its thermo entry says L. So every field of every parsed object has an entry here for every checker:
  used      changing the field changes the data that the checker compares a certificate with
  refused   a value that the checker cannot handle raises an error or excludes the reaction, with this reason
  ignored   the checker reads or may read the object, and the field cannot change a verdict, for the reason given
  not given the checker never reads an attribute of an object of this class
Each entry is tested. A field or a parsed class that is added later has no entry, and test_every_field_has_an_entry fails.
A Source, the bytes of a file, is what the readers get and not what they return; tests/test_source.py is about it.

The changes are made on the parsed objects, not in the files, so that one field changes and no other. "ignored" is shown for the change
tried; that no other value matters is the reason in the table, not a result of the test."""
import dataclasses
import inspect
import sys
from collections import namedtuple
from dataclasses import replace
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from made_up import mechanism_text, thermo_text

from chemcert import balance_check, check, collision_check, collision_total_check, mechanism, reader, search, transport
from chemcert.mechanism import NOT_GAS, ORDERS, PRESSURE, RATE_FORM, UNBALANCED, read_mechanism
from chemcert.reader import Number, reactions_of, read_chemkin
from chemcert.transport import read_transport

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "reactor")
# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import check as ignition
    import check_frame
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

# --- One made-up problem that every checker accepts ---

REACTIONS = """A+B=C+C 1.0E13 0.5 100.0
REV/2.0E13 0.0 200.0/
A+C=B+C 3.0E12 0.5 50.0
A+B(+M)=D2(+M) 1.0E13 0.0 0.0
LOW/1.0E16 0.0 0.0/
C/2.0/
A+C=>D2 1.0E12 0.0 0.0
DUP
A+C=>D2 2.0E12 0.0 0.0
DUP"""
THIRD_BODY = """A+B+M=D2+M 1.0E16 0.0 0.0
REV/1.0E15 0.0 0.0/
C/2.0/
DUP
A+B+M=D2+M 2.0E16 0.0 0.0
REV/2.0E15 0.0 0.0/
C/2.0/
DUP"""
PRESSURES = """A+B=>C+C 1.0E13 0.0 0.0
PLOG/1.0 1.0E13 0.0 0.0/
PLOG/10.0 2.0E13 0.0 0.0/"""
# cp and the entropy differ between the species and jump at Tmid. The zeros are printed with an exponent.
PLOG_WITH_M = PRESSURES.replace("A+B=>C+C", "A+B+M=>C+C+M")
THERMO = {name: (composition, [2.5 + k, k * 1e-4, 0, 0, 0, 100 * k, k], [2.6 + k, k * 2e-4, 0, 0, 0, 90 * k, 2 * k])
          for k, (name, composition) in enumerate([("A", "H   1"), ("B", "H   1"), ("C", "H   1"), ("D2", "H   2")], 1)}
TRANSPORT = """A   0  100.0  3.0  0.0  0.0  0.0
B   0  200.0  3.0  0.0  0.0  0.0
C   0  300.0  3.5  0.0  0.0  0.0
D2  1  400.0  4.0  0.0  0.8  280.0
"""


def parsed(reactions=REACTIONS):
    """The parsed objects. entry: what is done to the entries that balance_check makes; reactions: None, or the Reaction objects."""
    return SimpleNamespace(mechanism=read_mechanism(mechanism_text(reactions)), thermo=read_chemkin(thermo_text(**THERMO)),
                           transport=read_transport(TRANSPORT), entry=lambda e: e, reactions=None)


# --- What a checker compares a certificate with. Balls are printed with their radius. ---

@cache
def certificates():
    """Of the unchanged files. Making them reads the parsed classes, so a test that patches such a class calls this before."""
    base = parsed()
    return tuple(search.certify(base.thermo, reactions_of(base.mechanism)))


def seen_by_check(files):
    reactions = files.reactions or reactions_of(files.mechanism)
    out = {}
    for i, certificate in enumerate(certificates()):
        try:
            check.verify(certificate, files.thermo, reactions)
        except check.Rejected as err:
            out["certificate", i] = str(err)
    for name, s in files.thermo.species.items():
        boxes = [check.interval(a, rounding, False) for rounding in ("nearest", "truncate") for a in s.high + s.low]
        cp = [(check.cp_polynomial(s, side, check.CP_COMPATIBLE, "nearest"), check.side_range(s, side)) for side in ("low", "high")]
        out[name] = check.claims_for(s), boxes, cp, check.g_jump(s)
    return out


def seen_by_balance(files):
    classify = balance_check.classify

    def changed(*arguments):
        entries, excluded = classify(*arguments)
        return [files.entry(e) for e in entries], excluded
    with patch.object(balance_check, "classify", changed):
        p = balance_check.Problem(files.mechanism, files.thermo)
    out = {"assumed": balance_check.assumptions(next(iter(balance_check.CLAIMS)), files.mechanism.energy_unit),
           "excluded": [(line, reason) for line, _, reason in p.excluded], "range": p.entries and p.temperature_range()}
    for i, e in enumerate(p.entries):
        out[e.name] = (e.nu, [str(form.at(F(500))) for ends in p.ends.values() for form in ends[i]],
                       [str(p.own_ln_kc(e, F(t))) for t in (500, 1500)])
    return out


def ratios(directions, problem):
    out = {}
    for name, direction in directions.items():
        for text, (at_pressure, _) in direction.slices().items():
            ratio = collision_check.Ratio(at_pressure, problem)
            out[name, text] = direction.label, direction.kind, [str(f(F(t))) for f in (ratio.at, ratio.within_digits) for t in (500, 1500)]
    return out


def collision_problem(files):
    return collision_check.Problem(files.mechanism, files.thermo, files.transport, F(300), F(3000))


def seen_by_collision(files):
    p = collision_problem(files)
    return {**ratios(p.directions, p), "assumed": collision_check.assumptions(p.definition, files.mechanism.energy_unit, p.labelled),
            "excluded": [(line, way, reason) for line, way, _, reason in p.excluded]}


def seen_by_total(files):
    totals = collision_total_check.Totals(collision_problem(files))
    return {**ratios(totals.sums, totals.problem), **totals.apart(),
            "assumed": collision_total_check.assumptions(totals.problem.definition, files.mechanism.energy_unit,
                                                         totals.problem.labelled),
            "left out": {name: (collision_total_check.left_out(pair), [pair.extends(totals.problem, F(t)) for t in (300, 1000, 3000)])
                         for name, pair in totals.sums.items()}}


def seen_by_ignition(files):
    """The exact data of the reactor below and above Tmid. The two files are only names here: what they parse to is given."""
    first, second = (SimpleNamespace(sha256=name, columns=name) for name in ("mechanism", "thermo"))
    out = {}
    with patch.object(ignition, "read_mechanism", lambda _: files.mechanism), patch.object(ignition, "thermo_of", lambda _: files.thermo):
        for t0 in ("700", "1000"):
            found = vars(ignition.reactor_of(dict(mechanism="mechanism", thermo="thermo", t0=t0, pressure="101325",
                                                  moles={"A": "1", "B": "1"}, base=["A", "D2"]), first, second))
            # The line number of a reaction is for messages
            out[t0] = {**found, "reactions": [{k: v for k, v in r.items() if k != "line"} for r in found["reactions"]]}
    return out


SEEN = {"check": seen_by_check, "balance": seen_by_balance, "collision": seen_by_collision, "total": seen_by_total,
        "ignition": seen_by_ignition}  # vign1/check.py and vign1/check_frame.py, see test_both_ignition_checkers_...


# --- Changes of one field ---

def lines(*which, **fields):
    """Change these reaction lines. A function is applied to the old value."""
    def change(files):
        found = list(files.mechanism.reactions)
        for i in which or range(len(found)):
            found[i] = replaced(found[i], fields)
        files.mechanism = replace(files.mechanism, reactions=tuple(found))
    return change


def replaced(item, fields):
    return replace(item, **{k: v(getattr(item, k)) if callable(v) else v for k, v in fields.items()})


def whole(**fields):
    def change(files):
        files.mechanism = replaced(files.mechanism, fields)
    return change


def thermo(**fields):
    def change(files):
        files.thermo = replaced(files.thermo, fields)
    return change


def species(name, /, **fields):
    return thermo(species=lambda old: {**old, name: replaced(old[name], fields)})


def number(**fields):
    """The A, n and E of two lines, and all numbers of the thermo ranges of A."""
    def one(old):
        return replaced(old, fields)

    def rate(old):
        return old and replace(old, a=one(old.a), n=one(old.n), e=one(old.e))

    def change(files):
        lines(0, 1, forward=rate, reverse=rate)(files)
        species("A", high=lambda old: tuple(map(one, old)), low=lambda old: tuple(map(one, old)))(files)
    return change


def rate_number(name):
    return lines(0, 1, forward=lambda old: replace(old, **{name: Number("7.0", F(7), F(1, 10), False)}))


def entry(**fields):
    def change(files):
        files.entry = lambda e: replaced(e, fields)
    return change


def reaction(**fields):
    def change(files):
        files.reactions = [replaced(r, fields) for r in reactions_of(files.mechanism)]
    return change


def lennard_jones(**fields):
    return entries(lambda old: {name: [replaced(x, fields) for x in found] for name, found in old.items()})


def entries(function):
    def change(files):
        files.transport = transport.Transport(function(files.transport.entries), files.transport.remarks)
    return change


def transport_remarks(files):
    files.transport = transport.Transport(files.transport.entries, ("x",))


# --- The table ---

Cell = namedtuple("Cell", "status text change on", defaults=(None, REACTIONS))


def used(text="", change=None, on=REACTIONS):
    return Cell("used", text, change, on)


def refused(text, change=None, on=REACTIONS):
    """text: part of the message, or the reason for which the reaction is excluded."""
    return Cell("refused", text, change, on)


def ignored(text, change=None, on=REACTIONS):
    return Cell("ignored", text, change, on)


NOT_GIVEN = Cell("not given", "")
NO_RATES = ignored("ln Kc follows from the equation and the thermo data alone")
REMARK = ignored("a text for the reader of the output, which every program prints beside its verdict")
LABEL = ignored("a line number for messages")
LEFT_OUT = ignored("the reaction is excluded for its falloff form")
OWN_COPY = ignored("the key in the dict of species is the same name, and it is the one that is used")
AS_PRINTED = ignored("the file is taken exactly as printed, so only the value counts")
ONLY_VALUE = ignored("the value and the unit of the last digit are parsed from it")
CHOSEN = ignored("which entry counts is chosen by an option of the reader, and a remark names the species")
SAID = ignored("the verdict is about the reactions that were read, and a remark says which lines were not")
OTHER_THERMO = ignored("the verdict is about the data of the thermo file, and a remark says that this section was not used")
RANGE = collision_check.THERMO_RANGE
# The sums say only that every reverse rate constant of B + C is left out; the forward ones need no Kc
NO_KC = refused("['B + C', '10r']")


def row(change, check, balance, collision, total, ignition):
    return change, dict(zip(SEEN, (check, balance, collision, total, ignition), strict=True))


def only(name, change, cell):
    return row(change, *(cell if name == checker else NOT_GIVEN for checker in SEEN))


def lj(change, cell):
    return row(change, NOT_GIVEN, NOT_GIVEN, cell, cell, NOT_GIVEN)


half = {"D2": F(1)}
TABLE = {
    "RateLine.line": row(lines(line=lambda n: n + 100), used("key of a jump"), used("in the name of an entry"),
                         used("in the name of a direction"), used("in the name of a sum"), LABEL),
    "RateLine.equation": row(lines(equation="X"), used("key of a jump"), used("in the name of an entry"),
                             ignored("only a label: a certificate names a direction by line and reactants"),
                             used("in the lists of what is left out, which the certificate repeats"),
                             ignored("only a label: the sides, the arrow and the third body are parsed fields")),
    "RateLine.arrow": row(lines(1, arrow="=>"), used(), used("in the reason of the exclusion"), used(), used(), used()),
    "RateLine.left": row(lines(0, 1, left=half), used(), used(), used(), used(), used()),
    "RateLine.right": row(lines(0, 1, right=half), used(), used(), used(), used(), used("", lines(0, right=half))),
    "RateLine.collider": row(lines(1, collider="C"), ignored("a collider stands on both sides, so it does not change Kc"),
                             refused(PRESSURE), refused(collision_check.NO_LOW), refused(collision_check.NO_LOW),
                             refused("one named collider", lines(2, collider="C"))),
    "RateLine.forward": row(lines(0, 1, forward=lambda old: replace(old, a=old.n)), NO_RATES, used(), used(), used(), used()),
    "RateLine.reverse": row(lines(0, reverse=None), used("REV: Kc is not used"), used(), used(), used(), used()),
    "RateLine.duplicate": row(lines(duplicate=False), NO_RATES,
                              ignored("every line is counted, marked or not, and a remark names repeats without the mark"),
                              ignored("every line is counted, marked or not, and a remark names repeats without the mark"),
                              ignored("every line is counted, marked or not, and a remark names repeats without the mark"),
                              refused("not all marked DUPLICATE")),
    "RateLine.efficiencies": row(lines(2, efficiencies={"C": F(5)}), NO_RATES,
                                 used("lines with the same efficiencies are one entry", lines(0, efficiencies={"C": F(5)}), THIRD_BODY),
                                 refused(collision_check.PLOG_EFFICIENCIES, lines(0, efficiencies={"C": F(5)}), PLOG_WITH_M),
                                 ignored("a rate with a third body is left out; it vanishes as [M] -> 0 for any efficiencies"), used()),
    "RateLine.keywords": row(lines(0, keywords=("LT",), data=("1.0 2.0",)), NO_RATES, refused(RATE_FORM), refused(RATE_FORM),
                             refused(RATE_FORM), refused("this rate form is not supported")),
    "RateLine.orders": row(lines(0, orders={("FORD", "A"): F(2)}), NO_RATES, refused(ORDERS), refused(ORDERS), refused(ORDERS),
                           refused("orders other than mass action")),
    "RateLine.data": row(lines(2, data=("-1.0E16 0.0 0.0",)), NO_RATES, ignored("a line with any keyword that has data is excluded"),
                         used("PLOG; not used for the printed kinf of a line with LOW, TROE or SRI",
                              lines(0, data=("1.0 1.0E13 0.0 0.0", "10.0 5.0E13 0.0 0.0")), PRESSURES),
                         used("PLOG, and whether a falloff rate vanishes as [M] -> 0; not used for the printed kinf of a line with "
                              "LOW, TROE or SRI"), used("LOW", lines(2, data=("3.0E16 0.0 0.0",)))),
    "Mechanism.energy_unit": row(whole(energy_unit="cal/mol"), NO_RATES, used(), used(), used(), used()),
    "Mechanism.species": row(whole(species=lambda old: old[::-1]), *[ignored(
        "the reader has compared the equations with it; a species in no reaction is in no claim about reactions")] * 4,
        used("which species the reactor has, and their order")),
    "Mechanism.reactions": row(whole(reactions=lambda old: old[2:]), used(), used(), used(), used(), used()),
    "Mechanism.remarks": row(whole(remarks=("x",)), *[REMARK] * 5),
    "Mechanism.unread": row(whole(unread=((99, "A=B"),)), *[SAID] * 4, refused("were not read")),
    "Mechanism.thermo_lines": row(whole(thermo_lines=((99, "x"),)), *[OTHER_THERMO] * 4, refused("has data in its THERMO section")),
    "Arrhenius.a": row(rate_number("a"), NOT_GIVEN, used(), used(), used(), used()),
    "Arrhenius.n": row(rate_number("n"), NOT_GIVEN, used(), used(), used(), used()),
    "Arrhenius.e": row(rate_number("e"), NOT_GIVEN, used(), used(), used(), used()),
    "Number.text": row(number(text="x"), ONLY_VALUE, ONLY_VALUE, *[used(
        "names a PLOG pressure", lines(0, data=("1.00 1.0E13 0.0 0.0", "10.0 2.0E13 0.0 0.0")), PRESSURES)] * 2, ONLY_VALUE),
    "Number.value": row(number(value=F(2)), used(), used(), used(), used(), used()),
    "Number.unit": row(number(unit=F(1, 3)), used(), used(), used("within the digits"), used("within the digits"), AS_PRINTED),
    "Number.has_exponent": row(number(has_exponent=lambda old: not old), used("a zero with an exponent is exact"),
                               used("a zero with an exponent is exact"), used("within the digits"), used("within the digits"), AS_PRINTED),
    "Entry.name": only("balance", entry(name=lambda old: old + "X"), used("names the entry in a certificate")),
    "Entry.nu": only("balance", entry(nu={"A": F(-2), "D2": F(1)}), used()),
    "Entry.forward": only("balance", entry(forward=lambda old: old * 2), used()),
    "Entry.reverse": only("balance", entry(reverse=lambda old: old * 2), used()),
    "Entry.members": only("balance", entry(members=5), ignored("a count for the report; the terms themselves are in forward and reverse")),
    "Entry.fractional": only("balance", entry(fractional=True), ignored("a mark for the report; the coefficients are in nu, exact")),
    "Species.name": row(species("A", name="X"), *[OWN_COPY] * 5),
    "Species.line": row(species("A", line=99), *[LABEL] * 5),
    "Species.phase": row(species("A", phase="L"), used("cp/R >= 5/2 is claimed for a gas only; the phase cancels in a jump at Tmid"),
                         *[refused(NOT_GAS)] * 3,  # a blank phase is taken as a gas, and the output says so: test_printed_kinf.py
                         refused("has the phase 'L'")),  # and a blank one: test_vign1_attack_frame.py
    "Species.composition": row(species("A", composition={"H": F(3)}), ignored(
        "a jump is computed for the equation as it is written, balanced or not, and the claim says no more"),
        refused(UNBALANCED), refused(UNBALANCED), NO_KC, refused("does not balance")),
    "Species.tlow": row(species("A", tlow=lambda old: replace(old, value=F(400))), used(), used(), refused(RANGE), NO_KC, used()),
    "Species.tmid": row(species("A", tmid=lambda old: replace(old, value=F(1600))), used(), used(), used(), used(), used()),
    "Species.thigh": row(species("A", thigh=lambda old: replace(old, value=F(2000))), used(), used(), refused(RANGE), NO_KC, used()),
    "Species.high": row(species("A", high=lambda old: old[::-1]), used(), used(), used(), used(), used()),
    "Species.low": row(species("A", low=lambda old: old[::-1]), used(), used(), used(), used(), used()),
    "Thermo.source": row(thermo(source="yaml"), used("an assumption about the digits"), ignored("the thermo data are taken as printed"),
                         *[ignored("bounds take the data as printed; a YAML file can only drop zeros, which widens the digits, so what is "
                                   "refuted within them stays so")] * 2, AS_PRINTED),
    "Thermo.species": row(thermo(species=lambda old: {**old, "A": old["B"]}), used(), used(), used(), used(), used()),
    "Thermo.remarks": row(thermo(remarks=("x",)), *[REMARK] * 5),
    "Thermo.repeated": row(thermo(repeated={"A": True}), *[CHOSEN] * 5),
    "Reaction.line": only("check", reaction(line=lambda n: n + 100), used("key of a jump")),
    "Reaction.equation": only("check", reaction(equation="X"), used("key of a jump")),
    "Reaction.reversible": only("check", reaction(reversible=False), used()),
    "Reaction.explicit_reverse": only("check", reaction(explicit_reverse=True), used()),
    "Reaction.photon": only("check", reaction(photon=True), used()),
    "Reaction.nu": only("check", reaction(nu={"A": F(-2), "D2": F(1)}), used()),
    "LennardJones.line": lj(lennard_jones(line=99), LABEL),
    "LennardJones.eps": lj(lennard_jones(eps=lambda old: replace(old, value=old.value * 2)), used()),
    "LennardJones.sigma": lj(lennard_jones(sigma=lambda old: replace(old, value=old.value * 2)), used()),
    "Transport.entries": lj(entries(lambda old: {**old, "A": old["D2"]}), used()),
    "Transport.remarks": lj(transport_remarks, REMARK),
}
PARSED = {c.__name__: c for module in (reader, mechanism, transport) for c in vars(module).values()
          if inspect.isclass(c) and c.__module__ == module.__name__ and not issubclass(c, (Exception, dict))}
CASES = [pytest.param(field, checker, id=f"{field}-{checker}") for field, (_, cells) in TABLE.items() for checker in cells]


def fields_of(cls):
    if dataclasses.is_dataclass(cls):
        return {f.name for f in dataclasses.fields(cls)}
    assert cls is transport.Transport, f"say here how to list the fields of {cls.__name__}"
    return {name for name in vars(parsed().transport) if not name.startswith("_")}


def test_every_field_has_an_entry():
    """If this fails after a field was added: say in TABLE what each checker does with it, and how a change of it shows that."""
    assert {f"{name}.{field}" for name, cls in PARSED.items() for field in fields_of(cls)} == set(TABLE)


def test_the_unchanged_problem_is_accepted_and_seen_the_same_twice():
    for seen in SEEN.values():
        assert repr(seen(parsed())) == repr(seen(parsed()))
    assert not any("certificate" in key for key in seen_by_check(parsed()))
    problem = seen_by_balance(parsed()), seen_by_collision(parsed())
    assert "8: A+B=C+C" in problem[0] and {("8f", None), ("8r", None), ("10f", None), ("10r", None)} <= set(problem[1])


@pytest.mark.parametrize("field, checker", CASES)
def test_an_entry_is_true(field, checker):
    change, cells = TABLE[field]
    cell = cells[checker]
    if cell.status == "not given":
        def read(self, name):
            raise AssertionError(f"{checker} reads {field.split('.')[0]}.{name}")
        files = parsed()
        certificates()  # not under the patch: the search may read the class, only the checker may not
        with patch.object(PARSED[field.split(".")[0]], "__getattribute__", read):
            SEEN[checker](files)
        return
    before, files = parsed(cell.on), parsed(cell.on)
    before = repr(SEEN[checker](before))
    (cell.change or change)(files)
    try:
        after = repr(SEEN[checker](files))
    except (ValueError, check.Rejected) as err:
        assert cell.status == "refused" and cell.text in str(err), f"{type(err).__name__}: {err}"
        return
    if cell.status == "ignored":
        assert cell.text and after == before
    elif cell.status == "used":
        assert after != before
    else:
        assert after.count(cell.text) > before.count(cell.text)


@pytest.mark.parametrize("keyword, one, other", [("TROE", "0.5 100.0 1000.0", "0.9 50.0 2000.0 300.0"),
                                                 ("SRI", "0.5 100.0 1000.0 1.0 0.0", "0.9 50.0 2000.0 7.0 1.0")])
def test_the_printed_kinf_does_not_depend_on_low_troe_or_sri(keyword, one, other):
    """The entries of RateLine.data say so, and it holds for the efficiencies too. The line is tested alone and in the second sums."""
    found = []
    for low, data, efficiency in (("1.0E16 0.0 0.0", one, 2), ("3.0E15 1.0 50.0", other, 0)):
        files = parsed()
        lines(2, keywords=("LOW", keyword), data=(low, data), efficiencies={"C": F(efficiency)})(files)
        found.append([{key: value for key, value in seen(files).items() if isinstance(value, tuple) and kind in value} for seen, kind in (
            (seen_by_collision, collision_check.HIGH_PRESSURE), (seen_by_total, collision_total_check.AT_HIGH_PRESSURE))])
    assert found[0] == found[1] and all(found[0])


def test_both_ignition_checkers_take_their_reactor_from_the_same_function():
    """So one column of the table holds for vign1/check.py and vign1/check_frame.py."""
    assert check_frame.reactor_of is ignition.reactor_of and check_frame.Model is ignition.Model
    for module in (ignition, check_frame):
        assert "Model(reactor_of(" in inspect.getsource(module)
    assert not {"read_mechanism", "thermo_of", "Reactor"} & set(vars(check_frame))
