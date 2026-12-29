"""The rate reader and the choice of testable reactions, on made-up mechanisms."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

import pytest
from cantera import ck2yaml
from made_up import compare_rates, ln_kc_differences, mechanism_text, problem, thermo_text, with_phase
from ruamel.yaml import YAML

from chemcert import mechanism as m
from chemcert.mechanism import parse_rate_number, read_mechanism
from chemcert.reader import ReadError, Uses, read_chemkin


def read(reactions, units=""):
    return read_mechanism(mechanism_text(reactions, units))


@pytest.mark.parametrize("text, value", [("4.8749+04", F(48749)), ("1.5-3", F("0.0015")), ("-2.+10", F(-2 * 10**10)),
                                         ("1.2D3", F(1200)), ("1E5", F(10**5)), ("-7", F(-7))])
def test_numbers(text, value):
    number = parse_rate_number(text)
    assert (number.text, number.value) == (text, value)


def test_number_without_exponent_letter_keeps_its_last_digit():
    # Half a unit in the last place is half of the exponent form's `unit`, so both spellings must agree.
    assert parse_rate_number("4.8749+04").unit == parse_rate_number("4.8749E+04").unit == 1
    assert parse_rate_number("0.0+00").has_exponent  # so this zero is exact, as 0.0E+00 is


@pytest.mark.parametrize("text", ["1.2.3", "1+2+3", "x", "+", "1E", "nan"])
def test_bad_numbers(text):
    with pytest.raises(ValueError):
        parse_rate_number(text)


@pytest.mark.parametrize("units, expected", [("", "cal/mol"), ("KCAL/MOLE MOLES", "kcal/mol"), ("kelvins", "K"),
                                             ("KJOULES/MOLE", "kJ/mol"), ("JOULES/MOLE", "J/mol")])
def test_units(units, expected):
    assert read("A=B 1 0 0", units).energy_unit == expected


@pytest.mark.parametrize("units", ["MOLECULES", "EVOLTS", "FURLONGS"])
def test_unsupported_units_are_errors(units):
    with pytest.raises(ReadError, match="not supported"):
        read("A=B 1 0 0", units)


def test_reaction_lines():
    first, second, third = read("""
        A + m = B + m  1.5+3 0.5 100.  ! a comment
        rev / 2 0 0 /
        A/2.0/ B/0/  dup
        P+ + E => A    1 0 0
        A+2B=C+D2      1 0 0
    """).reactions
    assert (first.left, first.right) == ({"A": 1, "M": 1}, {"B": 1, "M": 1})
    assert first.nu == {"A": -1, "B": 1}
    assert [x.value for x in (first.forward.a, first.forward.n, first.forward.e)] == [1500, F(1, 2), 100]
    assert first.reverse.a.value == 2 and first.duplicate and first.efficiencies == {"A": 2, "B": 0}
    assert second.nu == {"P+": -1, "E": -1, "A": 1} and second.arrow == "=>"
    assert third.nu == {"A": -1, "B": -2, "C": 1, "D2": 1}


@pytest.mark.parametrize("reactions, complaint", [
    ("A=B 1 0", "three numbers"), ("A=Q 1 0 0", "equation"), ("A+M=B 1 0 0", "one side only"),
    ("A=B 1 0 0\nREV/1 0/", "expected 3 numbers"), ("A=B 1 0 0\nREV/1 0 0/\nREV/1 0 0/", "given twice"),
    ("A=>B 1 0 0\nREV/1 0 0/", "irreversible"), ("A=B 1 0 0\nFOO/1/", "unknown keyword"),
    ("A=B 1 0 0\nFOO", "not a keyword"), ("A=B 1 0 0\nA/2/", "no third body"),
    ("A+M=B+M 1 0 0\nA/2/ A/3/", "given twice"), ("REV/1 0 0/", "no reaction before it"),
    ("A=B 1 0 x", "not a number"), ("A=B=C 1 0 0", "equation"), ("A(+M)=B 1 0 0", "one side only"),
    ("A=B 1 0 0\n/1 2/", "cannot read"), ("A=B 1 0 0\nFORD/Q 1/", "unknown species"),
    ("A=B 1 0 0\nFORD/A 1/ FORD/A 1/", "given twice"), ("! nothing", "no reactions found"),
    ("A=B 1 0 0\nREACTIONS\nB=C 1 0 0", "a second REACTIONS")])
def test_unreadable_lines_are_errors(reactions, complaint):
    with pytest.raises(ReadError, match=complaint):
        read(reactions)


def test_species_listed_twice_is_reported():
    text = mechanism_text("A=B 1 0 0").replace("SPECIES\nA", "SPECIES\nA A")
    assert read_mechanism(text).remarks == ("listed twice under SPECIES, counted once: A",)
    assert read("A=B 1 0 0").remarks == ()


def test_a_species_named_like_the_third_body_or_a_keyword():
    text = mechanism_text("A=B 1 0 0\nREV/2 0 0/")
    with pytest.raises(ReadError, match="cannot be told from the third body"):
        read_mechanism(text.replace("SPECIES\nA", "SPECIES\nM A"))
    for name in ("REV", "rev"):  # REV/2 0 0/ could be the reverse rate or an efficiency
        with pytest.raises(ReadError, match="is a keyword and the name of a species: rename the species"):
            read_mechanism(text.replace("SPECIES\nA", f"SPECIES\n{name} A"))


def test_sections():
    """Names on the SPECIES line itself, a section without END, and '=' outside the reactions."""
    for after, unread in (("THERMO\nQ = 1 2 3\nEND", [5, 10]), ("ELEMENTS\nQ\nEND", [10])):
        text = f"SPECIES A B\nC\nEND\n{after}\nREACTIONS\nA=B 1 0 0\nEND\nA=C 1 0 0\n"
        found = read_mechanism(text)
        assert found.species == ("A", "B", "C") and [r.equation for r in found.reactions] == ["A=B"]
        assert [line for line, _ in found.unread] == unread
        assert found.remarks[-1] == f"IGNORED {len(unread)} lines with '=', which are not read as reactions: {', '.join(map(str, unread))}"
        with pytest.raises(ReadError, match="SPECIES .line 1. is still open: write END"):
            read_mechanism(text.replace("C\nEND\n", "C\n"))
    unclosed = read_mechanism(mechanism_text("A=B 1 0 0").replace("E\nEND\nREAC", "E\nREAC"))
    assert unclosed.remarks == ("SPECIES has no END: REACTIONS on line 6 closes it",) and len(unclosed.reactions) == 1


@pytest.mark.parametrize("reactions, reasons", [
    ("A+B(+M)=D2(+M) 1 0 0\nREV/1 0 0/\nLOW/1 0 0/", [m.PRESSURE]),
    ("A(+M)=B(+M) 1 0 0\nREV/1 0 0/", [m.PRESSURE]),
    ("A=B 1 0 0\nREV/1 0 0/\nPLOG/1 1 0 0/", [m.PRESSURE]),
    ("A=B 1 0 0\nREV/1 0 0/\nLT/1 1/", [m.RATE_FORM]),
    ("A=B 1 0 0\nREV/1 0 0/\nFORD/A 0.5/", [m.ORDERS]),
    ("A=D2 1 0 0\nREV/1 0 0/", [m.UNBALANCED]),
    ("A=P+ 1 0 0\nREV/1 0 0/", [m.UNBALANCED]),  # the hydrogen balances, the charge does not
    ("A=B 1 0 0", [m.FROM_THERMO]),
    ("A=B 1 0 0\nREV/1 0 0/\nDUP\nA=B 1 0 0\nDUP", [m.SHARED, m.FROM_THERMO]),
    ("A=>B 1 0 0", [m.NO_REVERSE]),
    ("A=B 1 0 0\nREV/0 0 0/", [m.ZERO_REVERSE]),
    ("A=B 0 0 0\nREV/1 0 0/", [m.ZERO_FORWARD]),
    ("A+M=>B+M 1 0 0\nA/2/\nB+M=>A+M 1 0 0\nA/3/", [m.COLLIDERS] * 2),
    ("A=B 1 0 0\nREV/1 0 0/", []),
    ("A=B 1 0 0\nREV/1 0 0/\nFORD/A 1/", []),  # the order that mass action has anyway
    ("A=B 1 0 0\nREV/1 0 0/\nFORD/C 1/", [m.ORDERS]),  # C does not react
    ("A(+M)=B(+M) 1 0 0\nREV/1 0 0/\nA/2/", [m.PRESSURE]),
    ("A+M=B+M 0 0 0\nREV/1 0 0/\nA/2/\nA+M=>B+M 1 0 0\nA/3/", [m.COLLIDERS] * 2),
    ("A=P++E 1 0 0\nREV/1 0 0/", []),
    ("A+M=>B+M 1 0 0\nA/1.0/\nB+M=>A+M 1 0 0", [])])  # an efficiency of 1 changes nothing
def test_each_exclusion(reactions, reasons):
    p = problem(reactions)
    assert [reason for _, _, reason in p.excluded] == reasons
    # every line is either excluded or in one entry, never both
    assert sum(e.members for e in p.entries) + len(p.excluded) == len(p.mechanism.reactions)


@pytest.mark.parametrize("phase, reasons", [("L", [m.NOT_GAS]), ("S", [m.NOT_GAS]), ("C", [m.NOT_GAS]), ("G", []), ("", [])])
def test_a_reaction_of_a_species_that_is_not_a_gas_is_excluded(phase, reasons):
    """Kc = Kp (p0/RT)^(sum of nu) counts every species as an ideal gas. C does not react, so its phase says nothing."""
    p = problem("A=B 1 0 0\nREV/1 0 0/\nA+B=D2 1 0 0\nREV/1 0 0/")
    assert p.excluded == []
    excluded = m.classify(p.mechanism, with_phase(p.thermo, "D2", phase))[1]
    assert excluded == [(10, "A+B=D2", reason) for reason in reasons]
    assert m.classify(p.mechanism, with_phase(p.thermo, "C", phase))[1] == []


def test_photon():
    """HV needs no declaration. It has no composition, so the balance of the line is not decided."""
    photon, plain = read("A=>B+HV 1 0 0\nA=>B 1 0 0").reactions
    assert (photon.right, photon.keywords, plain.keywords) == ({"B": 1, "HV": 1}, ("HV",), ())
    with pytest.raises(ReadError, match="no thermo data"):
        m.imbalance(photon, read_chemkin(thermo_text()))
    declared = read_mechanism("SPECIES A HV END\nREACTIONS\nA=HV 1 0 0\nEND\n").reactions
    assert declared[0].keywords == ()  # a species of that name is a species


def test_imbalance_is_products_minus_reactants():
    assert m.imbalance(read("A=D2+E 1 0 0").reactions[0], read_chemkin(thermo_text())) == {"H": 1, "E": 1}


def test_missing_thermo_is_an_error():
    thermo = read_chemkin("\n".join(line for k, line in enumerate(thermo_text().splitlines()) if not 2 <= k < 6))
    assert "A" not in thermo.species
    with pytest.raises(ReadError, match="no thermo data"):
        m.classify(read("A=B 1 0 0\nREV/1 0 0/"), thermo)


def test_channels_with_the_same_rate_law_are_summed():
    p = problem("""
        A=B 1 0 0
        REV/2 0 0/
        B=A 3 0 0
        REV/5 0 0/
        A+M=B+M 7 0 0
        REV/7 0 0/
        A=>C 1 0 0
        C=>A 1 0 0
        A+A=1.5B+0.5C 1 0 0
        REV/1 0 0/
    """)
    assert [e.name.split(":")[0] for e in p.entries] == ["8+10", "12", "14+15", "16"]
    first = p.entries[0]
    assert Counter(k.a.value for k in first.forward) == Counter([1, 5])
    assert Counter(k.a.value for k in first.reverse) == Counter([2, 3])
    assert [e.fractional for e in p.entries] == [False, False, False, True]
    assert m.undeclared(p.mechanism, p.entries) == ["8+10: A=B", "14+15: A=>C"]
    declared = problem("A=B 1 0 0\nREV/2 0 0/\nDUP\nA=B 3 0 0\nREV/2 0 0/\nDUP")
    assert len(declared.entries) == 1 and m.undeclared(declared.mechanism, declared.entries) == []


def test_column_79_and_lowercase_third_body():
    text = thermo_text()
    card = next(line for line in text.splitlines() if line.startswith("A "))
    thermo = read_chemkin(text.replace(card, card[:78] + "1" + card[79:]))
    assert "column 79" in thermo.remarks[0] and thermo.remarks[0].endswith(": A")
    assert thermo.species == read_chemkin(text).species and read_chemkin(text).remarks == ()
    with pytest.raises(ReadError, match="column 79"):
        read_chemkin(text.replace(card, card[:78] + "x" + card[79:]))


def test_rates_and_ln_kc_equal_cantera(tmp_path):
    reactions = """
        A+M=B+M        1.5E3 0.5 100.
        REV/2.5E2 -0.5 10./
        A/2.0/ B/0/
        A=B            1 0 0
        REV/3 0 0/
        DUP
        A=B            2 1 0
        REV/4 0 5/
        DUP
        A+A=D2         1E12 0 0
        REV/1E10 0 900/
        A=P++E         1 0 0
        REV/1 0 0/
        A=>C           1 0 0
        A+B(+M)=D2(+M) 1 0 0
        LOW/2 0 0/
    """
    changes = {"B": ("H   1", 300, 2), "D2": ("H   2", -500, 1)}
    (tmp_path / "mech.inp").write_text(mechanism_text(reactions))
    (tmp_path / "thermo.dat").write_text(thermo_text(**changes))
    ck2yaml.convert(tmp_path / "mech.inp", tmp_path / "thermo.dat", out_name=tmp_path / "mech.yaml", quiet=True)
    p = problem(reactions, **changes)
    compare_rates(p.mechanism, tmp_path / "mech.yaml")
    for t in (300, 777, 2500):
        assert ln_kc_differences(p, tmp_path / "mech.yaml", t) == pytest.approx([0] * len(p.entries), abs=1e-11)


def test_ignored_parts_are_listed():
    """A reaction or a thermo entry that does not count must not go unnoticed."""
    text = mechanism_text("A=B 1.0E10 0 0")
    assert read_mechanism(text).remarks == ()
    after, again = read_mechanism(text + "A=C 1.0E10 0 0\n").remarks
    assert after.startswith("IGNORED 1 lines") and "A=C 1.0E10 0 0" in after and "with '='" in again
    before, again = read_mechanism("A=C 1.0E10 0 0\n" + text).remarks
    assert before.startswith("IGNORED 1 lines") and "line 1:" in before and again.endswith(": 1")
    (inside,) = read_mechanism(text.replace("REACTIONS", thermo_text() + "REACTIONS")).remarks
    assert "THERMO section of the mechanism file" in inside
    (names,) = read_mechanism(text.replace("E\nEND\nREACTIONS", "E END\nC3 C4\nREACTIONS")).remarks
    assert "C3 C4" in names


def test_species_whose_name_starts_like_a_keyword():
    text = mechanism_text("A=B 1.0E10 0 0\nA=THERMOL 1.0E10 0 0").replace("SPECIES\n", "SPECIES\nTHERMOL A2\n")
    mechanism = read_mechanism(text)
    assert {"THERMOL", "A2", "A"} <= set(mechanism.species) and mechanism.remarks == ()


def test_two_energy_units():
    with pytest.raises(ReadError, match="several energy units: K, cal/mol"):
        read_mechanism(mechanism_text("A=B 1.0E10 0 100", "CAL/MOLE KELVINS"))
    assert read_mechanism(mechanism_text("A=B 1.0E10 0 100", "CAL/MOLE MOLES CAL/MOL")).energy_unit == "cal/mol"


def test_elements_section():
    """An atomic weight changes the collision limit; anything else that is not a symbol is a line that got lost."""
    text = mechanism_text("A=B 1.0E10 0 0")
    for wrong in ("H /2.014/ E", "H/2.014/ E", "H E\nA=C 1.0E10 0 0"):
        with pytest.raises(ReadError, match="is not an element symbol|a name with '='"):
            read_mechanism(text.replace("H E\n", wrong + "\n"))
    with pytest.raises(ReadError, match="text after END"):
        read_mechanism(text.replace("H E\nEND", "H E END A=C 1 0 0"))
    assert read_mechanism(text.replace("ELEMENTS\nH E\nEND", "ELEM h e END")).remarks == ()


def test_negative_efficiency():
    """[M] could be negative then, and a sum of rates smaller than one of them."""
    with pytest.raises(ReadError, match="efficiency: negative"):
        read("A+M=B+M 1.0E10 0 0\nC/-3/")
    assert read("A+M=B+M 1.0E10 0 0\nC/0/").reactions[0].efficiencies == {"C": 0}


def test_named_colliders():
    """In A(+C)=B(+C) only C is the third body, so it must be the same on both sides and has no efficiencies."""
    for wrong in ("A(+M)=B(+D2)", "A(+C)=B(+D2)"):
        with pytest.raises(ReadError, match="one side only"):
            read(f"{wrong} 1.0E10 0 0\nLOW/1 0 0/")
    with pytest.raises(ReadError, match="no third body"):
        read("A(+C)=B(+C) 1.0E10 0 0\nLOW/1 0 0/\nD2/2/")
    different = read("A(+C)=B(+C) 1.0E10 0 0\nLOW/1 0 0/\nA(+D2)=B(+D2) 1.0E10 0 0\nLOW/1 0 0/\n"
                     "A(+M)=B(+m) 1.0E10 0 0\nLOW/1 0 0/")
    assert [r.collider for r in different.reactions] == ["C", "D2", "M"] and all(r.falloff for r in different.reactions)
    assert m.undeclared_repeats(different.reactions) == []
    assert m.undeclared_repeats(read("A(+C)=B(+C) 1.0E10 0 0\nLOW/1 0 0/\nB(+C)=A(+C) 1.0E10 0 0\nLOW/1 0 0/").reactions) == [(8, 10)]


def test_repeated_reactions_without_a_mark_are_listed():
    """Every checker prints the remarks. A sum of two lines that the author may not have meant is not a silent one."""
    twice = "A=B 1.0E10 0 0\n{0}B=A 2.0E10 0 0\n{0}"
    (remark,) = read(twice.format("")).remarks
    assert "not all marked DUPLICATE" in remark and "8 and 9" in remark
    assert read(twice.format("DUP\n")).remarks == ()


PLOG_LINE = "{} 1.0E10 0 0\nPLOG/1 1.0E10 0 0/\nPLOG/10 1.0E10 0 0/\n"


@pytest.mark.parametrize("first, second, same", [
    (PLOG_LINE.format("A+B+M=D2+M"), PLOG_LINE.format("A+B=D2"), True),
    (PLOG_LINE.format("D2+M=A+B+M"), PLOG_LINE.format("A+B=D2"), True),
    (PLOG_LINE.format("A+B+M=D2+M"), "A+B=D2 1.0E10 0 0\n", True),
    (PLOG_LINE.format("A+B+M=>D2+M"), PLOG_LINE.format("D2=>A+B"), False),
    (PLOG_LINE.format("A+B+M=D2+M"), "A+B+M=D2+M 1.0E10 0 0\n", False),  # this M is a third body
    (PLOG_LINE.format("A+B+M=D2+M"), "A+B(+M)=D2(+M) 1.0E10 0 0\nLOW/1 0 0/\n", False),
    ("A+B+M=D2+M 1.0E10 0 0\n", "A+B=D2 1.0E10 0 0\n", False)])
def test_m_on_a_plog_line_does_not_make_another_reaction(first, second, same):
    """The collision check adds up what is the same reaction here."""
    for pair in (first, second), (second, first):
        found = read("".join(pair))
        lines = [r.line for r in found.reactions]
        assert m.undeclared_repeats(found.reactions) == ([tuple(lines)] if same else [])
        assert [r for r in found.remarks if "not all marked DUPLICATE" in r] == (
            [f"the same reaction on lines that are not all marked DUPLICATE, each counted: {lines[0]} and {lines[1]}"] if same else [])
        marked = read("".join(text + "DUPLICATE\n" for text in pair)).remarks
        assert any("no other line has the same reaction" in r for r in marked) != same


def test_a_duplicate_mark_without_a_partner_is_listed():
    alone, = read("A=B 1.0E10 0 0\nDUP\nA=C 1.0E10 0 0").remarks
    assert alone == "marked DUPLICATE, but no other line has the same reaction: 8"
    assert not read("A=B 1.0E10 0 0\nDUP\nB=A 1.0E10 0 0\nDUP").remarks


def test_a_rate_line_past_column_80_is_listed():
    """Cut at column 80 its activation energy would be 170."""
    line = "A=B".ljust(60) + "  1.0E14  0.0  17041.0"
    mechanism = read(line)
    assert mechanism.reactions[0].forward.e.value == 17041
    assert mechanism.remarks == ("rate lines that pass column 80, where the CHEMKIN format ends, read whole: 8",)
    assert not read(line.replace("A=B ", "A=B").replace(" 17041.0", "17041.0").ljust(90) + "! comment").remarks


# --- Every line is accounted for: each of these lost a line, or changed what it says, before 29 December 2026 unless marked ---

def with_species(name, reactions):
    """The mechanism text in which species C is called `name`."""
    return mechanism_text(reactions).replace(" C ", f" {name} ", 1)


@pytest.mark.parametrize("word", ["SPEC", "SPECIES", "ELEM", "ELEMENTS", "THER", "THERM", "THERMO", "REAC", "REACTIONS", "spec"])
def test_only_end_may_follow_reactions(word):
    """As a reaction that starts with a species of that name, or as a second section, also after END. ELEM and REAC were refused before."""
    line = f"{word} +A=>{word}+B 1 0 0"
    with pytest.raises(ReadError, match="line 5, .*a section keyword as a name: rename the species"):
        read_mechanism(with_species(word, "A=B 1 0 0\n" + line))
    for text in (mechanism_text("A=B 1 0 0\n" + line), mechanism_text(f"A=B 1 0 0\n{word}\nC+A=>C+B 1 0 0"),
                 mechanism_text("A=B 1 0 0") + word + "\nA=C 1 0 0\n"):
        with pytest.raises(ReadError, match="only END may follow REACTIONS .line 7."):
            read_mechanism(text)


@pytest.mark.parametrize("change, complaint", [
    (("REACTIONS", "SPECIES\nQ\nEND\nREACTIONS"), "line 7, .*a second SPECIES section, the first is on line 4: join them"),
    (("REACTIONS", "ELEM O END\nREACTIONS"), "line 7, .*a second ELEMENTS section"),
    (("H E\nEND", "H E"), "ELEMENTS .line 1. is still open"),
    (("E\nEND\nREAC", "E\nTHERMO\nEND\nREAC"), "SPECIES .line 4. is still open"),
    (("E\nEND\nREAC", "E\nTRANSPORT\nEND\nREAC"), "SPECIES .line 4. is still open"),  # was a species TRANSPORT
    (("A=C 1 0 0", "END +A=>END+C 1 0 0"), "line 9, .*text after END"),
    ((" C ", " C A=C "), "line 5, .*a name with '='"),
    (("REACTIONS KELVINS\n", ""), "no reactions found"),  # refused before
    (("E\nEND\nREACTIONS KELVINS", "E"), "a name with '='|numbers"),
    ((" C ", " C END "), "line 5, .*text after END")])  # a remark before
def test_a_section_that_could_hide_a_line(change, complaint):
    text = mechanism_text("A=B 1 0 0\nA=C 1 0 0")
    assert text.count(change[0]) == 1 and len(read_mechanism(text).reactions) == 2
    with pytest.raises(ReadError, match=complaint):
        read_mechanism(text.replace(*change))


def test_a_blank_inside_a_name():
    """A=B 2 0 0 0 was read as A=B2 with A = 0, and n and E one place off."""
    for reaction in ("A=B 2 0 0 0", "A=B 1 0 0 A=C 1 0 0", "A A=B 1 0 0"):
        with pytest.raises(ReadError, match="a blank between"):
            read_mechanism(with_species("B2 AA", reaction))
    for reaction in ("2 A = B + C 1 0 0", "A + A(+ M) = B + C (+M) 1 0 0", "A+0.5 A <=> 1.5 B 1 0 0"):  # nothing to confuse
        assert len(read(reaction).reactions) == 1


@pytest.mark.parametrize("name, lines", [
    ("LOW", "A+M=B+M 1 0 0\nLOW/2/"), ("low", "A(+M)=B(+M) 1 0 0\nLOW/2 0 0/"), ("DUP", "A+M=B+M 1 0 0\nDUP/2/"),
    ("TROE", "A(+M)=B(+M) 1 0 0\nLOW/1 0 0/ TROE/1 2 3/")])
def test_a_species_named_like_an_auxiliary_keyword(name, lines):
    with pytest.raises(ReadError, match="is a keyword and the name of a species"):
        read_mechanism(with_species(name, lines))
    found = read_mechanism(with_species(name, "A=B 1 0 0\nDUP\nA=B 2 0 0\nDUP"))  # a bare DUP can only be the mark
    assert [r.duplicate for r in found.reactions] == [True, True]


def test_auxiliary_lines_that_say_two_things():
    for lines in ("LOW/1 0 0/\nLOW/2 0 0/", "LOW/1 0 0/ TROE/1 2 3/\nTROE/1 2 4/"):
        with pytest.raises(ReadError, match="given twice for one reaction"):
            read("A(+M)=B(+M) 1 0 0\n" + lines)
    assert read("A=B 1 0 0\nPLOG/1 1 0 0/\nPLOG/2 1 0 0/").reactions[0].keywords == ("PLOG", "PLOG")
    with pytest.raises(ReadError, match="a third body besides .[+]M.: A[+]M"):  # was refused by the reactor only
        read("A+M(+M)=B+M(+M) 1 0 0\nLOW/1 0 0/")


def test_forms_that_were_read_as_printed_or_refused_before():
    """A continuation sign, lower case and tabs."""
    with pytest.raises(ReadError, match="line 8"):
        read("A+A=&\nB+B 1 0 0")
    text = mechanism_text("A(+M)=B(+M) 1 0 0\nLOW/2 0 0/\nDUP\nA(+M)=B(+M) 1 0 0\nLOW/1 0 0/\nDUP")
    lower = text.replace("REAC", "reac").replace("END", "end").replace("LOW", "low").replace("DUP", "dup").replace("+M", "+m")
    keys = [(r.keywords, r.duplicate, r.forward) for r in read_mechanism(text).reactions]
    assert [(r.keywords, r.duplicate, r.forward) for r in read_mechanism(lower).reactions] == keys and len(keys) == 2
    tabs = read("A\t=\tB\t1\t0\t0\n\tREV\t/ 2\t0 0 /").reactions[0]
    assert (tabs.equation, tabs.reverse.a.value) == ("A=B", 2)


def test_the_account_is_a_net_of_its_own(monkeypatch):
    """With the rule for sections taken out again, the counts at the end still refuse the file. A line may not have two uses either."""
    text = mechanism_text("A=B 1 0 0\nSPECIES\nC+A=>C+B 1 0 0")
    monkeypatch.setattr(m, "_section", lambda word, line, opened, section: opened.setdefault(m.SECTIONS[word], line) and m.SECTIONS[word])
    monkeypatch.setattr(m, "_block", lambda tokens, line, section: ([t for t in tokens if t != "END"], "END" in tokens))
    with pytest.raises(ReadError, match="line 10, .*field account: 2 lines have '=', but 1 were read or named"):
        read_mechanism(text)
    uses = Uses()
    uses.add(1, "a reaction")
    with pytest.raises(ReadError, match="read twice, as a reaction and as END"):
        uses.add(1, "END")
    with pytest.raises(ReadError, match="line 3, .*did not account"):
        uses.check("A\n! a comment\nB\n")


@pytest.mark.parametrize("names, lines", [
    ("A2<", "A2< = 2A"),            # could also be A2 <= 2A
    ("A2< >A2", "A2<=>A2"),         # A2 <=> A2, or A2< = >A2
    (">A", "A=>A"),                 # A => A, or A = >A
    ("A<=>B", "A=B"), ("A=B", "A=B")])
def test_a_name_that_could_be_part_of_an_arrow(names, lines):
    """The arrow is found before the sides are read, so these were read with one of two meanings, without a remark."""
    with pytest.raises(ReadError, match="line 5, .*a name with '[<>=]'.*rename the species"):
        read_mechanism(with_species(names, f"{lines} 1 0 0"))


@pytest.mark.parametrize("names, lines", [
    ("N2/2/O", "A+M=B+M 1 0 0\nN2/2/O/3/"),   # the efficiency 3 of N2/2/O, or 2 of N2 and 3 of O
    ("N2 O N2/2/O", "A+M=B+M 1 0 0\nN2/2/O/3/"), ("C/", "A=B 1 0 0"), ("/C", "A=B 1 0 0")])
def test_a_name_with_a_slash(names, lines):
    """An auxiliary line is cut at its slashes before the names on it are looked up."""
    with pytest.raises(ReadError, match="line 5, .*a name with '/'.*auxiliary line.*rename the species"):
        read_mechanism(with_species(names, lines))


def test_an_accepted_equation_has_exactly_one_arrow():
    """No declared name has '=', '<' or '>', and an accepted side is made of names, coefficients, '+' and '(+X)' alone. So the only such
    characters of an accepted equation are those of the arrow at which it was split: one '=', and no second way to split it. Here every
    string of up to five of these characters stands between A and B, alone and with a second '=' behind."""
    accepted = {}
    for size in range(6):
        for arrow in map("".join, product("<=>", repeat=size)):
            for text in (f"A{arrow}B", f"A{arrow}B=C", f"A=B{arrow}C"):
                try:
                    found, = read(f"{text} 1 0 0").reactions
                except ReadError:
                    continue
                accepted[text] = found.arrow
                assert text == "".join(found.left) + found.arrow + "".join(found.right)
    assert accepted == {"A=B": "=", "A=>B": "=>", "A<=>B": "<=>"}


# --- The same files through Cantera's converter, which shares no code with ours ---

def cantera_equations(tmp_path, mechanism, thermo, one_file=False):
    """The reactions that ck2yaml reads from two files, or from one with the thermo cards in front of REACTIONS."""
    if one_file:
        mechanism = mechanism.replace("REACTIONS", thermo.rstrip() + "\nREACTIONS", 1)
    (tmp_path / "mech.inp").write_text(mechanism)
    (tmp_path / "thermo.dat").write_text(thermo)
    ck2yaml.convert(tmp_path / "mech.inp", None if one_file else tmp_path / "thermo.dat", out_name=tmp_path / "mech.yaml",
                    quiet=True, permissive=True)
    return [r["equation"] for r in YAML(typ="safe").load(tmp_path / "mech.yaml")["reactions"]]


def named_thermo(name):
    return thermo_text().replace(f"\n{'C':<24}", f"\n{name:<24}")


def test_cantera_sees_the_reaction_that_we_refuse(tmp_path):
    """The forged miniature: Cantera reads two reactions, our reader read one before the repair and refuses the file now."""
    text = with_species("SPEC", "A=B 1 0 0\nSPEC +A=>SPEC+B 1 0 0")
    assert cantera_equations(tmp_path, text, named_thermo("SPEC"), one_file=True) == ["A <=> B", "SPEC + A => SPEC + B"]
    with pytest.raises(ck2yaml.InputError, match="No thermo data found for species 'SPEC'"):  # the card opens a section there
        cantera_equations(tmp_path, text, named_thermo("SPEC"))
    with pytest.raises(ck2yaml.InputError, match="Unparsable line: 'SPECIES'"):
        cantera_equations(tmp_path, mechanism_text("A=B 1 0 0\nSPECIES\nC+A=>C+B 1 0 0"), thermo_text())
    with pytest.raises(ReadError):
        read_mechanism(text)
    honest = with_species("Q", "A=B 1 0 0\nQ +A=>Q+B 1 0 0")
    for one_file in (False, True):
        assert len(cantera_equations(tmp_path, honest, named_thermo("Q"), one_file)) == len(read_mechanism(honest).reactions) == 2


@pytest.mark.parametrize("word", ["THERM", "THERMO"])
def test_cantera_can_lose_a_reaction_too(tmp_path, word):
    """ck2yaml takes the first line that starts with a section word for that section: with the thermo cards in a file of their own
    it drops this reaction and the ones after it, without an error. There only our own account protects."""
    text = with_species(word, f"A=B 1 0 0\n{word} +A=>{word}+B 1 0 0\nA=D2 1 0 0")
    assert cantera_equations(tmp_path, text, named_thermo(word)) == ["A <=> B"]
    assert len(cantera_equations(tmp_path, text, named_thermo(word), one_file=True)) == 3
    with pytest.raises(ReadError, match="a section keyword as a name"):
        read_mechanism(text)
