"""The rate reader and the choice of testable reactions, on made-up mechanisms."""
from collections import Counter
from fractions import Fraction as F

import pytest
from cantera import ck2yaml
from made_up import compare_rates, ln_kc_differences, mechanism_text, problem, thermo_text

from chemcert import mechanism as m
from chemcert.mechanism import parse_rate_number, read_mechanism
from chemcert.reader import ReadError, read_chemkin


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
    with pytest.raises(ReadError, match="given twice"):  # both lines are reverse rates, not an efficiency of REV
        read_mechanism(text.replace("SPECIES\nA", "SPECIES\nREV A").replace("REV/2 0 0/", "REV/2 0 0/ REV/2 0 0/"))


def test_sections():
    """Names on the SPECIES line itself, sections that end without END, and '=' outside the reactions."""
    for after in ("THERMO\nQ = 1 2 3\nEND", "ELEMENTS\nQ\nEND"):
        found = read_mechanism(f"SPECIES A B\nC\n{after}\nREACTIONS\nA=B 1 0 0\nEND\nA=C 1 0 0\n")
        assert found.species == ("A", "B", "C") and [r.equation for r in found.reactions] == ["A=B"]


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
    (after,) = read_mechanism(text + "A=C 1.0E10 0 0\n").remarks
    assert after.startswith("IGNORED 1 lines") and "A=C 1.0E10 0 0" in after
    (before,) = read_mechanism("A=C 1.0E10 0 0\n" + text).remarks
    assert before.startswith("IGNORED 1 lines") and "line 1:" in before
    (inside,) = read_mechanism(text.replace("REACTIONS", thermo_text() + "REACTIONS")).remarks
    assert "THERMO section of the mechanism file" in inside
    (names,) = read_mechanism(text.replace("E\nEND\nREACTIONS", "E END C3 C4\nREACTIONS")).remarks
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
        with pytest.raises(ReadError, match="is not an element symbol"):
            read_mechanism(text.replace("H E\n", wrong + "\n"))
    (remark,) = read_mechanism(text.replace("H E\nEND", "H E END A=C 1 0 0")).remarks
    assert "A=C 1 0 0" in remark
    assert read_mechanism(text.replace("ELEMENTS\nH E\nEND", "ELEM h e")).remarks == ()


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
