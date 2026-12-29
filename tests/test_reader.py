from fractions import Fraction as F
from pathlib import Path

import pytest

from chemcert.reader import ReadError, parse_number, read_chemkin, read_reactions, read_thermo
from chemcert.source import Source

TEXT = (Path(__file__).parent / "data" / "synthetic.inp").read_text()
LINES = TEXT.splitlines()
JOINT = next(i for i, line in enumerate(LINES) if line.startswith("JOINT "))  # 0-based, so its line number is JOINT + 1


def put(offset, start, text):
    """The file with `text` written at 1-based column `start` of the line `offset` below the JOINT card."""
    lines = list(LINES)
    line = lines[JOINT + offset]
    lines[JOINT + offset] = line[:start - 1] + text + line[start - 1 + len(text):]
    return "\n".join(lines)


@pytest.mark.parametrize("text, value, unit", [
    (" 0.24159429E+01", F("2.4159429"), F(1, 10**7)),
    ("-1.5D-03", F("-0.0015"), F(1, 10**4)),
    ("1.0E 04", F(10000), F(1000)),
    ("1.0E- 4", F(1, 10**4), F(1, 10**5)),
    ("1000.", F(1000), F(1)),
    ("0.000", F(0), F(1, 1000)),
    ("0.00000000E+00", F(0), F(1, 10**8)),
])
def test_number(text, value, unit):
    number = parse_number(text)
    assert (number.value, number.unit, number.text) == (value, unit, text.strip())


@pytest.mark.parametrize("text", ["", ".", "1.0 5E+01", "1.0E", "1.0E+1 0", "1.0+03", "nan", "1,0", "1.0E+01x"])
def test_not_a_number(text):
    with pytest.raises(ValueError):
        parse_number(text)


def test_record():
    species = read_chemkin(TEXT).species
    assert list(species) == ["CLEAN", "INSIDE", "OUTSIDE", "JOINT", "DIP", "COND", "OTHER"]
    joint = species["JOINT"]
    assert (joint.line, joint.phase, joint.composition) == (JOINT + 1, "G", {"H": 1})
    assert (joint.tlow.value, joint.tmid.value, joint.thigh.value) == (300, 1000, 3000)
    assert [a.value for a in joint.high] == [F("2.5"), 0, 0, 0, 0, F("-745.374995"), F("4.37967491")]
    assert [a.value for a in joint.low] == [F("2.5"), 0, 0, 0, 0, F("-745.375"), F("4.37967491")]


def test_lines_outside_the_thermo_section_are_listed():
    thermo = "\n".join(TEXT[TEXT.index("THERMO"):].splitlines()[:2] + LINES[JOINT:JOINT + 4])
    assert not read_chemkin(thermo + "\nEND\n").remarks
    remark, = read_chemkin("H2 first\n" + thermo + "\nEND\nLATE card\n").remarks
    assert remark == "IGNORED 2 lines outside the THERMO section: line 1: 'H2 first', line 9: 'LATE card'"


@pytest.mark.parametrize("offset, column, text, field", [
    (1, 16, " 1.0000x000E+00", "a2 high"),
    (1, 16, "               ", "a2 high"),  # blank is not zero
    (1, 16, " 0.0000 000E+00", "a2 high"),  # Fortran may read a blank inside the digits as a zero
    (2, 46, " 1.00000000+100", "a2 low"),
    (2, 80, "4", "card number"),
    (0, 80, " ", "card number"),
    (0, 66, "  100x.0", "Tmid"),
    (0, 66, "  200.00", "temperatures"),
    (0, 66, " 1000.0050", "Tmid"),  # runs past column 73, and that changes the value
    (0, 25, "H   x", "element"),
    (0, 25, "     ", "elements"),
    (0, 1, "CLEAN", "name"),  # defined twice
])
def test_malformed_record_is_reported(offset, column, text, field):
    with pytest.raises(ReadError) as error:
        read_chemkin(put(offset, column, text))
    assert error.value.line == JOINT + 1 + offset
    assert error.value.species == (text if text == "CLEAN" else "JOINT")
    assert error.value.field.startswith(field)


def twice(changed="", to="", third=()):
    """The file with a second JOINT entry before END, in which `changed` reads `to`, and with the lines `third`."""
    again = [line.replace(changed, to) for line in LINES[JOINT:JOINT + 4]]
    assert not changed or again != LINES[JOINT:JOINT + 4]
    end = next(i for i, line in enumerate(LINES) if i > JOINT and line.strip() == "END")
    return "\n".join([*LINES[:end], *again, *third, *LINES[end:]])


def test_repeated_entries():
    text = twice("-7.45375000E+02", "-7.00000000E+02")
    assert text != twice()
    with pytest.raises(ReadError, match="already defined"):
        read_chemkin(text)
    first, last = (read_chemkin(text, duplicates=choice) for choice in ("first", "last"))
    assert [thermo.species["JOINT"].low[5].value for thermo in (first, last)] == [F("-745.375"), -700]
    assert first.species["JOINT"].line == JOINT + 1 < last.species["JOINT"].line
    assert first.repeated == last.repeated == {"JOINT": True} and list(first.species) == list(last.species)
    assert "the last one is used. The entries differ for 1: JOINT" in last.remarks[-1]
    with pytest.raises(ValueError, match="duplicates must be"):
        read_chemkin(text, duplicates="best")


def test_repeated_entries_that_say_the_same():
    thermo = read_chemkin(twice(" 1000.00", " 1000.0 "), duplicates="first")
    assert thermo.repeated == {"JOINT": False} and "The entries differ for 0: -" in thermo.remarks[-1]


@pytest.mark.parametrize("changed, to, third", [
    ("H   1", "H   2", ()), ("-7.45375000E+02", "-7.00000000E+02", LINES[JOINT:JOINT + 4])])
def test_repeated_entries_that_differ(changed, to, third):
    """In the composition only, or only in the second of three."""
    assert read_chemkin(twice(changed, to, third), duplicates="first").repeated == {"JOINT": True}


@pytest.mark.parametrize("offset, column, text, repaired", [
    (3, 80, " ", "'4' not in column 80"), (3, 80, " 4", "'4' not in column 80"), (0, 44, "G ", "phase in column 44")])
def test_repair_of_shifted_columns(offset, column, text, repaired):
    text = put(offset, column, text)
    with pytest.raises(ReadError):
        read_chemkin(text)
    thermo = read_chemkin(text, repair_columns=True)
    assert thermo.species == read_chemkin(TEXT).species
    assert f"REPAIRED cards: JOINT (line {JOINT + 1 + offset}: {repaired})" in thermo.remarks


@pytest.mark.parametrize("offset, column, text", [
    (3, 80, "3"), (3, 80, " 5"), (3, 70, "1          "), (1, 80, " "), (2, 80, " "), (0, 80, " "), (0, 43, "1G "),
    (0, 40, "N  1G ")])
def test_what_is_not_repaired(offset, column, text):
    with pytest.raises(ReadError):
        read_chemkin(put(offset, column, text), repair_columns=True)


@pytest.mark.parametrize("offset, column, text", [(0, 25, "H   x"), (1, 80, " "), (3, 80, "3"), (2, 1, "  not a number ")])
def test_skipping_an_entry_that_cannot_be_read(offset, column, text):
    """Only that entry goes, and it is listed."""
    text, whole = put(offset, column, text), read_chemkin(TEXT)
    with pytest.raises(ReadError):
        read_chemkin(text)
    thermo = read_chemkin(text, skip_unreadable=True)
    assert thermo.species == {name: s for name, s in whole.species.items() if name != "JOINT"}
    (remark,) = [r for r in thermo.remarks if "SKIPPED" in r]
    assert f"JOINT (line {JOINT + 1 + offset}: " in remark
    assert read_chemkin(TEXT, skip_unreadable=True) == whole


def test_options_are_for_chemkin_files_only():
    for options in ({"duplicates": "first"}, {"repair_columns": True}, {"skip_unreadable": True}):
        with pytest.raises(ValueError, match="CHEMKIN files only"):
            read_thermo("gri30.yaml", **options)


def test_tmid_from_header_default():
    text = put(0, 66, "        ").replace("  1000.000  3000.000\n", "  1100.000  3000.000\n")
    species = read_chemkin(text).species
    assert (species["JOINT"].tmid.value, species["CLEAN"].tmid.value) == (1100, 1000)
    with pytest.raises(ReadError, match="no default"):
        read_chemkin(text.replace("   300.000  1100.000  3000.000\n", ""))


@pytest.mark.parametrize("header", ["300.000  1100.000  5000.000", "270.   1100.   3500. "])
def test_default_temperatures_between_blanks(header):
    """As in AramcoMech 3.0 and in the CRECK mechanism, where the numbers do not stand in fields of 10 columns."""
    text = put(0, 66, "        ").replace("   300.000  1000.000  3000.000", header)
    assert read_chemkin(text).species["JOINT"].tmid.value == 1100


@pytest.mark.parametrize("header", ["300.000  1100.000", "300.000  1100.000  900.0", "300.000  1100.000  5000.000 1"])
def test_bad_default_temperatures(header):
    with pytest.raises(ReadError, match="default temperature"):
        read_chemkin(TEXT.replace("   300.000  1000.000  3000.000", header))


@pytest.mark.parametrize("header", ["  1000.000   300.000  5000.000", "   300.000  3000.000  1000.000", "   300.000  1000.5000.000"])
def test_default_temperatures_not_in_ascending_order(header):
    """They were taken as they stand, for every species with a blank Tmid."""
    with pytest.raises(ReadError, match="default temperature"):
        read_chemkin(put(0, 66, "        ").replace("   300.000  1000.000  3000.000", header))


def test_thigh_that_runs_on_into_tmid():
    """3500.0001 and 391, or 3500.000 and 1391? By the columns the second, which is what we read."""
    assert read_chemkin(put(0, 56, " 3500.000 1391.000")).species["JOINT"].tmid.value == 1391
    with pytest.raises(ReadError, match="Thigh.*no blank between"):
        read_chemkin(put(0, 56, "  3500.0001391.000000"))


@pytest.mark.parametrize("text, ok", [(" 3.657675731E+01", False), (" 3.65767573E+01-0.12345678E+05", True), (" 3.65767573E+01 0.12345678E+05", True),
                                      (" 3.65767573E+01+1.", True), (" 3.65767573E+01+1", False), (" 3.65767573E+01.5", False)])
def test_a7_that_runs_on_into_column_61(text, ok):
    """a7 with one digit more was read without its last one. A fifteenth number there is common, and its sign may touch a7."""
    changed = put(3, 46, text.ljust(30))
    if ok:
        assert read_chemkin(changed).species["JOINT"].low[6].value == F("36.5767573")
    else:
        with pytest.raises(ReadError, match="a7 low.*runs on into column 61"):
            read_chemkin(changed)


def test_a_coefficient_without_a_decimal_point():
    """328253784 in F or E format can be 3.28253784. Zero is zero."""
    assert read_chemkin(put(1, 16, "              0")).species["JOINT"].high[1].value == 0
    for text in ("     328253784 ", "      25E-01   "):
        with pytest.raises(ReadError, match="a2 high.*no decimal point"):
            read_chemkin(put(1, 16, text))


def test_element_count_with_a_decimal_point():
    """As in the Galway syngas/NOx mechanism."""
    assert read_chemkin(put(0, 25, "H  2.O  1.")).species["JOINT"].composition["H"] == 2
    with pytest.raises(ReadError, match="bad element entry"):
        read_chemkin(put(0, 25, "H 2.5"))


def test_tmid_running_past_its_columns():
    assert read_chemkin(put(0, 66, "  1000.000")).species["JOINT"].tmid.value == 1000  # as in GRI-Mech 3.0


def test_truncated_file():
    with pytest.raises(ReadError, match="ends inside the record"):
        read_chemkin("\n".join(LINES[:JOINT + 3]))


@pytest.mark.parametrize("extension", ["&\nC 2 &\nO 1", "C   2O   1"])
def test_element_continuation(extension):
    text = "\n".join(LINES[:JOINT] + [LINES[JOINT] + extension] + LINES[JOINT + 1:])
    assert read_chemkin(text).species["JOINT"].composition == {"H": 1, "C": 2, "O": 1}


def test_reactions():
    reactions = read_reactions(TEXT)
    assert [(r.reversible, r.explicit_reverse) for r in reactions] == [
        (True, False), (True, False), (False, False), (True, True)]
    assert reactions[0].nu == {"JOINT": -2, "CLEAN": 1}
    assert reactions[1].nu == {"JOINT": -1, "OTHER": 1}


@pytest.mark.parametrize("equation, nu", [
    ("H++E=>H", {"H+": -1, "E": -1, "H": 1}),  # '+' inside a name
    ("2.5H=>E+H", {"H": F("-1.5"), "E": 1}),
    ("H+E(+H)=>H+H(+H)", {"E": -1, "H": 1}),
    ("H(+M)+E=>H+(+M)", {"H": -1, "E": -1, "H+": 1}),  # as line 5004 of JetSurF 2.0
])
def test_equation(equation, nu):
    text = f"SPECIES\nH H+ E\nEND\nREACTIONS\n{equation} 1.0 0 0\nEND\n"
    assert read_reactions(text)[0].nu == nu


@pytest.mark.parametrize("equation", ["H+X=>H", "H+M=>H", "H(+M)=>H", "H+=>E+"])
def test_bad_equation(equation):
    with pytest.raises(ReadError) as error:
        read_reactions(f"SPECIES\nH E\nEND\nREACTIONS\n{equation} 1.0 0 0\nEND\n")
    assert (error.value.line, error.value.field) == (5, "equation")


@pytest.mark.parametrize("separator", "\x0b\x0c\x1c\x1d\x1e\x85")
def test_only_a_line_end_ends_a_comment(separator):
    text = f"SPECIES\nH E\nEND\nREACTIONS\nH=E 1 0 0 ! was{separator}E=H 2 0 0\r\nEND\n"
    for same in (text, text.replace("\r\n", "\n").replace("\n", "\r")):
        assert [(r.line, r.equation) for r in read_reactions(same)] == [(5, "H=E")]


def test_a_carriage_return_alone_among_line_feeds():
    """It ended the comment, so the second reaction was read; a program that ends lines at line feeds does not see it."""
    text = "SPECIES\nH E\nEND\nREACTIONS\nH=E 1 0 0 ! old:\rE=H 2 0 0\nEND\n"
    with pytest.raises(ReadError, match="line 5.*carriage return alone"):
        read_reactions(text)
    with pytest.raises(ReadError, match="line 8.*carriage return alone"):
        read_chemkin(TEXT.replace("\n", "\r", 8).replace("\r", "\n", 7))
    source = Source("a.txt", text.encode())
    with pytest.raises(ValueError, match="a.txt, line 5: a carriage return alone"):
        source.columns


@pytest.mark.parametrize("line", ["REV/1 0 0/", "DUP REV/1 0 0/", "H/2/ REV/1 0 0/"])
def test_reverse_parameters_anywhere_on_a_line(line):
    text = f"SPECIES\nH E\nEND\nREACTIONS\nH+M=E+M 1 0 0\n{line}\nEND\n"
    assert read_reactions(text)[0].explicit_reverse


@pytest.mark.parametrize("line", ["FOO/1/", "REV/1 0/", "REACTIONS\nE=H 1 0 0"])
def test_reactions_are_read_as_strictly_as_mechanisms(line):
    with pytest.raises(ReadError):
        read_reactions(f"SPECIES\nH E\nEND\nREACTIONS\nH=E 1 0 0\n{line}\nEND\n")


ENTRY = """- name: {name}
  composition: {{H: 1}}
  thermo:
    model: NASA7
    temperature-ranges: [200.0, 1000.0, 6000.0]
    data:
    - [2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
"""


@pytest.mark.parametrize("extra, message", [
    ("", None), ("    reference-pressure: 1 atm\n", None), ("    reference-pressure: 1 bar\n", "reference-pressure"),
    ("    reference-pressure: 1.0e+05\n", "reference-pressure"), (ENTRY.format(name="H"), "given twice")])
def test_yaml_that_says_something_else(tmp_path, extra, message):
    path = tmp_path / "thermo.yaml"
    path.write_text("species:\n" + ENTRY.format(name="H") + extra)
    if message:
        with pytest.raises(ReadError, match=message):
            read_thermo(path)
    else:
        assert list(read_thermo(path).species) == ["H"]


# --- Every line of a thermo file is accounted for ---

READINGS = [{}, {"duplicates": "first"}, {"duplicates": "last"}, {"skip_unreadable": True}]


@pytest.mark.parametrize("options", READINGS)
@pytest.mark.parametrize("name", ["THER", "THERM", "THERMO", "END", "REACTIONS", "REAC", "end"])
def test_a_card_named_like_a_section(name, options):
    """END ended the section, and this entry and all after it became lines in a remark; so did REAC and REACTIONS. A checker whose
    species were read before went on. THER... was a second section, and refused."""
    text = put(0, 1, f"{name:<18}")
    with pytest.raises(ReadError, match="starts with a section keyword: rename the species") as error:
        read_chemkin(text, **options)
    assert error.value.line == JOINT + 1


def test_a_name_that_only_starts_like_a_section():
    """THERX was taken for a second THERMO section."""
    for name in ("THERX", "ENDO", "REACT", "SPECIES"):
        assert name in read_chemkin(put(0, 1, f"{name:<18}")).species


@pytest.mark.parametrize("options", READINGS)
def test_an_entry_outside_the_section(options):
    """It was named in a remark, also where duplicates="last" would have taken its data."""
    entry = "\n".join(LINES[JOINT:JOINT + 4]) + "\n"
    end = TEXT.index("\nEND", TEXT.index("JOINT ")) + 5
    for text in (entry + TEXT, TEXT[:end] + entry + TEXT[end:]):
        with pytest.raises(ReadError, match="a species entry outside the THERMO section"):
            read_chemkin(text, **options)


@pytest.mark.parametrize("change, complaint", [
    (("\nEND", "\nEND JOINT"), "text after END"), (("THERMO ALL", "THERMO JOINT"), "unexpected text after it")])
def test_text_on_the_lines_that_open_and_close(change, complaint):
    start = TEXT.index("THERMO")
    text = TEXT[start:].replace(*change, 1)
    assert text != TEXT[start:] and read_chemkin(TEXT[start:].replace("THERMO ALL", "thermo all").replace("\nEND", "\nend"))
    with pytest.raises(ReadError, match=complaint):
        read_chemkin(text)


def test_columns_that_are_not_clear():
    """A tab counted as one column, and a name was cut after 18. A second card with a 1 in column 80 was refused before."""
    with pytest.raises(ReadError, match="a tab in the THERMO section"):
        read_chemkin(put(0, 6, "\t"))
    with pytest.raises(ReadError, match="runs on into column 19"):
        read_chemkin(put(0, 1, "A-NAME-OF-19-LETTER"))
    with pytest.raises(ReadError, match="expected '2', found '1'"):
        read_chemkin(put(1, 80, "1"))


def test_lines_beyond_a_skipped_entry_are_listed():
    lines = LINES[:JOINT + 4] + ["a line that belongs to nothing"] + LINES[JOINT + 4:]
    text = "\n".join([*lines[:JOINT], lines[JOINT][:79], *lines[JOINT + 1:]])
    remark = read_chemkin(text, skip_unreadable=True).remarks[-1]
    assert remark == f"SKIPPED with them 1 lines beyond their four cards: {JOINT + 5}"
