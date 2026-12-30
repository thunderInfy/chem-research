"""The faults of the thermo and balance checkers that a third reading of 30 December 2026 found, this time with python-flint at hand.
Each is a test that failed before its repair. The letters are the labels of that reading's fixtures (see notes/claims.md)."""
import copy
import json

import pytest
from made_up import get_at, mechanism_text, set_at, thermo_text
from test_thermo_reading import YAML, Case, card, of, with_

from chemcert import check, reader
from chemcert.mechanism import read_mechanism
from chemcert.reader import AccountError, ReadError, read_chemkin
from chemcert.yaml_reader import read_yaml


# --- H: a photon as collider ---

@pytest.mark.parametrize("equation", ["A(+HV)=B(+HV)", "A(+HV)=B", "A=B(+HV)", "A+HV(+HV)=B(+HV)", "A(+HV)=>B(+HV)"])
def test_h_an_undeclared_hv_is_no_collider(equation):
    with pytest.raises(ReadError, match="line 8, .*unknown collider 'HV' in A") as error:
        read_mechanism(mechanism_text(f"{equation} 1 0 0\nLOW/1 0 0/"))
    assert equation in str(error.value)


def test_h_no_kc_is_claimed_for_a_photon_as_collider(tmp_path):
    case = Case(tmp_path, [card("A"), card("B")], "A(+HV)=B(+HV) 1 0 0\nLOW / 1 0 0 /")
    assert case.search.returncode == 2 and "line 3" in case.search.stderr and "unknown collider 'HV'" in case.search.stderr


def test_h_a_declared_hv_is_a_collider_and_a_photon_in_the_equation_stays_one():
    declared, = read_mechanism("SPECIES A B HV END\nREACTIONS\nA(+HV)=B(+HV) 1 0 0\nLOW/1 0 0/\nEND\n").reactions
    assert (declared.collider, declared.keywords) == ("HV", ("LOW",))
    photon, = read_mechanism("SPECIES OH* OH END\nREACTIONS\nOH*<=>OH+HV 1 0 0\nEND\n").reactions
    assert (photon.collider, photon.keywords) == (None, ("HV",))


# --- D: a species whose name starts with a digit, first in a file without default temperatures ---

DEFAULTS = "   300.000  1000.000  5000.000"


def thermo_file(*lines):
    return "\n".join(["THERMO", *lines, "END", ""])


def continued(*continuation, name="A"):
    first, *data = card(name).splitlines()
    return "\n".join([first + "&", *continuation, *data])


@pytest.mark.parametrize("head", [[], [DEFAULTS], ["1. 2. 3."]])
@pytest.mark.parametrize("options", [{}, {"skip_unreadable": True}])
def test_d_a_first_card_is_no_line_of_default_temperatures(head, options):
    thermo = read_chemkin(thermo_file(*head, card("2A"), card("B")), **options)
    assert list(thermo.species) == ["2A", "B"] and not thermo.remarks


def test_d_also_with_a_continuation_line():
    assert read_chemkin(thermo_file(continued("C 2", name="2A"))).species["2A"].composition == {"H": 1, "C": 2}


@pytest.mark.parametrize("head", ["300. 1000.x 5000.", "300. 1000.", "1000. 300. 5000.", DEFAULTS.ljust(79) + "1",
                                  "300. 1000.x 5000.".ljust(79) + "1"])
@pytest.mark.parametrize("options", [{}, {"skip_unreadable": True}])
def test_d_a_malformed_line_of_default_temperatures_is_not_skipped(head, options):
    with pytest.raises(ReadError, match="line 2, .*default temperature"):
        read_chemkin(thermo_file(head, card("2A")), **options)


# --- E: a continuation line with a 1 in column 80 ---

@pytest.mark.parametrize("continuation, composition", [
    (["E".ljust(79) + "1"], {"H": 1, "E": 1}),
    (["C 2".ljust(75) + "E   1&", "O".ljust(79) + "1"], {"H": 1, "C": 2, "E": 1, "O": 1})])
def test_e_a_continuation_line_may_have_a_1_in_column_80(continuation, composition):
    for options in ({}, {"skip_unreadable": True}):
        thermo = read_chemkin(thermo_file(continued(*continuation), card("B")), **options)
        assert thermo.species["A"].composition == composition and list(thermo.species) == ["A", "B"]


def test_e_an_entry_that_is_skipped_with_its_continuation_line():
    broken = continued("E".ljust(79) + "1").replace("3.", "3x", 1)
    thermo = read_chemkin(thermo_file(broken, card("B")), skip_unreadable=True)
    assert list(thermo.species) == ["B"] and "SKIPPED" in thermo.remarks[0]


def test_e_the_account_still_finds_a_first_card_that_was_not_read(monkeypatch):
    """The reader is made to miss the 1 of the last entry, so that it skips it as a part of the broken one before."""
    lines = reader._lines

    def without(text):
        return [(n, line[:79] + " " if line.startswith("B ") else line) for n, line in lines(text)]

    text = thermo_file(continued("E".ljust(79) + "1"), card("C").replace("3.", "3x", 1), card("B"))
    monkeypatch.setattr(reader, "_lines", without)
    with pytest.raises(AccountError, match="1 in column 80"):
        read_chemkin(text, skip_unreadable=True)


# --- X, Y: numbers with thousands of digits ---

LONG = "9" * 4301


@pytest.mark.parametrize("text", [LONG, "1/" + LONG, "0." + LONG, "-" + LONG + "e1"])
def test_x_a_certificate_number_that_is_too_long(text):
    with pytest.raises(check.Rejected, match="more than"):
        check.exact(text, "the threshold")


@pytest.mark.parametrize("place", ["threshold", "enclosure", "T", "y"])
def test_x_a_long_number_in_a_thermo_certificate_is_rejected(tmp_path, place):
    low_cp = with_(0, "2.")
    case = Case(tmp_path, [card("A", high=low_cp, low=low_cp)], options=("--threshold", "1"))
    certificates = case.certificates
    jump, bound, smooth = (of(certificates, claim) for claim in (check.G_JUMP, check.CP_PRINTED, check.CONTINUITY))
    if place == "threshold":
        jump["threshold"] = LONG
    elif place == "enclosure":
        jump["witness"]["enclosure"][1] = LONG
    elif place == "T":
        bound["witness"]["T"] = LONG
    else:
        smooth.update(verdict="REFUTED", witness=dict(y=[LONG, "0", "0"]), wide_zeros=dict(verdict="NOT REFUTED"))
    result = case.check(certificates)
    assert result.returncode == 1 and "REJECTED A: " in result.stdout and "more than" in result.stdout, result.stderr


@pytest.mark.parametrize("reaction", [
    "A=B LONG 0 0", "A=B 1.LONG 0 0", "A=B LONG+10 0 0", "LONGA=B 1 0 0", "A=.LONGB 1 0 0", "A=B 1 0 0\nREV/LONG 0 0/",
    "A+M=B+M 1 0 0\nA/LONG/", "A=B 1 0 0\nFORD/A LONG/"], ids=range(8))
def test_x_a_long_number_in_a_mechanism(reaction):
    with pytest.raises(ReadError, match=r"line \d+, .*more than 100 digits") as error:
        read_mechanism(mechanism_text(reaction.replace("LONG", LONG)))
    assert len(str(error.value)) < 300


def test_x_a_long_number_in_a_thermo_file():
    for text in (thermo_file(f"300. 1000.{LONG} 5000.", card("A")), thermo_file(continued(f"C {LONG}"))):
        with pytest.raises(ReadError, match=r"line \d, .*more than 100 digits"):
            read_chemkin(text)


@pytest.mark.parametrize("old, new", [("H: 2", "H: LONG"), ("[2.0", "[LONG"), ("200.0", "200.LONG")])
def test_x_a_long_number_in_yaml(old, new):
    with pytest.raises(ReadError, match="more than 100 digits"):
        read_yaml(YAML.format(selector="all").replace(old, new.replace("LONG", LONG), 1))


class Balance:
    """Certificates of the balance and of the count search for one mechanism: {module: [certificates]}. The triangle A, B, C is off by
    ln 9, so one of its entries must go for F = 2."""
    reactions = """
        A=B 9E0 0E0 0E0
        REV/1E0 0E0 0E0/
        B=C 1E0 0E0 0E0
        REV/1E0 0E0 0E0/
        A=C 1E0 0E0 0E0
        REV/1E0 0E0 0E0/
        A+A=D2 1E0 0E0 0E0
        REV/1E0 0E0 0E0/
    """

    def __init__(self, folder, *options, reactions=reactions, certificates=True):
        self.mechanism, self.thermo, self.out = (folder / name for name in ("mech.inp", "thermo.dat", "out.json"))
        self.mechanism.write_text(mechanism_text(reactions))
        self.thermo.write_text(thermo_text())
        self.certificates = {}
        for module, settings in (("balance", ("--range", 300, 2000, "--factor", 2, "--nodes", 2)),
                                 ("balance_count", ("--temperatures", 1000, "--factors", 2))):
            made = Case.call(f"chemcert.{module}", self.mechanism, self.thermo, *settings, *options, "--out", self.out)
            assert made.returncode == 0, made.stderr
            self.certificates[module] = json.loads(self.out.read_text())

    def check(self, module, certificates):
        self.out.write_text(certificates if isinstance(certificates, str) else json.dumps(certificates))
        return Case.call(f"chemcert.{module}_check", self.out, self.mechanism, self.thermo)


@pytest.fixture(scope="module")
def balance(tmp_path_factory):
    return Balance(tmp_path_factory.mktemp("third"))


@pytest.mark.parametrize("module, path", [
    ("balance", ("factor",)), ("balance", ("range", 1)), ("balance", ("T",)), ("balance", ("lower",)), ("balance", ("upper",)),
    ("balance", ("witness", "g", 0)), ("balance", ("witness", "cycle", "8: A=B")), ("balance_count", ("factor",)),
    ("balance_count", ("T",)), ("balance_count", ("witness", "g", 0)), ("balance_count", ("witness", "cycles", 0, "weight")),
    ("balance_count", ("witness", "cycles", 0, "cycle", "8: A=B"))])
def test_y_a_long_number_in_a_balance_or_count_certificate_is_rejected(balance, module, path):
    certificates = copy.deepcopy(balance.certificates[module])
    get_at(certificates[0], path)  # it is there
    set_at(certificates[0], path, LONG)
    result = balance.check(module, certificates)
    assert result.returncode == 1 and result.stderr == "", result.stderr
    assert "REJECTED" in result.stdout and "has more than 4000 characters" in result.stdout


@pytest.mark.parametrize("module, path", [
    ("balance_count", ("lower",)), ("balance_count", ("upper",)), ("balance", ("factor",)), ("balance", ("reading",))])
def test_y_a_long_json_integer_is_rejected(balance, module, path):
    certificates = copy.deepcopy(balance.certificates[module])
    set_at(certificates[0], path, {"leave_out": ["LONG"]} if path == ("reading",) else "LONG")
    result = balance.check(module, json.dumps(certificates).replace('"LONG"', LONG))
    assert result.returncode == 1 and result.stderr == "" and "REJECTED certificate file: not JSON" in result.stdout


# --- YAML: one element under two spellings ---

@pytest.mark.parametrize("composition", ["{H: 1, h: 2}", "{h: 2, H: 2}", "{Ar: 1, H: 2, AR: 1}"])
def test_yaml_an_element_given_twice(composition):
    with pytest.raises(ReadError, match="species entry 1, species H2, field composition: .*given twice"):
        read_yaml(YAML.format(selector="all").replace("{H: 2}", composition))
