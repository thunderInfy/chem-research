"""The faults of the thermo and balance checkers that a third reading of 30 December 2026 found, this time with python-flint at hand.
Each is a test that failed before its repair. The letters are the labels of that reading's fixtures (see notes/claims.md)."""
import copy
import json
from fractions import Fraction

import pytest
from flint import arb
from made_up import BAD_READINGS, get_at, mechanism_text, set_at, thermo_text
from test_thermo_reading import YAML, Case, card, of, with_

from chemcert import check, reader
from chemcert.__main__ import cell
from chemcert.balance_check import check_options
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


# --- P: at exactly 5/2 it matters whether the upper corner of the intervals is attained ---

EXACT = ("0.E0",) * 7
OPEN = with_(0, "2.4")  # truncated: a1 in [2.4, 2.5), and the rest exactly 0
MIXED = with_(0, "-0.5", with_(1, "2.9"))  # truncated: a1 in (-0.6, -0.5], a2 in [2.9, 3.0), so below 5/2 at 1 K
CLOSED = with_(0, "2.")  # to nearest: a1 in [1.5, 2.5]
NEVER = {"verdict": "NOT REFUTED"}


@pytest.mark.parametrize("a, wide_zeros, attained", [
    (EXACT, False, True), (EXACT, True, False), (with_(3, "0.", EXACT), False, False), (with_(0, "-2.4", EXACT), False, True),
    (with_(0, "-2.4", EXACT), True, False), (OPEN, False, False), (MIXED, False, False), (with_(5, "7.", EXACT), False, True)])
def test_p_when_the_upper_corner_is_attained(a, wide_zeros, attained):
    species = read_chemkin(thermo_file(card("A", low=a))).species["A"]
    assert check.corner_attained(species, "low", "truncate", wide_zeros) is attained
    assert check.corner_attained(species, "low", "nearest", wide_zeros) is True
    assert check.corner_attained(species, "high", "truncate", wide_zeros) is False  # 3. at a1


def bound(folder, low, rounding):
    case = Case(folder, [card("A", low=low)], options=("--rounding", rounding))
    return case, case.certificates


@pytest.mark.parametrize("low", [OPEN, MIXED])
def test_p_a_bound_that_is_not_attained_is_refuted(tmp_path, low):
    case, certificates = bound(tmp_path, low, "truncate")
    cert = of(certificates, check.CP_COMPATIBLE)
    assert cert["verdict"] == "REFUTED" and cert["wide_zeros"] == NEVER
    assert cert["witness"] == {"T": "1", "range": "low", "equal_to_bound": True}
    assert cell(cert) == "REFUTED, 5/2 is not attained at 1 K (flips with wide zeros)" and cell(cert) in case.search.stdout
    assert case.check().returncode == 0
    # VERIFIED at equality
    cert.update(verdict="VERIFIED", witness={"low": ["1", "2"], "high": ["2", "3"]})
    assert "do not prove it" in case.check(certificates).stdout


def test_p_a_bound_that_is_attained_is_verified(tmp_path):
    case, certificates = bound(tmp_path, CLOSED, "nearest")
    cert = of(certificates, check.CP_COMPATIBLE)
    assert cert["verdict"] == "VERIFIED" and case.check().returncode == 0
    # REFUTED at equality
    for depth in ({"equal_to_bound": True}, {"below_bound_by": "0"}):
        cert.update(verdict="REFUTED", witness={"T": "1", "range": "low", **depth}, wide_zeros=NEVER)
        assert "the bound holds at T" in case.check(certificates).stdout


@pytest.mark.parametrize("rounding, a1", [("truncate", "-1.5"), ("nearest", "0.")])
def test_p_the_same_with_wide_zeros(tmp_path, rounding, a1):
    """At 1 K the four zeros can reach 1 each (truncated, not attained) or 1/2 each (to nearest, attained): the sum is 5/2 for both."""
    case, certificates = bound(tmp_path, with_(0, a1), rounding)
    cert = of(certificates, check.CP_COMPATIBLE)
    refuted = {"verdict": "REFUTED", "T": "1", "range": "low"}
    assert cert["verdict"] == "REFUTED" and cert["wide_zeros"] == (refuted if rounding == "truncate" else NEVER)
    assert case.check().returncode == 0
    if rounding == "nearest":
        cert["wide_zeros"] = refuted
        assert "with wide zeros the bound holds at T" in case.check(certificates).stdout


@pytest.mark.parametrize("change", [
    {"below_bound_by": "0"}, {"below_bound_by": "0", "equal_to_bound": True}, {"equal_to_bound": 1}, {"equal_to_bound": False}, {}])
def test_p_equality_is_recorded_in_one_way(tmp_path, change):
    case, certificates = bound(tmp_path, OPEN, "truncate")
    of(certificates, check.CP_COMPATIBLE)["witness"] = {"T": "1", "range": "low", **change}
    assert f"REJECTED A: {check.CP_COMPATIBLE}: " in case.check(certificates).stdout


def test_p_a_depth_and_equality_exclude_each_other(tmp_path):
    case, certificates = bound(tmp_path, with_(0, "2.3"), "truncate")
    of(certificates, check.CP_COMPATIBLE)["witness"]["equal_to_bound"] = True
    assert "wrong depth" in case.check(certificates).stdout


def test_p_cp_of_exactly_zero_is_not_below_zero_by_0(tmp_path):
    case, certificates = bound(tmp_path, EXACT, "nearest")
    cert = of(certificates, check.CP_POSITIVE)
    assert cert["witness"] == {"T": "1", "range": "low", "equal_to_bound": True}
    assert cell(cert) == "REFUTED, cp/R is 0 at 1 K" and case.check().returncode == 0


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

    def __init__(self, folder, *options, reactions=reactions):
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


# --- L, T: the reading options of every record ---

@pytest.fixture(scope="module")
def left_out(tmp_path_factory):
    return Balance(tmp_path_factory.mktemp("left_out"), "--leave-out", 14)


@pytest.mark.parametrize("module", ["balance", "balance_count"])
@pytest.mark.parametrize("option, text, complaint", [
    ("leave_out", "[14.0000000000000001]", "leave_out is not a list of line numbers"),
    ("leave_out", "[14.0]", "leave_out is not a list of line numbers"),
    ("repair_columns", "0", "repair_columns is not true or false"),
    ("repair_columns", "0.0", "repair_columns is not true or false")])
def test_l_a_later_record_with_an_option_that_only_python_calls_equal(left_out, module, option, text, complaint):
    certificates = copy.deepcopy(left_out.certificates[module])
    assert len(certificates) > 1 and left_out.check(module, certificates).returncode == 0
    certificates[-1]["reading"][option] = "HERE"
    result = left_out.check(module, json.dumps(certificates).replace('"HERE"', text))
    assert result.returncode == 1 and result.stderr == "", result.stderr
    (line,) = (line for line in result.stdout.splitlines() if "reading" in line or "different ways" in line)
    assert line.startswith("REJECTED") and line.endswith(f"reading: {complaint}"), line


@pytest.mark.parametrize("module", ["balance", "balance_count"])
@pytest.mark.parametrize("reading, complaint", BAD_READINGS[:-1])  # the last one has a good form
def test_l_a_bad_reading_in_a_later_record(balance, module, reading, complaint):
    certificates = copy.deepcopy(balance.certificates[module])
    certificates[-1]["reading"] = reading
    result = balance.check(module, certificates)
    assert result.returncode == 1 and f"reading: {complaint}" in result.stdout and result.stderr == "", result


@pytest.mark.parametrize("first, later", [([1], [True]), ([True], [1]), ([0], [False])])
def test_l_true_is_not_line_1(first, later):
    with pytest.raises(check.Rejected, match="reading: leave_out is not a list of line numbers"):
        for lines in first, later:
            check_options({"leave_out": lines})


@pytest.mark.parametrize("module", ["balance", "balance_count"])
def test_l_an_option_that_is_not_given_has_its_default(balance, left_out, module):
    """In the first record and in a later one alike. Other options are still refused."""
    for i in (0, -1):
        certificates = copy.deepcopy(balance.certificates[module])
        del certificates[i]["reading"]["repair_columns"]
        assert balance.check(module, certificates).returncode == 0
    certificates = copy.deepcopy(left_out.certificates[module])
    del certificates[-1]["reading"]["leave_out"]
    assert "the certificates read the files in different ways" in left_out.check(module, certificates).stdout

# --- J, F: equality that the ball arithmetic cannot decide ---

def test_f_a_factor_met_exactly_is_not_called_missed(balance):
    """kf/kr of A=B is 9 and the others have 1. With g = 0 and F = 9 every entry is within the factor, one of them exactly."""
    (certificate,) = (c for c in balance.certificates["balance_count"] if c["claim"].endswith("as printed"))
    certificate = copy.deepcopy(certificate)
    witness = certificate["witness"]
    certificate.update(factor="9", lower=0, upper=0)
    witness.update(cycles=[], left_out=[], g=["0"] * len(witness["g"]))
    result = balance.check("balance_count", [certificate])
    assert result.returncode == 1 and "could not certify that 1 entries outside the list are within the factor" in result.stdout, result
    assert "not within" not in result.stdout


def test_j_a_jump_at_the_end_of_its_interval_is_not_called_outside():
    jump = arb(2).log()  # a ball with a width
    end = Fraction(int(jump.mid().fmpq().p), int(jump.mid().fmpq().q))
    entry = {"enclosure": [str(end), str(end + Fraction(1, 10**20))], "exceeds_threshold": None}
    with pytest.raises(check.Rejected, match="could not certify that the stated interval contains the jump"):
        check.check_enclosure(entry, jump, None)


# --- Q, G, T: what the output says it tested ---

def test_q_an_entry_with_other_coefficients_is_no_elementary_step(tmp_path):
    made = Balance(tmp_path, reactions="A=B 9E0 0 0\nREV/1E0 0 0/\nA+A=B+.5D2 1E0 0 0\nREV/1E0 0 0/")
    for module in ("balance", "balance_count"):
        output = made.check(module, made.certificates[module]).stdout
        assert "every tested reaction is an elementary step" not in output
        assert "every tested reaction with integer coefficients is an elementary step" in output
        assert "1 tested entries have non-integer coefficients (lumped or global steps), tested as formal mass action: 10: " in output


def test_g_each_count_of_gases_says_what_it_is_for(tmp_path):
    cards = [card(name, phase=" ") for name in "AB"]
    output = Case(tmp_path, cards, "A=B 1 0 0").check().stdout
    assert "cp/R >= 5/2: 0 of 2 species tested as gases (phase G in the thermo data, not a blank one)" in output
    assert "Assumed for Kc: a species with a blank phase is taken as a gas (2 species of the reactions)" in output


def test_t_the_convention_at_tmid_and_the_unit_are_printed(balance):
    output = balance.check("balance", balance.certificates["balance"]).stdout
    assert "at Tmid the low polynomial is used" in output and "concentrations in mol/cm3" in output
