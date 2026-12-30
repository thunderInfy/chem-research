"""The faults of the thermo and balance checkers that a third reading of 30 December 2026 found, this time with python-flint at hand.
Each is a test that failed before its repair. The letters are the labels of that reading's fixtures (see notes/claims.md)."""
import pytest
from made_up import mechanism_text
from test_thermo_reading import Case, card


from chemcert.mechanism import read_mechanism
from chemcert.reader import ReadError, read_chemkin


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
