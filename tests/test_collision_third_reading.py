"""The points of the third reading of the collision checkers. Its fixtures, shortened, on the made-up species of made_up.py."""
from fractions import Fraction as F

import pytest
from made_up import mechanism_text, thermo_text
from test_collision import TRANSPORT

from chemcert import collision_check as check
from chemcert.collision_search import certify
from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin
from chemcert.transport import read_transport

ATOM = "H   1", 0, 0
WIDE, FINE = "0 100.0 3. 0 0 0", "0 100.0 3.000 0 0 0"  # the same values, sigma to 1 and to 4 digits


def problem(reactions, transport=TRANSPORT, species="", **thermo):
    """At 1000 to 1001 K, with these species besides those of made_up.py."""
    text = mechanism_text(reactions).replace("SPECIES\n", f"SPECIES\n{species} ", 1)
    return check.Problem(read_mechanism(text), read_chemkin(thermo_text(**thermo)), read_transport(transport), F(1000), F(1001))


# --- Several transport entries that could be the one of a species ---

def of_aa(*entries):
    return problem("aa+aa=>D2 5E14 0E0 0E0", TRANSPORT + "\n".join(entries), "aa", aa=ATOM)


@pytest.mark.parametrize("second", [FINE, WIDE, "0 100.0 4.000 0 0 0"])
def test_two_names_that_fit_ignoring_case_are_no_data(second):
    """Also if their values agree, and in either order."""
    for entries in ((f"Aa {FINE}", f"aA {second}"), (f"aA {second}", f"Aa {FINE}")):
        p = of_aa(*entries)
        assert p.transport.find("aa") == (None, "several names fit")
        assert not p.directions and p.excluded[0][-1] == check.TRANSPORT + "several names fit"


def test_an_exact_name_comes_before_the_others():
    p = of_aa(f"Aa {WIDE}", f"aa {FINE}", f"aA {WIDE}")
    assert p.transport.find("aa")[0].sigma.text == "3.000" and len(p.directions) == 1
    assert not any("ignoring case" in line for line in check.input_lines(p))


@pytest.mark.parametrize("name", ["aa", "AA"])
def test_entries_with_equal_values_count_with_the_digits_of_all(name):
    """k/k_lim is 1.10 as printed and with sigma to 4 digits, and can be 0.8 if sigma is 3 to one digit. The order of the
    entries in the file decides nothing."""
    alone = of_aa(f"{name} {WIDE}")
    (direction,) = alone.directions.values()
    expected = certify(direction, alone, [F(1)])
    assert expected["verdicts"] == {"1": "REFUTED"} and F(expected["within_digits"]["low"]) < 1
    for entries in ((WIDE, FINE), (FINE, WIDE), (FINE, WIDE, FINE)):
        p = of_aa(*(f"{name} {x}" for x in entries))
        (direction,) = p.directions.values()
        item = certify(direction, p, [F(1)])
        assert item == expected
        check.verify(item, direction, p, [F(1)])
        item["within_digits"]["low"] = "1.05"
        with pytest.raises(check.Rejected, match="within the digits k/k_lim can be below the bound"):
            check.verify(item, direction, p, [F(1)])


def test_the_digits_of_eps_count_too():
    """The widest interval of each number, here from different entries."""
    both = of_aa("aa 0 100.0 3. 0 0 0", "aa 0 1E2 3.000 0 0 0")
    widest = of_aa("aa 0 1E2 3. 0 0 0")
    found = [certify(*p.directions.values(), p, [F(1)])["within_digits"] for p in (both, widest)]
    assert found[0] == found[1]


def test_a_match_that_ignores_case_is_printed():
    lines = check.input_lines(of_aa(f"AA {FINE}", f"C2H {FINE}"))
    assert "Reader: 1 species have their transport data from the one name that fits ignoring case: aa from AA" in lines
