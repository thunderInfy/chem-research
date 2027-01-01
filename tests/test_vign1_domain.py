"""The ignition checkers test the domain of their theorems themselves (gaps G13 and G15 of notes/theorems-kinetics.md): the heat capacity at the
start is positive, and T stays in the range of every declared species. And they name a certificate that was made for another program.

Each forged file comes with a certificate that fits it, hash included. The first version of the programs said VERIFIED for those that have
one. The search uses the same reactor as the checkers and refuses a forged file too. So a certificate for one is made here from the reactor of
the true file, with the forged number put in by hand."""
import copy
import json
import re
from fractions import Fraction as F
from pathlib import Path

import pytest
from made_up import mechanism_text, run_and_count, sources, thermo_text
from plain_imports import PlainImports
from test_vign1_check_frame import hydrogen  # noqa: F401  (a fixture: the start of the committed certificate)

from chemcert.check import Rejected
from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin
from chemcert.source import Source

VIGN1 = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
with PlainImports(VIGN1):
    import check as single
    import check_family as family
    import check_frame as frame
    import search
    import search_family
    from reactor import Reactor

MECHANISM, THERMO = search.H2_FILES
needs_h2 = pytest.mark.skipif(not (MECHANISM.exists() and THERMO.exists()), reason="mechanism not downloaded")
FAMILY = dict(tolerance=1e-9, degree=12, bits=60, order=8, growth_step=0.4, kelvin_step=8.0, beyond=10.0)
N2 = " 0.02926640e+02", "-0.03073360e+02"  # a1 of the high range: cp/R of N2 falls by 6, and cv/R of the gas at the start is below 0
AR = ("ar                120186ar  1               g  0300.00   5000.00", "ar                120186ar  1               g  0300.00   {:7.2f}")
HEAT = r"heat capacity.*not positive.*n2"


def forged(folder, old, new):
    """The hydrogen files, with one text of the thermo file replaced."""
    text = THERMO.read_bytes().decode("latin-1")
    assert text.count(old) == 1 and len(old) == len(new)
    path = folder / "therm.txt"
    path.write_bytes(text.replace(old, new).encode("latin-1"))
    return MECHANISM, path


def for_file(certificate, files):
    """The certificate with the hash of another thermo file."""
    return {**certificate, "problem": {**certificate["problem"], "thermo": Source.read(files[1]).sha256}}


def program(name, folder, certificate, files):
    path = folder / "certificate.json"
    path.write_text(json.dumps(certificate))
    return run_and_count(VIGN1 / name, path, *files)[:2]


def refused(name, folder, certificate, files, message):
    code, text = program(name, folder, certificate, files)
    print(f"{name}, exit {code}: {text}")
    assert code == 1 and text.startswith("UNKNOWN: rejected") and "VERIFIED" not in text, text
    assert re.search(message, text), text


# --- G13: the heat capacity at the start ---

@pytest.fixture
def negative(tmp_path, monkeypatch):
    """The N2 card that makes the heat capacity negative, and the problem of a small rise. T rises at once: the first reactions take up heat."""
    files = forged(tmp_path, *N2)
    problem = {**search.hydrogen(sources((MECHANISM, THERMO))), "rise": "0.00001"}

    def reactor_of(problem, *_):
        reactor = single.reactor_of({**problem, "thermo": Source.read(THERMO).sha256}, *sources((MECHANISM, THERMO)))
        assert reactor.nasa["n2"][0] == F(N2[0])
        reactor.nasa["n2"][0] = F(N2[1])
        return reactor
    for module in (search, search_family):
        monkeypatch.setattr(module, "reactor_of", reactor_of)
    return files, for_file(dict(problem=problem), files)["problem"]


@needs_h2
def test_a_negative_heat_capacity_is_refused(negative, tmp_path):
    files, problem = negative
    certificate = search.search(problem, *sources(files), tolerance=1e-12, degree=12, bits=70, growth_step=0.4, kelvin_step=8.0)
    refused("check.py", tmp_path, certificate, files, HEAT)


@needs_h2
def test_a_negative_heat_capacity_is_refused_for_a_family(negative, tmp_path):
    files, problem = negative
    certificate, _ = search_family.Search(problem, sources(files), **{**FAMILY, "beyond": 1e-6}).certificate("1e-7")
    refused("check_family.py", tmp_path, certificate, files, HEAT)


@needs_h2
def test_a_negative_heat_capacity_is_refused_in_a_frame(hydrogen, tmp_path):  # noqa: F811
    """No certificate that fits: the test comes before anything of the certificate but the problem is used."""
    files = forged(tmp_path, *N2)
    refused("check_frame.py", tmp_path, for_file(hydrogen, files), files, HEAT)


def made_up(a1, t0="1100", low=None):
    """A and as much of the inert D2, whose cp/R is a1 + 0.001 T. cv/R of A is 3/2. low: another a1 below 1000 K."""
    high, low = [a1, 0.001, 0, 0, 0, 0, 0], [a1 if low is None else low, 0.001, 0, 0, 0, 0, 0]
    return (read_mechanism(mechanism_text("A=C 1e10 0 0")), read_chemkin(thermo_text(D2=("H   2", high, low))), F(t0), 101325,
            {"A": F(1), "D2": F(1)}, ["A", "C"])


@pytest.mark.parametrize("a1, t0, low, positive", [
    (-1.6, "1100", None, False),          # -1.6 + 1.1 - 1 + 1.5 = 0, exactly
    (-1.60000001, "1100", None, False),
    (-1.59999999, "1100", None, True),
    (-1.3, "800", None, False),           # 0 again, with the low range
    (2.5, "800", -1.4, False),            # the range that holds at T0 counts, not the other one
    (-9.0, "800", 2.5, True)])
def test_the_boundary(a1, t0, low, positive):
    if positive:
        reactor = Reactor(*made_up(a1, t0, low))
        assert sum(reactor.start[n] * (v[0] - 1 + v[1] * F(t0)) for n, v in reactor.nasa.items()) > 0
    else:
        with pytest.raises(ValueError, match="heat capacity.*not positive.*D2"):
            Reactor(*made_up(a1, t0, low))


@pytest.mark.parametrize("name, module", [("check.py", single), ("check_family.py", family)])
def test_a_heat_capacity_of_0_is_refused_by_the_programs(tmp_path, name, module):
    """Without the test there is no verdict either, as the programs would divide by 0. Now the message says why."""
    files = tmp_path / "mech.txt", tmp_path / "therm.txt"
    files[0].write_text(mechanism_text("A=C 1e10 0 0"))
    files[1].write_text(thermo_text(D2=("H   2", *[[-1.6, 0.001, 0, 0, 0, 0, 0]] * 2)))
    problem = search.problem_of(sources(files), 1100, 101325, {"A": "1", "D2": "1"}, ["A", "C"])
    certificate = dict(problem=problem, tick=100, order=8, delta="0", a=0, b=1, pieces=[])
    refused(name, tmp_path, certificate, files, "heat capacity.*not positive.*D2")


# --- G15: the ranges of all declared species ---

@pytest.fixture(scope="module")
def to_1500():
    """Certificates of the true files for T0 + 400 K = 1500 K. Argon takes no part, so its card changes nothing in them."""
    files = sources((MECHANISM, THERMO))
    return search_family.Search(search.hydrogen(files), files, **FAMILY).certificate("1e-7")[0]


@needs_h2
@pytest.mark.parametrize("name", ["check.py", "check_family.py"])
def test_a_short_range_of_argon_is_refused(to_1500, tmp_path, name):
    files = forged(tmp_path, AR[0], AR[1].format(1300))
    refused(name, tmp_path, for_file(to_1500, files), files, r"temperature may leave.*\(1000, 1300\) K.*upper end.* ar\b")


@needs_h2
def test_a_short_range_of_argon_is_refused_in_a_frame(hydrogen, tmp_path):  # noqa: F811
    """This certificate ends 1e-5 K above T0 = 1100 K, so the range has to end there."""
    files = forged(tmp_path, AR[0], AR[1].format(1100))
    refused("check_frame.py", tmp_path, for_file(hydrogen, files), files, r"temperature may leave.*\(1000, 1100\) K.*upper end.* ar\b")


def test_the_lower_end_is_named():
    mechanism, _, t0, pressure, moles, base = made_up(2.5)
    thermo = read_chemkin(thermo_text().replace("E                       E   1               G   300.000  5000.000 1000.00",
                                                "E                       E   1               G   300.000  5000.000 1050.50"))
    reactor = Reactor(mechanism, thermo, t0, pressure, moles, base)
    assert "E" not in reactor.names and (reactor.t_low, reactor.t_high) == (F("1050.5"), 5000)
    assert "(1050.5, 5000) K" in reactor.range and "lower end is that of E" in reactor.range


def test_a_declared_species_without_a_card(tmp_path):
    """Its range is not known. P+ takes no part, and was passed over before. C reacts: that was a bare KeyError."""
    lines = thermo_text().splitlines(keepends=True)
    files = tmp_path / "mech.txt", tmp_path / "therm.txt"
    files[0].write_text(mechanism_text("A=C 1e10 0 0"))
    for name in ("P+", "C"):
        k = next(i for i, line in enumerate(lines) if line.startswith(name + " "))
        files[1].write_text("".join(lines[:k] + lines[k + 4:]))
        for rule in (None, {"H": 5}):
            problem = search.problem_of(sources(files), 1100, 101325, {"A": "1"}, ["A", "C"], leave_out=rule)
            certificate = dict(problem=problem, tick=100, order=8, a=0, b=1, pieces=[])
            refused("check.py", tmp_path, certificate, files, rf"{name.replace('+', '.')} .*no data in the thermo file")


# --- A certificate of another program ---

@needs_h2
def test_a_certificate_of_another_program_is_named(hydrogen, to_1500, tmp_path):  # noqa: F811
    files = MECHANISM, THERMO
    plain = {key: value for key, value in to_1500.items() if key != "delta"}
    refused("check_frame.py", tmp_path, to_1500, files, "not a certificate for check_frame.py.*'frames'.*has the form of one for check_family.py")
    refused("check_frame.py", tmp_path, plain, files, "not a certificate for check_frame.py.*'frames'.*has the form of one for check.py")
    refused("check_family.py", tmp_path, plain, files, "not a certificate for check_family.py.*'delta'.*has the form of one for check.py")
    for name in ("check.py", "check_family.py"):
        refused(name, tmp_path, hydrogen, files, f"not a certificate for {name}.*'w'.*has the form of one for check_frame.py")


@pytest.mark.parametrize("module, name", [(single, "check.py"), (family, "check_family.py"), (frame, "check_frame.py")])
@pytest.mark.parametrize("content", [None, 3, "text", [], {}, {"problem": {}}, {"pieces": 3}, {"pieces": [None]}])
def test_what_is_no_certificate_at_all(module, name, content):
    with pytest.raises(Rejected, match=f"not a certificate for {name}") as error:
        module.check(copy.deepcopy(content), None, None)
    assert "has the form" not in str(error.value)
