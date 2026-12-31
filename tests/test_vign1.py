"""Proven ignition delays (experiments/vign1): the model against Cantera and differences, a small system against a quadrature
that uses none of our code, a cheap hydrogen certificate, and certificates that have to be rejected."""
import copy
import hashlib
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import cantera as ct
import numpy as np
import pytest
from cantera import ck2yaml
from flint import arb
from made_up import FORGED, mechanism_text, one_verdict, run_and_count, sources, thermo_text, with_forged_names
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
# other experiments have a check.py too, and other tests may have imported theirs: ours is used here and theirs put back
OURS = "check", "search", "reactor"
theirs = {name: sys.modules.pop(name) for name in OURS if name in sys.modules}
sys.path.insert(0, str(ROOT / "experiments" / "vign1"))
from check import GUARD, ball, check, main, reactor_of  # noqa: E402
from search import H2_FILES, hydrogen, problem_of, search  # noqa: E402
from search import main as search_main  # noqa: E402
sys.path.remove(str(ROOT / "experiments" / "vign1"))
for name in OURS:
    del sys.modules[name]
sys.modules.update(theirs)

from chemcert.check import Rejected  # noqa: E402

needs_h2 = pytest.mark.skipif(not all(p.exists() for p in H2_FILES), reason="mechanism not downloaded")


# A + B => B + B with k1 = 1e13 exp(-3000/T) and A + B => C + B with k1/4, cp/R = 5/2 for all, u_B - u_A = -20000 R K,
# u_C - u_A = -12000 R K.
@pytest.fixture(scope="module")
def small(tmp_path_factory):
    folder = tmp_path_factory.mktemp("small")
    files = folder / "mech.txt", folder / "therm.txt"
    files[0].write_text(mechanism_text("A+B=>B+B 1.0E13 0 3000\nA+B=>C+B 2.5E12 0 3000"))
    files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)))
    return search(problem_of(sources(files), 1100, 101325, {"A": "1", "B": "0.000001"}, ["A", "C"]), *sources(files)), files


def small_reference():
    """By the extent z = B formed / all moles: C = z/4, T = T0 + (20000 + 12000/4) z / 1.5, dz/dt = k1 c A B."""
    total = 1 + 1e-6
    concentration = 101325 / (8.31446261815324 * 1100) * 1e-6

    def slowness(z):
        k = 1e13 * math.exp(-3000 / (1100 + 23000 * z / 1.5))
        return 1 / (k * concentration * (1 / total - 1.25 * z) * (1e-6 / total + z))
    # z = exp(y) - B0 takes the peak at z = 0 away
    start = 1e-6 / total
    end = 400 * 1.5 / 23000
    return quad(lambda y: slowness(math.exp(y) - start) * math.exp(y), math.log(start), math.log(start + end), epsabs=0,
                epsrel=1e-13)[0]


def test_small_system_against_quadrature(small):
    a, b = check(small[0], *sources(small[1]))
    assert 0 < b - a < F(1, 10**12) * a
    assert abs(small_reference() / float(a) - 1) < 1e-12


def tampered(certificate):
    """(name, certificate, part of the message)"""
    def changed(name, message, function):
        other = copy.deepcopy(certificate)
        function(other, other["pieces"][len(other["pieces"]) // 2])
        return name, other, message

    def coefficient(c, piece):  # of the temperature, by 1e-6 K
        piece["p"][0][1] += int(1e-6 * 2.0**piece["e"][0])

    def shrink(c, piece):
        piece["w"][0][1] = [v // 2 for v in piece["w"][0][1]]

    def shrink_all(c, piece):  # every bound of every piece, so that the joints still fit
        for piece in c["pieces"]:
            piece["w"] = [[[v // 1000 + 1 for v in side] for side in pair] for pair in piece["w"]]

    def drop(c, piece):
        c["pieces"].remove(piece)

    def negative(c, piece):
        piece["w"][0][0][0] *= -1

    def later(c, piece):
        c["a"] = c["b"]

    def earlier(c, piece):
        c["b"] = c["a"]

    def short(c, piece):
        c["pieces"].pop()

    def state(c, piece):
        c["problem"]["t0"] = "1100.000001"

    def mechanism(c, piece):
        c["problem"]["mechanism"] = "0" * 64

    def fraction(c, piece):
        piece["p"][0][0] = float(piece["p"][0][0])

    def no_rise(rise):  # with a = 0 nothing is checked before a, and T0 + rise is passed at the end of the first piece
        def change(c, piece):
            del c["pieces"][1:]
            c["problem"]["rise"], c["a"], c["b"] = rise, 0, c["pieces"][0]["length"]
        return change

    def problem(**fields):
        return lambda c, piece: c["problem"].update(fields)
    return [changed("one coefficient", "too slowly", coefficient), changed("one bound", "too slowly", shrink),
            changed("all bounds", "jump|too slowly", shrink_all), changed("a piece dropped", "jump", drop),
            changed("a negative bound", "not positive", negative), changed("a too late", "before a", later),
            changed("b too early", "at b", earlier), changed("last piece missing", "before", short),
            changed("another initial state", "jump", state), changed("another file", "files", mechanism),
            changed("a float", "integer", fraction),
            changed("rise below 0", "rise", no_rise("-10")), changed("rise 0", "rise", no_rise("0")),
            # the same numbers for the checker, but not what a reader takes the printed claim for
            changed("t0 a float", "string", problem(t0=1100.0)), changed("rise a float", "string", problem(rise=400.0)),
            changed("moles a bool", "string", problem(moles={"A": True, "B": "0.000001"})),
            changed("a line break", "string", problem(t0="1100\n")), changed("an underscore", "string", problem(t0="1_100")),
            changed("negative moles", "negative", problem(moles={"A": "-1", "B": "-0.000001"})),
            changed("negative pressure", "pressure", problem(pressure="-101325")),
            changed("base a string", "base", problem(base="AC")), changed("base twice", "base", problem(base=["A", "A"]))]


def test_tampered_certificates_are_rejected(small):
    certificate, files = small
    check(certificate, *sources(files))
    wrong = []
    for name, other, message in tampered(certificate):
        try:
            check(other, *sources(files))
            wrong.append(f"{name}: accepted")
        except Rejected as error:
            if not re.search(message, str(error)):
                wrong.append(f"{name}: {error}")
    assert not wrong


def test_numbers_that_would_fill_the_memory(small, tmp_path, monkeypatch, capsys):
    """As exponents they are refused before they are used. Without an answer at all they would be no verdict, but no quick end either."""
    certificate, files = small
    middle = certificate["pieces"][len(certificate["pieces"]) // 2]["e"]
    path = tmp_path / "certificate.json"
    monkeypatch.setattr(sys, "argv", ["check.py", str(path), *map(str, files)])

    def text(change):
        other = copy.deepcopy(certificate)
        change(other, other["pieces"][len(other["pieces"]) // 2])
        return json.dumps(other)
    forged = [(text(lambda c, piece, v=v: c.update(tick=v)), "tick") for v in (10**400, 10**9, 1001, -1)]
    forged += [(text(lambda c, piece, v=v: piece.update(e=[v] * len(middle))), "an exponent that is too large") for v in (10**400, -10**9, 10001)]
    forged += [(text(lambda c, piece, v=v: c["problem"].update(t0=v)), "string") for v in ("1e1000000000", "1e-10000")]
    forged += [("[" * 10**6, "RecursionError")]
    for content, message in forged:
        path.write_text(content)
        assert main() == 1
        out = capsys.readouterr().out
        assert out.startswith("UNKNOWN: rejected") and message in out, (content[:60], out)


@pytest.mark.parametrize("error", [MemoryError, RecursionError])
def test_a_machine_that_is_too_small_gives_no_verdict(small, tmp_path, monkeypatch, capsys, error):
    path = tmp_path / "certificate.json"
    path.write_text(json.dumps(small[0]))
    monkeypatch.setattr(sys, "argv", ["check.py", str(path), *map(str, small[1])])

    def fails(*arguments):
        raise error("too much")
    monkeypatch.setitem(check.__globals__, "Model", fails)
    assert main() == 1
    assert capsys.readouterr().out == f"UNKNOWN: rejected, {error.__name__}: too much\n"


def test_the_printed_width_is_not_below_that_of_the_printed_ends(small, tmp_path, monkeypatch, capsys):
    path = tmp_path / "certificate.json"
    monkeypatch.setattr(sys, "argv", ["check.py", str(path), *map(str, small[1])])
    for wider in range(0, 10**14, 3 * 10**13):
        path.write_text(json.dumps({**small[0], "b": small[0]["b"] + wider}))
        assert main() == 0
        low, high, width, relative = map(F, re.search(r"is\n? *\[(\S+), (\S+)\] s, width (\S+) s, relative (\S+)", capsys.readouterr().out).groups())
        assert high - low <= width <= (high - low) * F(102, 100) and width / low * F(98, 100) <= relative <= width / low * F(102, 100)


def test_each_file_is_opened_once(small, tmp_path):
    path = tmp_path / "certificate.json"
    path.write_text(json.dumps(small[0]))
    code, out, opened = run_and_count(ROOT / "experiments" / "vign1" / "check.py", path, *small[1])
    assert code == 0 and out.startswith("VERIFIED"), out
    assert list(opened.values()) == [1, 1, 1], opened


def test_interval_from_zero(small, tmp_path, monkeypatch, capsys):
    """a = 0 is a weaker claim, and true; its interval has no relative width to print."""
    certificate, files = small
    path = tmp_path / "certificate.json"
    monkeypatch.setattr(sys, "argv", ["check.py", str(path), *map(str, files)])
    for a, relative in ((certificate["a"], True), (0, False)):
        path.write_text(json.dumps({**certificate, "a": a}))
        assert main() == 0
        out = capsys.readouterr().out
        assert out.startswith("VERIFIED") and ("relative" in out) == relative
    assert "[0/1, " in out


def test_verdict_names_what_it_rests_on(small, tmp_path, monkeypatch, capsys):
    certificate, files = small
    path = tmp_path / "certificate.json"
    path.write_text(json.dumps(certificate))
    monkeypatch.setattr(sys, "argv", ["check.py", str(path), *map(str, files)])
    assert main() == 0
    out = capsys.readouterr().out
    for text in ("adiabatic", "constant volume", "ideal gas", "mass-action", "R = 8.31446261815324 J/(mol K)", "1 cal = 4.184 J",
                 "standard pressure 101325 Pa", *(f"{f.name}, SHA-256 {hashlib.sha256(f.read_bytes()).hexdigest()}" for f in files)):
        assert text in out


def test_verdict_lists_what_the_readers_ignored(tmp_path, monkeypatch, capsys):
    files, path = (tmp_path / "mech.txt", tmp_path / "therm.txt"), tmp_path / "certificate.json"
    text = "a title\n" + mechanism_text("A+B=>B+B 1.0E13 0 3000\nA+B=>C+B 2.5E12 0 3000")
    files[0].write_text(text)
    files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)) + "a line after the end\n")
    path.write_text(json.dumps(search(problem_of(sources(files), 1100, 101325, {"A": "1", "B": "0.000001"}, ["A", "C"]), *sources(files))))
    monkeypatch.setattr(sys, "argv", ["check.py", str(path), *map(str, files)])
    assert main() == 0
    out = capsys.readouterr().out
    assert "Read from the mechanism: 6 species, 2 reactions (lines with '=')" in out
    assert "Reader: IGNORED 1 lines of the mechanism file outside every section: line 1: 'a title'" in out
    assert "Reader: IGNORED 1 lines outside the THERMO section" in out and "'a line after the end'" in out
    # What may belong to the reactions is refused, a remark is not enough.
    for lost in (text + "A+B=>C+C 1.0E13 0 0\n", text + "DUP\n", "A+B=>C+C 1.0E13 0 0\n" + text,
                 text.replace("REACTIONS", "THERMO\nA+B=>C+C 1.0E13 0 0\nEND\nREACTIONS")):
        files[0].write_text(lost)
        with pytest.raises(Rejected, match="may belong to the reactions but were not read"):
            reactor_of(problem_of(sources(files), 1100, 101325, {"A": "1", "B": "0.000001"}, ["A", "C"]), *sources(files))


ALL_ZERO = " ".join(f"{n}/0/" for n in ("A", "B", "C", "D2", "P+", "E"))


def test_third_body_forms(tmp_path):
    """[M] is 0 if every efficiency is 0, and forms whose rate the model would get wrong are refused."""
    def reactor(line, names=""):
        files = tmp_path / "mech.txt", tmp_path / "therm.txt"
        text = mechanism_text(line + "\nA+B=>C+B 2.5E12 0 3000")
        files[0].write_text(text.replace("SPECIES\n", f"SPECIES\n{names} "))
        files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)))
        return reactor_of(problem_of(sources(files), 1100, 101325, {"A": "1"}, ["A", "C"]), *sources(files))
    assert reactor("A+M=>B+M 1.0E13 0 3000").at(float).f([1100.0, 0.0])[1] > 0
    assert reactor("A+M=>B+M 1.0E13 0 3000\n" + ALL_ZERO).at(float).f([1100.0, 0.0]) == [0, 0]
    reactor("A(+M)=>B(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/")
    with pytest.raises(ValueError, match="besides"):
        reactor("A+M(+M)=>B+M(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/")
    for name, line in (("T", "A+T=>B+T 1.0E13 0 3000"), ("m", "A(+m)=>B(+m) 1.0E13 0 3000\nLOW/1E16 0 3000/")):
        with pytest.raises(ValueError, match="named T or m"):
            reactor(line, name)


def decomposition(tmp_path, line):
    """D2 => A + A with cp/R = 5/2 for both and h_A = 30000 R K more, at 800 K and 1 atm. T is the only variable."""
    files = tmp_path / "mech.txt", tmp_path / "therm.txt"
    files[0].write_text(mechanism_text(line))
    files[1].write_text(thermo_text(A=("H   1", 30000, 0)))
    return reactor_of(problem_of(sources(files), 800, 101325, {"D2": "1"}, ["A", "D2"]), *sources(files))


def test_a_float_rate_constant_below_exp_of_minus_700(tmp_path):
    """The float branch of exp had a floor at -700, so this rate was exp(-700), 22000 times too large. By hand: k = exp(-710), and
    dT/dt = -(2 u_A - u_D2) k/cv = -(1.5 T + 60000) k/1.5 with u and cv in units of R."""
    reactor = decomposition(tmp_path, "D2=>A+A 1 0 568000")
    (ours,), (proven,) = reactor.at(float).f([800.0]), reactor.at(ball).f([arb(800)])
    expected = -(1.5 * 800 + 60000) / 1.5 * math.exp(-710)
    assert 0 < -ours < 1e-300 and ours == pytest.approx(expected, rel=1e-10, abs=0)
    assert float(proven) == pytest.approx(expected, rel=1e-10, abs=0) and proven.rel_accuracy_bits() > 30


def test_a_float_that_underflows_is_not_put_into_a_logarithm(tmp_path):
    """exp(-1000) is 0 as a float. As a rate that is harmless. In a falloff formula a logarithm of it follows, or 1/0."""
    assert decomposition(tmp_path, "D2=>A+A 1 0 800000").at(float).f([800.0]) == [0]
    for line, message in (("D2(+M)=>A+A(+M) 1E13 0 0\nLOW/1E16 0 800000/\nTROE/0.5 100 1000/", "logarithm.*underflow"),
                          ("D2(+M)=>A+A(+M) 1 0 800000\nLOW/1 0 800000/\nTROE/0.5 100 1000/", "denominator.*underflow")):
        reactor = decomposition(tmp_path, line)
        with pytest.raises(ArithmeticError, match=message):
            reactor.at(float).f([800.0])
        assert reactor.at(ball).f([arb(800)])[0] < 0


REFUSED = {
    "TROE without (+M)": ("rate form", "A+B=>B+B 1.0E13 0 3000\nTROE/0.5 100 1000/"),
    "TROE without LOW": ("rate form", "A(+M)=>B(+M) 1.0E13 0 3000\nTROE/0.5 100 1000/"),
    "TROE twice": ("given twice", "A(+M)=>B(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/ TROE/0.5 100 1000/ TROE/0.6 100 1000/"),
    "orders": ("orders", "A+B=>B+B 1.0E13 0 3000\nFORD/A 2/"),
    "T** = 0": ("Cantera leaves it out", "A(+M)=>B(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/ TROE/0.5 100 1000 0/"),
    "T*** = 0": ("nonzero", "A(+M)=>B(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/ TROE/0.5 0 1000/"),
    "T* = 0": ("nonzero", "A(+M)=>B(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/ TROE/0.5 100 0/"),
    "not marked": ("DUPLICATE", "A+B=>B+B 1.0E13 0 3000\nA+B=>B+B 2.0E13 0 3000"),
    "one of two marked": ("DUPLICATE", "A+B=>B+B 1.0E13 0 3000\nDUP\nB+A=>2B 2.0E13 0 3000"),
    "backwards": ("DUPLICATE", "A+B=>B+B 1.0E13 0 3000\nB+B=A+B 2.0E13 0 3000"),
    "other efficiencies": ("DUPLICATE", "A+M=>B+M 1.0E13 0 3000\nD2/2/\nA+M=>B+M 2.0E13 0 3000"),
}
ACCEPTED = {
    "both marked": "A+B=>B+B 1.0E13 0 3000\nDUP\nA+B=>B+B 2.0E13 0 3000\nDUPLICATE",
    "one line for each direction": "A+B=>B+B 1.0E13 0 3000\nB+B=>A+B 2.0E13 0 3000",
    "with and without a third body": "A=>B 1.0E13 0 3000\nA+M=>B+M 2.0E13 0 3000\nA(+M)=>B(+M) 1E13 0 0\nLOW/1E16 0 3000/",
    "T** given": "A(+M)=>B(+M) 1.0E13 0 3000\nLOW/1E16 0 3000/ TROE/0.5 100 1000 5000/",
}


def test_lines_that_do_not_say_one_thing(tmp_path):
    """Keywords that would not be used, forms that programs read differently, repeated lines that nobody declared."""
    files = tmp_path / "mech.txt", tmp_path / "therm.txt"
    files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)))

    def reactor(lines):
        files[0].write_text(mechanism_text(lines + "\nA+B=>C+B 2.5E12 0 3000"))
        return reactor_of(problem_of(sources(files), 1100, 101325, {"A": "1"}, ["A", "C"]), *sources(files))
    for lines in ACCEPTED.values():
        reactor(lines)
    wrong = []
    for name, (message, lines) in REFUSED.items():
        try:
            reactor(lines)
            wrong.append(f"{name}: accepted")
        except ValueError as error:
            if not re.search(message, str(error)):
                wrong.append(f"{name}: {error}")
    assert not wrong


def test_species_that_only_collides(tmp_path):
    """D2 stands on both sides of one reaction and in no other: constant, no variable, but in the rate."""
    files = tmp_path / "mech.txt", tmp_path / "therm.txt"
    files[0].write_text(mechanism_text("A+D2=>B+D2 1.0E13 0 3000\nA+B=>C+B 2.5E12 0 3000"))
    files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)))
    for d2, rate in (("0.5", 0.5), (None, 0)):
        moles = {"A": "1", **({"D2": d2} if d2 else {})}
        reactor = reactor_of(problem_of(sources(files), 1100, 101325, moles, ["A", "C"]), *sources(files))
        c = float(reactor.start["A"])
        f, jacobian = reactor.at(float).f([1100.0, 0.0], True)
        assert reactor.variables == ["T", "B"]
        assert f[1] == pytest.approx(1e13 * math.exp(-3000 / 1100) * c * c * rate, rel=1e-13)
        other = reactor.at(float).f([1100.0, 1e-6 * c])
        assert (other[1] - f[1]) / (1e-6 * c) == pytest.approx(jacobian[1][1], rel=1e-5, abs=1e-9)


NOTE = ROOT / "notes" / "validated-ignition.md"
one_process = pytest.mark.xdist_group("cheap hydrogen")  # the tests share one search
published = pytest.mark.skipif(not all(p.exists() for p in H2_FILES), reason="hydrogen mechanism not in cache/ (tools/fetch.py gets it): the "
                               '"cheap" row of notes/validated-ignition.md is NOT recomputed in this run')


@pytest.fixture(scope="module")
def cheap(tmp_path_factory):
    """The file that search.py writes with the settings that the note gives for the row "cheap"."""
    settings = re.search(r'"Cheap" is `([^`]*)`', NOTE.read_text())
    assert settings, "the note does not give the cheap settings"
    out = tmp_path_factory.mktemp("cheap") / "h2.json"
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(sys, "argv", ["search.py", str(out), *settings[1].split()])
        assert search_main() == 0
    return out


def against_the_note(text, printed):
    """The row "cheap" of the note against the output of check.py: an end may be off by 1 % of the width, the counts by nothing."""
    rows = re.findall(r"^\| 1100 K \| cheap \| \[([0-9.e-]+), ([0-9.e-]+)\] \| [^|]* \| (\d+) / (\d+) \|", text, re.M)
    assert len(rows) == 1, "no row, or more than one, for the cheap settings"
    ends = re.search(r"that is\n  \[([0-9.e-]+), ([0-9.e-]+)\] s, width", printed)
    counts = re.search(r"^  (\d+) pieces, (\d+) subintervals", printed, re.M)
    stated, found = [F(v) for v in rows[0][:2]], [F(v) for v in ends.groups()]
    off = [float(abs(u - v) / (stated[1] - stated[0])) for u, v in zip(stated, found)]
    assert stated[0] < stated[1] and max(off) <= 0.01, f"the ends are off by {off} of the width"
    assert rows[0][2:] == counts.groups()


@published
@one_process
def test_cheap_row_of_the_note(cheap, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["check.py", str(cheap), *map(str, H2_FILES)])
    assert main() == 0
    printed, text = capsys.readouterr().out, NOTE.read_text()
    against_the_note(text, printed)
    # the row before 17eb4d4, off by about 4 %, does not pass, nor does a note without the row
    row = next(line for line in text.splitlines() if line.startswith("| 1100 K | cheap |"))
    old = re.sub(r"\[.*?\]", "[7.8290283137314e-05, 7.8290380622445e-05]", row)
    with pytest.raises(AssertionError, match="off by"):
        against_the_note(text.replace(row, old), printed)
    with pytest.raises(AssertionError, match="no row"):
        against_the_note(text.replace(row, ""), printed)


@needs_h2
@one_process
def test_hydrogen(cheap):
    """A cheap certificate, wide enough for Cantera's default tolerances; its interval holds the one of 5e-15 relative width that
    the note reports."""
    certificate = json.loads(cheap.read_text())
    a, b = check(certificate, *sources(H2_FILES))
    assert (b - a) / a < F(1, 10**5)
    assert a < F(49622393099802876595695511, 2**99) < F(49622393099803136683655559, 2**99) < b
    piece = certificate["pieces"][60]
    piece["p"][0][0] += 2 * piece["w"][0][0][0] // 2**GUARD + 1
    with pytest.raises(Rejected, match="jump"):
        check(certificate, *sources(H2_FILES))


@needs_h2
def test_right_hand_side_and_jacobian(tmp_path):
    reactor = reactor_of(hydrogen(sources(H2_FILES)), *sources(H2_FILES))
    ours = reactor.at(float)
    path = tmp_path / "h2.yaml"
    ck2yaml.convert(*map(str, H2_FILES), out_name=str(path), quiet=True, permissive=True)
    gas = ct.Solution(str(path))
    random = np.random.default_rng(1)
    for t in (1100.0, 1300.0, 1650.0):
        x = np.array([t, *(1.1e-5 * 10**random.uniform(-6, -2, 5))])
        amounts = ours.amounts(x)[0]
        c = np.array([float(amounts.get(n, 0)) for n in gas.species_names]) * 1e3
        gas.TD = t, float(c @ gas.molecular_weights)
        gas.concentrations = c
        w = gas.net_production_rates
        slope = -(gas.partial_molar_int_energies @ w) / (gas.density * gas.cv_mass)
        reference = [slope, *(w[gas.species_index(n)] * 1e-3 for n in reactor.free)]
        f, jacobian = ours.f(x, True)
        assert f == pytest.approx(reference, rel=1e-11)
        for j in range(len(x)):
            h = np.zeros(len(x))
            h[j] = 1e-5 * x[j]
            column = (np.array(ours.f(x + h)) - ours.f(x - h)) / (2 * h[j])
            size = np.abs(np.array(jacobian) * x).max(1) / x[j]
            assert np.all(abs(column - np.array(jacobian)[:, j]) <= 1e-7 * size)


def test_a_file_name_cannot_add_a_verdict(small, tmp_path, monkeypatch, capsys):
    certificate, files = small
    paths = with_forged_names(tmp_path, json.dumps(certificate), *(path.read_text() for path in files))
    monkeypatch.setattr(sys, "argv", ["check.py", *map(str, paths)])
    assert main() == 0
    out = capsys.readouterr().out
    assert out.startswith("VERIFIED: from 1100 K") and one_verdict(out, 3), out
    certificate = {**certificate, "problem": {**certificate["problem"], "moles": {FORGED: "none"}}}  # a text in the reason of a refusal
    paths[0].write_text(json.dumps(certificate))
    assert main() == 1
    out = capsys.readouterr().out
    assert out.startswith("UNKNOWN: rejected") and one_verdict(out, 1), out
