"""The NASA ranges of all declared species contain the temperatures of K4 and K5 (gap G15 of notes/theorems-kinetics.md).

    uv run python tests/test_declared_ranges.py    prints the interval of every case and what decides it

The domain D asks for T in the range of every declared species. reactor.py forms that interval from all of them, also from those that it drops:
they do not react, are absent at the start and are on no side of a reaction line. The checkers prove that T stays strictly inside it, on the whole
tube. Here the interval is formed again from the published files, with nothing of reactor.py, and the two have to agree. K5 has the files, the
start and the rise of the hydrogen case."""
import json
import re
from fractions import Fraction as Fr

import pytest
from plain_imports import PlainImports
from test_ignition_model import CACHE, CASES, ROOT, needs_files
from test_start_in_domain import NOTE, cases

from chemcert.mechanism import mechanism_of
from chemcert.reader import thermo_of
from chemcert.source import Source

VIGN1 = ROOT / "experiments" / "vign1"
with PlainImports(VIGN1):
    from reactor import Reactor

RISE = 400
DROPPED = {"hydrogen": ["ar"], "methane, 1 atm": [], "methane, 10 atm": []}
AR = "g  0300.00   5000.00  1000.00      1"  # end of the first line of the card of ar in the hydrogen file


def paths(name):
    return [CACHE / file for file in CASES[name][0]]


def ranges(files, t0):
    """Declared species -> the ends of the range that holds at T0: the high one if Tmid <= T0, else the low one."""
    species = {n.upper(): s for n, s in thermo_of(Source.read(files[1])).species.items()}
    found = {}
    for n in mechanism_of(Source.read(files[0])).species:
        s = species[n.upper()]
        low, middle, high = (Fr(v.value) for v in (s.tlow, s.tmid, s.thigh))
        found[n] = (middle, high) if middle <= t0 else (low, middle)
    return found


def too_short(found, low, high):
    """The species whose range does not contain [low, high]."""
    return [n for n, (a, b) in found.items() if a > low or b < high]


def made(name, files):
    _, t0, pressure, moles, base = CASES[name]
    return Reactor(mechanism_of(Source.read(files[0])), thermo_of(Source.read(files[1])), Fr(t0), pressure,
                   {n: Fr(v) for n, v in moles.items()}, base)


def table():
    """The last column of the table of the cases in the note: name -> (T_lo, T_hi)."""
    rows = re.findall(r"^\| (hydrogen|methane, 1 atm|methane, 10 atm) \|.*\| \((\d+), (\d+)\) K \|$", NOTE, re.M)
    return {name: (Fr(low), Fr(high)) for name, low, high in rows}


def polynomial_range(certificate):
    """Exact bounds of p_T over all pieces of a certificate: on [0, 1] each term lies between 0 and its coefficient."""
    lows, highs = [], []
    for piece in certificate["pieces"]:
        first, *rest = (Fr(c, 2 ** certificate["e"][0]) for c in piece["p"][0])
        lows.append(first + sum(c for c in rest if c < 0))
        highs.append(first + sum(c for c in rest if c > 0))
    return min(lows), max(highs)


@needs_files
@pytest.mark.parametrize("name", CASES)
def test_every_declared_species_has_the_range(name):
    t0, found, program = cases()[name][1], ranges(paths(name), cases()[name][1]), made(name, paths(name))
    assert [n for n in found if n not in program.names] == DROPPED[name]
    low, high = max(a for a, _ in found.values()), min(b for _, b in found.values())
    assert (low, high) == table()[name] == (program.t_low, program.t_high)
    assert not too_short(found, program.t_low, program.t_high)  # the checkers show that the tube is strictly inside this interval
    assert low < t0 < t0 + RISE < high


@needs_files
def test_the_temperatures_of_the_hydrogen_certificate():
    """The one certificate that is in the repository: its p_T lies strictly inside, with more than 90 K to spare."""
    certificate = json.loads((VIGN1 / "certificates" / "hydrogen-1100K.json").read_text())
    assert (certificate["problem"]["t0"], certificate["problem"]["rise"]) == ("1100", str(RISE))
    low, high = polynomial_range(certificate)
    assert 1099 < low <= 1100 and 1500 < high < 1610
    assert not too_short(ranges(paths("hydrogen"), 1100), low - 90, high + 90)


@needs_files
@pytest.mark.parametrize("card, interval", [
    ("g  0300.00   1300.00  1000.00      1", (1000, 1300)),  # ends before T0 + 400 K
    ("g  0300.00   5000.00  1200.00      1", (300, 1200)),   # at 1100 K the low range holds, up to 1200 K
    ("g  1050.00   5000.00  1600.00      1", (1050, 1600)),  # T_lo and T_hi of the note both change
])
def test_a_short_range_of_a_dropped_species_is_noticed(tmp_path, card, interval):
    """The interval of the program becomes the shorter one, though the species is dropped. The computation here gives the same."""
    mechanism, thermo = paths("hydrogen")
    text = thermo.read_bytes().decode("latin-1")
    assert text.count("ar                120186ar  1               " + AR) == 1
    changed = tmp_path / "therm.txt"
    changed.write_bytes(text.replace("120186ar  1               " + AR, "120186ar  1               " + card).encode("latin-1"))
    program = made("hydrogen", (mechanism, changed))
    found, before = ranges((mechanism, changed), 1100), table()["hydrogen"]
    assert found["ar"] == interval and "ar" not in program.names
    assert too_short(found, *before) == ["ar"]
    assert (program.t_low, program.t_high) == (max(before[0], interval[0]), min(before[1], interval[1])) != before
    assert not too_short(found, program.t_low, program.t_high)


if __name__ == "__main__":
    for name, (_, t0, *_) in cases().items():
        found = ranges(paths(name), t0)
        low, high = max(a for a, _ in found.values()), min(b for _, b in found.values())
        print(f"{name}: {len(found)} species, ({low}, {high}) K; lower end: {[n for n in found if found[n][0] == low]}, "
              f"upper end: {[n for n in found if found[n][1] == high]}")
