"""One meaning for each side of an equation: the reader against a brute-force enumerator that shares no code with it.

A meaning is the count of every species, and the collider X of a (+X), relative to the declared names. The reader stripped the longest
number first, so with CH2 and 1CH2 declared it read 1CH2 as one CH2 and saw no second reading."""
import random
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import product

import pytest

from chemcert.mechanism import read_mechanism
from chemcert.reader import ReadError, _side


def read(species, equation, more=""):
    return read_mechanism(f"SPECIES\n{species}\nEND\nREACTIONS\n{equation} 1.0E10 0 0\n{more}\nEND\n").reactions


@pytest.mark.parametrize("species, equation, readings", [
    ("CH2 1CH2 H2 CH3 H", "1CH2+H2=CH3+H", "1 CH2 + 1 H2 or 1 1CH2 + 1 H2"),
    ("CH2 1CH2 N2", "1CH2+N2=CH2+N2", "1 CH2 + 1 N2 or 1 1CH2 + 1 N2"),
    ("NO 2NO O NO2", "2NO+O=NO+NO2", "2 NO + 1 O or 1 2NO + 1 O"),
    ("O2 1O2 O", "O+O=1O2", "1 O2 or 1 1O2"),
    ("O2 1O2 O", "2O+O=21O2+O", "21 O2 + 1 O or 2 1O2 + 1 O"),
    ("A .5A B", ".5A=B", "0.5 A or 1 .5A"),
    ("A .5A B", "2.5A=B", "2.5 A or 2 .5A"),
    ("2CH2 12CH2 B", "12CH2=B", "1 2CH2 or 1 12CH2"),
    ("A B A(+M)", "A(+M)=B(+M)", "1 A (+M) or 1 A(+M)"),
    ("A B A(+M)", "A(+M)+B=B+B(+M)", "1 A + 1 B (+M) or 1 A(+M) + 1 B"),
    ("A B A+B C", "A+B=C", "1 A + 1 B or 1 A+B"),
    ("A B (+B) A(+B)", "A(+B)=B(+B)", "1 A (+B) or 1 A(+B)"),
])
def test_two_meanings_are_refused(species, equation, readings):
    with pytest.raises(ReadError) as error:
        read(species, equation)
    assert (error.value.line, error.value.field) == (5, "equation")
    message = str(error.value)
    assert "rename the species" in message and equation in message
    found = message.split("can be read as ")[1].split(": rename")[0]
    assert set(found.split(" or ")) == set(readings.split(" or "))


def test_both_lines_marked_duplicate():
    with pytest.raises(ReadError, match="rename the species"):
        read("CH2 1CH2 H2 CH3 H", "CH2+H2=CH3+H", "DUP\n1CH2+H2=CH3+H 1.0E10 0 0\nDUP")


@pytest.mark.parametrize("species, equation, left, right", [
    ("1CH2 H2 CH3 H", "1CH2+H2=CH3+H", {"1CH2": 1, "H2": 1}, {"CH3": 1, "H": 1}),
    ("1CH2 H2 CH3 H", "21CH2=2CH3", {"1CH2": 2}, {"CH3": 2}),
    ("CH2 1CH2 H2 CH3 H", "CH2+H2=CH3+H", {"CH2": 1, "H2": 1}, {"CH3": 1, "H": 1}),
    ("O2 1O2 O", "O+O2=2O+O", {"O": 1, "O2": 1}, {"O": 3}),
    ("2CH2 B", "12CH2=2.B", {"2CH2": 1}, {"B": 2}),
    (".5A B", ".5A=.5B", {".5A": 1}, {"B": F(1, 2)}),
    ("E+ E B", "E++E=B+E+", {"E+": 1, "E": 1}, {"B": 1, "E+": 1}),
    ("A(+M) B", "A(+M)=B", {"A(+M)": 1}, {"B": 1}),
])
def test_one_meaning_is_read(species, equation, left, right):
    reaction, = read(species, equation)
    assert (reaction.left, reaction.right, reaction.collider) == (left, right, None)


@pytest.mark.parametrize("equation", ["A+A=>A+A+0B", "0B+A=>A", "A=>A+0.B", "A(+M)=>A+.0B(+M)", "A=>2A+00B"])
def test_a_coefficient_of_zero_is_refused(equation):
    with pytest.raises(ReadError, match="B with the coefficient 0 in") as error:
        read("A B", equation)
    assert (error.value.line, error.value.field) == (5, "equation") and equation in str(error.value)


def test_names_on_auxiliary_lines_are_taken_whole():
    reaction, = read("CH2 1CH2 A B", "A+M=B+M", "1CH2/3/ CH2/2/")
    assert reaction.efficiencies == {"1CH2": 3, "CH2": 2}


def test_the_cost_does_not_explode():
    """Two readings per term and 40 terms: 2^40 readings, or one if the second name is missing."""
    names = [f"X{k}Y" for k in range(40)]
    side = "+".join("1" + name for name in names)
    assert len(_side(side, {*names}, 1, side)[0]) == 40
    with pytest.raises(ReadError, match="rename the species"):
        _side(side, {*names, *("1" + name for name in names)}, 1, side)


# --- Brute force: every choice of the '+' signs that separate terms, every end of the coefficient, every place of the collider ---

def terms(piece, known):
    for name in known:
        if piece.endswith(name):
            front = piece[:len(piece) - len(name)]
            if not front:
                yield name, F(1)
            elif front.isascii() and front.replace(".", "", 1).isdigit():
                yield name, F("0" + front + "0" if "." in front else front)


def splittings(text, known):
    """Lists of (name, count)."""
    signs = [k for k, c in enumerate(text) if c == "+"]
    for chosen in product((False, True), repeat=len(signs)):
        cuts = [-1, *(k for k, use in zip(signs, chosen) if use), len(text)]
        yield from product(*(list(terms(text[a + 1:b], known)) for a, b in zip(cuts, cuts[1:])))


def brute_force(text, names):
    """The set of meanings, each (counts without zeros, collider), and what a reading has zero times (M for the third body)."""
    bodies = {"M", "m"} - names
    known = names | bodies
    found = [(s, None) for s in splittings(text, known)]
    for name in known:
        mark = f"(+{name})"
        if text.endswith(mark):
            found += [(s, name) for s in splittings(text[:-len(mark)], known)]
        if name in ("M", "m"):  # A(+M)+B is A+B(+M)
            for k in range(len(text)):
                if text.startswith(mark + "+", k):
                    found += [(a + b, name) for a in splittings(text[:k], known) for b in splittings(text[k + len(mark) + 1:], known)]
    meanings, zero = set(), set()
    for splitting, collider in found:
        counts = Counter()
        for name, count in splitting:
            counts["M" if name in bodies else name] += count
        zero |= {name for name, count in counts.items() if not count}
        meanings.add((frozenset((n, v) for n, v in counts.items() if v), "M" if collider in bodies else collider))
    return meanings, zero


FIXED = ("M", "E", "E+", "A", "1A", "2A", ".5A", "A+", "A(+M)", "(+M)", "A+E", "m", "HV")


def one_case(draw):
    names = set()
    for _ in range(draw.randint(1, 5)):
        made = "".join(draw.choice("AAE12.0+") for _ in range(draw.randint(1, 3))) + draw.choice(("", "", "", "(+M)", "+", "(A)"))
        names.add(draw.choice(FIXED) if draw.random() < 0.6 else made)
    known = sorted(names | {"M", "m"})
    side = "+".join(draw.choice(("", "", "1", "2", "12", ".5", "1.5", "2.", "0")) + draw.choice(known) for _ in range(draw.randint(1, 4)))
    if draw.random() < 0.4:
        side += f"(+{draw.choice(known)})"
    if draw.random() < 0.1:
        side = side.replace("+", "(+M)+", 1)
    if draw.random() < 0.2:
        at = draw.randrange(len(side))
        side = side[:at] + draw.choice(("", "+", "1", "A", "(+M)")) + side[at + 1:]
    return names, side


def compare(seed, cases):
    """How often there was no meaning (0), several (2), one (1), one with a third body that is not taken once, or one with a species
    that is taken zero times. Raises if the reader differs from the brute force."""
    draw, seen = random.Random(seed), Counter()
    for _ in range(cases):
        names, side = one_case(draw)
        meanings, zero = brute_force(side, names)
        try:
            counts, collider = _side(side, names, 1, side)
            outcome = {(frozenset(counts.items()), collider)}
        except ReadError as error:
            outcome = next((kind for kind in ("third body", "coefficient 0") if kind in str(error)), "refused")
        if len(meanings) != 1:
            expected, kind = "refused", 2 if meanings else 0
        elif "M" in zero or dict(next(iter(meanings))[0]).get("M", 1) != 1:
            expected = kind = "third body"
        elif zero:
            expected = kind = "coefficient 0"
        else:
            expected, kind = meanings, 1
        assert outcome == expected, (names, side)
        seen[kind] += 1
    return seen


def test_the_reader_agrees_with_brute_force():
    seen = compare(seed=1, cases=20_000)
    assert sum(seen.values()) == 20_000 and all(seen[kind] > 500 for kind in (0, 1, 2, "coefficient 0")), seen


if __name__ == "__main__":  # more cases: uv run python tests/test_equation_side.py SEED CASES
    print(dict(compare(*map(int, sys.argv[1:]))))
