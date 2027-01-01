"""The blind recomputation (experiments/vign1/blind/result.json) against the two notes, in exact decimals.

    uv run python tests/test_vign1_blind.py        prints the gaps

`compare` looks at every value of section 1.9 of notes/ignition-model.md and at the three proved intervals of notes/validated-ignition.md.
The tests after the first change one digit at a time, on either side, and `compare` has to notice."""
import copy
import hashlib
import json
import re
from decimal import Context, Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT / "experiments" / "vign1" / "blind" / "result.json"
SHA256 = "f6c0327eb98e2d8bc5ddd8ffabaef463fa9c91ca646ef8a5ec835d8bfa42341d"
MODEL, IGNITION = (ROOT / "notes" / f"{name}.md" for name in ("ignition-model", "validated-ignition"))
DIGITS = 25  # printed in section 1.9
HEADS = {("A", "hydrogen"): "hydrogen", ("A", "GRI-Mech 3.0"): "methane", ("B", "hydrogen"): "hydrogen", ("B", "methane, 1 atm"): "methane"}
ROWS = {("A", "hydrogen"): 6, ("A", "methane"): 6, ("B", "hydrogen"): 9, ("B", "methane"): 11}
# The intervals as the checker printed them. They are here too, so that a changed end in the note is seen even if the delay is still inside.
PROVED = {"hydrogen_1atm": ("7.82903318798869796546342e-05", "7.82903318798869796546503e-05"),
          "methane_1atm": ("1.10020155838986887224850e-03", "1.10020155838986887224882e-03"),
          "methane_10atm": ("1.72156346870215747409058e-04", "1.72156346870215747409111e-04")}
TIMES = {"hydrogen_1atm": 1, "methane_1atm": 2, "methane_10atm": 1}  # how often each stands in the note, on a line of its own
NUMBER = r"-?\d+(?:\.\d+)?(?:e[+-]?\d+)?"


def printed(text):
    """The values of section 1.9: (state, mechanism, name) -> the number as printed, and its place in the text."""
    start = text.index("## 1.9 ")
    end, state, mechanism, found = text.index("\n# Part 2", start), None, None, {}
    pattern = rf"\*\*State (?P<state>[AB])\*\*|^ {{8}}(?P<head>\S.*?)?  +(?P<name>c_\w+|dT/dt|omega_\w+) += +(?P<value>{NUMBER})$"
    for m in re.compile(pattern, re.M).finditer(text, start, end):
        if m["state"]:
            state = m["state"]
            continue
        mechanism = HEADS[state, m["head"]] if m["head"] else mechanism
        assert (state, mechanism, m["name"]) not in found
        found[state, mechanism, m["name"]] = m["value"], m.start("value")
    return found


def place(state, mechanism, name):
    """The keys of that value in result.json."""
    kind, _, species = name.partition("_")
    return ("states", mechanism, state, *(("dT_dt",) if name == "dT/dt" else ("base_mol_cm3", species) if kind == "c" else ("omega", species)))


def at(tree, keys):
    for key in keys:
        tree = tree[key]
    return tree


def intervals(text):
    """The lines of the note that hold nothing but an interval. Two of them are not of the delays compared here."""
    return re.findall(rf"^ {{4}}\[({NUMBER}), ({NUMBER})\] s$", text, re.M)


def compare(model, ignition, result):
    """What does not agree, as a list. Empty: everything does."""
    wrong, rows = [], printed(model)
    count = {key: sum(row[:2] == key for row in rows) for key in ROWS}
    if count != ROWS:
        wrong.append(f"rows of section 1.9: {count}")
    for key, (value, _) in rows.items():
        if Context(prec=DIGITS).create_decimal(at(result, place(*key))) != Decimal(value):
            wrong.append(f"{key}: {value}")
    shown = intervals(ignition)
    for name, ends in PROVED.items():
        low, high = map(Decimal, ends)
        if shown.count(ends) != TIMES[name]:
            wrong.append(f"{name}: the interval stands {shown.count(ends)} times in the note")
        if not low <= Decimal(result["delays"][name]["value_s"]) <= high:
            wrong.append(f"{name}: the delay is not in the interval")
    return wrong


@pytest.fixture(scope="module")
def sides():
    return MODEL.read_text(), IGNITION.read_text(), json.loads(RESULT.read_bytes())


def test_the_file_is_the_one_we_received():
    assert hashlib.sha256(RESULT.read_bytes()).hexdigest() == SHA256


@pytest.mark.parametrize("name", ["result", "family_reading", "jacobian_theorems_reading", "repaired_theorems_reading",
                                  "theorems_with_certificate_reading"])
def test_the_answers_are_unchanged(name):
    """The README of the folder prints the SHA-256 of each answer."""
    digest = hashlib.sha256((RESULT.parent / f"{name}.json").read_bytes()).hexdigest()
    assert f"    sha256  {digest}\n" in (RESULT.parent / "README.md").read_text()


def test_the_blind_run_agrees_with_the_notes(sides):
    assert compare(*sides) == []


def test_the_delays_quoted_in_the_note_are_those_of_the_file(sides):
    _, ignition, result = sides
    quoted = {Decimal(v) for v in re.findall(r"^\| [^|]*\| (\d\.\d{29}e-\d) \|", ignition, re.M)}
    assert quoted == {Decimal(result["delays"][name]["value_s"]) for name in PROVED}


def changed(number):
    """The number with one digit changed, for each digit in turn (also of the exponent)."""
    for i, c in enumerate(number):
        if c.isdigit():
            yield number[:i] + str((int(c) + 1) % 10) + number[i + 1:]


def test_a_changed_digit_in_the_notes_is_seen(sides):
    model, ignition, result = sides
    for value, start in printed(model).values():
        for other in changed(value):
            assert compare(model[:start] + other + model[start + len(value):], ignition, result), (value, other)
    for ends in PROVED.values():
        for value in ends:
            for m in re.finditer(rf"^ {{4}}\[(?:.*, )?{re.escape(value)}", ignition, re.M):
                start = m.end() - len(value)
                for other in changed(value):
                    assert compare(model, ignition[:start] + other + ignition[m.end():], result), (value, other)


def test_a_changed_digit_in_the_file_is_seen(sides):
    """In the values: the first 25 digits, all that the note prints. In the delays: every digit that is worth more than the interval is wide.
    A change further back is seen by the hash of the file only."""
    model, ignition, result = sides
    targets = [(place(*key), Decimal(10)**(Decimal(value).adjusted() - DIGITS + 1)) for key, (value, _) in printed(model).items()]
    targets += [(("delays", name, "value_s"), Decimal(high) - Decimal(low)) for name, (low, high) in PROVED.items()]
    for keys, least in targets:
        value, seen = at(result, keys), 0
        for other in changed(value):
            if abs(Decimal(other) - Decimal(value)) >= least:
                damaged = copy.deepcopy(result)
                at(damaged, keys[:-1])[keys[-1]] = other
                assert compare(model, ignition, damaged), (keys, value, other)
                seen += 1
        assert seen >= 20, keys


if __name__ == "__main__":
    model, ignition, result = MODEL.read_text(), IGNITION.read_text(), json.loads(RESULT.read_bytes())
    for key, (value, _) in printed(model).items():
        theirs = Decimal(at(result, place(*key)))
        print(*key, value, f"relative gap {abs(Decimal(value) - theirs) / abs(theirs):.1e}")
    for name, (low, high) in PROVED.items():
        print(name, f"at {(Decimal(result['delays'][name]['value_s']) - Decimal(low)) / (Decimal(high) - Decimal(low)):.3f} of the interval")
    print("differences:", compare(model, ignition, result))
