"""papers/helium-crystal-energy/numbers.tex against the certificate and the DFTK results. The numbers that come from the
log of the run cannot be recomputed here (the log is not in the repo); for them we test that the parts add up."""
import importlib.util
import json
import re
import tomllib
from decimal import Decimal
from pathlib import Path

import pytest

PAPER = Path(__file__).parents[1] / "papers" / "helium-crystal-energy"
NUMBERS = dict(re.findall(r"^\\newcommand\{\\n([A-Za-z]+)\}\{(.*)\}$", (PAPER / "numbers.tex").read_text(), re.M))
UP = Decimal("0.01")                                                          # every part is rounded up in units of 1e-8 Ry


def load():
    spec = importlib.util.spec_from_file_location("make_numbers", PAPER / "make_numbers.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


make = load()
CERTIFICATE = json.loads((make.CODE / "certificates" / "helium-40.json").read_text())


@pytest.mark.parametrize("numbers", [
    lambda: make.from_certificate(CERTIFICATE, make.load_checker()),
    lambda: make.from_dftk(tomllib.loads(make.DFTK.read_text()), CERTIFICATE),
    lambda: make.from_levels(*(tomllib.loads(path.read_text()) for path in (make.DFTK, make.LEVELS)))],
    ids=["certificate", "dftk", "levels"])
def test_committed_numbers_are_the_recomputed_ones(numbers):
    fresh = numbers()
    assert fresh
    assert {name: NUMBERS.get(name) for name in fresh} == {name: str(value) for name, value in fresh.items()}


def test_interval_and_width():
    low, high = Decimal(NUMBERS["Elow"]), Decimal(NUMBERS["Ehigh"])
    assert (low, high) == (Decimal(CERTIFICATE["E_low"]), Decimal(CERTIFICATE["E_high"]))
    assert Decimal(NUMBERS["WidthMicro"]) == (high - low) * 10**6


@pytest.mark.parametrize("total, parts", [
    ("WidthMicro", ["PartGrid", "PartTail", "PartLevels", "PartDensity"]),
    ("PartDensity", ["PartAlphaAlpha", "PartBB", "PartAlphaB", "PartMismatch"])])
def test_parts_add_up(total, parts):
    """The printed total is itself rounded outward: the interval at both ends (1e-8 Ry each), a part once."""
    excess = sum(Decimal(NUMBERS[p]) for p in parts) - Decimal(NUMBERS[total])
    assert -2 * UP <= excess <= len(parts) * UP


def test_paper_types_no_result_by_hand():
    text = (PAPER / "main.tex").read_text()
    used = set(re.findall(r"\\n([A-Z][A-Za-z]*)", text))
    assert used <= set(NUMBERS), f"not in numbers.tex: {sorted(used - set(NUMBERS))}"

    long = {v for v in re.findall(r"\d+\.\d+", " ".join(NUMBERS.values())) if len(v.replace(".", "").lstrip("0")) >= 4}
    typed = sorted(v for v in long if v in text)
    assert not typed, f"typed by hand in main.tex: {typed}"


def test_no_path_of_this_computer_in_the_paper():
    for path in PAPER.iterdir():
        if path.is_file():
            assert "/home/" not in path.read_text(), path.name
