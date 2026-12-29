"""Reader for NASA-7 thermo in Cantera YAML, keeping every scalar as the string in the file.

ck2yaml drops trailing zeros, so the digits here do not show the original precision. Use this for comparing values."""
from ruamel.yaml import YAML
from ruamel.yaml.error import YAMLError

from chemcert.reader import ReadError, Species, Thermo, parse_number

KINDS = {str: "a value", list: "a list", dict: "a mapping"}


def _document(text):
    try:
        return YAML(typ="base", pure=True).load(text)  # "base": every scalar stays a string
    except YAMLError as err:
        mark = getattr(err, "problem_mark", None)
        reason = getattr(err, "problem", None) or " ".join(str(err).split())
        raise ReadError(mark.line + 1 if mark else 0, None, "YAML", reason) from None


def _is(value, kind, where, name, field):
    """The value, if it has this shape. A key without a value is an empty string here, and counts as an empty list."""
    if kind is list and value == "":
        return []
    if not isinstance(value, kind):
        raise ReadError(where, name, field, "missing" if value is None else f"expected {KINDS[kind]}")
    return value


def read_yaml(text) -> Thermo:
    document = _is(_document(text) or {}, dict, 0, None, "YAML")
    gas = set()
    for phase in _is(document.get("phases", []), list, 0, None, "phases"):
        if _is(phase, dict, 0, None, "phases").get("thermo") == "ideal-gas":
            names = phase.get("species", [])  # or a word such as "all"
            if not isinstance(names, str):
                _is(names, list, 0, None, "phases")
            gas |= {name for name in names if isinstance(name, str)}
    species = {}
    for number, entry in enumerate(_is(document.get("species"), list, 0, None, "species"), 1):
        where = f"species entry {number}"
        name = _is(_is(entry, dict, where, None, "species").get("name"), str, where, None, "name")
        thermo = _is(entry.get("thermo"), dict, where, name, "thermo")
        if thermo.get("model") != "NASA7":
            raise ReadError(where, name, "thermo", "expected NASA7 with two temperature ranges")
        ranges, data = (_is(thermo.get(key), list, where, name, key) for key in ("temperature-ranges", "data"))
        if len(ranges) != 3 or len(data) != 2:
            raise ReadError(where, name, "thermo", "expected NASA7 with two temperature ranges")
        if name in species:
            raise ReadError(where, name, "name", "given twice")
        if thermo.get("reference-pressure", "101325") not in ("101325", "101325.0", "1.01325e+05", "1 atm", "1.0 atm"):
            raise ReadError(where, name, "reference-pressure", "only 101325 Pa, which the checkers assume, is supported")
        for value in (*ranges, *(number for row in data for number in _is(row, list, where, name, "data"))):
            _is(value, str, where, name, "thermo")
        try:
            tlow, tmid, thigh = map(parse_number, ranges)
            low, high = (tuple(map(parse_number, row)) for row in data)
        except ValueError as err:
            raise ReadError(where, name, "thermo", str(err)) from None
        if len(low) != 7 or len(high) != 7 or not 0 < tlow.value < tmid.value < thigh.value:
            raise ReadError(where, name, "thermo", "expected 7 coefficients per range and ordered temperatures")
        composition = {}
        for symbol, count in _is(entry.get("composition"), dict, where, name, "composition").items():
            symbol, count = (_is(value, str, where, name, "composition") for value in (symbol, count))
            try:
                composition[symbol.upper()] = int(count)
            except ValueError:
                raise ReadError(where, name, "composition", f"expected a whole number of {symbol}, found {count!r}") from None
        species[name] = Species(name, number, "G" if name in gas else "", composition, tlow, tmid, thigh, high, low)
    return Thermo("yaml", species)
