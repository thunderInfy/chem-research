"""Reader for NASA-7 thermo in Cantera YAML, keeping every scalar as the string in the file.

ck2yaml drops trailing zeros, so the digits here do not show the original precision. Use this for comparing values."""
from ruamel.yaml import YAML
from ruamel.yaml.error import YAMLError

from chemcert.reader import MAX_DIGITS, ReadError, Species, Thermo, limited, parse_number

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


def _phases(document, names):
    """{species: phase}: G if an ideal-gas phase has it, OTHER if only other phases do. A species that no phase has is not in it.
    A phase without a list has all species of the file, as in Cantera. Its other selectors (species of another section or
    another file) are refused: we would not know which species they add."""
    found = {}
    for phase in _is(document.get("phases", []), list, 0, None, "phases"):
        selected = _is(phase, dict, 0, None, "phases").get("species", "all")
        if selected == "all":
            selected = names
        elif isinstance(selected, str) or not all(
                isinstance(name, str) and name in names for name in _is(selected, list, 0, None, "phases")):
            raise ReadError(0, None, "phases", f"the species of phase {phase.get('name')} must be 'all' or a list of species of this file")
        gas = phase.get("thermo") == "ideal-gas"
        for name in selected:
            found[name] = "G" if gas or found.get(name) == "G" else "OTHER"
    return found


def _pressure_unit(*levels):
    """The unit of a pressure without one. levels: the mappings around it, the nearest first. Cantera: "Units not specified by a
    mapping use the values from higher level mappings, or the Cantera defaults" (https://cantera.org/3.2/yaml/general.html);
    the default is Pa (setupSpeciesThermo and UnitSystem in the source of Cantera 3.2.0)."""
    for level in levels:
        units = _is(level.get("units", {}), dict, 0, None, "units")
        if "pressure" in units:
            return units["pressure"]
    return "Pa"


def _line_of_pressure(text, position):
    """The line of the reference-pressure of an item of the species list (its position in that list, from 0)."""
    def value(node, key):
        return next(pair for pair in node.value if pair[0].value == key)

    item = value(YAML(typ="base", pure=True).compose(text), "species")[1].value[position]
    return value(value(item, "thermo")[1], "reference-pressure")[0].start_mark.line + 1


def read_yaml(text) -> Thermo:
    document = _is(_document(text) or {}, dict, 0, None, "YAML")
    items = _is(document.get("species"), list, 0, None, "species")
    # "If a `units` mapping appears in a list, it must be the first item in that list": it holds for the whole list.
    head = items[0] if items and isinstance(items[0], dict) and set(items[0]) == {"units"} else {}
    items = items[bool(head):]
    phases = _phases(document, {entry.get("name") for entry in items if isinstance(entry, dict) and isinstance(entry.get("name"), str)})
    species = {}
    for number, entry in enumerate(items, 1):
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
        if "reference-pressure" in thermo:  # the default is 1 atm
            pressure, unit = thermo["reference-pressure"], _pressure_unit(thermo, entry, head, document)
            bare = pressure in ("101325", "101325.0", "1.01325e+05")
            if not bare and pressure not in ("1 atm", "1.0 atm") or bare and unit != "Pa":
                raise ReadError(_line_of_pressure(text, number - 1 + bool(head)), name, "reference-pressure",
                                "only 101325 Pa, which the checkers assume, is supported"
                                + (f"; a number without a unit is in {unit} here" if unit != "Pa" else ""))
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
            if symbol.upper() in composition:
                raise ReadError(where, name, "composition", f"element {symbol} given twice")
            try:
                composition[symbol.upper()] = int(limited(count))
            except ValueError:
                raise ReadError(where, name, "composition", f"expected a whole number of {symbol}, not one with more than {MAX_DIGITS} digits, "
                                                            f"found {count[:20]!r}") from None
        species[name] = Species(name, number, phases.get(name, ""), composition, tlow, tmid, thigh, high, low)
    return Thermo("yaml", species)
