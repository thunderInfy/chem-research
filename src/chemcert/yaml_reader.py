"""Reader for NASA-7 thermo in Cantera YAML, keeping every scalar as the string in the file.

ck2yaml drops trailing zeros, so the digits here do not show the original precision. Use this for comparing values."""
from ruamel.yaml import YAML

from chemcert.reader import ReadError, Species, Thermo, parse_number


def read_yaml(path) -> Thermo:
    with open(path, encoding="utf-8") as handle:
        document = YAML(typ="base", pure=True).load(handle)  # "base": every scalar stays a string
    gas = {name for phase in document.get("phases", []) if phase.get("thermo") == "ideal-gas"
           for name in phase.get("species", []) if isinstance(name, str)}
    species = {}
    for number, entry in enumerate(document["species"], 1):
        name, thermo = entry["name"], entry["thermo"]
        where = f"species entry {number}"
        if thermo["model"] != "NASA7" or len(thermo["temperature-ranges"]) != 3 or len(thermo["data"]) != 2:
            raise ReadError(where, name, "thermo", "expected NASA7 with two temperature ranges")
        if name in species:
            raise ReadError(where, name, "name", "given twice")
        if thermo.get("reference-pressure", "101325") not in ("101325", "101325.0", "1.01325e+05", "1 atm", "1.0 atm"):
            raise ReadError(where, name, "reference-pressure", "only 101325 Pa, which the checkers assume, is supported")
        try:
            tlow, tmid, thigh = map(parse_number, thermo["temperature-ranges"])
            low, high = (tuple(map(parse_number, row)) for row in thermo["data"])
        except ValueError as err:
            raise ReadError(where, name, "thermo", str(err)) from None
        if len(low) != 7 or len(high) != 7 or not 0 < tlow.value < tmid.value < thigh.value:
            raise ReadError(where, name, "thermo", "expected 7 coefficients per range and ordered temperatures")
        composition = {symbol.upper(): int(count) for symbol, count in entry["composition"].items()}
        species[name] = Species(name, number, "G" if name in gas else "", composition, tlow, tmid, thigh, high, low)
    return Thermo("yaml", species)
