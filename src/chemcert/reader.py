"""Reader for CHEMKIN NASA-7 thermo records and reaction equations. Part of the trusted base.

Numbers are kept as printed text plus an exact rational; nothing passes through a float.

Column layout (1-based), from Table 3 of R. J. Kee, F. M. Rupley and J. A. Miller, "Chemkin-II", Sandia report
SAND89-8009 (1989), as reproduced at https://shepherd.caltech.edu/EDL/PublicResources/sdt/formats/chemkin.html:
  THERMO header   3F10.0 in 1-30: lowest, common and highest default temperature
  species card    name 1-18, date 19-24, elements 4(2A1,I3) 25-44, phase 45, Tlow 46-55, Thigh 56-65,
                  Tcommon 66-73 (blank: header default), fifth element 74-78, "1" in 80
  data cards      5(E15.0) in 1-75 with "2", "3", "4" in 80: a1..a7 high range, then a1..a7 low range
Two later extensions of the element list are read as described in the Ansys Chemkin Input Manual, section 2.2:
more elements as 4(2A1,I3) in 81-100, and "&" at the end of the card, followed by lines of "symbol count" pairs.

The table assigns no meaning to column 79. A digit there (the THERM program writes a rotor count) is ignored, and
Thermo.remarks says for which species. Anything else is an error that names the line, the species and the field.
"""
import re
from dataclasses import dataclass
from fractions import Fraction


class ReadError(ValueError):
    def __init__(self, line, species, field, message):
        super().__init__(f"line {line}, species {species or '-'}, field {field}: {message}")
        self.line, self.species, self.field = line, species, field


@dataclass(frozen=True)
class Number:
    text: str
    value: Fraction
    unit: Fraction  # one unit in the last printed digit
    has_exponent: bool


@dataclass(frozen=True)
class Species:
    name: str
    line: int
    phase: str
    composition: dict
    tlow: Number
    tmid: Number
    thigh: Number
    high: tuple  # a1..a7 as Number
    low: tuple


@dataclass(frozen=True)
class Thermo:
    source: str  # "chemkin" or "yaml"
    species: dict
    remarks: tuple = ()  # what the reader ignored or repaired


@dataclass(frozen=True)
class Reaction:
    line: int
    equation: str
    reversible: bool
    explicit_reverse: bool  # has REV parameters, so the mechanism does not use Kc for it
    nu: dict  # species -> net stoichiometric coefficient (products positive), zeros dropped


# Blanks are accepted only between the exponent letter, its sign and its first digit ("1.0E 04"), where they cannot
# change the value. A blank anywhere else inside a number is an error, because Fortran may read it as a zero.
NUMBER = re.compile(r"([+-]?)(\d*)(\.?)(\d*)(?:[EeDd] *([+-]?) *(\d{1,3}))?")


def parse_number(text: str) -> Number:
    text = text.strip(" ")
    match = NUMBER.fullmatch(text)
    if not match or not (match[2] or match[4]):
        raise ValueError(f"not a number: {text!r}")
    exponent = int((match[5] or "") + match[6]) if match[6] else 0
    unit = Fraction(10) ** (exponent - len(match[4]))
    value = int(match[2] + match[4]) * unit
    return Number(text, -value if match[1] == "-" else value, unit, match[6] is not None)


def _number(text, line, species, field):
    try:
        return parse_number(text)
    except ValueError as err:
        raise ReadError(line, species, field, str(err)) from None


def _lines(text):
    """(line number, text without its comment) for every line with content."""
    for number, raw in enumerate(text.splitlines(), 1):
        content = raw.split("!", 1)[0].rstrip()
        if content:
            yield number, content


def _keyword(content):
    return content.split()[0].upper()


def _add_element(composition, symbol, count, line, species, field):
    symbol, count = symbol.strip(), count.strip()
    if symbol in ("", "0", "00") and count in ("", "0", "00"):
        return  # an unused slot; some files fill it with zeros
    if not re.fullmatch(r"[A-Za-z][A-Za-z]?", symbol) or not re.fullmatch(r"[+-]?\d+", count):
        raise ReadError(line, species, field, f"bad element entry {symbol!r} {count!r}")
    if symbol.upper() in composition:
        raise ReadError(line, species, field, f"element {symbol} given twice")
    composition[symbol.upper()] = int(count)


def _species_card(line, card, continuation, default_tmid):
    name = (card[:18].split() or [""])[0]
    if not name or card[0] == " ":
        raise ReadError(line, name, "name (columns 1-18)", "the name must start in column 1")
    if card[79:80] != "1":
        raise ReadError(line, name, "card number (column 80)", f"expected '1', found {card[79:80]!r}")
    if card[78] not in " 0123456789":
        raise ReadError(line, name, "column 79", f"expected a blank or a digit, found {card[78]!r}")
    composition = {}
    slots = [(24 + 5 * i, card) for i in range(4)] + [(80 + 5 * i, card) for i in range(4)]
    for start, source in slots:
        _add_element(composition, source[start:start + 2], source[start + 2:start + 5], line, name,
                     f"element (columns {start + 1}-{start + 5})")
    if card[100:].strip():
        raise ReadError(line, name, "columns 101+", f"unexpected text {card[100:]!r}")

    tmid_field, fifth = card[65:73], card[73:78]
    if tmid_field.strip() and tmid_field[-1] != " " and re.match(r"[\d.]", fifth):
        # Common in practice (GRI-Mech 3.0 does it): Tmid is written in columns 66-75, running over into the fifth
        # element slot. We accept it only if the overflow does not change the value read from 66-73.
        overflow, rest = re.match(r"([\d.]+)(.*)", fifth).groups()
        if rest.strip() or (_number(tmid_field + overflow, line, name, "Tmid (columns 66-78)").value
                            != _number(tmid_field, line, name, "Tmid (columns 66-73)").value):
            raise ReadError(line, name, "Tmid (columns 66-78)",
                            f"{card[65:78]!r}: columns 66-73 alone and the full text give different values")
        tmid = _number(tmid_field + overflow, line, name, "Tmid (columns 66-78)")
    else:
        _add_element(composition, fifth[:2], fifth[2:], line, name, "element (columns 74-78)")
        if tmid_field.strip():
            tmid = _number(tmid_field, line, name, "Tmid (columns 66-73)")
        elif default_tmid is not None:
            tmid = default_tmid
        else:
            raise ReadError(line, name, "Tmid (columns 66-73)", "blank, and the THERMO header gives no default")

    for number, content in continuation:
        tokens = content.split()
        if len(tokens) % 2:
            raise ReadError(number, name, "element continuation", "expected 'symbol count' pairs")
        for symbol, count in zip(tokens[::2], tokens[1::2]):
            _add_element(composition, symbol, count, number, name, "element continuation")
    if not composition:
        raise ReadError(line, name, "elements", "no elements given")
    tlow = _number(card[45:55], line, name, "Tlow (columns 46-55)")
    thigh = _number(card[55:65], line, name, "Thigh (columns 56-65)")
    if not 0 < tlow.value < tmid.value < thigh.value:
        raise ReadError(line, name, "temperatures", f"expected 0 < {tlow.text} < {tmid.text} < {thigh.text}")
    return name, card[44].strip().upper(), composition, tlow, tmid, thigh


def read_chemkin(text: str) -> Thermo:
    lines = list(_lines(text))
    starts = [i for i, (_, content) in enumerate(lines) if _keyword(content).startswith("THER")]
    if len(starts) != 1:
        raise ReadError(lines[starts[1]][0] if starts else 0, None, "THERMO",
                        f"expected one THERMO section, found {len(starts)}")
    position = starts[0] + 1
    default_tmid = None
    if position < len(lines) and re.match(r"\s*[\d.+-]", lines[position][1]):
        number, header = lines[position]
        temperatures = [_number(header[k:k + 10], number, None, f"default temperature (columns {k + 1}-{k + 10})")
                        for k in (0, 10, 20)]
        if header[30:].strip():
            raise ReadError(number, None, "default temperatures", f"unexpected text {header[30:]!r}")
        default_tmid = temperatures[1]
        position += 1

    species, column_79 = {}, []
    while position < len(lines) and _keyword(lines[position][1]) not in ("END", "REACTIONS", "REAC"):
        number, card = lines[position]
        name = (card[:18].split() or [""])[0]
        position += 1
        continuation = []
        more = card.endswith("&")
        card = card.removesuffix("&").ljust(80)
        while more:
            if position == len(lines):
                raise ReadError(number, name, "element continuation", "the file ends after '&'")
            follow_number, follow = lines[position]
            more = follow.endswith("&")
            continuation.append((follow_number, follow.removesuffix("&")))
            position += 1
        header = _species_card(number, card, continuation, default_tmid)
        if card[78] != " ":
            column_79.append(name)
        if name in species:
            raise ReadError(number, name, "name (columns 1-18)", f"already defined on line {species[name].line}")
        coefficients = []
        for mark, count in (("2", 5), ("3", 5), ("4", 4)):
            if position == len(lines):
                raise ReadError(number, name, f"data card {mark}", "the file ends inside the record")
            data_number, data = lines[position]
            if data[79:80] != mark:
                raise ReadError(data_number, name, "card number (column 80)",
                                f"expected {mark!r}, found {data[79:80]!r}")
            if data[75:79].strip() or data[80:].strip():
                raise ReadError(data_number, name, "columns 76-79 and 81+", "expected blanks")
            for k in range(count):
                index = len(coefficients)
                field = (f"a{index % 7 + 1} {'high' if index < 7 else 'low'} "
                         f"(columns {15 * k + 1}-{15 * k + 15})")
                coefficients.append(_number(data[15 * k:15 * k + 15], data_number, name, field))
            position += 1
        species[name] = Species(name, number, *header[1:], tuple(coefficients[:7]), tuple(coefficients[7:]))
    remarks = ()
    if column_79:
        remarks = (f"ignored a digit in column 79, which the format does not define: {', '.join(column_79)}",)
    return Thermo("chemkin", species, remarks)


def read_thermo(path) -> Thermo:
    """Read a thermo file; .yaml/.yml means Cantera YAML, anything else CHEMKIN."""
    if str(path).endswith((".yaml", ".yml")):
        from chemcert.yaml_reader import read_yaml
        return read_yaml(path)
    with open(path, encoding="latin-1") as handle:  # one byte is one column
        return read_chemkin(handle.read())


# --- Reactions: only what ln Kc needs, i.e. stoichiometry and reversibility ---

RATE = re.compile(r"(.*?\S)\s+(\S+)\s+(\S+)\s+(\S+)")


def _side(text, names, line, equation):
    """Net counts of one side of an equation. Species names may contain '+', so we match known names. The third body
    is M, or m unless a species has that name."""
    bodies = {"M", "m"} - names
    collider = re.search(r"\(\+([^()]*(?:\([^()]*\))?[^()]*)\)$", text)
    if collider:
        if collider[1] not in names | bodies:
            raise ReadError(line, None, "equation", f"unknown collider {collider[1]!r} in {equation}")
        text = text[:collider.start()]
    readings = []

    def match(rest, found):
        if not rest:
            readings.append(found)
            return
        count = re.match(r"\d+\.?\d*|\.\d+", rest)
        tail = rest[count.end():] if count else rest
        for name in names | bodies:
            if tail == name or tail.startswith(name + "+"):
                following = tail[len(name) + 1:]
                if tail != name and not following:
                    continue
                match(following, found + [(name, Fraction(count[0]) if count else Fraction(1))])

    match(text, [])
    totals = []
    for reading in readings:
        total = {}
        for name, count in reading:
            name = "M" if name in bodies else name
            total[name] = total.get(name, 0) + count
        if total not in totals:
            totals.append(total)
    if len(totals) != 1:
        raise ReadError(line, None, "equation", f"{len(totals)} ways to read {text!r} in {equation}")
    return totals[0], bool(collider)


def read_reactions(text: str) -> list:
    names, reactions, section = set(), [], None
    for line, content in _lines(text):
        word = _keyword(content)
        if word in ("SPECIES", "SPEC"):
            section, content = "species", content.split(None, 1)[1] if len(content.split()) > 1 else ""
        elif word in ("REACTIONS", "REAC"):
            section = "reactions"
            continue
        elif word in ("ELEMENTS", "ELEM") or word.startswith("THER"):
            section = None
        if word == "END":
            section = None
        elif section == "species":
            tokens = content.split()
            if tokens and tokens[-1].upper() == "END":
                tokens, section = tokens[:-1], None
            names.update(tokens)
        elif section == "reactions" and "=" in content:
            match = RATE.fullmatch(content.strip())
            if not match:
                raise ReadError(line, None, "rate parameters", f"expected an equation and three numbers: {content!r}")
            for value in match.groups()[1:]:
                _number(value, line, None, "rate parameters")
            equation = "".join(match[1].split())
            arrow = next(a for a in ("<=>", "=>", "=") if a in equation)
            left, right = equation.split(arrow, 1)
            (reactants, falloff_l), (products, falloff_r) = (_side(s, names, line, equation) for s in (left, right))
            nu = {n: products.get(n, 0) - reactants.get(n, 0) for n in {**reactants, **products}}
            if falloff_l != falloff_r or ("M" not in names and nu.pop("M", 0)):
                raise ReadError(line, None, "equation", f"third body on one side only: {equation}")
            reactions.append(Reaction(line, equation, arrow != "=>", False, {n: v for n, v in nu.items() if v}))
        elif section == "reactions" and re.match(r"\s*REV\s*/", content, re.I):
            if not reactions:
                raise ReadError(line, None, "REV", "no reaction before it")
            last = reactions[-1]
            reactions[-1] = Reaction(last.line, last.equation, last.reversible, True, last.nu)
    if not reactions:
        raise ReadError(0, None, "REACTIONS", "no reactions found")
    return reactions
