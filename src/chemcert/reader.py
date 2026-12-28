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

Two defects are errors unless the caller asks for them to be handled; Thermo.remarks then says what was done:
  duplicates="first" or "last"   which entry counts for a species that has several. The manuals we read (the page above,
                                 Chemkin 3.6 of 2000, Ansys 2025) state no rule. Cantera uses the first.
  repair_columns=True            accept a last data card whose "4" is missing or stands in column 81 instead of 80, if
                                 nothing else is on the card after the fourth coefficient; and a phase letter G in
                                 column 44 instead of 45, if the rest of columns 40-45 is blank
"""
import re
from dataclasses import dataclass, field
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
    repeated: dict = field(default_factory=dict)  # species with several entries -> do their values differ?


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
    # Not splitlines(): it also ends a line at a form feed and the like, and would read the rest of a comment as content.
    for number, raw in enumerate(re.split(r"\r\n|\n|\r", text), 1):
        content = raw.split("!", 1)[0].rstrip()
        if content:
            yield number, content


def _keyword(content):
    return content.split()[0].upper()


def _add_element(composition, symbol, count, line, species, field):
    symbol, count = symbol.strip(), count.strip()
    if symbol in ("", "0", "00") and count in ("", "0", "00", "0."):
        return  # an unused slot; some files fill it with zeros
    if not re.fullmatch(r"[A-Za-z][A-Za-z]?", symbol) or not re.fullmatch(r"[+-]?\d+\.?", count):
        raise ReadError(line, species, field, f"bad element entry {symbol!r} {count!r}")
    if symbol.upper() in composition:
        raise ReadError(line, species, field, f"element {symbol} given twice")
    composition[symbol.upper()] = int(count.rstrip("."))


def _default_temperatures(header, line):
    """Three fields of 10 columns. If they cannot be read so, three numbers between blanks, as many files have them."""
    try:
        found = [_number(header[k:k + 10], line, None, f"default temperature (columns {k + 1}-{k + 10})")
                 for k in (0, 10, 20)]
        if header[30:].strip():
            raise ReadError(line, None, "default temperatures", f"unexpected text {header[30:]!r}")
        return found
    except ReadError:
        if len(header.split()) != 3:
            raise
        found = [_number(x, line, None, "default temperature") for x in header.split()]
        if not 0 < found[0].value < found[1].value < found[2].value:
            raise
        return found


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


def _listed(names, limit=10):
    more = f" and {len(names) - limit} more" if len(names) > limit else ""
    return ", ".join(names[:limit]) + more


def _bad_card_number(data):
    """True for a card "4" whose only defect is that the "4" is missing or stands in column 81."""
    return not data[60:80].strip() and data[80:] in ("", "4")


def _values(species):
    """What an entry says, however many digits it is printed with."""
    numbers = (species.tlow, species.tmid, species.thigh, *species.high, *species.low)
    return species.phase, species.composition, [x.value for x in numbers]


def _outside(lines, where):
    """The remark on lines that no section claims: a list of none or one."""
    if not lines:
        return []
    shown = [f"line {number}: {content.strip()[:60]!r}" for number, content in lines]
    return [f"IGNORED {len(lines)} lines {where}: {_listed(shown, 3)}"]


def _shifted_phase(card):
    """True for a first card whose phase letter G stands in column 44, the last one of an empty element slot."""
    return card[39:45].upper() == "    G "


def read_chemkin(text: str, duplicates=None, repair_columns=False, skip_unreadable=False) -> Thermo:
    """skip_unreadable leaves out, and lists, every entry with an error, up to the next line with a 1 in column 80. Its
    species has no thermo data then, unless the file has another entry for it."""
    if duplicates not in (None, "first", "last"):
        raise ValueError(f"duplicates must be None, 'first' or 'last', not {duplicates!r}")
    lines = list(_lines(text))
    starts = [i for i, (_, content) in enumerate(lines) if _keyword(content).startswith("THER")]
    if len(starts) != 1:
        raise ReadError(lines[starts[1]][0] if starts else 0, None, "THERMO",
                        f"expected one THERMO section, found {len(starts)}")
    position = starts[0] + 1
    default_tmid = None
    if position < len(lines) and re.match(r"\s*[\d.+-]", lines[position][1]):
        number, header = lines[position]
        default_tmid = _default_temperatures(header, number)[1]
        position += 1

    species, column_79, repaired, repeated, skipped = {}, [], [], {}, []

    def read_entry(position):
        """Read the entry that starts there and return the position after it."""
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
        if repair_columns and _shifted_phase(card):
            repaired.append(f"{card[:18].split()[0]} (line {number}: phase in column 44)")
            card = card[:43] + " G" + card[45:]
        header = _species_card(number, card, continuation, default_tmid)
        if card[78] != " ":
            column_79.append(name)
        if name in species and duplicates is None:
            raise ReadError(number, name, "name (columns 1-18)", f"already defined on line {species[name].line}")
        coefficients = []
        for mark, count in (("2", 5), ("3", 5), ("4", 4)):
            if position == len(lines):
                raise ReadError(number, name, f"data card {mark}", "the file ends inside the record")
            data_number, data = lines[position]
            if mark == "4" and repair_columns and _bad_card_number(data):
                repaired.append(f"{name} (line {data_number}: '4' not in column 80)")
                data = data[:60].ljust(79) + "4"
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
        entry = Species(name, number, *header[1:], tuple(coefficients[:7]), tuple(coefficients[7:]))
        if name in species:
            repeated[name] = repeated.get(name, False) or _values(entry) != _values(species[name])
        if name not in species or duplicates == "last":
            species[name] = entry
        return position

    while position < len(lines) and _keyword(lines[position][1]) not in ("END", "REACTIONS", "REAC"):
        try:
            position = read_entry(position)
        except ReadError as err:
            if not skip_unreadable:
                raise
            skipped.append(f"{err.species or '-'} (line {err.line}: {err.field})")
            position += 1
            while position < len(lines) and lines[position][1][79:80] != "1" and _keyword(lines[position][1]) != "END":
                position += 1
    end = position < len(lines) and _keyword(lines[position][1]) == "END"
    remarks = _outside(lines[:starts[0]] + lines[position + end:], "outside the THERMO section")
    if column_79:
        remarks.append(f"ignored a digit in column 79, which the format does not define: {_listed(column_79)}")
    if repaired:
        remarks.append(f"REPAIRED cards: {', '.join(repaired)}")
    if skipped:
        remarks.append(f"SKIPPED entries that could not be read: {', '.join(skipped)}")
    if repeated:
        different = [name for name, differs in repeated.items() if differs]
        remarks.append(f"{len(repeated)} species have several thermo entries, and the {duplicates} one is used. The "
                       f"entries differ for {len(different)}: {', '.join(different) or '-'}")
    return Thermo("chemkin", species, tuple(remarks), repeated)


def read_thermo(path, duplicates=None, repair_columns=False, skip_unreadable=False) -> Thermo:
    """Read a thermo file; .yaml/.yml means Cantera YAML, anything else CHEMKIN. The options are for CHEMKIN only."""
    if str(path).endswith((".yaml", ".yml")):
        if duplicates or repair_columns or skip_unreadable:
            raise ValueError("the options for defective files apply to CHEMKIN files only")
        from chemcert.yaml_reader import read_yaml
        return read_yaml(path)
    with open(path, encoding="latin-1") as handle:  # one byte is one column
        return read_chemkin(handle.read(), duplicates, repair_columns, skip_unreadable)


# --- Reactions: only what ln Kc needs, i.e. stoichiometry and reversibility ---

RATE = re.compile(r"(.*?\S)\s+(\S+)\s+(\S+)\s+(\S+)")


def _side(text, names, line, equation):
    """Net counts of one side of an equation, and the X of a (+X) or None. Species names may contain '+', so we match known names. The third body
    is M, or m unless a species has that name."""
    bodies = {"M", "m"} - names
    text = re.sub(r"^(.+)(\(\+[Mm]\))(\+.+)$", r"\1\3\2", text)  # A(+M)+B, as JetSurF 2.0 has it once, is A+B(+M)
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
    return totals[0], ("M" if collider[1] in bodies else collider[1]) if collider else None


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
