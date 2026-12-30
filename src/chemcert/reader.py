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

The line of default temperatures may be missing. A line after THERMO that starts with a digit, a sign or a point is that line, unless it
is the first card of a species with such a name (2A): it has the "1" in column 80, and "&" at its end or a data card "2" after it. If
that line cannot be read, the file is refused, also under skip_unreadable.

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

from chemcert.source import InputError, Source, stray_return


class OptionError(ValueError):
    """An option that does not fit the file it is for."""


class ReadError(InputError):
    def __init__(self, line, species, field, message):
        super().__init__(f"line {line}, species {species or '-'}, field {field}: {message}")
        self.line, self.species, self.field = line, species, field


class AccountError(ReadError):
    """The net under the readers found a line that was read twice or not at all."""
    ours = True

    def __init__(self, line, message):
        super().__init__(line, None, "account", message)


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
    photon: bool = False  # HV is written in the equation and is no species


PHASES = ("G", "L", "S", "")

# Blanks are accepted only between the exponent letter, its sign and its first digit ("1.0E 04"), where they cannot
# change the value. A blank anywhere else inside a number is an error, because Fortran may read it as a zero.
NUMBER = re.compile(r"([+-]?)(\d*)(\.?)(\d*)(?:[EeDd] *([+-]?) *(\d{1,3}))?")
MAX_DIGITS = 100  # of a number in an input file; Python itself refuses to convert more than 4300


def limited(text):
    """The text of a number, or a ValueError if it has too many digits."""
    if sum(c.isdigit() for c in text) > MAX_DIGITS:
        raise ValueError(f"a number with more than {MAX_DIGITS} digits: {text[:20]}...")
    return text


def parse_number(text: str) -> Number:
    text = limited(text.strip(" "))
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
    if stray := stray_return(text):
        raise ReadError(stray, None, "line end", "a carriage return alone, in a file with line feeds: whether a line ends there is not clear")
    # Not splitlines(): it also ends a line at a form feed and the like, and would read the rest of a comment as content.
    for number, raw in enumerate(re.split(r"\r\n|\n|\r", text), 1):
        content = raw.split("!", 1)[0].rstrip()
        if content:
            yield number, content


def content_of(text):
    """The same lines as _lines, found in another way: for the counts at the end of a reading."""
    raw = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    return [(i + 1, line.partition("!")[0].strip()) for i, line in enumerate(raw) if line.partition("!")[0].strip()]


class Uses(dict):
    """Line number -> what the line was read as. The net under the readers: every line with content has exactly one use."""

    def add(self, line, what):
        if line in self:
            raise AccountError(line, f"the line was read twice, as {self[line]} and as {what}")
        self[line] = what

    def check(self, text):
        wrong = sorted({number for number, _ in content_of(text)} ^ set(self))
        if wrong:
            raise AccountError(wrong[0], "the reader did not account for this line")


def _keyword(content):
    return content.split()[0].upper()


def _add_element(composition, symbol, count, line, species, field):
    try:
        symbol, count = symbol.strip(), limited(count.strip())
    except ValueError as err:
        raise ReadError(line, species, field, str(err)) from None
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
        if not 0 < found[0].value < found[1].value < found[2].value:
            raise ReadError(line, None, "default temperatures", f"not in ascending order: {header.strip()!r}")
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
    if len(card.split()[0]) > 18:
        raise ReadError(line, name, "name (columns 1-18)", f"{card.split()[0]!r} runs on into column 19, so where the name ends is not clear")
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
    if re.match(r"\d\d", card[64:66]):
        raise ReadError(line, name, "Thigh (columns 56-65)", f"{card[55:73]!r}: no blank between it and Tmid, so where it ends is not clear")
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


THERMO, SECTION_ENDS = ("THER", "THERM", "THERMO"), ("END", "REACTIONS", "REAC")


def _refuse_hidden_entries(lines, start, end):
    """lines[start:end] is the THERMO section. Entries that its borders hide: one named like a section keyword, or one outside."""
    for i, (number, card) in enumerate(lines):
        first, second = card[79:80] == "1", i + 1 < len(lines) and lines[i + 1][1][79:80] == "2"
        word = _keyword(card)
        if (first or second) and word in THERMO + SECTION_ENDS and len(card.split()) > 1:
            raise ReadError(number, word, "name (columns 1-18)", "a species card that starts with a section keyword: rename the species")
        if first and second and not start <= i < end:
            raise ReadError(number, card.split()[0], "THERMO", "a species entry outside the THERMO section")


def _is_first_card(lines, i):
    """The "1" alone is not enough: a defective line of default temperatures would pass for a species, which skip_unreadable leaves out."""
    card = lines[i][1]
    return card[79:80] == "1" and (card.endswith("&") or i + 1 < len(lines) and lines[i + 1][1][79:80] == "2")


def read_chemkin(text: str, duplicates=None, repair_columns=False, skip_unreadable=False) -> Thermo:
    """skip_unreadable leaves out, and lists, every entry with an error, up to the next line with a 1 in column 80. Its
    species has no thermo data then, unless the file has another entry for it."""
    if duplicates not in (None, "first", "last"):
        raise ValueError(f"duplicates must be None, 'first' or 'last', not {duplicates!r}")
    lines, uses = list(_lines(text)), Uses()
    starts = [i for i, (_, content) in enumerate(lines) if _keyword(content) in THERMO]
    _refuse_hidden_entries(lines, 0, len(lines))
    if len(starts) != 1:
        raise ReadError(lines[starts[1]][0] if starts else 0, None, "THERMO",
                        f"expected one THERMO section, found {len(starts)}")
    number, content = lines[starts[0]]
    if content.upper().split()[1:] not in ([], ["ALL"]):
        raise ReadError(number, None, "THERMO", f"unexpected text after it: {content!r}")
    position = starts[0] + 1
    default_tmid = None
    if position < len(lines) and re.match(r"\s*[\d.+-]", lines[position][1]) and not _is_first_card(lines, position):
        number, header = lines[position]
        default_tmid = _default_temperatures(header, number)[1]
        position += 1
    for number, _ in lines[starts[0]:position]:
        uses.add(number, "the head of THERMO")

    species, column_79, repaired, repeated, skipped, left_over = {}, [], [], {}, [], []
    entries = 0  # first cards read or skipped
    continued = []  # lines with a 1 in column 80 that an entry which was read took as the continuation of its elements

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
            # Many files have a fifteenth number there, H/R at 298 K, whose sign may touch a7. Anything else that touches it may be its end.
            if mark == "4" and " " not in data[59:61] and not re.match(r"[+-]\d*\.", data[60:75]):
                raise ReadError(data_number, name, "a7 low (columns 46-60)", f"{data[45:75].rstrip()!r} runs on into column 61")
            for k in range(count):
                index = len(coefficients)
                field = (f"a{index % 7 + 1} {'high' if index < 7 else 'low'} "
                         f"(columns {15 * k + 1}-{15 * k + 15})")
                coefficients.append(_number(data[15 * k:15 * k + 15], data_number, name, field))
                if coefficients[-1].value and "." not in coefficients[-1].text:
                    raise ReadError(data_number, name, field, f"no decimal point in {coefficients[-1].text!r}: a format may put one into it")
            position += 1
        entry = Species(name, number, *header[1:], tuple(coefficients[:7]), tuple(coefficients[7:]))
        if name in species:
            repeated[name] = repeated.get(name, False) or _values(entry) != _values(species[name])
        if name not in species or duplicates == "last":
            species[name] = entry
        continued.extend(number for number, content in continuation if content[79:80] == "1")
        return position

    while position < len(lines) and _keyword(lines[position][1]) not in SECTION_ENDS:
        first = position
        entries += lines[first][1][79:80] == "1"
        try:
            position = read_entry(first)
        except ReadError as err:
            if not skip_unreadable:
                raise
            skipped.append(f"{err.species or '-'} (line {err.line}: {err.field})")
            position += 1
            while (position < len(lines) and lines[position][1][79:80] != "1"
                   and _keyword(lines[position][1]) not in SECTION_ENDS):
                position += 1
            left_over += [number for number, _ in lines[first + 4:position]]
        for number, card in lines[first:position]:
            if "\t" in card:
                raise ReadError(number, None, "columns", "a tab in the THERMO section: which column follows it is not defined")
            uses.add(number, f"the entry on line {lines[first][0]}")
    _refuse_hidden_entries(lines, starts[0], position)
    end = position < len(lines) and _keyword(lines[position][1]) == "END"
    if end:
        if len(lines[position][1].split()) > 1:
            raise ReadError(lines[position][0], None, "END", "text after END: put it on a line of its own, or rename the species if END is one")
        uses.add(lines[position][0], "END")
    outside = lines[:starts[0]] + lines[position + end:]
    for number, _ in outside:
        uses.add(number, "outside")
    uses.check(text)
    printed = sum(raw.partition("!")[0][79:80] == "1" for raw in text.replace("\r\n", "\n").replace("\r", "\n").split("\n"))
    if printed != entries + len(continued) + sum(content[79:80] == "1" for _, content in outside):
        raise AccountError(0, f"{printed} lines have a 1 in column 80, but {entries} entries were read or skipped"
                              + (f", and {len(continued)} of the lines continue an entry" if continued else ""))
    remarks = _outside(outside, "outside the THERMO section")
    if column_79:
        remarks.append(f"ignored a digit in column 79, which the format does not define: {_listed(column_79)}")
    codes = {}
    for name, entry in species.items():
        if entry.phase not in PHASES:
            codes.setdefault(entry.phase, []).append(name)
    for code, names in codes.items():
        remarks.append(f"phase code {code}, which we do not know (known: G, L, S and blank), taken as not a gas: {_listed(names)}")
    if repaired:
        remarks.append(f"REPAIRED cards: {', '.join(repaired)}")
    if skipped:
        remarks.append(f"SKIPPED entries that could not be read: {', '.join(skipped)}")
    if left_over:
        remarks.append(f"SKIPPED with them {len(left_over)} lines beyond their four cards: {_listed([str(n) for n in left_over])}")
    if repeated:
        different = [name for name, differs in repeated.items() if differs]
        remarks.append(f"{len(repeated)} species have several thermo entries, and the {duplicates} one is used. The "
                       f"entries differ for {len(different)}: {', '.join(different) or '-'}")
    return Thermo("chemkin", species, tuple(remarks), repeated)


def read_thermo(path, duplicates=None, repair_columns=False, skip_unreadable=False) -> Thermo:
    """`thermo_of` for a file that is not hashed. Whoever also hashes it reads a Source and calls thermo_of."""
    _is_yaml(path, duplicates or repair_columns or skip_unreadable)
    return thermo_of(Source.read(path), duplicates, repair_columns, skip_unreadable)


def _is_yaml(path, options):
    yaml = str(path).endswith((".yaml", ".yml"))
    if yaml and options:
        raise OptionError("the options for defective files apply to CHEMKIN files only")
    return yaml


def thermo_of(source, duplicates=None, repair_columns=False, skip_unreadable=False) -> Thermo:
    """Read a thermo file, a Source; .yaml/.yml means Cantera YAML, anything else CHEMKIN. The options are for CHEMKIN only."""
    if _is_yaml(source.path, duplicates or repair_columns or skip_unreadable):
        from chemcert.yaml_reader import read_yaml
        try:
            text = source.text
        except UnicodeDecodeError as err:
            line = source.data.count(b"\n", 0, err.start) + 1
            raise InputError(f"line {line}: not UTF-8 text (byte 0x{source.data[err.start]:02x})", source.path) from None
        with source.named():
            return read_yaml(text)
    with source.named():
        return read_chemkin(source.columns, duplicates, repair_columns, skip_unreadable)


# --- Reactions: only what ln Kc needs, i.e. stoichiometry and reversibility ---

RATE = re.compile(r"(.*?\S)\s+(\S+)\s+(\S+)\s+(\S+)")


def _coefficients(text):
    """(length, value) for no coefficient and for every start of the text that is one: 1, 12, 12. and 12.5 in 12.5A."""
    longest = re.match(r"\d+\.?\d*|\.\d+", text)
    yield 0, Fraction(1)
    for size in range(1, len(longest[0]) + 1 if longest else 0):
        if text[:size] != ".":
            yield size, Fraction(text[:size].rstrip("."))


def _meanings(text, names, bodies):
    """The different meanings of one side of an equation, each (counts, collider or None); of more than three, three.

    From right to left: found[start, free] are the meanings of the text from `start`, where a term begins; free: a (+X) may still come.
    Three are enough: the same term in front of two different meanings leaves them different, so no choice between them is lost."""
    known = names | bodies
    found = {}

    def add(meanings, term, count, collider, rest):
        for counts, later in rest:
            counts = {term: count + counts.get(term, 0), **{n: v for n, v in counts.items() if n != term}}
            key = frozenset((n, v) for n, v in counts.items() if v), collider or later
            if key in meanings:  # they differ at most in a species that is counted zero times
                counts = {**dict.fromkeys(meanings[key][0], Fraction(0)), **counts}
            if key in meanings or len(meanings) < 3:
                meanings[key] = counts, collider or later

    starts = [0, *(k + 1 for k, c in enumerate(text) if c == "+")]
    ends = [k for k in range(1, len(text) + 1) if text[k:k + 1] in ("", "+") or text.startswith("(+", k)]
    colliders = {f"(+{name})": name for name in known}
    for start in reversed(starts):
        for free in (False, True):
            meanings = found[start, free] = {}
            for size, count in _coefficients(text[start:]):
                for end in ends:
                    name = text[start + size:end]
                    if name not in known:
                        continue
                    term, rest = "M" if name in bodies else name, text[end:]
                    if not rest:
                        add(meanings, term, count, None, [({}, None)])
                    if rest[:1] == "+":
                        add(meanings, term, count, None, found[end + 1, free].values())
                    if free and rest in colliders:
                        add(meanings, term, count, "M" if colliders[rest] in bodies else colliders[rest], [({}, None)])
                    if free and rest[:5] in ("(+M)+", "(+m)+") and rest[2] in known:  # A(+M)+B, as JetSurF 2.0 has it once, is A+B(+M)
                        add(meanings, term, count, "M" if rest[2] in bodies else rest[2], found[end + 5, False].values())
    return list(found[0, True].values())


def _side(text, names, line, equation):
    """Net counts of one side of an equation, and the X of a (+X) or None. The third body is M, or m unless a species has that name.

    A side is accepted only if it has exactly one meaning. A reading splits the whole text into terms joined by '+', each a declared name
    or the third body with or without a coefficient in front, and takes a collider (+X) off the end or not. Names may contain '+', a
    point or (+M) and may start with a digit, so all readings are tried; those with the same net counts and the same collider are one
    meaning. A species that is counted zero times is refused. This is relative to the declared names: if SPECIES misses a name or has it
    wrong, the one meaning can be the wrong one."""
    bodies = {"M", "m"} - names
    if long := re.search(rf"[\d.]{{{MAX_DIGITS + 1},}}", text):  # before it is tried as a coefficient, digit by digit
        raise ReadError(line, None, "equation", f"a number with more than {MAX_DIGITS} digits: {long[0][:20]}...")
    meanings = _meanings(text, names, bodies)
    if not meanings:
        collider = re.search(r"\(\+([^()]*(?:\([^()]*\))?[^()]*)\)$", text)
        if collider and collider[1] not in names | bodies:
            raise ReadError(line, None, "equation", f"unknown collider {collider[1]!r} in {equation}")
        raise ReadError(line, None, "equation", f"0 ways to read {text!r} in {equation}")
    if len(meanings) > 1:
        ways = " or ".join(" + ".join(f"{float(v):g} {n}" for n, v in counts.items()) + f" (+{x})" * bool(x) for counts, x in meanings)
        raise ReadError(line, None, "equation", f"{text!r} in {equation} can be read as {ways}: rename the species")
    (counts, collider), = meanings
    if counts.get("M", 1) != 1:
        raise ReadError(line, None, "equation", f"the third body M is counted {counts['M']} times in {text!r} of {equation}: rate laws "
                        "take it once, so write a plain +M (or (+M) for falloff), and put a factor into A")
    none = [name for name, count in counts.items() if not count]
    if none:
        raise ReadError(line, None, "equation", f"{', '.join(none)} with the coefficient 0 in {text!r} of {equation}: we do not guess "
                        "what is meant, so leave the species out or correct the number")
    return counts, collider


def read_reactions(text: str) -> list:
    from chemcert.mechanism import read_mechanism  # here, because mechanism imports this module
    return reactions_of(read_mechanism(text))


def reactions_of(mechanism) -> list:
    return [Reaction(r.line, r.equation, r.arrow != "=>", r.reverse is not None, r.nu, "HV" in r.keywords)
            for r in mechanism.reactions]
