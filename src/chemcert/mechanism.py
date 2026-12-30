"""Reader for CHEMKIN reaction rates, and the choice of reactions whose kf/kr the file itself fixes. Trusted base.

Format: R. J. Kee, F. M. Rupley and J. A. Miller, "Chemkin-II", Sandia report SAND89-8009 (1989), and the Ansys Chemkin
Input Manual, sections 3.4 and 3.5. Keywords and the third body M are read in either case, species names exactly.
Rate numbers may leave out the exponent letter ("4.8749+04"), as Fortran allows. Numbers keep their printed text and an
exact value. A side of an equation must have exactly one meaning with the names of SPECIES (reader._side). Anything not
understood is an error; what is ignored is listed in Mechanism.remarks. Every line with content has exactly one use, which
read_mechanism records and counts at the end. After REACTIONS only END may follow.
"HV" in an equation is a photon unless SPECIES lists that name. The line then counts as having the keyword HV. A photon is no
collider: (+HV) without that species is an error.

Every line gives one-way channels: the printed kf, and kr if there is a REV line. Channels with the same reactants,
products and third-body efficiencies follow the same rate law, so only their sum is observable; such lines (DUPLICATE)
become one entry. An entry is testable if the file fixes both sums. classify() gives a reason for every other line."""
import re
from dataclasses import dataclass, field
from fractions import Fraction

from chemcert.reader import RATE, AccountError, Number, ReadError, Uses, _lines, _listed, _outside, _side, content_of, parse_number

ENERGY_UNITS = {"CAL/MOLE": "cal/mol", "CAL/MOL": "cal/mol", "KCAL/MOLE": "kcal/mol", "KCAL/MOL": "kcal/mol",
                "JOULES/MOLE": "J/mol", "JOULES/MOL": "J/mol", "KJOULES/MOLE": "kJ/mol", "KJOULES/MOL": "kJ/mol",
                "KELVINS": "K"}
PRESSURE_KEYWORDS = {"LOW", "HIGH", "TROE", "SRI", "PLOG", "CHEB", "TCHEB", "PCHEB"}
OTHER_RATE_FORMS = {"LT", "RLT", "JAN", "FIT1", "HV", "TDEP", "EXCI", "MOME", "XSMI"}
AUXILIARY = PRESSURE_KEYWORDS | OTHER_RATE_FORMS | {"REV", "FORD", "RORD", "DUP", "DUPLICATE"}
SEVERAL = {"PLOG", "CHEB"}  # may stand more than once under a reaction
SECTIONS = {"ELEMENTS": "ELEMENTS", "ELEM": "ELEMENTS", "SPECIES": "SPECIES", "SPEC": "SPECIES", "THERMO": "THERMO",
            "THERM": "THERMO", "THER": "THERMO", "REACTIONS": "REACTIONS", "REAC": "REACTIONS"}
OTHER_SECTIONS = {"TRAN", "TRANSPORT", "SITE", "BULK", "MATERIAL"}  # of other CHEMKIN files

_ARROW = "the arrow of an equation could then be read in several ways"
NOT_IN_NAMES = {"=": "this may be a reaction before REACTIONS, and " + _ARROW, "<": _ARROW, ">": _ARROW,
                "/": "an auxiliary line is cut at its slashes, also inside a name"}

PRESSURE = "pressure-dependent rate (falloff, PLOG, Chebyshev)"
RATE_FORM = "rate form other than Arrhenius"
FROM_THERMO = "reversible without REV: its reverse rate comes from the thermo data"
SHARED = "same rate law as a line whose reverse rate comes from the thermo data"
NO_REVERSE = "one direction only: no reverse rate in the file"
ZERO_REVERSE = "one direction only: REV with A = 0"
ZERO_FORWARD = "one direction only: forward A = 0"
COLLIDERS = "the two directions are separate lines with different third-body efficiencies"
ORDERS = "FORD/RORD orders differ from mass action"
UNBALANCED = "elements or charge do not balance exactly"
NOT_GAS = "a species is not a gas in the thermo data"
NO_COLLIDER = "every species has collision efficiency zero, so the rate is zero"
PLOG_UNREADABLE = "PLOG data that cannot be read as a pressure and three rate parameters"
PLOG_ORDER = "PLOG pressures not in ascending order, which the CHEMKIN manual asks for"
PLOG_ONE = "PLOG with a single pressure, where the CHEMKIN manual asks for two"


@dataclass(frozen=True)
class Arrhenius:
    """k = A T^n exp(-E/RT), with E in the file's unit."""
    a: Number
    n: Number
    e: Number


@dataclass(frozen=True)
class RateLine:
    line: int
    equation: str
    arrow: str
    left: dict  # species, and M, -> coefficient
    right: dict
    collider: str | None  # M or a species, if written with (+M) or (+species)
    forward: Arrhenius
    reverse: Arrhenius | None = None
    duplicate: bool = False
    efficiencies: dict = field(default_factory=dict)
    keywords: tuple = ()
    orders: dict = field(default_factory=dict)  # (keyword, species) -> order
    data: tuple = ()  # the text between the slashes, for each of the keywords

    @property
    def falloff(self):
        return self.collider is not None

    @property
    def nu(self):
        """Net stoichiometry, products positive, zeros and M dropped."""
        net = {n: self.right.get(n, 0) - self.left.get(n, 0) for n in {**self.left, **self.right} if n != "M"}
        return {n: v for n, v in net.items() if v}


@dataclass(frozen=True)
class Mechanism:
    energy_unit: str
    species: tuple
    reactions: tuple
    remarks: tuple
    unread: tuple = ()  # (line, text) that may belong to the reactions but was ignored: with "=", or after the END of REACTIONS
    thermo_lines: tuple = ()  # (line, text) of the THERMO section, without its first line and END: data that were ignored


@dataclass(frozen=True)
class Entry:
    """A reaction for which the file fixes both rate constants. Each direction is a sum of Arrhenius terms."""
    name: str  # "LINE+LINE: equation"
    nu: dict
    forward: tuple
    reverse: tuple
    members: int  # lines of the file that it combines
    fractional: bool  # has a non-integer coefficient, so it is a lumped or global step


def parse_rate_number(text):
    if re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)[+-]\d{1,3}", text):
        k = max(text.rfind("+"), text.rfind("-"))
        shifted = parse_number(text[:k] + "E" + text[k:])
        return Number(text, shifted.value, shifted.unit, True)
    return parse_number(text)


def _numbers(tokens, line, name, count=None):
    if count is not None and len(tokens) != count:
        raise ReadError(line, None, name, f"expected {count} numbers, found {len(tokens)}")
    try:
        return [parse_rate_number(t) for t in tokens]
    except ValueError as err:
        raise ReadError(line, None, name, str(err)) from None


def _units(content, line):
    energy = set()
    for token in content.upper().split()[1:]:
        if token in ENERGY_UNITS:
            energy.add(ENERGY_UNITS[token])
        elif token != "MOLES":
            raise ReadError(line, None, "REACTIONS", f"unit {token} is not supported")
    if len(energy) > 1:
        raise ReadError(line, None, "REACTIONS", f"several energy units: {', '.join(sorted(energy))}")
    return energy.pop() if energy else "cal/mol"


def _equation(text, line):
    """The equation without its blanks. A blank between two words is an error, because joining them can give another species:
    A=B 2 0 0 0 would be A=B2 with A = 0. Only a coefficient may stand apart, as in 2 OH."""
    for match in re.finditer(r"(\S+)\s+(?=(\S+))", text):
        left, right = match[1], match[2]
        coefficient = re.fullmatch(r"\d+\.?\d*|\.\d+", re.split("[+=>]", left)[-1]) and not re.match(r"[\d.(]", right)
        if not (left[-1] in "+=<>(" or right[0] in "+=<>)" or right.startswith("(+") or coefficient):
            raise ReadError(line, None, "equation", f"a blank between {left!r} and {right!r}: expected an equation and three numbers")
    return "".join(text.split())


def _auxiliary(entry, content, names, both, line):
    """Apply one auxiliary line, which holds 'KEYWORD / numbers /' items and bare DUPLICATE. both: keywords that are also the
    name of a species, in either case."""
    position = 0
    content = content.strip()
    while position < len(content):
        match = re.compile(r"([^\s/]+)\s*(?:/([^/]*)/)?\s*").match(content, position)
        if not match:
            raise ReadError(line, None, "auxiliary line", f"cannot read {content[position:]!r}")
        position = match.end()
        word, data = match[1], match[2]
        key = word.upper()
        if data is None:
            if key not in ("DUP", "DUPLICATE"):
                raise ReadError(line, None, "auxiliary line", f"{word!r} is not a keyword or has no data")
            entry["duplicate"] = True
        elif key in both:
            raise ReadError(line, word, "auxiliary line", f"{word!r} is a keyword and the name of a species: rename the species")
        elif word in names:
            if word in entry["efficiencies"]:
                raise ReadError(line, word, "efficiency", "given twice for one reaction")
            value = entry["efficiencies"][word] = _numbers(data.split(), line, "efficiency", 1)[0].value
            if value < 0:
                raise ReadError(line, word, "efficiency", "negative")
        elif key == "REV":
            if entry["arrow"] == "=>" or entry["reverse"]:
                raise ReadError(line, None, "REV", "given twice, or for an irreversible reaction")
            entry["reverse"] = Arrhenius(*_numbers(data.split(), line, "REV", 3))
        elif key in ("FORD", "RORD"):
            name, *order = data.split() or [""]
            if name not in names or (key, name) in entry["orders"]:
                raise ReadError(line, name, key, "unknown species, or given twice")
            entry["orders"][key, name] = _numbers(order, line, key, 1)[0].value
        elif key in entry["keywords"] and key not in SEVERAL:
            raise ReadError(line, None, key, "given twice for one reaction")
        elif key in PRESSURE_KEYWORDS | OTHER_RATE_FORMS:
            entry["keywords"] += (key,)
            entry["data"] += (data,)
        else:
            raise ReadError(line, None, "auxiliary line", f"unknown keyword or species {word!r}")


def _section(word, line, opened, section):
    """The section that this word opens. Whatever could hide a line is an error."""
    kind = SECTIONS[word]
    if "REACTIONS" in opened:
        raise ReadError(line, None, word, f"only END may follow REACTIONS (line {opened['REACTIONS']}): a second {kind} section must be "
                                          f"joined with the first, and a species named {word} renamed")
    if kind in opened:
        raise ReadError(line, None, word, f"a second {kind} section, the first is on line {opened[kind]}: join them")
    if section and (section, kind) != ("SPECIES", "REACTIONS"):
        raise ReadError(line, None, word, f"{section} (line {opened[section]}) is still open: write END before this line, or rename the "
                                          f"species if {word} is one")
    opened[kind] = line
    return kind


def _block(tokens, line, section):
    """(the names on this line of ELEMENTS or SPECIES, whether END closes the section here).

    A name has none of = < > /. Therefore an accepted equation has exactly one arrow: _side accepts only names, coefficients, '+' and (+X),
    so the only '=', '<' and '>' of the equation are those of the arrow at which it was split. And an auxiliary line, which is cut at its
    slashes, is never cut inside a name."""
    upper = [token.upper() for token in tokens]
    closed = "END" in upper
    if closed and upper.index("END") != len(tokens) - 1:
        raise ReadError(line, None, section, "text after END: put it on a line of its own, or rename the species if END is one")
    tokens = tokens[:-1] if closed else tokens
    for token in tokens:
        if token.upper() in SECTIONS:
            raise ReadError(line, token, section, "a section keyword as a name: rename the species, or write END and the section on a "
                                                  "line of its own")
        found = next((c for c in "=<>/" if c in token), None)
        if found and not (found == "/" and section == "ELEMENTS"):  # an atomic weight, for which read_mechanism has its own message
            raise ReadError(line, token, section, f"a name with {found!r}: {NOT_IN_NAMES[found]}, so rename the species")
    return tokens, closed


def _count(text, reactions, unread):
    """The second net, which knows nothing of sections: every line with "=" is a reaction or is named in a remark."""
    printed = [number for number, content in content_of(text) if "=" in content]
    found = sorted([r["line"] for r in reactions] + [line for line, content in unread if "=" in content])
    if printed != found:
        wrong = sorted(set(printed) ^ set(found)) or found
        raise AccountError(wrong[0], f"{len(printed)} lines have '=', but {len(found)} were read or named as ignored")


def mechanism_of(source):
    """Read a mechanism file, a Source."""
    with source.named():
        return read_mechanism(source.columns)


def read_mechanism(text):
    names, twice, reactions, section, energy = {}, [], [], None, None
    opened, uses, remarks = {}, Uses(), []  # opened: section -> its first line
    outside, thermo = [], []  # lines that are not used
    wide = []  # rate lines that pass column 80
    for line, content in _lines(text):
        word, *tokens = content.split()
        word = word.upper()
        if word == "END":
            if tokens:
                raise ReadError(line, None, "END", "text after END: put it on a line of its own, or rename the species if END is one")
            section = None
            uses.add(line, "END")
            continue
        if word in SECTIONS:
            if section == "SPECIES" and SECTIONS[word] == "REACTIONS":
                remarks.append(f"SPECIES has no END: REACTIONS on line {line} closes it")
            section = _section(word, line, opened, section)
            uses.add(line, f"the keyword {section}")
            if section == "REACTIONS":
                energy = _units(content, line)
                both = {name.upper() for name in names} & AUXILIARY
            elif section == "THERMO":
                if tokens and [token.upper() for token in tokens] != ["ALL"]:
                    raise ReadError(line, None, word, f"unexpected text after it: {' '.join(tokens)!r}")
                thermo.append((line, content))
            if section in ("REACTIONS", "THERMO"):
                continue
        else:
            tokens = content.split()
            uses.add(line, section or "outside")
        if section is None:
            outside.append((line, content))
        elif section == "THERMO":
            thermo.append((line, content))
        elif section == "ELEMENTS":
            tokens, closed = _block(tokens, line, section)
            section = None if closed else section
            for token in tokens:
                if not re.fullmatch("[A-Za-z]{1,2}", token):  # above all an atomic weight, H /2.014/, which we do not use
                    raise ReadError(line, None, "ELEMENTS", f"{token!r} is not an element symbol; atomic weights are not supported")
        elif section == "SPECIES":
            if word in OTHER_SECTIONS:
                raise ReadError(line, None, word, f"SPECIES (line {opened[section]}) is still open: write END before this section, or "
                                                  "rename the species if this is one")
            tokens, closed = _block(tokens, line, section)
            section = None if closed else section
            for token in tokens:
                if token in names:
                    twice.append(token)
                names[token] = line
        elif "=" in content:
            match = RATE.fullmatch(content.strip())
            if not match:
                raise ReadError(line, None, "rate parameters", f"expected an equation and three numbers: {content!r}")
            if len(content) > 80:
                wide.append(str(line))
            equation = _equation(match[1], line)
            arrow = next((a for a in ("<=>", "=>", "=") if a in equation), None)
            if arrow is None:
                raise ReadError(line, None, "rate parameters", f"expected an equation and three numbers: {content!r}")
            sides = [_side(side, {*names, "HV"}, line, equation) for side in equation.split(arrow, 1)]
            (left, collider), (right, collider_right) = sides
            if "HV" not in names and "HV" in (collider, collider_right):
                raise ReadError(line, None, "equation", f"unknown collider 'HV' in {equation}")
            if collider != collider_right or left.get("M", 0) != right.get("M", 0):
                raise ReadError(line, None, "equation", f"third body on one side only: {equation}")
            if collider and "M" in left:
                raise ReadError(line, None, "equation", f"a third body besides (+{collider}): {equation}")
            photon = "HV" not in names and "HV" in {**left, **right}
            reactions.append(dict(line=line, equation=equation, arrow=arrow, left=left, right=right, collider=collider,
                                  forward=Arrhenius(*_numbers(match.groups()[1:], line, "rate parameters")),
                                  reverse=None, duplicate=False, efficiencies={}, orders={},
                                  keywords=("HV",) * photon, data=("",) * photon))
        else:
            if not reactions:
                raise ReadError(line, None, "auxiliary line", "no reaction before it")
            _auxiliary(reactions[-1], content, names, both, line)
    if not reactions:
        raise ReadError(0, None, "REACTIONS", "no reactions found")
    if "M" in names:
        raise ReadError(names["M"], "M", "SPECIES", "a species named M cannot be told from the third body")
    for r in reactions:
        if r["efficiencies"] and "M" not in r["left"] and r["collider"] != "M":
            raise ReadError(r["line"], None, "efficiency", f"no third body in {r['equation']}")
    if twice:
        remarks.append(f"listed twice under SPECIES, counted once: {', '.join(twice)}")
    if thermo:
        remarks.append(f"IGNORED the THERMO section of the mechanism file, lines {thermo[0][0]} to {thermo[-1][0]}: thermo data come "
                       "from the thermo file alone")
    remarks += _outside(outside, "of the mechanism file outside every section")
    unread = [(line, content.strip()) for line, content in thermo + outside
              if "=" in content or (line, content) in outside and line > opened["REACTIONS"]]
    with_equals = [str(line) for line, content in unread if "=" in content]
    if with_equals:
        remarks.append(f"IGNORED {len(with_equals)} lines with '=', which are not read as reactions: {', '.join(with_equals)}")
    uses.check(text)
    _count(text, reactions, unread)
    lines = tuple(RateLine(**r) for r in reactions)
    repeats = undeclared_repeats(lines)
    if repeats:
        remarks.append("the same reaction on lines that are not all marked DUPLICATE, each counted: "
                       + ", ".join(f"{a} and {b}" for a, b in repeats))
    alone = {r.line for r in lines if r.duplicate} - {r.line for pair in _repeats(lines) for r in pair}
    if alone:
        remarks.append(f"marked DUPLICATE, but no other line has the same reaction: {_listed([str(line) for line in sorted(alone)])}")
    if wide:
        remarks.append(f"rate lines that pass column 80, where the CHEMKIN format ends, read whole: {_listed(wide)}")
    return Mechanism(energy, tuple(names), lines, tuple(remarks), tuple(unread), tuple(thermo[1:]))


def plog_table(reaction):
    """(table, None), or (None, reason) if it cannot be used. table: ((P, (Arrhenius, ...)), ...) in ascending order of P,
    a Number in atm. Entries at one pressure are kept together: k at that pressure is their sum. A, n and E have the
    units of the reaction line, whose own three numbers do not count."""
    table = []
    for key, text in zip(reaction.keywords, reaction.data):
        if key != "PLOG":
            continue
        try:
            pressure, *numbers = map(parse_rate_number, text.split())
            rate = Arrhenius(*numbers)
        except (ValueError, TypeError):
            return None, PLOG_UNREADABLE
        if pressure.value <= 0:
            return None, PLOG_UNREADABLE
        if table and pressure.value < table[-1][0].value:
            return None, PLOG_ORDER
        if table and pressure.value == table[-1][0].value:
            table[-1] = table[-1][0], (*table[-1][1], rate)
        else:
            table.append((pressure, (rate,)))
    return (tuple(table), None) if len(table) > 1 else (None, PLOG_ONE)


def imbalance(reaction, thermo):
    """{element: products minus reactants}, non-zero ones. The electron E carries the charge."""
    total = {}
    for name, nu in reaction.nu.items():
        if name not in thermo.species:
            raise ReadError(reaction.line, name, "equation", f"no thermo data for a species of {reaction.equation}")
        for element, count in thermo.species[name].composition.items():
            total[element] = total.get(element, 0) + nu * count
    return {element: value for element, value in total.items() if value}


def condensed(names, thermo):
    """The species that the thermo data give a phase other than G. They have no concentration p/RT, so neither our Kc nor a collision
    limit is theirs. A blank phase counts as a gas: Cantera's YAML files have species without one."""
    return [name for name in names if thermo.species[name].phase not in ("G", "")]


def blank_phase_lines(mechanism, thermo, purpose=""):
    """What `condensed` assumes about a blank phase, as a line to print if a species of the reactions has one. purpose: what it is
    assumed for, where the same output also has a test that does not assume it."""
    names = {name for r in mechanism.reactions for name in {**r.left, **r.right} if name in thermo.species}
    count = sum(thermo.species[name].phase == "" for name in names)
    return [f"Assumed{purpose}: a species with a blank phase is taken as a gas ({count} species of the reactions)"] if count else []


def _mass_action(reaction):
    sides = {"FORD": reaction.left, "RORD": reaction.right}
    return all(order == sides[key].get(name, 0) for (key, name), order in reaction.orders.items())


def _participants(reaction, mechanism, thermo):
    """The species on either side, also those that cancel in the net reaction."""
    names = [name for name in {**reaction.left, **reaction.right} if name != "M" or name in mechanism.species]
    for name in names:
        if name not in thermo.species:
            raise ReadError(reaction.line, name, "equation", f"no thermo data for a species of {reaction.equation}")
    return names


def _without_collider(reaction, mechanism):
    """Whether the sum over the third bodies is empty: it runs over the declared species, and each has the efficiency 0."""
    return ("M" in reaction.left and "M" not in mechanism.species
            and all(reaction.efficiencies.get(name, 1) == 0 for name in mechanism.species))


def classify(mechanism, thermo):
    """(entries, excluded): the testable entries, and (line, equation, reason) for every line that is in none."""
    excluded, groups = [], {}
    for r in mechanism.reactions:
        reason = (PRESSURE if r.falloff or PRESSURE_KEYWORDS & set(r.keywords)
                  else RATE_FORM if r.keywords
                  else ORDERS if not _mass_action(r)
                  else UNBALANCED if imbalance(r, thermo)
                  else NOT_GAS if condensed(_participants(r, mechanism, thermo), thermo)
                  else NO_COLLIDER if _without_collider(r, mechanism) else None)
        if reason:
            excluded.append((r.line, r.equation, reason))
            continue
        left, right = (tuple(sorted(side.items())) for side in (r.left, r.right))
        efficiencies = tuple(sorted((n, v) for n, v in r.efficiencies.items() if v != 1))
        groups.setdefault((min(left, right), max(left, right), efficiencies), []).append((r, left))

    one_way, entries = {}, []
    for key, members in groups.items():
        first, start = members[0]
        directions = {True: [], False: []}  # keyed by "runs like the first line's forward direction"
        for r, left in members:
            directions[left == start].append(r.forward)
            if r.reverse:
                directions[left != start].append(r.reverse)
        # The printed values decide which directions exist. The entry keeps every rate: a printed zero can stand for an interval.
        forward, reverse = (any(k.a.value for k in directions[d]) for d in (True, False))
        thermal = [r.arrow != "=>" and not r.reverse for r, _ in members]
        if any(thermal):
            excluded += [(r.line, r.equation, FROM_THERMO if t else SHARED) for (r, _), t in zip(members, thermal)]
        elif forward and reverse:
            lines = "+".join(str(r.line) for r, _ in members)
            fractional = any(v.denominator != 1 for side in (first.left, first.right) for v in side.values())
            entries.append(Entry(f"{lines}: {first.equation}", first.nu, tuple(directions[True]), tuple(directions[False]),
                                 len(members), fractional))
        else:
            one_way.setdefault(key[:2], []).append((members, forward or reverse, forward))
    for (low, _), found in one_way.items():
        # Two groups that differ only in efficiencies and run in opposite directions
        ways = {(members[0][1] == low) == is_forward for members, any_rate, is_forward in found if any_rate}
        for members, _, _ in found:
            for r, _ in members:
                reason = (COLLIDERS if len(ways) == 2 else ZERO_FORWARD if not r.forward.a.value
                          else ZERO_REVERSE if r.reverse else NO_REVERSE)
                excluded.append((r.line, r.equation, reason))
    return entries, sorted(excluded)


def undeclared(mechanism, entries):
    """Entries that combine several lines although not all of those are marked DUPLICATE."""
    marked = {r.line for r in mechanism.reactions if r.duplicate}
    return [e.name for e in entries if e.members > 1
            and not {int(line) for line in e.name.split(":")[0].split("+")} <= marked]


def is_plog(reaction):
    return "PLOG" in reaction.keywords


def sides(reaction):
    """(left, right) as they count for the reaction and its rate. M on a PLOG line is a label, not a third body: the table gives k at each
    pressure. It is left out here, and only here; the reader has made sure that it is on both sides."""
    return tuple({name: count for name, count in side.items() if name != "M"} if is_plog(reaction) else side
                 for side in (reaction.left, reaction.right))


def _repeats(reactions):
    """Pairs of lines with the same reaction, whatever their rate laws. A line with M, (+M) or (+species) is another reaction than one
    without, except for the M of a PLOG line, and so is the backward one if both lines are irreversible."""
    seen = {}
    for r in reactions:
        left, right = (tuple(sorted(side.items())) for side in sides(r))
        same = seen.setdefault((r.collider, frozenset((left, right))), [])
        for other in same:
            backwards = sides(other)[0] != sides(r)[0]
            if not (backwards and r.arrow == other.arrow == "=>"):
                yield other, r
        same.append(r)


def undeclared_repeats(reactions):
    """The lines of such pairs that are not both marked DUPLICATE."""
    return [(a.line, b.line) for a, b in _repeats(reactions) if not (a.duplicate and b.duplicate)]
