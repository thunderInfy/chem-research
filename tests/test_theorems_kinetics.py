"""The tagged lines of notes/theorems-kinetics.md are those of the records, so the note cannot drift.

A line such as "(K2a)  196 ≤ N_C7(1000, 2) ≤ 227   of 2014 entries" is read as text: tag, lower end, quantity, upper end, rest. All five are
compared with what the records say, digit by digit. No checker runs here. For methane and the family the record is the output of
a checker run, see tests/test_ignition_records.py; the certificates are not in the repository, and the note says so in its gaps."""
import json
import re
from decimal import Decimal
from fractions import Fraction as Fr
from functools import cache

import pytest
import test_ignition_records
import test_theorems
import test_vign1_blind
from test_theorems import ROOT, outward, text

NOTE = text("notes/theorems-kinetics.md")
END = r"\d+(?:\.\d+)?(?:e-\d+)?"
LINE = re.compile(rf"^    \((K\d[a-z])\)  ({END}) ≤ (.+?)(?: ≤ ({END}))?(?:   (\S.*))?$", re.M)
TAGS = [f"K{n}{letter}" for n, letters in ((1, "abcde"), (2, "abcdefghijkl"), (3, "abcdefghijkl"), (4, "abc"), (5, "abcd")) for letter in letters]
FILES = {"llnl-h2": "LLNL hydrogen", "gri30": "GRI-Mech 3.0", "heptane": "LLNL n-heptane"}
RANGE = "over 500 ≤ T ≤ 2000"


def stated(note):
    """tag -> (lower end, quantity, upper end or None, rest), as the note writes them."""
    lines = re.findall(r"^    \(K\d.*$", note, re.M)
    found = {}
    for line in lines:
        match = LINE.fullmatch(line)
        assert match, line
        tag, low, quantity, high, rest = match.groups()
        assert tag not in found, f"({tag}) stands twice"
        found[tag] = low, quantity, high, rest
    return found


@cache
def record(path):
    return json.loads(text(path), parse_float=Fr)


def survey(name):
    return record(f"experiments/survey1/results/{name}.json")["collision"]["500-2000"]


def detailed_balance():
    key = "300 K, size, as printed"
    (value,) = [group["values"][key] for group in record("tools/published.json")["balance-hydrogen"]
                if group.get("round") == "nearest" and key in group["values"]]
    half = Fr(1, 2 * 10 ** len(value.split(".")[1]))
    lines = {"K1a": (Fr(value) - half, "size_H(300)", Fr(value) + half, None)}
    for name, short, worst, best in (("llnl-h2", "H", "K1b", "K1c"), ("heptane", "C7", "K1d", "K1e")):
        entry = record("experiments/survey1/results/balance.json")[name]
        assert entry["range"] == ["500", "2000"]
        sizes = {word: entry["whole range"][f"kf/kr within F of some thermodynamic data at {word} T in the range, as printed"]["size"]
                 for word in ("every", "some")}
        lines[worst] = Fr(sizes["every"][0]), f"max size_{short}(T) {RANGE}", Fr(sizes["every"][1]), None
        lines[best] = Fr(sizes["some"][0]), f"min size_{short}(T) {RANGE}", Fr(sizes["some"][1]), None
    return lines


def counts():
    results, lines = record("experiments/count_all/results.json"), {}
    rest = results["isooctane_rest"]

    def add(tag, name, source, factor):
        low, high = source["bounds"]["as printed"][f"1000 {factor}"]
        lines[tag] = low, f"N_{name}(1000, {factor})", high, f"of {source['entries']} entries"

    for tag, name, source, factor in (("K2a", "C7", "heptane", 2), ("K2b", "C7", "heptane", 10), ("K2c", "C7", "heptane", 1000),
                                      ("K2d", "C8", "isooctane", 2), ("K2e", "C8", "isooctane", 10), ("K2j", "CRECK", "creck", 2),
                                      ("K2k", "DLR", "dlr", 2), ("K2l", "H2", "llnl-h2", 2)):
        add(tag, name, results["mechanisms"][source], factor)
    add("K2f", "rest", rest, 2)
    add("K2g", "rest", rest, 10)
    for tag, factor, first, second in (("K2h", 2, "K2a", "K2f"), ("K2i", 10, "K2b", "K2g")):
        low = rest["lower_with_heptane"]["as printed"][f"1000 {factor}"]
        assert low == lines[first][0] + lines[second][0]
        both = results["mechanisms"]["heptane"]["entries"] + rest["entries"]
        lines[tag] = low, f"N_C7(1000, {factor}) + N_rest(1000, {factor})", lines[first][2] + lines[second][2], f"of {both} entries"
    return lines


def count(verdicts, factor):
    """How many are verified and how many refuted at this factor, over all classes; the rest is undecided."""
    said = [group[str(factor)] for group in verdicts.values()]
    return tuple(sum(group.get(word, 0) for group in said) for word in ("VERIFIED", "REFUTED"))


def collisions():
    lines = {}
    for tag, name, factor in (("K3a", "llnl-h2", 1), ("K3b", "gri30", 1), ("K3c", "gri30", 10), ("K3d", "heptane", 10)):
        verified, refuted = count(survey(name)["verdicts"], factor)
        tested = survey(name)["directions tested"]
        lines[tag] = verified, f"#{{ d : s_d ≤ {factor} }}", tested - refuted, f"of {tested} directions, {FILES[name]}"
    for tag, name, channels in (("K3e", "gri30", ["159f", "161f"]), ("K3f", "gri30", ["47r"]), ("K3g", "gri30", ["78f"]), ("K3h", "heptane", ["1589r"])):
        (case,) = [case for case in survey(name)["exceeding"] if case["channels"] == channels]
        lines[tag] = Fr(case["low"]), "s_d", None, f"for {case['direction']}, {FILES[name]}, at {case['T']} K"
    for tag, name, factor in (("K3i", "llnl-h2", 1), ("K3j", "gri30", 1), ("K3k", "gri30", 10)):
        total = survey(name)["total"]
        verified, refuted = count(total["verdicts"], factor)
        lines[tag] = verified, f"#{{ {{A,B}} : s_AB ≤ {factor} }}", total["tested"] - refuted, f"of {total['tested']} pairs, {FILES[name]}"
    every = survey("gri30")["total at every pressure"]
    lines["K3l"] = (every["verdicts"]["2"]["VERIFIED"], "#{ {A,B} : total ≤ 2 k_LJ at every pressure and in every mixture }", every["tested"],
                    f"of {every['tested']} pairs, {FILES['gri30']}")
    return lines


def from_log(tag, digits):
    """The two ends of the recorded run for this theorem, from its exact fractions, rounded outward to this many places."""
    (name,) = [name for name, run in test_ignition_records.RECORDS.items() if run["theorem"] == tag]
    return outward(*test_ignition_records.read(test_ignition_records.LOGS[name])["ends"], digits)


def ignition():
    lines = {}
    certificate = json.loads(text("experiments/vign1/certificates/hydrogen-1100K.json"))
    assert (certificate["tick"], certificate["problem"]["rise"], certificate["problem"]["t0"]) == (100, "400", "1100")
    low, high = outward(*(Fr(int(certificate[end]), 2**100) for end in "ab"), 28)
    assert (low, high) == tuple(map(Fr, test_vign1_blind.PROVED["hydrogen_1atm"]))
    lines["K4a"] = low, "τ", high, "s, hydrogen, 1 atm"
    for tag, pressure, digits in ("K4b", 1, 26), ("K4c", 10, 27):
        low, high = from_log(tag, digits)
        assert (low, high) == tuple(map(Fr, test_vign1_blind.PROVED[f"methane_{pressure}atm"]))
        lines[tag] = low, "τ", high, f"s, methane, {pressure} atm"
    return lines


def family_table():
    """delta -> (lower end, upper end), from the table of the note on the family."""
    number = r"\d\.\d+e-\d+"
    rows = re.findall(rf"^\| *(\d+e-\d+) *\|.*?\[({number}), ({number})\]", text("notes/ignition-family.md"), re.M)
    assert len({row[0] for row in rows}) == len(rows)
    return {row[0]: row[1:] for row in rows}


def family():
    table, lines = family_table(), {}
    for tag, delta in ("K5a", "1e-10"), ("K5b", "1e-8"), ("K5c", "1e-6"), ("K5d", "4e-6"):
        low, high = from_log(tag, 18)
        assert (low, high) == tuple(map(Fr, table[delta]))
        lines[tag] = low, "τ_θ", high, f"s, for δ = {delta}"
    return lines


@cache
def recorded():
    return detailed_balance() | counts() | collisions() | ignition() | family()


def differences(note):
    """The tags whose line in the note does not say what the records say."""
    found = stated(note)
    assert list(found) == TAGS
    return [tag for tag, (low, quantity, high, rest) in found.items()
            if (Fr(low), quantity, None if high is None else Fr(high), rest) != recorded()[tag]]


def test_the_lines_are_those_of_the_records():
    assert set(recorded()) == set(TAGS)
    assert differences(NOTE) == []


@pytest.mark.parametrize("tag", TAGS)
def test_a_changed_digit_is_noticed(tag):
    """Every digit after the tag, one at a time: both ends, T, F, the number of entries, names of species, δ."""
    (line,) = re.findall(rf"(?m)^    \({tag}\)  .*$", NOTE)
    places = [i for i, character in enumerate(line) if character.isdecimal() and i >= len(f"    ({tag})")]
    assert places
    for i in places:
        wrong = line[:i] + str((int(line[i]) + 1) % 10) + line[i + 1:]
        assert differences(NOTE.replace(line, wrong)) == [tag], wrong


def test_the_family_encloses_the_one_mechanism():
    """A smaller δ gives an interval inside, and the delay of the printed mechanism lies in all of them."""
    inner = recorded()["K4a"]
    for tag in ("K5a", "K5b", "K5c", "K5d"):
        outer = recorded()[tag]
        assert outer[0] < inner[0] < inner[2] < outer[2], tag
        inner = outer


def entries(tree):
    """Every dictionary in a record, at any depth."""
    if isinstance(tree, dict):
        yield tree
    for part in tree.values() if isinstance(tree, dict) else tree if isinstance(tree, list) else ():
        yield from entries(part)


def test_the_counts_in_the_text():
    """Numbers of lines, entries and pairs outside the tagged lines."""
    results = record("experiments/count_all/results.json")
    heptane, octane, creck, dlr, hydrogen = (results["mechanisms"][name] for name in ("heptane", "isooctane", "creck", "dlr", "llnl-h2"))
    for source in (heptane, octane, creck, dlr):
        assert f"Of the {source['lines']} lines" in NOTE or f"{source['lines'] - source['lines_tested']} of {source['lines']} lines" in NOTE
    for source in (heptane, octane):
        assert f"{source['lines'] - source['lines_tested']} are in no entry" in NOTE
    assert [source["bounds"]["as printed"]["1000 10"] for source in (creck, dlr, hydrogen)] == [[0, 0], [2, 2], [0, 0]]
    assert results["overlap"]["same_equation"] == 1270 and "1270 of the entries of iso-octane have the same equation" in NOTE
    assert octane["entries"] - 1270 == results["isooctane_rest"]["entries"] == 1793
    assert f"{hydrogen['entries']} tested entries, from {hydrogen['lines_tested']} of its {hydrogen['lines']} lines" in NOTE
    assert f"{heptane['entries']} tested entries, from {heptane['lines_tested']} of its {heptane['lines']} lines" in NOTE
    every = {name: survey(name)["total at every pressure"] for name in ("gri30", "llnl-h2")}
    assert (every["llnl-h2"]["tested"], every["llnl-h2"]["verdicts"]["1"]) == (2, {"VERIFIED": 2})
    without = [len(every[name]["without a bound"]) for name in every]
    assert without == [12, 4] and "12 pairs in GRI-Mech 3.0, 4 in LLNL hydrogen" in NOTE
    assert len(survey("gri30")["exceeding"]) == 3
    assert max(Fr(case["low"]) for case in survey("heptane")["exceeding"]) == recorded()["K3h"][0]
    assert all(survey(name)["PLOG"]["lines"] == 0 for name in FILES)
    (left_out,) = [n for reason, n in survey("heptane")["not tested"].items() if "several transport entries that differ" in reason]
    assert f"({left_out} in n-heptane)" in NOTE
    (upper,) = re.findall(r'"direction": "C2H \+ H",\s*"high": "([\de-]+)"', json.dumps(survey("heptane"), default=str))
    assert f"upper bound {Decimal(upper):f} of the total" in NOTE
    (entry,) = [e for e in entries(survey("heptane")) if e.get("direction") == "C2H + H" and "high" in e]
    assert entry["channels"] == ["765f"]  # the only channel of the total, so the bound holds for the direction itself


def test_which_entry_of_a_species_counts():
    """Two thermo files have several entries for a species; the note says which one counts, and for how many species it matters."""
    files = {name: record(f"experiments/survey1/results/{name}.json") for name in ("heptane", "isooctane", "gri30", "llnl-h2")}
    repeated = {name: file["thermo"]["repeated"] for name, file in files.items()}
    for name in "heptane", "isooctane":
        assert files[name]["reading"] == {"duplicates": "first", "repair_columns": True}
    for name in "gri30", "llnl-h2":
        assert files[name]["reading"] == {} == repeated[name]
    several, differ = ([count(repeated[name]) for name in ("heptane", "isooctane")] for count in (len, lambda found: sum(found.values())))
    assert "({} and {} species)".format(*several) in NOTE and "differ for {} and {} species".format(*differ) in NOTE


def test_the_constants_are_those_of_the_program():
    from chemcert import balance_check, collision_check
    from chemcert.transport import ATOMIC_WEIGHTS
    assert f"R = {Decimal(balance_check.GAS_CONSTANT.numerator) / balance_check.GAS_CONSTANT.denominator} J/(mol K)" in NOTE
    assert balance_check.CALORIE == Fr("4.184") and "cal = 4.184 J" in NOTE
    assert balance_check.STANDARD_PRESSURE == 101325 and "p₀ = 101325 Pa" in NOTE
    (a, b, terms), = [collision_check.OMEGA["(2,2)*"]]
    (c, d), (e, f) = terms
    printed = re.findall(r"Ω\(x\) = ([\d.]+) x\^\(−([\d.]+)\) \+ ([\d.]+) exp\(−([\d.]+) x\) \+ ([\d.]+) exp\(−([\d.]+) x\)", NOTE)
    assert [tuple(map(Fr, row)) for row in printed] == [(a, b, c, d, e, f)]
    weights = dict(re.findall(r"\b(H|HE|C|N|O|AR) (\d+\.\d+)", NOTE[NOTE.index("the atomic weights of its atoms"):][:200]))
    assert len(weights) == 6 and all(Fr(value) == ATOMIC_WEIGHTS[element] for element, value in weights.items())
    assert collision_check.AVOGADRO == Fr("6.02214076e23") and "N_A = 6.02214076·10²³" in NOTE


def test_what_the_note_names_exists():
    files = {name for name in re.findall(r"`([\w./-]+\.(?:py|json|txt|md))(?::\d+)?`", NOTE) if "/" in name}
    links = set(re.findall(r"\]\(([\w-]+\.md)", NOTE))
    assert len(files) >= 8 and len(links) >= 6
    assert [x for x in files if not (ROOT / x).exists()] + [x for x in links if not (ROOT / "notes" / x).exists()] == []
    programs = {name for name in re.findall(r"`(\w+\.py)`", NOTE)}
    known = {path.name for folder in ("src", "experiments", "tools") for path in (ROOT / folder).rglob("*.py")}
    assert programs and programs <= known
    assert "theorems-kinetics.md" in test_theorems.NOTE
