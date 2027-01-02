"""The intervals in notes/theorems.md are those of the records, so the note cannot drift.

A tagged line, such as "(T1)  −1.17 ≤ E₀ ≤ −1.16   Ha", is read digit by digit and compared with the record: the output of a checker that
runs here in seconds, the record files of the crystals, or the numbers that another test pins to the output of a slower checker.
The line numbers cited in the note are not tested, because other changes move them."""
import json
import re
import subprocess
import sys
from fractions import Fraction as Fr
from functools import cache
from pathlib import Path

import pytest
import test_h2_depth_check as depth
import test_molecule_claim as molecules

from chemcert.twoel import h2plus_check, he_check, heh2plus_check

ROOT = Path(__file__).resolve().parents[1]
NOTE = (ROOT / "notes/theorems.md").read_text()
CERTIFICATES = ROOT / "src/chemcert/twoel/certificates"
NUMBER = r"([−-]?\d+\.\d+)"
TAGS = ["T1", "T2", "T3", "T4a", "T4b", "T4c", "T4d", "T5a", "T5b", "T5c", "T5d", "T5e", "T5f", "T6a", "T6b", "T7a", "T7b", "T7c", "T8a", "T8b",
        "T9a", "T9b", "T9c", "T10a", "T10b", "T10c", "T11a", "T11b", "T11c", "T11d",
        "T12a", "T12b", "T12c"]


def plain(number):
    return number.replace("−", "-")


def stated(note):
    """tag -> (lower end or None, upper end or None, the unit with what follows it), as the note writes them."""
    found = {}
    for tag, rest in re.findall(r"^    \((T\w+)\)  (.*)$", note, re.M):
        assert tag not in found, f"({tag}) stands twice"
        two, one_end = re.fullmatch(rf"{NUMBER} ≤ (.+) ≤ {NUMBER}   (\S.*)", rest), re.fullmatch(rf"([^≤≥]+) ([≤≥]) {NUMBER}   (\S.*)", rest)
        assert two or one_end, rest
        if two:
            found[tag] = plain(two[1]), plain(two[3]), two[4]
        else:
            end = plain(one_end[3])
            found[tag] = (end, None, one_end[4]) if one_end[2] == "≥" else (None, end, one_end[4])
    return found


def text(path):
    return (ROOT / path).read_text()


def one(pattern, where):
    """The groups of the only match."""
    (found,) = re.findall(pattern, where)
    return found


def levels(check, name, *symbols):
    code, said = check.report([str(CERTIFICATES / name)])
    assert code == 0, said
    return [one(rf"{NUMBER} <= {re.escape(symbol)} <= {NUMBER}", said) for symbol in symbols]


def outward(low, high, digits):
    """The decimals with so many digits that enclose [low, high]."""
    unit = 10**digits
    return Fr((low * unit).__floor__(), unit), Fr((high * unit).__ceil__(), unit)


def crystal(name):
    interval = json.loads(text(f"src/chemcert/crystals/helium-{name}.json"))["interval"]
    assert (interval["unit"], interval["per"], interval["omits"]) == ("Ry", "primitive cell", ["ewald", "psp_g0"])
    return outward(Fr(interval["lower"]), Fr(interval["upper"]), 8)


def argon(run):
    """The ends of (T11a) to (T11d) in the record of a run; the levels and the gap are those of the worse of the two potentials, v and w0."""
    record = json.loads(text(f"experiments/gaproute_bands/results/ar-{run}-join.json"))
    assert (record["crystal"], record["bands"], record["parts_read_from_state"]) == ("ar", 4, [])
    assert record["hypothesis"].startswith("PROVED") and record["trial_density_sha256"] in NOTE
    gaps = [record["trial_gap"][potential] for potential in ("v", "w0")]
    ends = {"T11a": (record["lower_decimal"], record["upper_decimal"]), "T11b": (record["beta_prime"], None),
            "T11c": (None, max(Fr(gap["lambda_4_decimal"]) for gap in gaps)), "T11d": (min(Fr(gap["gap_decimal"]) for gap in gaps), None)}
    return {tag: tuple(None if x is None else Fr(x) for x in pair) for tag, pair in ends.items()}


@cache
def recorded():
    """tag -> (lower end, upper end), from the records."""
    ends = {"T1": molecules.INTERVALS["H2"], "T6a": molecules.INTERVALS["HeH+"], "T6b": molecules.STATED_REACTION}
    code, said = depth.quick.report([str(CERTIFICATES / "h2-depth.json")])
    assert code == 0, said
    ends["T2"], ends["T3"] = one(rf"{NUMBER} <= D_e <= {NUMBER}", said), one(rf"lies in {NUMBER} <= R <= {NUMBER} bohr", said)
    for Z, total, ionisation in ((2, "T4a", "T4c"), (3, "T4b", "T4d")):
        low, high = ends[total] = [Fr(str(x)) for x in he_check.interval(he_check.read((CERTIFICATES / f"he-{Z}.json").read_bytes()))[:2]]
        ends[ionisation] = -Fr(Z * Z, 2) - high, -Fr(Z * Z, 2) - low
    parities = "lowest even level", "lowest odd level"
    ends["T5a"], ends["T5b"] = levels(h2plus_check, "h2plus-R1.4.json", *parities)
    ends["T5c"], ends["T5d"] = levels(h2plus_check, "h2plus-R2.0.json", *parities)
    ends["T5e"], ends["T5f"] = levels(heh2plus_check, "heh2plus-R1.46.json", "g", "g2")
    ends["T7a"], ends["T8a"] = crystal("fcc"), crystal("hcp")
    runs = "helium-26", "helium-26-fresh"
    (lower,) = {one(rf"PROVEN   E_inf >= {NUMBER} Ry per cell", text(f"experiments/fcclower/runs/{run}/output.txt")) for run in runs}
    ends["T7b"] = lower, None
    for tag, run in ("T7c", "fcc-14"), ("T8b", "hcp-21-21-13"):
        ends[tag] = None, one(rf"PROVEN, given the assumptions above: E <= {NUMBER} Ry per cell", text(f"experiments/explicit/runs/{run}/output.txt"))
    for tag, name in ("T9a", "I_fcc"), ("T9b", "I_hcp/2"):
        ends[tag] = tuple(map(plain, one(rf"\| {name} \| {NUMBER} \| {NUMBER} \|", text("notes/ion-ion.md"))))
    done = subprocess.run([sys.executable, ROOT / "experiments/fcchcp/decide.py"], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    ends["T9c"] = (one(rf"VERIFIED  hcp is lower than fcc in this model by at least {NUMBER} micro-Ry per atom", done.stdout),
                   one(rf"hcp is lower by at most {NUMBER} micro-Ry per atom", done.stdout))
    for tag, name in ("T10a", "fcc"), ("T10b", "hcp"):
        record = json.loads(text(f"experiments/gaproute/results/{name}.json"))
        assert record["crystal"] == name
        ends[tag] = record["lower_decimal"], record["upper_decimal"]
    done = subprocess.run([sys.executable, ROOT / "experiments/gaproute/difference.py"], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    ends["T10c"] = one(rf"d = e\(fcc\) - e\(hcp\) in \[{NUMBER}, {NUMBER}\] micro-Ry per atom: hcp is lower", done.stdout)
    ends |= argon("fine")
    minimiser = json.loads(text("experiments/minimiser_gap/results.json"))
    ends |= {tag: (minimiser[name]["gap"], None) for tag, name in (("T12a", "ar"), ("T12b", "fcc"), ("T12c", "hcp"))}
    return {tag: tuple(None if x is None else Fr(x) for x in pair) for tag, pair in ends.items()}


def explicit():
    """The exact upper bounds by explicit states, of which (T7c) and (T8b) are the roundings."""
    return {tag: Fr(one(r"(?m)exactly:? +(-\d+/\d+)", text(f"experiments/explicit/runs/{run}/output.txt")))
            for tag, run in (("T7c", "fcc-14"), ("T8b", "hcp-21-21-13"))}


def unit(tag):
    special = {"T3": "bohr", "T9c": "µRy per atom", "T10a": "Ry", "T10b": "Ry", "T10c": "µRy per atom"}
    return special.get(tag, "Ry" if tag >= "T7" or tag.startswith(("T11", "T12")) else "Ha")


def differences(note):
    """The tags whose ends or units in the note are not those of the records."""
    found = stated(note)
    assert list(found) == TAGS
    return [tag for tag, (low, high, words) in found.items()
            if tuple(None if x is None else Fr(x) for x in (low, high)) != recorded()[tag] or not re.match(rf"{unit(tag)}\b", words)]


def test_the_intervals_are_those_of_the_records():
    assert set(recorded()) == set(TAGS)
    assert differences(NOTE) == []


@pytest.mark.parametrize("tag", TAGS)
def test_a_changed_digit_is_noticed(tag):
    """The last digit of each end on the tagged line, changed by one."""
    line = one(rf"(?m)^    \({tag}\)  .*$", NOTE)
    ends = [found.end() for found in re.finditer(rf"{NUMBER}(?= ≤|   )", line)]
    assert len(ends) == sum(x is not None for x in recorded()[tag])
    for end in ends:
        wrong = line[:end - 1] + str((int(line[end - 1]) + 1) % 10) + line[end:]
        assert differences(NOTE.replace(line, wrong)) == [tag]


def test_the_ends_fit_together():
    """What the note derives from other lines of it; (T9c) from the exact ends, as the note says."""
    end = recorded()
    old = [Fr(x) for x in depth.PROVEN["h2-R1.4.json"]]
    assert end["T1"][0] == Fr(depth.PROVEN["h2-depth-R1.4.json"][0])
    assert old[0] < end["T1"][0] < end["T1"][1] < old[1] == -1 - end["T2"][0]                    # Theorem 2 uses the certificate of 78 functions
    assert end["T6b"] == (end["T6a"][0] - end["T4a"][1], end["T6a"][1] - end["T4a"][0])
    assert end["T7a"][0] < end["T7b"][0] < end["T7c"][1] < end["T7a"][1] and end["T8a"][0] < end["T8b"][1] < end["T8a"][1]
    fcc, hcp = explicit()["T7c"], explicit()["T8b"]
    assert (outward(fcc, fcc, 8)[1], outward(hcp, hcp, 8)[1]) == (end["T7c"][1], end["T8b"][1])
    lowest = Fr(json.loads(text("src/chemcert/crystals/helium-hcp.json"))["interval"]["lower"])
    least = 10**6 * (end["T7b"][0] + end["T9a"][0] - hcp / 2 - end["T9b"][1])
    most = 10**6 * (fcc + end["T9a"][1] - lowest / 2 - end["T9b"][0])
    assert (outward(least, least, 6)[0], outward(most, most, 6)[1]) == end["T9c"]
    fcc, hcp = end["T10a"], end["T10b"]
    assert end["T7b"][0] < fcc[0] < fcc[1] < end["T7c"][1] and end["T8a"][0] < hcp[0] < hcp[1] < end["T8b"][1]
    least = 10**6 * (fcc[0] + end["T9a"][0] - hcp[1] / 2 - end["T9b"][1])
    most = 10**6 * (fcc[1] + end["T9a"][1] - hcp[0] / 2 - end["T9b"][0])
    assert outward(least, most, 5) == end["T10c"] and end["T9c"][0] < end["T10c"][0] < end["T10c"][1] < end["T9c"][1]
    fine, coarse = end["T11a"], argon("coarse")
    assert coarse["T11a"][0] < fine[0] < fine[1] < coarse["T11a"][1] and coarse["T11b"] == end["T11b"]
    assert fine[1] - fine[0] <= Fr("9.934e-9") and coarse["T11a"][1] - coarse["T11a"][0] <= Fr("1.413e-6")
    assert end["T11d"][0] <= end["T11b"][0] - end["T11c"][1]


def test_the_other_long_decimals_occur_in_a_record():
    """Numbers with seven or more decimals outside the tagged lines, and the exact fractions."""
    prose = re.sub(r"(?m)^    \(T\w+\)  .*$", "", NOTE)
    potential = json.loads(text("src/chemcert/crystals/helium-fcc.json"))["model"]["potential"]
    known = {Fr(potential["c1_hartree"]), Fr(potential["c2_hartree"]), *recorded()["T1"], *recorded()["T4a"], *(-1 - x for x in recorded()["T2"])}
    known |= {Fr(x) for x in re.findall(NUMBER, text("tests/test_h2_depth_check.py")) if "−" not in x}
    known |= {x for run in ("fine", "coarse") for pair in argon(run).values() for x in pair}
    known |= {Fr(x) for x in re.findall(r'Fr\("(-?\d+\.\d+)"\)', text("experiments/gaproute_projectors/bounds.py"))}       # the projectors of argon
    known.add(Fr(plain(one(r"\|Minimum energy, Ry per primitive cell\|\*\*(−\d+\.\d+)\*\*\|", text("experiments/argon_blind/reading.md")))))   # the blind energy
    long = [plain(x) for x in re.findall(r"[−-]?\d+\.\d{7,}", prose)]
    assert len(long) > 5 and [x for x in long if Fr(x) not in known] == []
    fractions = [plain(x) for x in re.findall(r"−?\d{8,}/\d{8,}", NOTE)]
    records = {json.loads(text(f"src/chemcert/crystals/helium-{name}.json"))["interval"][end] for name in ("fcc", "hcp") for end in ("lower", "upper")}
    assert len(fractions) == 6 and set(fractions) == records | {str(x) for x in explicit().values()}


def test_what_the_note_names_exists():
    files = {name for name in re.findall(r"`([\w./-]+\.(?:py|json|txt|md))(?::\d+)?`", NOTE) if "/" in name}
    links = set(re.findall(r"\]\(([\w-]+\.md)", NOTE))
    assert len(files) > 12 and len(links) > 10
    assert [x for x in files if not (ROOT / x).exists()] + [x for x in links if not (ROOT / "notes" / x).exists()] == []
    lean = "".join(path.read_text() for folder in ("H2Depth", "GapRoute") for path in (ROOT / "lean" / folder).glob("*.lean"))
    names = [name for group in re.findall(r"Lean: ([^\]]*)\]", NOTE) for name in re.findall(r"`(\w+)`", group)]
    assert len(names) >= 8 and [x for x in names if not re.search(rf"theorem {x}\b", lean)] == []
