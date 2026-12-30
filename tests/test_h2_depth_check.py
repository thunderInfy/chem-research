"""The checker of a proven interval for the well depth of H2, src/chemcert/twoel/h2_depth_check.py.

One test runs the program on the committed certificates and compares every bound with PROVEN. The others take the bounds of these files
from PROVEN and compute the bound of any other certificate, so that they are fast.
Literature: inf E0 = -1.17447593 at R = 1.4011, Pachucki, Phys. Rev. A 82, 032509 (2010), arXiv:1007.0322; the energies of
test_h2_depth.py. Neither has a proven error; they are compared and not used."""
import json
import re
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace

import pytest
from test_h2_depth import DIR as EXPERIMENTS
from test_h2_depth import REFERENCE

from chemcert.twoel import h2_depth_check as checker
from chemcert.twoel import h2plus_check as h2plus

PROGRAM = Path(checker.__file__)
SOURCE = PROGRAM.read_text()
FOLDER = PROGRAM.parent / "certificates"
LIST = json.loads((FOLDER / "h2-depth.json").read_text())
DEPTH = F("0.17447593")
INTERVAL = "0.174473699", "0.174564753"
PROVEN = {"he-2.json": ("-2.903759580", "-2.903686184"), "h2-R1.4.json": ("-1.174714099", "-1.174473699"), **{f"{name}.json": (bound, None) for name, bound in {
    "h2-depth-R0.9": "-1.083717588", "h2-depth-R1.2": "-1.164978765", "h2-depth-R1.3": "-1.172388271", "h2-depth-R1.35": "-1.174004669",
    "h2-depth-R1.375": "-1.174387352", "h2-depth-R1.4": "-1.174517191",
    "h2-depth-R1.425": "-1.174414983", "h2-depth-R1.45": "-1.174099870", "h2-depth-R1.5": "-1.172900100", "h2-depth-R1.6": "-1.168636230", "h2-depth-R2": "-1.138243476",
    "h2-depth-R3": "-1.093881923", "h2-depth-R4": "-1.145324053", "h2-depth-R5": "-1.163376296", "h2-depth-R6": "-1.163544306",
    "h2plus-depth-R7": "-1.154045233", "h2plus-depth-R10": "-1.101177819", "h2plus-depth-R16": "-1.062572751",
    "h2plus-depth-R24": "-1.041680337"}.items()}}
KNOWN = {(FOLDER / name).read_bytes(): tuple(x and F(x) for x in ends) for name, ends in PROVEN.items()}


class Serial:
    """In place of the pool of processes."""
    def __init__(self, processes):
        pass

    def __enter__(self):
        return SimpleNamespace(map=map)

    def __exit__(self, *error):
        pass


def load(source):
    module = SimpleNamespace()
    space = {"__name__": "h2_depth_check_copy"}
    exec(compile(source, "h2_depth_check_copy", "exec"), space)
    compute = space["bounds"]
    space.update(ProcessPoolExecutor=Serial, bounds=lambda job: KNOWN[job[1]] if job[1] in KNOWN else compute(job))
    module.__dict__.update(space)
    return module


quick = load(SOURCE)


@pytest.fixture
def folder(tmp_path):
    for file in FOLDER.glob("*.json"):
        (tmp_path / file.name).symlink_to(file)
    return tmp_path


def report(folder, module=quick, **changes):
    (folder / "list.json").write_text(json.dumps({**LIST, **changes}))
    return module.report([str(folder / "list.json")])


def interval(text):
    lines = text.splitlines()
    assert lines[0].startswith("PROVEN for the well depth")
    return tuple(map(F, re.fullmatch(r"  (\d\.\d{9}) <= D_e <= (\d\.\d{9})", lines[1]).groups()))


def with_point(R, kind, file):
    """The committed list with one more point, or another one at the same R."""
    points = {F(p[0]): p for p in LIST["points"]} | {F(R): [R, kind, file]}
    return [points[r] for r in sorted(points)]


# ---- the result ----

@pytest.mark.xdist_group("well depth")
def test_well_depth():
    """The whole proof, from the committed files: 4 to 6 minutes of CPU time in 3 processes."""
    run = subprocess.run([sys.executable, "-m", "chemcert.twoel.h2_depth_check", str(FOLDER / "h2-depth.json"), "3"], capture_output=True, text=True)
    assert (run.returncode, run.stderr) == (0, "")
    lower, upper = interval(run.stdout)
    assert (lower, upper) == tuple(map(F, INTERVAL)) and lower <= DEPTH <= upper and upper - lower <= F("0.0001")
    rows = [line.split() for line in run.stdout.splitlines() if ".json" in line and line.startswith("   ")]
    assert [(row[0], row[1], row[3]) for row in rows] == [(R, PROVEN[file][0], file) for R, _, file in LIST["points"]]
    # PROVEN also holds for the atom and the upper bound: the same report from its 9 decimals, where the program has 12
    got, want = (re.split(r"(-?\d+\.\d{4,})", text) for text in (run.stdout, quick.report([str(FOLDER / "h2-depth.json")])[1] + "\n"))
    assert got[::2] == want[::2] and all(abs(F(x) - F(y)) <= F(2, 10**9) for x, y in zip(got[1::2], want[1::2], strict=True))


def test_the_curve_lies_below_the_reference_energies():
    bounds = {F(R): F(PROVEN[file][0]) for R, _, file in LIST["points"]}
    curve = sorted({**bounds, F(LIST["left"]): checker.near(F(LIST["left"]), F(PROVEN["he-2.json"][0])), F(LIST["right"]): checker.far(F(LIST["right"]))}.items())
    for R, energy in REFERENCE.items():
        assert R not in bounds or bounds[R] < energy
        (a, La), (b, Lb) = next((p, q) for p, q in zip(curve, curve[1:]) if p[0] <= R <= q[0])
        assert (a**2 * La * (b - R) + b**2 * Lb * (R - a)) / (b - a) < R**2 * energy    # the chord itself, at this R


def test_the_number_of_processes_does_not_matter(folder):
    """The real pool, on a list that is cheap: H2+ and helium, and four functions for the upper bound."""
    ion = json.loads((FOLDER / "h2plus-R1.4.json").read_text())
    (folder / "four.json").write_text(json.dumps({"format": "h2-2", "R": "7/5", "s": "1", "exponent": "1", "denominator": 100, "h2plus": ion,
                                                 "terms": [[0, 0, 0, 0, 0, 100], [0, 0, 0, 0, 1, 35], [0, 0, 1, 1, 0, -30], [0, 0, 2, 0, 0, 20]]}))
    points = [["7/5", "h2plus", "h2plus-R1.4.json"], *(p for p in LIST["points"] if p[0] in ("7", "10"))]
    (folder / "list.json").write_text(json.dumps({**LIST, "upper": "four.json", "points": points}))
    one, three = (checker.report([str(folder / "list.json"), n]) for n in "13")
    assert one == three and one[0] == 0
    lower, upper = interval(one[1])
    assert lower <= DEPTH <= upper and upper - lower > F("0.1")


# ---- attempts to cheat ----

@pytest.mark.parametrize("missing", range(len(LIST["points"])), ids=[p[0] for p in LIST["points"]])
def test_without_one_distance_the_interval_is_wider(folder, missing):
    code, text = report(folder, points=LIST["points"][:missing] + LIST["points"][missing + 1:])
    lower, upper = interval(text)
    assert code == 0 and lower == F(INTERVAL[0]) and upper > F(INTERVAL[1])


POINTS = LIST["points"]
REFUSED = {
    "swapped order": ({"points": [POINTS[1], POINTS[0], *POINTS[2:]]}, "the distances must increase"),
    "a distance twice": ({"points": [POINTS[0], *POINTS]}, "the distances must increase"),
    "a distance twice, written differently": ({"points": [["18/20", *POINTS[0][1:]], *POINTS]}, ""),
    "another R in the list": ({"points": [["1", *POINTS[0][1:]], *POINTS[1:]]}, "h2-depth-R0.9.json: the certificate is for R = 9/10, the list says 1"),
    "another R for H2+": ({"points": [*POINTS[:-1], ["25", *POINTS[-1][1:]]]}, "h2plus-depth-R24.json: the certificate is for R = 24, the list says 25"),
    "right end too small": ({"right": "32"}, "right must be at least 33"),
    "left end too large": ({"left": "579/1000"}, "left must be at most 289/500"),
    "left end zero": ({"left": "0"}, ""),
    "left end above the first distance": ({"left": "1/2", "points": [["2/5", *POINTS[0][1:]], *POINTS]}, "the distances must increase"),
    "upper bound with s < 1": ({"upper": "h2-depth-R3.json"}, "h2-depth-R3.json: with s < 1 the energy is no upper bound"),
    "another atom": ({"helium": "he-3.json"}, "he-3.json: the nuclear charge is 3, not 2"),
    "no points": ({"points": []}, "points must be a list"),
    "an energy in the list": ({"energy": "-1.17"}, "the list"),
    "an energy in a point": ({"points": [[*POINTS[0], "-1.08"], *POINTS[1:]]}, "a point must be"),
    "a float": ({"left": 0.46}, "not an integer: 0.46"),
    "H2+ as H2": ({"points": [[POINTS[-1][0], "h2", POINTS[-1][2]]]}, "h2plus-depth-R24.json: "),
    "a file elsewhere": ({"upper": "../certificates/h2-R1.4.json"}, "a certificate must be the name of a file"),
    "a file that is absent": ({"upper": "absent.json"}, "absent.json"),
}


@pytest.mark.parametrize("name", REFUSED)
def test_refused(folder, name):
    changes, reason = REFUSED[name]
    code, text = report(folder, **changes)
    assert code == 2 and text.startswith("REFUSED: ") and reason in text and len(text.splitlines()) == 1


@pytest.mark.parametrize("s", ["0", "11/10", "-1/2", 1, 0.5])
def test_s_outside_its_range_is_refused(folder, s):
    (folder / "s.json").write_text(json.dumps({**json.loads((FOLDER / "h2-depth-R3.json").read_text()), "s": s}))
    code, text = report(folder, points=with_point("3", "h2", "s.json"))
    assert code == 2 and text.startswith("REFUSED: s.json: ")


def test_the_h2plus_part_of_another_distance_is_refused(folder):
    value = json.loads((FOLDER / "h2-depth-R3.json").read_text())
    value["h2plus"] = json.loads((FOLDER / "h2-depth-R4.json").read_text())["h2plus"]
    (folder / "other.json").write_text(json.dumps(value))
    assert report(folder, points=with_point("3", "h2", "other.json")) == (2, "REFUSED: other.json: the H2+ certificate is for another R")


@pytest.fixture(scope="module")
def levels():
    """At R = 11/2 the lowest even and odd level, and the even one that h2plus_find.py finds from its start at -2."""
    sys.path.insert(0, str(EXPERIMENTS.parent / "twoel"))
    try:
        from h2plus_find import ritz_vector
    finally:
        sys.path.pop(0)
    R, a = F(11, 2), F(11, 4)

    def level(parity, shift):
        p = {k: F(c) for k, c in ritz_vector(a, R, parity, 8, 3, F(shift)).items() if c}
        return {"exponent": str(a), "terms": [[i, j, int(c)] for (i, j), c in p.items()]}, float(h2plus.energy_and_variance(p, a, R, parity)[0])
    return level(0, "-0.71"), level(1, "-0.68"), level(0, "-0.3")


def test_an_excited_level_of_h2plus_is_not_taken_for_the_lowest(folder, levels):
    (even, low), (odd, _), (wrong, high) = levels
    assert low == pytest.approx(-0.69905, abs=1e-4) and high > -0.5
    good, bad = ({"format": "h2plus-1", "R": "11/2", "even": x, "odd": odd} for x in (even, wrong))
    (folder / "good.json").write_text(json.dumps(good))
    (folder / "bad.json").write_text(json.dumps(bad))
    pair = {"format": "h2-2", "R": "11/2", "s": "1/5", "exponent": "3", "denominator": 1, "terms": [[0, 0, 0, 0, 0, 1]], "h2plus": bad}
    (folder / "pair.json").write_text(json.dumps(pair))
    code, text = report(folder, points=with_point("11/2", "h2plus", "good.json"))
    assert code == 0 and interval(text)[0] == F(INTERVAL[0]) and interval(text)[1] > F(INTERVAL[1])       # a true bound, but a weak one
    for kind, file in ("h2plus", "bad.json"), ("h2", "pair.json"):
        assert report(folder, points=with_point("11/2", kind, file)) == (1, f"UNKNOWN: {file}: its checker proves no bound")


@pytest.fixture
def swapped(folder, monkeypatch):
    """The program finds one certificate at the first opening of x.json and another one at the next. Returns the openings so far."""
    def swap(*files):
        rest, opened = iter(files), []

        def open_(path, mode):
            if Path(path).name == "x.json":
                opened.append(next(rest))
                path = FOLDER / opened[-1]
            return open(path, mode)
        monkeypatch.setitem(quick.report.__globals__, "open", open_)
        return opened
    return swap


def test_a_file_that_changes_between_two_reads(folder, swapped):
    """One name at two distances, and another certificate at the second read: each would fit its own R, but the file is read once."""
    opened = swapped("h2-depth-R1.35.json", "h2-depth-R1.4.json")
    points = [[R, kind, "x.json" if R in ("27/20", "7/5") else file] for R, kind, file in POINTS]
    assert report(folder, points=points) == (2, "REFUSED: x.json: the certificate is for R = 27/20, the list says 7/5")
    assert opened == ["h2-depth-R1.35.json"]


@pytest.mark.parametrize("changes, files", [
    ({"helium": "x.json", "upper": "x.json"}, ("he-2.json", "h2-R1.4.json")),
    ({"upper": "x.json", "points": with_point("7", "h2plus", "x.json")}, ("h2-R1.4.json", "h2plus-depth-R7.json"))], ids=["atom and H2", "H2 and H2+"])
def test_one_name_for_two_kinds_is_opened_once(folder, swapped, changes, files):
    """Each file would be right for its own kind. A report on both would credit one name with bounds that no single file proves."""
    opened = swapped(*files)
    code, text = report(folder, **changes)
    assert (code, text[:17]) == (2, "REFUSED: x.json: ") and opened == [files[0]]


# ---- errors in the program ----

def by_hand(m):
    """Chords that one can compute by hand, and chords.lowest of the plan, on the reference energies and on the proven bounds."""
    sys.path.insert(0, str(EXPERIMENTS))
    try:
        from chords import lowest
    finally:
        sys.path.pop(0)
    f = F
    if m.chord((f(1), f(-1)), (f(2), f(-1))) != (f(-9, 8), f(4, 3)) or m.chord((f(1), f(-2)), (f(2), f(-5, 4))) != (-2, 1) or \
            m.chord((f(1), f(-1)), (f(2), f(-1, 4))) != (-1, 1):
        return False
    return all(m.lowest(points)[0] == lowest(points)[0] for points in
               (sorted(REFERENCE.items()), [(F(R), F(PROVEN[file][0])) for R, _, file in POINTS]))


def ends(m):
    """P3 at 1/2 by hand. P7 at 33 and 40: below the exact value, by less than 2e-12; pi cut after 20 decimals."""
    pi = F("3.14159265358979323846")
    values = [(-1 - 5 / R - 9 * pi**2 / (4 * R**2), m.far(R)) for R in (F(33), F(40))]
    return m.near(F(1, 2), F("-2.9")) == F("-0.9") and all(0 <= exact - got < F(2, 10**12) for exact, got in values)


CHECKS = by_hand, ends


@pytest.mark.parametrize("check", CHECKS)
def test_checker(check):
    assert check(quick)


@pytest.mark.parametrize("changes, noticed_by", [
    ([("return *min(*chords,", "return *max(*chords,")], {by_hand}),
    ([("R2**2 * L2 - R1**2 * L1", "R2 * L2 - R1 * L1"), ("A = R1**2 * L1", "A = R1 * L1")], {by_hand}),
    ([("if A > 0 and 1 / R2 < -B / (2 * A) < 1 / R1:", "if A > 0:")], {by_hand}),
    ([("if A > 0 and 1 / R2 < -B / (2 * A) < 1 / R1:", "if False:")], {by_hand}),
    ([(", 12)[0])", ", 12)[1])")], {ends}),
    ([("return helium + 1 / R", "return helium + 2 / R")], {ends}),
], ids=["max over the pieces", "R E0 is not concave", "minimum outside the piece", "ends of the piece alone", "P7 rounded up", "P3"])
def test_seeded_error(changes, noticed_by):
    source = SOURCE
    for old, new in changes:
        assert source.count(old) == 1
        source = source.replace(old, new)
    module = load(source)
    assert {check for check in CHECKS if not check(module)} == noticed_by


def test_a_bound_above_the_upper_bound_is_an_error(folder, monkeypatch):
    """Such a contradiction can come from an error in a program alone, so it is no answer."""
    name = "h2-R1.4.json"
    monkeypatch.setitem(KNOWN, (FOLDER / name).read_bytes(), (F(-2), F("-1.18")))
    with pytest.raises(ArithmeticError):
        report(folder)
