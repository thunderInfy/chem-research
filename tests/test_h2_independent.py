"""The values of the independent derivation (experiments/h2_independent) beside ours, from stored numbers.

`rerun/` holds what its programs printed when we ran them, `ours.json` our bounds, written by ours.py from the certificates.
No integral is computed here."""
import hashlib
import json
import re
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import pytest
from test_h2_depth import DIR as DEPTH
from test_h2_depth import REFERENCE, chords  # noqa: F401  (a fixture)
from test_h2_depth_check import FOLDER, INTERVAL, PROVEN

DIR = DEPTH.parent / "h2_independent"
NOTE = (Path(__file__).resolve().parents[1] / "notes" / "h2-well-depth.md").read_text().replace("−", "-").replace("*", "")
PROGRAMS = {"calc.py": "79b9e0784dad9601036f5c135618229027799f318c3485fc3d58a283a9819126",
            "ion.py": "c8d0a6645fc6061e1dd153884f882b3421ca15c51651215ee42720f36269ad0a",
            "far.py": "43f97da182823e269fc31adf969381bb5b6620c0f90893f00ba6ad31f932011b",
            "grid.py": "753ead1003102f09cd24db3d320761ba304aa00d96996110eebd0901a9c6f56e",
            "second.py": "4e9a8fa6ea6c40212dcc4e0b405148910d7a123d7676561d68e56eb617c1202b"}
COMMON = [F(r) for r in ("1.3", "1.35", "1.375", "1.4", "1.45", "1.6")]
ITS_INTERVAL = "0.174473950949", "0.174699245288"


def ball(text):
    """The two ends of a printed ball, [middle +/- radius]."""
    middle, radius = map(F, text.split(" +/- "))
    return middle - radius, middle + radius


def theirs():
    """{R: bounds}: "energy" (lower, upper or None), and for H2+ "even" and "odd"."""
    found = {}
    for name in "ABC":
        levels = {}
        for line in (DIR / "rerun" / name).read_text().splitlines():
            if "g,o" in line:
                g, high_g, o, high_o = map(ball, re.findall(r"\[(.*?)\]", line))
                levels = {"even": (g[0], high_g[1]), "odd": (o[0], high_o[1])}
            elif line.startswith("node"):
                _, r, low, high = line.split()
                found[F(int(r), 1000)] = {"energy": (F(low), F(high) if F(high) else None), **levels}
                levels = {}
    return found


def ours():
    """The same for our certificates. At R = 1.4 there are two."""
    found = []
    for name, row in json.loads((DIR / "ours.json").read_text()).items():
        ends = F(row["lower"]), F(row["upper"]) if "upper" in row else None
        found.append((F(name.split()[0]), {"energy": ends, "even": tuple(map(F, row["even"])), "odd": tuple(map(F, row["odd"]))}))
    return found


def disordered(rows):
    """The pairs (R, quantity) for which some lower bound lies above some upper bound."""
    bad = set()
    for r in {r for r, _ in rows}:
        for key in ("energy", "even", "odd"):
            ends = [row[key] for at, row in rows if at == r and key in row]
            if any(high is not None and low > high for (low, _), (_, high) in product(ends, ends)):
                bad.add((r, key))
    return bad


def test_programs_are_unchanged():
    assert {name: hashlib.sha256((DIR / name).read_bytes()).hexdigest() for name in PROGRAMS} == PROGRAMS


def test_our_values_belong_to_the_certificates():
    for name, row in json.loads((DIR / "ours.json").read_text()).items():
        assert hashlib.sha256((FOLDER / row["certificate"]).read_bytes()).hexdigest() == row["sha256"], name
        assert row["lower"] == PROVEN[row["certificate"]][0]
    assert row["upper"] == PROVEN["h2-R1.4.json"][1] and name == "1.4 upper"


def test_every_lower_bound_lies_below_every_upper_bound():
    its, own = theirs(), ours()
    assert {r for r, _ in own} & set(its) == {*COMMON, F(16)}
    rows = [*its.items(), *own]
    assert not disordered(rows)
    # H2 is above H2+ without the repulsion: 2g + 1/R, with g from the one, is below every upper bound for H2 from the other
    for (r, a), (at, b) in product(rows, rows):
        if r == at and "even" in a and b["energy"][1] is not None:
            assert 2 * a["even"][0] + 1 / r < b["energy"][1]
    # the comparison notices an error of 0.3 mHa in H2 and of 1e-6 in H2+
    for r in COMMON:
        for key, shift in (("energy", F("0.0003")), ("even", F("0.000001")), ("odd", F("0.000001"))):
            low, high = its[r][key]
            assert disordered([(r, {**its[r], key: (low + shift, high + shift)}), *own]) == {(r, key)}


def test_far_out_the_two_bounds_from_h2plus_agree():
    """At R = 16 neither has an upper bound for H2; both lower bounds are 2g + 1/16, rounded down."""
    low = theirs()[F(16)]["energy"][0]
    row = dict(ours())[F(16)]
    assert low <= 2 * row["even"][1] + F(1, 16) and abs(low - row["energy"][0]) < F("1e-9")


def test_its_curve_lies_below_the_reference_energies():
    its = theirs()
    shared = set(its) & set(REFERENCE)
    assert shared == {F(r) for r in ("1", "1.3", "1.4", "1.6", "1.8")}
    assert all(its[r]["energy"][0] < REFERENCE[r] for r in shared)


def test_its_interval_follows_from_its_bounds(chords):  # noqa: F811
    """With our chord formula, in fractions, and its two ends: helium >= -4 for R <= 0.35, and P7 with w = R/8 for R >= 40."""
    its = theirs()
    points = [(F("0.35"), F(-8, 7)), *((r, row["energy"][0]) for r, row in its.items())]
    low, left, right = chords.lowest(points)
    assert (left, right) == (F("1.375"), F("1.4"))
    assert -1 - F(13, 120) - F(22, 7) ** 2 / 400 > low and -4 + 1 / F("0.35") == F(-8, 7)
    top = min(row["energy"][1] for row in its.values() if row["energy"][1] is not None)
    assert -1 - top == F(ITS_INTERVAL[0]) and 0 <= F(ITS_INTERVAL[1]) - (-1 - low) < F("1e-12")
    # two intervals for one number must overlap
    assert max(F(ITS_INTERVAL[0]), F(INTERVAL[0])) < min(F(ITS_INTERVAL[1]), F(INTERVAL[1]))


def test_projection_bound_in_place_of_four_certificates(chords):  # noqa: F811
    """What the note says about it: enough at 4, 5 and 6, not at 3."""
    far = {F(line.split()[0]): ball(re.search(r"\[(.*?)\]", line)[1])[0] for line in (DIR / "rerun" / "far.out").read_text().splitlines()}
    own = {F(re.search(r"R([\d.]+)\.json", name)[1]): F(low) for name, (low, _) in PROVEN.items() if "depth-R" in name}
    limit = -1 - F(INTERVAL[1])
    assert set(far) == {3, 4, 5, 6} and far[3] < own[3] - F("0.03")

    def lowest(new):
        return chords.lowest([(r, low) for r, low in {**own, **new}.items() if 2 <= r <= 7])[0]

    assert lowest({r: far[r] for r in (4, 5, 6)}) > F("-1.1638")
    assert lowest(far) == pytest.approx(F("-1.177011"), abs=1e-6) and lowest(far) < limit


def test_note_has_these_values():
    its = theirs()
    for r in COMMON:
        low, high = its[r]["energy"]
        row = next(line for line in NOTE.splitlines() if line.startswith(f"| {float(r):g} | -") and f"{float(low):.12f}" in line)
        assert f"{float(high):.12f}" in row
        own = next(own for at, own in ours() if at == r)
        assert f"{float(own['energy'][0]):.9f}" in row and f"{float(own['energy'][1]):.9f}" in row
    for end in ITS_INTERVAL + INTERVAL:
        assert end in NOTE
