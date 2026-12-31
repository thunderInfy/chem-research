"""The second derivation for fcc and hcp helium (experiments/fcchcp_blind): its intervals formed again from its recorded numbers, and inside ours.

Its numbers are floats and its proofs are on paper, so this checks arithmetic and agreement, not its bounds."""
import copy
import hashlib
import importlib.util
import json
from fractions import Fraction as F
from pathlib import Path

import pytest
from plain_imports import PlainImports

DIR = Path(__file__).resolve().parents[1] / "experiments/fcchcp_blind"
spec = importlib.util.spec_from_file_location("fcchcp_blind_compare", DIR / "compare.py")
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)
LOGS = {"its session": compare.recorded(), "our rerun": (DIR / "rerun/log").read_text()}
TEXT = compare.from_text((DIR / "reading.md").read_text())
UNCHANGED = {
    "he.py": "bc29955a3a26cfbc2de11e3703e7d0616243a2d31b09165c23a89afb3e62ee1b",
    "est.py": "8fd72e95876d82b136c9da1c094569367cb3ef4bcf65365e51d0351f15a8c7d4",
    "separate.py": "824a865d7719a9b13e9ac1279f2c685f5f1446d238d95daee9caf0281eebc092",
    "checks.py": "9f2c2345cec2b14c8d75c547bf2d309b8bc7a9b625dbba4037c3ae29c714ff6f",
    "gap.py": "7fb2a82a66121ae4f5641203cd534dac04af9f89e6c8a8519bd5ceb30fdac2b2",
    "train.py": "962bd72235628d01e2caf55dadafa876944a5caf0e83d704cbb8a0f6c1ff3fee",
    "checkgap.py": "b15f8bdfde5904572f5ad2ec4459f706de098adc8d72492f5cc8e2156cd46d4c",
    "compress.py": "a164a3fdb2180a26654177aed2cc7c04234416037c4601ea071de724e6a3e769",
    "integ.py": "7946897102f79d4a0250d69147dcaf4e65ca2b6ae109d5a03ad00b80861cffe3",
    "density.py": "0a4c575714bb2cc8395eccb5e8716bf208af5825573075fa05b0ff56175241f9",
    "audit.py": "63865e83931e5554968c2d5651b10f73cb4087a959bd47e39914516330c57245",
    "run.sh": "c00968ae5c13a84b1d93993854a5b89511147c9d5546a347d00bd436dfd5aed1"}


@pytest.fixture(scope="module")
def ours():
    with PlainImports():  # it loads decide.py, which changes sys.path and imports ion_balls
        return compare.our_intervals()


def test_programs_are_unchanged():
    assert {name: hashlib.sha256((DIR / name).read_bytes()).hexdigest() for name in UNCHANGED} == UNCHANGED


def test_the_report_of_the_reader_is_unchanged_and_the_notes_no_longer_wait_for_it():
    digest = hashlib.sha256((DIR / "attack.md").read_bytes()).hexdigest()
    assert digest == "4c3fbac379a13d07cda2873fcb38ffe6433c33ca6ef31b936b4aac91b1f3a8d3"
    readme = (DIR / "README.md").read_text()
    assert digest in readme
    notes = DIR.parents[1] / "notes"
    for text in (readme, (notes / "fcc-hcp-helium.md").read_text(), (notes / "theorems.md").read_text()):
        assert "a separate Claude session" in text
        for pending in ("being read separately", "is going through them", "vouch for them here", "not vouched for here"):
            assert pending not in text


@pytest.mark.parametrize("source", LOGS)
def test_intervals_come_out_again_and_lie_inside_ours(source, ours):
    assert compare.mismatches(compare.from_log(LOGS[source]), TEXT, ours) == []


def test_an_altered_number_is_noticed(ours):
    log = compare.from_log(LOGS["its session"])

    def unit(shown):
        mantissa, _, power = shown.partition("e")
        return F(1, 10**len(mantissa.partition(".")[2])) * F(10)**int(power or 0)

    for name in compare.ATOMS:
        for key in ("B0", "R", "q", "a2 low", "a2 tail", "I"):
            for sign in (1, -1):
                wrong = copy.deepcopy(log)
                wrong[name][key] += sign * 3 * unit(TEXT[key][name])
                assert any(f"{name}: {key} " in line for line in compare.mismatches(wrong, TEXT, ours)), (name, key, sign)
        for key, value in {"tau": F("3.1e-11"), "eps": F("1.1e-6"), "largest": F("-0.079")}.items():
            wrong = copy.deepcopy(log)
            wrong[name][key] = value
            assert compare.mismatches(wrong, TEXT, ours), (name, key)
        for side in (0, 1):
            for sign in (1, -1):
                wrong = copy.deepcopy(TEXT)
                ends = list(map(F, TEXT["ends"][name]))
                ends[side] += sign * F("3e-10")
                wrong["ends"][name] = tuple(f"{float(x):.10f}" for x in ends)
                assert compare.mismatches(log, wrong, ours), (name, side, sign)


def test_numbers_of_the_other_crystal_or_outside_ours_are_noticed(ours):
    log = compare.from_log(LOGS["its session"])
    assert compare.mismatches({"fcc": log["hcp"], "hcp": log["fcc"]}, TEXT, ours)
    narrow = {**ours, "d": (F("9.24"), ours["d"][1])}
    assert compare.mismatches(log, TEXT, narrow) == ["the interval of d is not inside ours"]


def test_plane_wave_samples():
    """Stored floats of planewaves.py. Its trial span lies in our plane waves, so its Ritz values are not below ours, up to our solver's error,
    about residual^2 / gap < 1e-12."""
    data = json.loads((DIR / "planewaves.json").read_text())
    assert data["status"] == "sampled" and [row["crystal"] for row in data["rows"]] == ["fcc"] * 5 + ["hcp"] * 5
    for row in data["rows"]:
        n = row["n"]
        assert len(row["ours"]) == n + 1 and row["ours"][n] > data["beta"]
        assert len(row["its_span"]) == len(row["its_orbitals"]) == n and max(row["residual"]) < 1e-6
        for mine, span, orbital in zip(row["ours"], row["its_span"], row["its_orbitals"]):
            assert abs(span - mine) < 1e-12 and abs(orbital - mine) < 1e-12
