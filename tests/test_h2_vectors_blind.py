"""Four H2 vectors computed without our values (experiments/h2_vectors_blind) against our enclosures, from stored numbers.

`rerun/report` is what its program printed when we ran it, `ours.json` what our checkers print for the same certificates, written
by `compare.py --ours`. No integral is computed here."""
import copy
import hashlib
import importlib.util
import json
from fractions import Fraction as F
from pathlib import Path

from test_h2_depth_check import FOLDER, PROVEN

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
DIR = EXPERIMENTS / "h2_vectors_blind"
spec = importlib.util.spec_from_file_location("h2_vectors_blind_compare", DIR / "compare.py")
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)
OURS = json.loads((DIR / "ours.json").read_text())
BLIND = compare.blind_values((DIR / "rerun/report").read_text())
TABLE = compare.table_values((DIR / "reading.md").read_text())
UNCHANGED = {
    "h2_vectors_blind/solve.py": "489c0fbec6556600548f230c51a907394a048c2e55ff52552842e993357d79c3",
    "h2_vectors_blind/ion.py": "aa441306ecbba13a55d738010810f2ba64ac4dd07443975c548e10fe785bf08c",
    "h2_vectors_blind/report.py": "ca7443dd23f4512b67a803d23205712f951af32054ca9c3f1c10038e4db6211e",
    "h2_vectors_blind/cross.py": "5fa9746884fc0d30bd5582ca056e379e39ddf26d57a85c1ed277640a674c89e7",
    "h2_vectors_blind/fd.py": "0b59a6c37f9c30de7e802f92eb6153fedf76e1c83057a046df7b8787e687deb5",
    "h2_independent/reading-of-the-programs.md": "4a57393258da84139f8492bc09990915315f7360f623cfb3449e712c990c6463",
    "h2_independent/mytau.py": "49fd019cc233ad36838cc989049d67397bb4690b9c9857c420d4358521f01dcb",
    "h2_independent/myion.py": "7776a1993d2b853e09070a45a09c5fdcdb18d842d7205c26aac4b0e7c0908a74",
    "h2_independent/myfar.py": "10877f1df22478f0426614ff6002c6f760c9c30edde5d0795c4a10ac86392f9b",
    "h2_independent/chord_check.py": "618737b56c0417ffdddda676f778d9f095d7869e9dffafc30d315cde4eb8aa1b",
    "h2_independent/savec.py": "ad6a2a03a9d2e678a347b060d07a4a6966f2945eadc87f8877103ea45939734e"}


def test_programs_and_verdict_are_unchanged():
    assert {name: hashlib.sha256((EXPERIMENTS / name).read_bytes()).hexdigest() for name in UNCHANGED} == UNCHANGED


def test_our_values_belong_to_the_certificates():
    assert set(OURS) == set(compare.DISTANCES)
    for R, row in OURS.items():
        file = f"h2-depth-R{R}.json"
        assert hashlib.sha256((FOLDER / file).read_bytes()).hexdigest() == row["sha256"] and row["L"] == PROVEN[file][0]


def test_blind_values_lie_inside_our_enclosures():
    assert all(set(BLIND[R]) >= {*compare.NAMES, "L"} and len(TABLE[R]) == 6 for R in compare.DISTANCES)
    assert compare.mismatches(BLIND, OURS, TABLE) == []


def test_a_wrong_value_is_noticed():
    """Each value moved by a little more than the width of our enclosure of it."""
    for R in compare.DISTANCES:
        for name, own in {**compare.NAMES, "L": None}.items():
            low, high = map(F, OURS[R][own]) if own else (F(0), F(1, 10**9))
            for shift in (high - low) * F(11, 10), (low - high) * F(11, 10):
                wrong = copy.deepcopy(BLIND)
                wrong[R][name] = tuple(x + shift for x in BLIND[R][name])
                found = compare.mismatches(wrong, OURS, {r: {} for r in TABLE})
                assert len(found) == 1 and found[0].startswith(f"R = {R}: {name} ")


def test_note_has_these_values():
    note = (EXPERIMENTS.parent / "notes/h2-well-depth.md").read_text().replace("−", "-")
    for R, row in TABLE.items():
        tau = f"{F(row['tau']) * 10**6:.17f}"
        cells = [R, row["N"], row["E"], tau, row["g"], row["o"], row["L"], OURS[R]["L"]]
        assert "| " + " | ".join(cells) + " |" in note.splitlines()
