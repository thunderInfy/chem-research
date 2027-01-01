"""The recorded outputs of the checkers in experiments/vign1/records/ against notes/theorems-kinetics.md (K4b, K4c, K5a to K5d) and, for the
runs that are named by a case, against notes/reduction-error.md.

No checker runs here. The exact fractions of a log, rounded outward, have to give the decimals of the log and those of the note. The hashes
in records.json have to be those of the log, of the notes and of the trusted files as they are now; a trusted file that has changed since the
run must be named in the README there, and so must a file that a checker loads now and that the record of a run does not name."""
import hashlib
import json
import re
from decimal import Decimal
from fractions import Fraction as Fr
from pathlib import Path

import pytest
from plain_imports import PlainImports
from test_theorems import ROOT, outward, text

FOLDER = "experiments/vign1/records"
ALL = json.loads(text(f"{FOLDER}/records.json"))
LOGS = {name: text(f"{FOLDER}/{name}.log") for name in ALL}
RECORDS = {name: run for name, run in ALL.items() if "theorem" in run}
CASES = {name: run for name, run in ALL.items() if "case" in run and "certificate" in run}  # of notes/reduction-error.md
CHANGES = {name: run for name, run in ALL.items() if name not in RECORDS | CASES}  # outputs of reduction_error.py
README = text(f"{FOLDER}/README.md")
NOTE, FAMILY, IGNITION, REDUCTION = (text(f"notes/{name}.md") for name in ("theorems-kinetics", "ignition-family", "validated-ignition", "reduction-error"))
DECIMAL = r"\d\.\d+e-\d+"
HYDROGEN = {"h2": "2", "o2": "1", "n2": "3.76"}
METHANE = {"CH4": "1", "O2": "2", "N2": "7.52"}
START = {"K4b": (1500, 101325, METHANE), "K4c": (1500, 1013250, METHANE)} | {f"K5{x}": (1100, 101325, HYDROGEN) for x in "abcd"}
CHAIN = [f"src/chemcert/{name}.py" for name in ("source", "reader", "mechanism", "check", "balance_check", "outward")]
MECHANISMS = {"reduced": "120 reactions are left out and 205 stay.", "no N": "106 reactions are left out and 219 stay.", "full": None}
SECTIONS = {"reduced": re.search(r"^## 4\. .*?(?=^## 5\. )", REDUCTION, re.M | re.S)[0], "no N": re.search(r"^## 7\. .*", REDUCTION, re.M | re.S)[0]}
CASE_START = {"1": (1500, 101325, METHANE), "2": (1500, 1013250, METHANE), "3": (1800, 101325, METHANE)}
TRUSTED = {"K4": ["check_frame.py", "check.py", "reactor.py"], "K5": ["check_family.py", "family.py", "check.py", "reactor.py"]}

with PlainImports(ROOT / "experiments" / "vign1"):
    import recheck_methane
    import reduction_error


def sha(content):
    return hashlib.sha256(content).hexdigest()


def read(log):
    """What a log says: the exact ends, the decimals as printed, the initial state, δ or None, the three hashes."""
    first = re.match(r"VERIFIED: from (\d+) K, (\d+) Pa, (\{.*\}), T first reaches T0 \+ 400 K in\n"
                     r"  \[(\d+/\d+), (\d+/\d+)\] s, (?:that is|which lies in)\n"
                     rf"  \[({DECIMAL}), ({DECIMAL})\] s, width (?:at most )?({DECIMAL}) s", log)
    if not first:
        return None
    t0, p, amounts, low, high, *decimals, width = first.groups()
    delta = re.search(r"^  in \[1 - delta, 1 \+ delta\], delta = (\S+) \(exactly (\S+)\)$", log, re.M)
    hashes = dict(re.findall(r"^  (Certificate|Mechanism|Thermo) \S+, SHA-256 ([0-9a-f]{64})$", log, re.M))
    return {"ends": (Fr(low), Fr(high)), "decimals": decimals, "width": Fr(width), "start": (int(t0), int(p), json.loads(amounts.replace("'", '"'))),
            "delta": delta and delta.groups(), "hashes": hashes}


def line(tag, note):
    """The two ends in the note, as printed, and δ if the line has one."""
    (found,) = re.findall(rf"^    \({tag}\)  ({DECIMAL}) ≤ τ(?:_θ)? ≤ ({DECIMAL})   s, (?:for δ = (\S+)|methane, .*)$", note, re.M)
    return found


def problems(name, log, note=NOTE):
    """What in this log does not agree with the note or with records.json, apart from the hash of the log itself."""
    run, said, wrong = RECORDS[name], read(log), []
    if said is None:
        return ["not a VERIFIED with an interval"]
    tag, (low, high, delta) = run["theorem"], line(run["theorem"], note)
    places = -Decimal(low).as_tuple().exponent, -Decimal(high).as_tuple().exponent
    if len(set(places)) != 1 or outward(*said["ends"], places[0]) != (Fr(low), Fr(high)):
        wrong.append("the fractions rounded outward are not the ends in the note")
    if any(end.denominator & (end.denominator - 1) for end in said["ends"]):
        wrong.append("an end is no binary number, as every end of the checkers is")
    if said["decimals"] != [low, high]:
        wrong.append("the decimals of the log are not those of the note")
    if said["start"] != START[tag]:
        wrong.append("initial state")
    if (said["delta"] or ("", ""))[0] != delta or (delta and Fr(delta) != Fr(said["delta"][1])):
        wrong.append("δ")
    files = list(run["files"].items())
    if said["hashes"] != {"Certificate": run["certificate"]["sha256"], "Mechanism": files[-2][1], "Thermo": files[-1][1]}:
        wrong.append("hashes of the certificate and the inputs")
    return wrong


def changed_since(records):
    """The trusted files whose content is no longer that of the runs."""
    return {path for run in records.values() for path, digest in run["files"].items()
            if not path.startswith("cache/") and sha((ROOT / path).read_bytes()) != digest}


def not_in(records, loaded):
    """The files that the checker of a run loads now and that the record of this run does not name. loaded: {checker: its files}"""
    return {path for run in records.values() for path in set(loaded[run["command"].split()[1]]) - set(run["files"])}


@pytest.fixture(scope="module")
def loaded():
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(ROOT)
        return {program: recheck_methane.trusted(program) for program in recheck_methane.CHECKERS}


def test_the_records_are_complete():
    assert [run["theorem"] for run in RECORDS.values()] == list(START)
    assert {path.name for path in (ROOT / FOLDER).iterdir()} == {"README.md", "records.json", *(f"{name}.log" for name in ALL)}
    assert [run["case"] for run in CASES.values()] == ["1, reduced", "2, reduced", "3, reduced", "3, full",
                                                          "1, no N", "2, no N", "3, no N"]  # the full ones of 1, 2: K4b, K4c
    assert [run["case"] for run in CHANGES.values()] == ["1, d", "2, d", "3, d", "1, d no N", "2, d no N", "3, d no N"]
    for name, run in (RECORDS | CASES).items():
        own = [f"experiments/vign1/{x}" for x in TRUSTED[run.get("theorem", "K4")[:2]]]
        *trusted, mechanism, thermo = run["files"]
        assert sorted(trusted) == sorted(own + CHAIN)
        assert f"{mechanism} {thermo}" in run["command"] and own[0] in run["command"]
        assert run["exit"] == 0 and run["start"] < run["end"]
        assert sha(LOGS[name].encode()) == run["log_sha256"]
        assert "/home/" not in LOGS[name]


@pytest.mark.parametrize("name", RECORDS)
def test_the_theorem_follows_from_the_record(name):
    assert problems(name, LOGS[name]) == []


@pytest.mark.parametrize("name", RECORDS)
def test_a_changed_digit_is_noticed(name):
    """In the note: every digit of both ends. In the log: every digit of the two ends in decimals, of δ and of the hashes; of the fractions, every
    digit but those of the numerators that are worth less than the last printed decimal, which only the hash of the log sees."""
    log, tag = LOGS[name], RECORDS[name]["theorem"]
    (stated,) = re.findall(rf"(?m)^    \({tag}\)  .*$", NOTE)
    for match in re.finditer(DECIMAL, stated):
        for i in range(*match.span()):
            if stated[i].isdecimal():
                wrong = stated[:i] + str((int(stated[i]) + 1) % 10) + stated[i + 1:]
                assert problems(name, log, NOTE.replace(stated, wrong)), wrong
    unit = Fr(1, 10**-Decimal(read(log)["decimals"][0]).as_tuple().exponent)
    seen = 0
    for match in re.finditer(rf"(?m)\d+/\d+|\d\.\d{{9,}}e-\d+|(?<=delta = )\S+|[0-9a-f]{{64}}$", log):
        for i in range(*match.span()):
            if not log[i].isdecimal():
                continue
            wrong = log[:i] + str((int(log[i]) + 1) % 10) + log[i + 1:]
            assert sha(wrong.encode()) != RECORDS[name]["log_sha256"]
            numerator, slash, denominator = match[0].partition("/")
            if slash and i < match.start() + len(numerator):
                if Fr(10**(match.start() + len(numerator) - 1 - i), int(denominator)) < unit:
                    continue
            assert problems(name, wrong), (match[0], i - match.start())
            seen += 1
    assert seen > 200


@pytest.mark.parametrize("name", CASES)
def test_the_runs_named_by_a_case(name):
    run, log, said = CASES[name], LOGS[name], read(LOGS[name])
    case, mechanism = run["case"].split(", ")
    places = {-Decimal(x).as_tuple().exponent for x in said["decimals"]}
    assert len(places) == 1 and outward(*said["ends"], *places) == tuple(map(Fr, said["decimals"]))
    assert said["start"] == CASE_START[case] and said["delta"] is None
    assert re.findall(r"^  NOT THE WHOLE MECHANISM: (.*? stay\.)", log, re.M) == [x for x in [MECHANISMS[mechanism]] if x]
    *_, mechanism_file, thermo = run["files"].values()
    digest, size = run["certificate"]["sha256"], run["certificate"]["bytes"]
    assert said["hashes"] == {"Certificate": digest, "Mechanism": mechanism_file, "Thermo": thermo}
    assert f" {run['cpu_s']} CPU s\n" in log
    assert f"| {size} | `{digest}` |" in REDUCTION and all(f"`{run['files'][path]}`" in REDUCTION for path in changed_since({name: run}))
    (row,) = [row for row in README.splitlines() if row.startswith(f"| case {run['case']} |")]
    assert f"`{name}.log`" in row and f"| {size} | `{digest}` |" in row and run["start"][:16] in row and run["end"][11:16] in row


@pytest.mark.parametrize("name", CHANGES)
def test_the_outputs_of_reduction_error_come_out_again(name, monkeypatch, capsys):
    run = CHANGES[name]
    _, _, *logs = run["command"].split()
    monkeypatch.chdir(ROOT)
    assert reduction_error.main(logs) == run["exit"] == 0
    assert capsys.readouterr().out == LOGS[name] and sha(LOGS[name].encode()) == run["log_sha256"]
    (case, kind), names = run["case"].split(", "), [Path(log).name for log in logs]
    left_out, label = ("no N", f"{case}, no N") if kind == "d no N" else ("reduced", case)
    assert kind in ("d", "d no N")
    section = SECTIONS[left_out]
    assert f"| {label} | `{name}.log` | `{names[0]}`, `{names[1]}` | {LOGS[name].partition(':')[0]} |" in README
    for mechanism, log in zip((left_out, "full"), names):
        assert f"| {case} | {mechanism} | {' | '.join(read(text(f'{FOLDER}/{log}'))['decimals'])} | `{log}` |" in section
    interval, distance = re.search(r"^  d in (\[.*\]),(?:.*\n)+?.*threshold: (at least \S+)$", LOGS[name], re.M).groups()
    (row,) = [row for row in section.splitlines() if row.startswith(f"| {case}: ") and "**" in row]
    assert row.split(" | ")[1:] == [interval, f"**{LOGS[name].partition(':')[0]}**", f"{distance} |"]
    reduced, full = (ALL[Path(log).stem] for log in logs)
    assert reduced["case"] == f"{case}, {left_out}" and full.get("case", full.get("theorem")) == {"1": "K4b", "2": "K4c", "3": "3, full"}[case]


def test_the_hashes_are_those_in_the_notes():
    for name, run in RECORDS.items():
        digest, size = run["certificate"]["sha256"], run["certificate"]["bytes"]
        (row,) = [row for row in README.splitlines() if row.startswith(f"| {run['theorem']} |")]
        assert f"`{name}.log`" in row and f"| {size} | `{digest}` |" in row and run["start"][:16] in row and run["end"][11:16] in row
        *_, mechanism, thermo = run["files"].values()
        assert f"| `{mechanism}` | `{thermo}` |" in NOTE
        if run["theorem"].startswith("K5"):
            delta = line(run["theorem"], NOTE)[2]
            assert f"| {delta} | `{digest}` |" in FAMILY
        else:
            assert digest in IGNITION and str(size) in IGNITION and str(size) in NOTE


def test_a_trusted_file_that_changed_is_named():
    """If this fails after a change of a trusted file: name the file in the README of the records and in the gaps G5 and G6 of the note, or
    run the checker again and record that run."""
    (said,) = re.findall(r"^Trusted files changed since these runs: (.*)\.$", README, re.M)
    named = set(re.findall(r"`([^`]+)`", said))
    assert named == changed_since(RECORDS | CASES)
    assert named or said == "none"


def test_a_trusted_file_that_no_record_names_is_named(loaded):
    """If this fails because a checker loads one more file of ours: name it in the README of the records, or run the checker again and record
    that run with recheck_methane.py, which hashes every loaded file."""
    (said,) = re.findall(r"^Trusted files that these records do not name: (.*)\.$", README, re.M)
    named = set(re.findall(r"`([^`]+)`", said))
    assert named == not_in(RECORDS | CASES, loaded)
    assert named or said == "none"


def test_one_more_loaded_file_would_be_noticed(loaded):
    for name, run in (RECORDS | CASES).items():
        program = run["command"].split()[1]
        more = loaded | {program: [*loaded[program], "src/chemcert/added.py"]}
        assert "src/chemcert/added.py" in not_in({name: run}, more)
        for path in loaded[program]:
            fewer = {name: run | {"files": {k: v for k, v in run["files"].items() if k != path}}}
            assert path in not_in(fewer, loaded)


def test_a_changed_trusted_file_would_be_noticed():
    for name, run in (RECORDS | CASES).items():
        for path in run["files"]:
            if not path.startswith("cache/"):
                other = {name: run | {"files": run["files"] | {path: "0" * 64}}}
                assert path in changed_since(other)
