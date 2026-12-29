"""The commands that write or check certificates open each input file once, so the hash is that of the data used."""
from pathlib import Path

import pytest
from made_up import mechanism_text, run_and_count, thermo_text

import chemcert
from chemcert.source import Source

CODE = Path(chemcert.__file__).parent
TRANSPORT = "".join(f"{name:8} 1 100.0 3.0 0.0 0.0 0.0\n" for name in ("A", "B", "C", "D2"))
REACTIONS = """
    A=B 2E9 0E0 0E0
    REV/1E9 0E0 0E0/
    A+M=B+M 1E13 0E0 0E0
    REV/1E13 0E0 0E0/
    A+B=>D2 1E13 0E0 0E0"""
RANGE = "--range", 900, 1100
COMMANDS = {  # search, its options, checker, number of input files
    "balance": (("balance.py", *RANGE, "--factor", 2, "--nodes", 2), "balance_check.py", 2),
    "count": (("balance_count.py", "--temperatures", 1000, "--factors", 2), "balance_count_check.py", 2),
    "collision": (("collision.py", *RANGE, "--factor", 1), "collision_check.py", 3),
    "total": (("collision.py", *RANGE, "--factor", 1, "--total"), "collision_total_check.py", 3)}


def once(program, *arguments):
    code, out, opened = run_and_count(CODE / program, *arguments)
    assert code == 0, out
    assert opened and set(opened.values()) == {1}, opened


@pytest.mark.parametrize("name", COMMANDS)
def test_each_file_is_opened_once(tmp_path, name):
    (search, *options), checker, count = COMMANDS[name]
    files = [tmp_path / file for file in ("mech.txt", "thermo.txt", "transport.txt")][:count]
    for file, text in zip(files, (mechanism_text(REACTIONS), thermo_text(), TRANSPORT)):
        file.write_text(text)
    certificate = tmp_path / "certificate.json"
    once(search, *files, *options, "--out", certificate)
    once(checker, certificate, *files)


def test_each_file_of_the_thermo_check_is_opened_once(tmp_path):
    text = (Path(__file__).parent / "data" / "synthetic.inp").read_text()
    thermo, reactions, certificate = (tmp_path / name for name in ("thermo.txt", "reactions.txt", "certificate.json"))
    thermo.write_text(text)
    reactions.write_text(text)
    once("__main__.py", thermo, "--reactions", reactions, "--out", certificate)
    once("check.py", certificate, thermo, "--reactions", reactions)


def test_a_source_is_the_file(tmp_path):
    file = tmp_path / "a.txt"
    file.write_bytes(b"a\r\nb\rc\xe9\n")
    source = Source.read(file)
    assert Source.read(source) is source and str(source) == str(file)
    assert source.columns == file.read_text(encoding="latin-1") == "a\nb\nc\xe9\n"
