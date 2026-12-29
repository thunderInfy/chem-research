"""The commands that write or check certificates open each input file once, so the hash is that of the data used."""
import re
import runpy
import sys
from pathlib import Path

import pytest
from made_up import mechanism_text, run_and_count, thermo_text

import chemcert
from chemcert.source import Source, run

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


def test_a_claim_is_opened_once(tmp_path):
    example, = (block for block in re.findall(r"```json\n(.*?)```", (CODE.parents[1] / "README.md").read_text(), re.S) if '"tolerance"' in block)
    (tmp_path / "claim.json").write_text(example)
    once("energy_claim.py", tmp_path / "claim.json")


def test_a_source_is_the_file(tmp_path):
    file = tmp_path / "a.txt"
    file.write_bytes(b"a\r\nb\nc\xe9\n")
    source = Source.read(file)
    assert Source.read(source) is source and str(source) == str(file)
    assert source.columns == file.read_text(encoding="latin-1") == "a\nb\nc\xe9\n"


FILES = "certificate.json", "mech.txt", "thermo.txt", "transport.txt"
PROGRAMS = {  # its files by place in FILES, in the order of its arguments, and what else it needs
    "__main__.py": ((2, "--reactions", 1), ()),
    "check.py": ((0, 2, "--reactions", 1), ()),
    "balance.py": ((1, 2), (*RANGE, "--factor", 2)),
    "balance_check.py": ((0, 1, 2), ()),
    "balance_count.py": ((1, 2), ("--temperatures", 1000, "--factors", 2)),
    "balance_count_check.py": ((0, 1, 2), ()),
    "balance_residuals.py": ((1, 2), ("--temperatures", 1000)),
    "collision.py": ((1, 2, 3), (*RANGE, "--factor", 1)),
    "collision_check.py": ((0, 1, 2, 3), ()),
    "collision_total_check.py": ((0, 1, 2, 3), ()),
    "energy_claim.py": ((0,), ())}


def call(monkeypatch, capsys, program, folder):
    """(exit code, stdout, stderr) of `python program ...` on the files in this folder, in this process."""
    files, options = PROGRAMS[program]
    arguments = [folder / FILES[file] if isinstance(file, int) else file for file in files]
    monkeypatch.setattr(sys, "argv", [program, *map(str, (*arguments, *options))])
    with pytest.raises(SystemExit) as end:
        runpy.run_path(str(CODE / program), run_name="__main__")
    return end.value.code, *capsys.readouterr()


@pytest.mark.parametrize("program, bad", [(p, file) for p, (files, _) in PROGRAMS.items() for file in files if isinstance(file, int)])
def test_a_file_that_cannot_be_opened_is_one_line(tmp_path, monkeypatch, capsys, program, bad):
    for file, text in zip(FILES, ("[]", mechanism_text(REACTIONS), thermo_text(), TRANSPORT)):
        (tmp_path / file).write_text(text)
    file = tmp_path / FILES[bad]
    file.unlink()
    assert call(monkeypatch, capsys, program, tmp_path) == (2, "", f"{file}: No such file or directory\n")
    file.mkdir()
    assert call(monkeypatch, capsys, program, tmp_path) == (2, "", f"{file}: Is a directory\n")


def test_every_command_is_in_the_table():
    assert {path.name for path in CODE.glob("*.py") if '__name__ == "__main__"' in path.read_text()} == set(PROGRAMS)


def test_run_keeps_the_exit_code_and_other_errors():
    for code in (None, 0, 1):
        with pytest.raises(SystemExit) as end:
            run(lambda: code)
        assert end.value.code == code
    for error in (ValueError("no file"), OSError("no name")):
        def main():
            raise error
        with pytest.raises(type(error), match=str(error)):
            run(main)


def test_a_file_without_permission(tmp_path, capsys):
    file = tmp_path / "a.txt"

    def main():
        raise PermissionError(13, "Permission denied", str(file))  # raised by hand: root may read every file
    with pytest.raises(SystemExit) as end:
        run(main)
    assert (end.value.code, *capsys.readouterr()) == (2, "", f"{file}: Permission denied\n")
