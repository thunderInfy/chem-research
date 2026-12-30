"""The commands that write or check certificates open each input file once, so the hash is that of the data used."""
import re
import runpy
import sys
from pathlib import Path

import pytest
from made_up import mechanism_text, run_and_count, thermo_text

import chemcert
from chemcert import reader
from chemcert.source import InputError, Source, run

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
    example, *_ = re.findall(r"```json\n(.*?)```", (CODE.parents[1] / "notes" / "molecule-claims.md").read_text(), re.S)
    (tmp_path / "claim.json").write_text(example)
    once("molecule_claim.py", tmp_path / "claim.json")


def test_a_source_is_the_file(tmp_path):
    file = tmp_path / "a.txt"
    file.write_bytes(b"a\r\nb\nc\xe9\n")
    source = Source.read(file)
    assert Source.read(source) is source and str(source) == str(file)
    assert source.columns == file.read_text(encoding="latin-1") == "a\nb\nc\xe9\n"
    with pytest.raises(UnicodeDecodeError):  # a command says in its own words that its file is not UTF-8
        source.text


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
    "energy_claim.py": ((0,), ()),
    "molecule_claim.py": ((0,), ())}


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
    write_inputs(tmp_path)
    file = tmp_path / FILES[bad]
    file.unlink()
    assert call(monkeypatch, capsys, program, tmp_path) == (2, "", f"{file}: No such file or directory\n")
    file.mkdir()
    assert call(monkeypatch, capsys, program, tmp_path) == (2, "", f"{file}: Is a directory\n")


NOT_TEXT = bytes(range(128, 256)) + b"\n\x00\x01\xff\xfe\n"
UNUSABLE = {  # file: content, what is said after its name
    "mech.txt": ((b"", "line 0, species -, field REACTIONS: no reactions found"),
                 (NOT_TEXT, "line 0, species -, field REACTIONS: no reactions found"),
                 (mechanism_text("A=B 1 0 0\nREV/1 0").encode()[:-6], "line 9, species -, field auxiliary line: 'REV' is not a keyword or has no data"),
                 (b"a\rb\n", "line 1: a carriage return alone, in a file with line feeds")),
    "thermo.txt": ((b"", "line 0, species -, field THERMO: expected one THERMO section, found 0"),
                   (NOT_TEXT, "line 0, species -, field THERMO: expected one THERMO section, found 0"),
                   (thermo_text().encode()[:300], "line 6, species A, field card number (column 80): expected '4', found ''"),
                   (b"a\rb\n", "line 1: a carriage return alone, in a file with line feeds")),
    "transport.txt": ((b"TRANSPORT\nTRANSPORT\n", "line 2, species -, field TRANSPORT: a second TRANSPORT section"),
                      (b"a\rb\n", "line 1: a carriage return alone, in a file with line feeds"))}


def write_inputs(folder, certificate="[]"):
    for file, text in zip(FILES, (certificate, mechanism_text(REACTIONS), thermo_text(), TRANSPORT)):
        (folder / file).write_text(text)


@pytest.mark.parametrize("program, bad", [(p, file) for p, (files, _) in PROGRAMS.items() for file in files if file in (1, 2, 3)
                                          and p not in ("collision_check.py", "collision_total_check.py")])
def test_a_file_that_cannot_be_used_is_one_line(tmp_path, monkeypatch, capsys, program, bad):
    write_inputs(tmp_path)
    file = tmp_path / FILES[bad]
    for data, reason in UNUSABLE[FILES[bad]]:
        file.write_bytes(data)
        assert call(monkeypatch, capsys, program, tmp_path) == (2, "", f"{file}: {reason}\n")


@pytest.mark.parametrize("program", [p for p in PROGRAMS if p.endswith("check.py")])
def test_an_unusable_certificate_is_rejected(tmp_path, monkeypatch, capsys, program):
    write_inputs(tmp_path)
    for data in (b"", NOT_TEXT, b'[{"claim": "x', b"[{]", b"{}", b"3", b"[1]"):
        (tmp_path / "certificate.json").write_bytes(data)
        code, out, err = call(monkeypatch, capsys, program, tmp_path)
        assert (code, err) == (1, "") and "REJECTED certificate" in out


@pytest.mark.parametrize("bad", ["mech.txt", "thermo.txt", "transport.txt"])
@pytest.mark.parametrize("program", ["collision_check.py", "collision_total_check.py"])
def test_a_file_that_the_collision_checkers_cannot_use(tmp_path, monkeypatch, capsys, program, bad):
    """If the certificate is for another file, it is rejected. If it is for this file, the file is at fault: exit code 2."""
    write_inputs(tmp_path)
    monkeypatch.setitem(PROGRAMS, "collision.py", ((1, 2, 3), (*RANGE, "--factor", 1, "--out", tmp_path / "certificate.json",
                                                             *["--total"] * ("total" in program))))
    assert call(monkeypatch, capsys, "collision.py", tmp_path)[0] == 0
    certificate, old = (tmp_path / "certificate.json").read_text(), Source.read(tmp_path / bad).sha256
    for data, reason in UNUSABLE[bad]:
        (tmp_path / bad).write_bytes(data)
        (tmp_path / "certificate.json").write_text(certificate)
        code, out, err = call(monkeypatch, capsys, program, tmp_path)
        assert (code, err) == (1, "") and out.startswith("REJECTED certificate: ") and "sha256" in out.splitlines()[0]
        (tmp_path / "certificate.json").write_text(certificate.replace(old, Source.read(tmp_path / bad).sha256))
        assert call(monkeypatch, capsys, program, tmp_path) == (2, "", f"{tmp_path / bad}: {reason}\n")


@pytest.mark.parametrize("program", ["__main__.py", "balance.py", "balance_check.py", "balance_count.py", "balance_count_check.py",
                                     "balance_residuals.py"])
def test_a_species_without_thermo_data_is_a_defect_of_the_mechanism(tmp_path, monkeypatch, capsys, program):
    write_inputs(tmp_path)
    (tmp_path / "mech.txt").write_text(mechanism_text("A=B 1 0 0"))
    lines = thermo_text().splitlines(keepends=True)
    (tmp_path / "thermo.txt").write_text("".join(lines[:2] + lines[6:]))
    assert call(monkeypatch, capsys, program, tmp_path) == (
        2, "", f"{tmp_path / 'mech.txt'}: line 8, species A, field equation: no thermo data for a species of A=B\n")


ENTRY = """species:
- name: A
  composition: {H: 1}
  thermo:
    model: NASA7
    temperature-ranges: [300, 1000, 5000]
    data: [[2.5, 0, 0, 0, 0, 0, 0], [2.5, 0, 0, 0, 0, 0, 0]]
"""


@pytest.mark.parametrize("old, new, reason", [
    (ENTRY, "", "field species: missing"),
    (ENTRY, "- 1", "field YAML: expected a mapping"),
    (ENTRY, "species: [\n", "line 2, species -, field YAML: expected the node content, but found '<stream end>'"),
    (ENTRY, "a: \x01", "field YAML: unacceptable character #x0001: special characters are not allowed in \"<unicode string>\", position 3"),
    (ENTRY, "a: 1\n# \udcff", "line 2: not UTF-8 text (byte 0xff)"),
    (ENTRY, "a: 1", "field species: missing"),
    (ENTRY, "species: 3", "field species: expected a list"),
    (ENTRY, "species: [3]", "line species entry 1, species -, field species: expected a mapping"),
    ("species:", "phases: 3\nspecies:", "field phases: expected a list"),
    ("species:", "phases: [3]\nspecies:", "field phases: expected a mapping"),
    ("species:", "phases: [{thermo: ideal-gas, species: {A: 1}}]\nspecies:", "field phases: expected a list"),
    ("name: A", "nome: A", "field name: missing"),
    ("name: A", "name: [A]", "field name: expected a value"),
    ("  thermo:", "  termo:", "species A, field thermo: missing"),
    ("NASA7", "NASA9", "field thermo: expected NASA7 with two temperature ranges"),
    ("[300, 1000, 5000]", "3", "field temperature-ranges: expected a list"),
    ("[300, 1000, 5000]", "[300, [1000], 5000]", "field thermo: expected a value"),
    ("data: [[2.5, 0, 0, 0, 0, 0, 0],", "data: [3,", "field data: expected a list"),
    ("composition:", "komposition:", "field composition: missing"),
    ("{H: 1}", "[H]", "field composition: expected a mapping"),
    ("{H: 1}", "{H: [1]}", "field composition: expected a value"),
    ("{H: 1}", "{H: x}", "field composition: expected a whole number of H, not one with more than 100 digits, found 'x'")])
def test_an_unusable_yaml_file_is_one_line(tmp_path, monkeypatch, capsys, old, new, reason):
    file = tmp_path / "thermo.yaml"
    monkeypatch.setitem(PROGRAMS, "__main__.py", (("thermo.yaml",), ()))
    monkeypatch.chdir(tmp_path)
    file.write_text(ENTRY)
    assert call(monkeypatch, capsys, "__main__.py", tmp_path)[0] is None
    file.write_bytes(ENTRY.replace(old, new).encode(errors="surrogateescape"))
    code, out, err = call(monkeypatch, capsys, "__main__.py", tmp_path)
    assert (code, out) == (2, "") and err.startswith("thermo.yaml: line ") and err.endswith(f"{reason}\n") and err.count("\n") == 1


@pytest.mark.parametrize("bug", [KeyError("species"), ValueError("no number"), AttributeError("get"), InputError("no file named"),
                                 reader.AccountError(3, "the reader did not account for this line")])
def test_a_bug_in_a_reader_is_not_a_defect_of_the_file(tmp_path, monkeypatch, capsys, bug):
    def broken(*_):
        raise bug
    write_inputs(tmp_path)
    if type(bug) is InputError:
        with pytest.raises(SystemExit) as end:
            run(broken)
    else:
        monkeypatch.setattr(reader, "read_chemkin", broken)
        monkeypatch.setattr(sys, "argv", ["chemcert", str(tmp_path / "thermo.txt")])
        with pytest.raises(SystemExit) as end:
            runpy.run_path(str(CODE / "__main__.py"), run_name="__main__")
    out, err = capsys.readouterr()
    assert (end.value.code, out) == (3, "")
    assert err.startswith("Traceback") and err.splitlines()[-1] == f"INTERNAL ERROR, nothing proven: {bug!r}"


def test_every_command_is_in_the_table():
    assert {path.name for path in CODE.glob("*.py") if '__name__ == "__main__"' in path.read_text()} == set(PROGRAMS)


@pytest.mark.parametrize("name, printed", [
    ("a\nb.txt", "a\\nb.txt"), ("a\r\tb", "a\\r\\tb"), ("\x1b[2Ka\x85\x7f", "\\x1b[2Ka\\x85\\x7f"), ("a\u2028b\u2029", "a\\u2028b\\u2029"),
    ("a\u202eb\u2066", "a\\u202eb\\u2066"), ("a\udce9", "a\\udce9"),
    *((same, same) for same in ("a b.txt", "a\\nb", "it's \"a\"", "Zündung\u00a0\u3000反応.txt", "e\u0301\u200d"))])
def test_a_file_name_is_printed_on_one_line(tmp_path, monkeypatch, capsys, name, printed):
    """A file that does not exist, and one that cannot be used. An ordinary name, also one that is not ASCII, is printed as it is."""
    write_inputs(tmp_path)
    monkeypatch.setitem(PROGRAMS, "balance.py", ((name, 2), PROGRAMS["balance.py"][1]))
    monkeypatch.chdir(tmp_path)
    assert call(monkeypatch, capsys, "balance.py", tmp_path) == (2, "", f"{printed}: No such file or directory\n")
    Path(name).write_bytes(b"a\rb\n")
    assert call(monkeypatch, capsys, "balance.py", tmp_path) == (
        2, "", f"{printed}: line 1: a carriage return alone, in a file with line feeds\n")


def test_run_keeps_the_exit_code_and_gives_3_for_other_errors(capsys):
    for code in (None, 0, 1):
        with pytest.raises(SystemExit) as end:
            run(lambda: code)
        assert end.value.code == code
    for error in (ValueError("no file"), OSError("no name")):
        def main():
            raise error
        with pytest.raises(SystemExit) as end:
            run(main)
        assert end.value.code == 3
        assert capsys.readouterr().err.splitlines()[-1] == f"INTERNAL ERROR, nothing proven: {error!r}"
    for error in (KeyboardInterrupt(), SystemExit(7)):
        def main():
            raise error
        with pytest.raises(type(error)):
            run(main)


def test_a_file_without_permission(tmp_path, capsys):
    file = tmp_path / "a.txt"

    def main():
        raise PermissionError(13, "Permission denied", str(file))  # raised by hand: root may read every file
    with pytest.raises(SystemExit) as end:
        run(main)
    assert (end.value.code, *capsys.readouterr()) == (2, "", f"{file}: Permission denied\n")
