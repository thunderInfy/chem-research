"""experiments/vign1/reduction_error.py: d and the verdict from two outputs of check_frame.py. All delays here are made up."""
import sys
from fractions import Fraction
from pathlib import Path

import pytest
from made_up import FORGED, one_verdict, with_forged_names

sys.path.insert(0, str(Path(__file__).parents[1] / "experiments" / "vign1"))
import reduction_error as program  # noqa: E402
import reduction_run  # noqa: E402

RULE = "  NOT THE WHOLE MECHANISM: 2 reactions are left out and 3 stay. Left out is each reaction that ...\n"


def output(low, high, rule="", t0="1500", mechanism="a" * 64):
    return (f"VERIFIED: from {t0} K, 101325 Pa, {{'CH4': '1'}}, T first reaches T0 + 400 K in\n  [{low}, {high}] s, that is\n"
            f"  [1.0e-03, 2.0e-03] s, width 1.0e-3 s\n{rule}  Certificate x.json, SHA-256 {'c' * 64}\n"
            f"  Mechanism m.dat, SHA-256 {mechanism}\n  Thermo t.dat, SHA-256 {'b' * 64}\n")


@pytest.mark.parametrize("reduced, full, verdict, ends", [
    (("10005/10000000", "10006/10000000"), ("1/1000", "1/1000"), "VERIFIED", ("1/2000", "6/10000")),
    (("999/1000000", "1001/1000000"), ("1/1000", "1/1000"), "VERIFIED", ("-1/1000", "1/1000")),  # the threshold itself is allowed
    (("998/1000000", "9989/10000000"), ("1/1000", "1/1000"), "REFUTED", ("-2/1000", "-11/10000")),
    (("1002/1000000", "1003/1000000"), ("1/1000", "1/1000"), "REFUTED", ("2/1000", "3/1000")),
    (("1001/1000000", "1002/1000000"), ("1/1000", "1/1000"), "UNKNOWN", ("1/1000", "2/1000")),  # touches it
    (("1/1000", "1/1000"), ("1/1002", "1/998"), "UNKNOWN", ("-2/1000", "2/1000")),
])
def test_verdict(tmp_path, capsys, reduced, full, verdict, ends):
    small, whole = output(*reduced, RULE), output(*full)
    assert program.change(program.read(small), program.read(whole)) == tuple(map(Fraction, ends))
    names = []
    for name, text in ("reduced", small), ("full", whole):
        (tmp_path / name).write_text(text)
        names.append(str(tmp_path / name))
    assert program.main(names) == (verdict == "UNKNOWN")
    out = capsys.readouterr().out
    assert out.startswith(verdict + ":") and "Assumed:" in out and "2 reactions are left out" in out


def test_the_ends_are_the_extreme_quotients():
    a, b, c, e = map(Fraction, ("2", "3", "5", "7"))
    low, high = program.change(program.read(output(c, e, RULE)), program.read(output(a, b)))
    quotients = [x / y - 1 for x in (c, e) for y in (a, b)]
    assert (low, high) == (min(quotients), max(quotients))


def test_printed_ends_are_outward():
    reduced, full = program.read(output("1/7", "1/7", RULE)), program.read(output("1/3", "1/3"))  # d = -4/7
    line = next(x for x in program.report(reduced, full)[1].splitlines() if x.startswith("  d in"))
    low, high = (Fraction(x) for x in line[line.index("[") + 1:line.index("]")].split(", "))
    assert low < Fraction(-4, 7) < high and high - low == Fraction(1, 10**13)


def test_a_rejected_certificate_gives_unknown():
    good, bad = program.read(output("1/1000", "1/1000", RULE)), program.read("UNKNOWN: rejected, some reason\n")
    assert program.report(bad, good)[0] == program.report(good, bad)[0] == "UNKNOWN"


@pytest.mark.parametrize("reduced, full, message", [
    (output(1, 1, RULE), output(1, 1, t0="1800"), "different problems"),
    (output(1, 1, RULE), output(1, 1, mechanism="d" * 64), "different mechanism"),
    (output(1, 1), output(1, 1, RULE), "left out"),
    (output(1, 1), output(1, 1), "left out"),
    (output(1, 1, RULE), output(1, 1, RULE), "left out"),
    (output(2, 1, RULE), output(1, 1), "not positive"),
    (output(0, 1, RULE), output(1, 1), "not positive"),
    (output(1, 1, RULE), "nothing", "not an output"),
    (output(1, 1, RULE), output(1, 1).replace("  Thermo", "  Other"), "exactly one"),
])
def test_texts_that_do_not_fit(tmp_path, capsys, reduced, full, message):
    (tmp_path / "reduced").write_text(reduced)
    (tmp_path / "full").write_text(full)
    assert program.main([str(tmp_path / "reduced"), str(tmp_path / "full")]) == 2
    out, err = capsys.readouterr()
    assert message in err and not out


def test_the_run_script_reads_the_recorded_outputs():
    here = Path(program.__file__).parent
    assert set(reduction_run.RECORDS) == set(reduction_run.KNOWN)
    for full, name in reduction_run.RECORDS.items():
        delay = program.read((here / "records" / f"{name}.log").read_text())
        assert not delay.left_out and delay.low < Fraction(reduction_run.KNOWN[full]) < delay.high


@pytest.mark.parametrize("body, stored", [("print('d')", True), ("print('UNKNOWN'); raise SystemExit(1)", True), ("raise SystemExit(3)", False), ("1 / 0", False)])
def test_the_run_script_stores_a_result_and_no_crash(tmp_path, monkeypatch, body, stored):
    run = reduction_run
    monkeypatch.setattr(run, "OUT", tmp_path)
    monkeypatch.chdir(Path(__file__).parents[1])
    if not Path(".venv/bin/python").exists():
        pytest.skip("the script needs .venv")
    assert (run.step("s", ["-c", body]) is not None) == stored == (tmp_path / "s.log").exists()
    (tmp_path / "s.log").write_text("Traceback (most recent call last)")  # from the version of the script that stored a crash
    assert run.step("s", ["-c", "print('again')"]) == "again\n" == run.step("s", ["-c", "1 / 0"])


def test_neither_a_file_name_nor_a_text_can_add_a_verdict(tmp_path, capsys):
    """A line break ends the line for `read`, so it cannot stand in a text that is taken over. U+2028 and the others can."""
    forged = FORGED.replace("\n", "")
    paths = with_forged_names(tmp_path, output(1, 1, RULE.replace("...", forged), t0=forged), output(1, 1, t0=forged))
    assert program.main(list(map(str, paths))) == 0
    out = capsys.readouterr().out
    assert out.startswith("VERIFIED: |d| <= 0.001") and one_verdict(out.replace("xVERIFIED", "x\\nVERIFIED"), 2), out
    paths[1].unlink()  # the reason of the error has the name
    assert program.main(list(map(str, paths))) == 2
    out, err = capsys.readouterr()
    assert not out and err.startswith("ERROR: ") and len(err.splitlines()) == 1 and "\x1b" not in err
