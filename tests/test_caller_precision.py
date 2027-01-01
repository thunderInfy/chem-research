"""A checker must not depend on the precisions of flint and decimal that its caller has set. The checkers that take a few seconds; the others are in
experiments/caller_precision/run.py and notes/caller-precision.md."""
import importlib.util
import json
from fractions import Fraction
from pathlib import Path

import pytest
from flint import ctx

from chemcert import balance_check, check
from chemcert.balance_check import log_ball
from chemcert.precision import BITS, own_precision
from chemcert.reader import read_thermo
from chemcert.source import Source

spec = importlib.util.spec_from_file_location("caller_precision_run", Path(__file__).parents[1] / "experiments/caller_precision/run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)
REPAIRED = ("chemcert.check", "chemcert.balance_check", "chemcert.balance_count_check", "chemcert.collision_check", "chemcert.collision_check, falloff",
            "chemcert.collision_total_check", "chemcert.collision_total_check, falloff", "count1/tree_check")  # refused these certificates when the caller had set 10 bits
FAST = *REPAIRED, "chemcert.energy_claim", "chemcert.molecule_claim", "twoel.he_check", "twoel.h2plus_check", "rhf1", "rhf1k"


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    path = tmp_path_factory.mktemp("inputs")
    run.small_inputs(path)
    return path


@pytest.mark.parametrize("name", FAST)
def test_the_answer_is_the_same_whatever_the_caller_has_set(name, folder):
    reference = run.answer(folder, name)
    assert reference["code"] == 0, reference["text"]
    for order, bits, digits in (("after", 10, 5), ("again", 10, 5), ("after", 53, 28), ("after", 512, 200)):
        row = run.answer(folder, name, order, bits, digits)
        assert (row["code"], run.comparable(row["text"])) == (0, run.comparable(reference["text"])), (order, bits, digits)
        if name in REPAIRED:
            assert row["left"] == [bits, digits], "the caller does not get its precision back"


# --- The entry functions of chemcert.check and chemcert.balance_check, called in this process ---

def numbers(problem):
    """Everything in a Problem that is a ball, to the last bit. Coarse ones left by an earlier call would all be the same, so the radius counts too."""
    balls = [form.p for mode in problem.ends.values() for pair in mode for form in pair]
    assert balls and max(x.rad() for x in balls) < 2.0**-200
    return [(x.mid().man_exp(), x.rad().man_exp()) for x in balls]


def verified(module, folder, name, *inputs):
    """verify() for each certificate of a file. It raises Rejected unless the certificate is good."""
    certificates = json.loads((folder / name).read_text())
    return len(certificates), [module.verify(certificate, *inputs) for certificate in certificates]


def paths(folder, *names):
    return [str(folder / name) for name in names]


BALANCE = "balance.json", "mech.txt", "thermo.txt"
ENTRIES = {
    "check.verify": lambda at: verified(check, at, "thermo.json", read_thermo(at / "synthetic.inp"),
                                      check.reactions_of(check.mechanism_of(Source.read(at / "synthetic.inp")))),
    "check.check_file": lambda at: check.check_file(*paths(at, "thermo.json", "synthetic.inp", "synthetic.inp")),
    "check.check_certificates": lambda at: check.check_certificates(*paths(at, "thermo.json", "synthetic.inp", "synthetic.inp")),
    "balance_check.verify": lambda at: verified(balance_check, at, "balance.json", balance_check.load(*paths(at, *BALANCE[1:]))),
    "balance_check.check_file": lambda at: balance_check.check_file(*paths(at, *BALANCE))[:2],
    "balance_check.load": lambda at: numbers(balance_check.load(*paths(at, *BALANCE[1:]))),
    "balance_check.open_files": lambda at: numbers(balance_check.open_files(*paths(at, *BALANCE))[2]),
    "balance_check.Problem": lambda at: numbers(balance_check.Problem(balance_check.mechanism_of(Source.read(at / "mech.txt")),
                                                                             read_thermo(at / "thermo.txt"))),
}


@pytest.mark.parametrize("name", ENTRIES)
def test_an_entry_function_has_its_own_precision_and_gives_back_that_of_the_caller(name, folder):
    found = []
    for bits in (10, 10, 53, 512, BITS):
        ctx.prec = bits
        found.append(ENTRIES[name](folder))
        assert ctx.prec == bits
    assert all(answer == found[-1] for answer in found)
    if name.endswith("check_file"):
        accepted, problems = found[-1]
        assert accepted and not problems


@pytest.mark.parametrize("bits", (10, 53, 512))
def test_an_entry_function_gives_the_precision_back_after_an_exception(bits, folder):
    ctx.prec = bits
    missing = folder / "missing"
    thermo, problem = read_thermo(folder / "synthetic.inp"), balance_check.load(*paths(folder, *BALANCE[1:]))
    for call, *arguments in ((check.check_file, missing, missing), (check.check_certificates, missing, missing), (check.verify, {}, thermo),
                             (balance_check.check_file, missing, missing, missing), (balance_check.open_files, missing, missing, missing),
                             (balance_check.load, missing, missing), (balance_check.verify, {}, problem)):
        with pytest.raises((OSError, KeyError)):
            call(*arguments)
        assert ctx.prec == bits, call
    certificate = json.loads((folder / "balance.json").read_text())[0] | {"verdict": "no verdict"}
    with pytest.raises(balance_check.Rejected, match="the verdict does not follow from the bounds"):     # raised after the balls were used
        balance_check.verify(certificate, problem)
    assert ctx.prec == bits


def test_what_a_caller_computed_with_a_problem_at_a_low_precision_is_not_used(folder):
    problem = balance_check.load(*paths(folder, *BALANCE[1:]))
    certificates = json.loads((folder / "balance.json").read_text())
    own = [x for x in certificates if balance_check.CLAIMS[x["claim"]][0] == balance_check.OWN]
    assert own
    ctx.prec = 10
    for certificate in own:
        for entry in problem.entries:
            problem.own_ln_kc(entry, Fraction(certificate["T"]))
    for certificate in certificates:
        balance_check.verify(certificate, problem)


def test_a_logarithm_kept_from_a_call_at_a_low_precision_is_not_used():
    ctx.prec = 10
    coarse = log_ball(Fraction(901))
    assert coarse.rel_accuracy_bits() < 20
    with own_precision():
        assert ctx.prec == BITS and log_ball(Fraction(901)).rel_accuracy_bits() > 200
    assert ctx.prec == 10
    assert log_ball(Fraction(901)).rel_accuracy_bits() < 20


def test_the_precision_comes_back_after_an_error():
    ctx.prec = 77
    with pytest.raises(ZeroDivisionError), own_precision():
        raise ZeroDivisionError
    assert ctx.prec == 77
