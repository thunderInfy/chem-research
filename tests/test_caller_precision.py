"""A checker must not depend on the precisions of flint and decimal that its caller has set. The checkers that take a few seconds; the others are in
experiments/caller_precision/run.py and notes/caller-precision.md. chemcert.check and chemcert.balance_check do depend on them: see that note."""
import importlib.util
from fractions import Fraction
from pathlib import Path

import pytest
from flint import ctx

from chemcert.balance_check import log_ball
from chemcert.precision import BITS, own_precision

spec = importlib.util.spec_from_file_location("caller_precision_run", Path(__file__).parents[1] / "experiments/caller_precision/run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)
REPAIRED = ("chemcert.balance_count_check", "chemcert.collision_check", "chemcert.collision_check, falloff", "chemcert.collision_total_check",
            "chemcert.collision_total_check, falloff", "count1/tree_check")  # refused these certificates when the caller had set 10 bits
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


def test_a_logarithm_kept_from_a_call_at_a_low_precision_is_not_used():
    ctx.prec = 10
    log_ball.cache_clear()
    coarse = log_ball(Fraction(900))
    assert coarse.rel_accuracy_bits() < 20
    with own_precision():
        assert ctx.prec == BITS and log_ball(Fraction(900)).rel_accuracy_bits() > 200
    assert ctx.prec == 10


def test_the_precision_comes_back_after_an_error():
    ctx.prec = 77
    with pytest.raises(ZeroDivisionError), own_precision():
        raise ZeroDivisionError
    assert ctx.prec == 77
