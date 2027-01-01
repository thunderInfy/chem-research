"""The precision of the balls in a checker. Part of the trusted base of the checkers that use it.

flint keeps one precision for the whole process, so a caller can change it after a checker was imported. With this decorator a checker
has its own bits while it runs, and its caller gets back the precision it had."""
from contextlib import contextmanager

from flint import ctx

from chemcert.balance_check import log_ball

BITS = 256


@contextmanager
def own_precision():
    """log_ball keeps its results. Those of an earlier call may have been made at another precision, so they are dropped."""
    before = ctx.prec
    log_ball.cache_clear()
    ctx.prec = BITS
    try:
        yield
    finally:
        ctx.prec = before
