"""One BLAS thread per process, and the order of the tests.

OpenBLAS reads OPENBLAS_NUM_THREADS once, when it is loaded with numpy or scipy. pytest loads this file before every test
module, so the variable is set here: in a test module it comes too late if a module collected earlier has imported numpy.
Without it every pytest process starts one thread per core, and the processes take the cores from each other: a fixture of
test_rhfpsp_check.py that takes 16 s alone took more than 300 s in the full suite with 4 processes on 4 cores.

The longest test starts first and the groups that share a process soon after, each in a process of its own. pytest-xdist deals
out the work in this order: one piece to every process, then a second one to those with at most two tests waiting. With 2
processes the third piece therefore waits behind the longest test, so it is a single test and not a group.

A test file must leave sys.path and sys.modules without our folders and plain-named modules, when it is imported and after its tests:
plain_imports.py says why and how. Otherwise it fails here. What it left is removed, so that the next file is not blamed for it.

The precisions of flint, decimal and mpmath (if it is installed) are one number each for the whole process. Every test file starts at
the precisions of START, whatever an import or another file has set. What a test sets ends with the test, and what a fixture for the
whole file sets ends with the file. So a test that needs a certain precision sets it itself or in a fixture.

The environment variable TEST_PRECISION sets other starting values, for example TEST_PRECISION=flint=512,decimal=200 (flint in bits,
decimal and mpmath in digits). What it does not name keeps the value of START. A value that cannot be read stops pytest with an error.
Programs that a test starts as processes of their own do not read it."""
import decimal
import os
import re

import pytest
from plain_imports import left_since, restore, state

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from flint import ctx  # after the line above, like everything that may load numpy

try:
    from mpmath import mp
except ImportError:
    mp = None

LONGEST = "test_slowest_certificate"
START = {"flint": 53, "decimal": 28, "mpmath": 15}  # the values the libraries have when they are loaded


def read_start(text):
    """START, changed by the text of TEST_PRECISION (None if it is not set)."""
    found = {}
    for part in [] if text is None else text.split(","):
        name, _, number = part.strip().partition("=")
        if name not in START or name in found or not re.fullmatch("[1-9][0-9]{0,5}", number) or (name, number) == ("flint", "1"):
            raise pytest.UsageError(f"TEST_PRECISION={text!r}: cannot read {part!r}. Write for example flint=512,decimal=200: each of "
                                    f"{', '.join(START)} at most once, whole numbers below 10^6, flint at least 2")
        found[name] = int(number)
    return START | found


def set_precisions(values):
    ctx.prec, decimal.getcontext().prec = values["flint"], values["decimal"]
    if mp:
        mp.dps = values["mpmath"]


def precisions():
    return {"flint": ctx.prec, "decimal": decimal.getcontext().prec, "mpmath": mp.dps if mp else None}


def pytest_configure(config):
    config.start_precisions = read_start(os.environ.get("TEST_PRECISION"))
    set_precisions(config.start_precisions)


def pytest_report_header(config):
    return "starting precisions: " + ", ".join(f"{name} {'not installed' if name == 'mpmath' and not mp else value}"
                                               for name, value in config.start_precisions.items())


def pytest_collection_modifyitems(items):
    longest, groups, single = [], {}, []
    for item in items:
        if item.name == LONGEST:
            longest.append(item)
        elif mark := item.get_closest_marker("xdist_group"):
            groups.setdefault(mark.args[0], []).append(item)
        else:
            single.append(item)
    first, *others = groups.values() or [[]]
    items[:] = longest + first + single[:1] + sum(others, []) + single[1:]


def leaves(name, when, left):
    return "\n  ".join([f"{name} leaves behind, {when} (use PlainImports of tests/plain_imports.py):", *left])


@pytest.hookimpl(wrapper=True)
def pytest_make_collect_report(collector):
    if not isinstance(collector, pytest.Module):
        return (yield)
    before = state()
    report = yield
    if left := left_since(before):
        restore(before)
        if report.passed:
            report.outcome, report.longrepr = "failed", leaves(collector.path.name, "when it is imported", left)
    return report


@pytest.fixture(scope="module", autouse=True)
def nothing_left_behind(request):
    before = state()
    set_precisions(request.config.start_precisions)
    yield
    set_precisions(request.config.start_precisions)  # a fixture for the whole file may have set others
    if left := left_since(before):
        restore(before)
        pytest.fail(leaves(request.path.name, "after its tests", left), pytrace=False)


@pytest.fixture(autouse=True)
def same_precisions():
    """The precisions after a test are the ones before it, whatever the test or a function it calls sets."""
    before = precisions()
    yield
    set_precisions(before)
