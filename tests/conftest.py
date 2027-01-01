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

The precision of flint is one number for the whole process. What a test sets ends with the test, and what a fixture for the whole
file sets ends with the file, so a test that needs a certain precision sets it itself or in a fixture. What an import sets stays."""
import os

import pytest
from plain_imports import left_since, restore, state

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from flint import ctx  # after the line above, like everything that may load numpy

LONGEST = "test_slowest_certificate"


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
    before, precision = state(), ctx.prec
    yield
    ctx.prec = precision  # a fixture for the whole file may have set it
    if left := left_since(before):
        restore(before)
        pytest.fail(leaves(request.path.name, "after its tests", left), pytrace=False)


@pytest.fixture(autouse=True)
def same_precision():
    """The precision of flint after a test is the one before it, whatever the test or a function it calls sets."""
    with ctx.workprec(ctx.prec):
        yield
