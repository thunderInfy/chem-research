"""One BLAS thread per process, and the order of the tests.

OpenBLAS reads OPENBLAS_NUM_THREADS once, when it is loaded with numpy or scipy. pytest loads this file before every test
module, so the variable is set here: in a test module it comes too late if a module collected earlier has imported numpy.
Without it every pytest process starts one thread per core, and the processes take the cores from each other: a fixture of
test_rhfpsp_check.py that takes 16 s alone took more than 300 s in the full suite with 4 processes on 4 cores.

The longest test starts first and the groups that share a process soon after, each in a process of its own. pytest-xdist deals
out the work in this order: one piece to every process, then a second one to those with at most two tests waiting. With 2
processes the third piece therefore waits behind the longest test, so it is a single test and not a group."""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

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
