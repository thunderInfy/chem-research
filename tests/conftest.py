"""Start the longest test first and the groups that share a process second, each in a process of its own.

pytest-xdist gives every process two pieces of work at the start. In this order, what waits behind the longest test is a
short test and not a group."""
LONGEST = "test_slowest_certificate"


def pytest_collection_modifyitems(items):
    items.sort(key=lambda item: 0 if item.name == LONGEST else 1 if item.get_closest_marker("xdist_group") else 2)
