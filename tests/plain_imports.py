"""Import the programs of experiments/ and tools/ by their plain names, and leave sys.path and sys.modules as they were.

Several folders have a check.py, a table.py or a compare.py. If a test leaves its folder on sys.path or its `check` in sys.modules, another
test file may get the wrong one, and which one it gets depends on the order of the files. conftest.py fails a test file that does so.

    SURVEY = PlainImports(ROOT / "experiments" / "survey1")
    with SURVEY:
        import survey

Many programs look for a module later: an import inside a function, inspect.getsource, a pool of processes that pickles a function. For
these, enter the same object again around the call or in a fixture: the same modules are there again, not new copies."""
import os
import sys
from collections import Counter
from pathlib import Path

TESTS = Path(__file__).resolve().parent
OURS = tuple(str(TESTS.parent / name) + os.sep for name in ("experiments", "tools"))


def plain_modules():
    """{name: module} of what is imported from experiments/ or tools/ under the name of its file or folder. A module registered under a name
    of its own, such as rhfstrip_estimate, is not in it: no other file has that name."""
    found = {}
    for name, module in list(sys.modules.items()):
        inside = getattr(module, "__dict__", {})        # not getattr(module, "__file__"): some packages import more when asked
        path = next(iter(inside.get("__path__") or ()), None) or inside.get("__file__")
        if path and os.path.abspath(path).startswith(OURS) and Path(path).stem == name.rpartition(".")[2]:
            found[name] = module
    return found


def state():
    return list(sys.path), plain_modules()


def restore(before):
    path, modules = before
    for name in plain_modules():
        del sys.modules[name]
    sys.modules.update(modules)
    sys.path[:] = path


def left_since(before):
    """What was added since `before = state()`, as lines of text. pytest itself puts tests/ on sys.path."""
    path, modules = before
    folders = Counter(sys.path) - Counter(path)
    folders.pop(str(TESTS), None)
    return [f"on sys.path: {folder}" + f" ({n} times)" * (n > 1) for folder, n in folders.items()] + [
        f"in sys.modules: {name} from {getattr(module, '__file__', None) or list(module.__path__)[0]}"
        for name, module in plain_modules().items() if modules.get(name) is not module]


class PlainImports:
    def __init__(self, *folders):
        self.folders, self.modules, self.before = [str(folder) for folder in folders], {}, []

    def __enter__(self):
        before = state()
        self.before.append(before)
        restore((self.folders + before[0], self.modules))

    def __exit__(self, *error):
        self.modules = plain_modules()
        restore(self.before.pop())
