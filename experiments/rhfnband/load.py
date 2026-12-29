"""Every module of the checker, compiled from the bytes that are hashed.

The modules of experiments/ load each other with importlib.util.spec_from_file_location(name, path). A `Loader` reads all files of
FILES once, at the start, and gives each module it executes an `importlib` whose loader compiles these bytes. A path that is not in
FILES is refused, so no code of this repository runs that is not in the key. Libraries (numpy, scipy, python-flint) and Python enter
the key with their version numbers only: they are trusted.

As in ordinary Python, each call of exec_module makes a new module: rhfhcp/kpoint.py has its own copy of rhfblock/kpoint.py, in which it
replaces a function. `get` keeps one copy of each module of this folder.
"""
import builtins
import hashlib
import importlib
import importlib.util
import json
import sys
import types
from importlib.metadata import version
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = ("rhfnband/load.py", "rhfnband/crystal.py", "rhfnband/zone.py", "rhfnband/strip.py", "rhfnband/check.py",
         "rhfhcp/kpoint.py", "rhfblock/kpoint.py", "rhfpsp/kpoint.py", "rhfpsp/estimate.py",
         "rhfscreen/estimate.py", "rhflih/estimate.py")                       # the last two: only the untrusted solver of rhfhcp
EMPTY = ("rhf1k/estimate3d.py",)            # rhflih/estimate.py loads it for float estimates that the solver never calls: it gets an empty module


class Refused(Exception):
    """A module that is not in the list."""


class Loader:
    def __init__(self, root=ROOT, files=FILES, read=None):
        """read: bytes that were already executed ({name: bytes}); they are hashed, not read again."""
        self.root, self.kept = Path(root).resolve(), {}
        self.source = {name: (read or {}).get(name) or (self.root / name).read_bytes() for name in files}
        self.hashes = {name: hashlib.sha256(x).hexdigest() for name, x in self.source.items()}
        self.versions = {"python": sys.version.split()[0], **{x: version(x) for x in ("numpy", "scipy", "python-flint")}}
        util = types.SimpleNamespace(spec_from_file_location=self.spec, module_from_spec=self.module)
        self.importlib = types.SimpleNamespace(util=util)
        self.builtins = {**vars(builtins), "__import__": self.importer}

    def importer(self, name, globals=None, locals=None, fromlist=(), level=0):
        if name in ("importlib", "importlib.util"):
            return self.importlib.util if name == "importlib.util" and fromlist else self.importlib
        return builtins.__import__(name, globals, locals, fromlist, level)

    def spec(self, name, path):
        """What spec_from_file_location gives, as far as our modules use it."""
        path = Path(path).resolve()
        key = path.relative_to(self.root).as_posix() if path.is_relative_to(self.root) else str(path)
        if key not in self.source and key not in EMPTY:
            raise Refused(f"{key} is not in the list of source files of the checker")
        return types.SimpleNamespace(name=name, origin=str(path), key=key, loader=types.SimpleNamespace(exec_module=self.execute))

    @staticmethod
    def module(spec):
        module = types.ModuleType(spec.name)
        module.__file__, module.__spec__ = spec.origin, spec
        return module

    def execute(self, module):
        module.__dict__["__builtins__"], module.__dict__["LOADER"] = self.builtins, self
        exec(compile(self.source.get(module.__spec__.key, b""), module.__file__, "exec", dont_inherit=True), module.__dict__)

    def fresh(self, key):
        spec = self.spec(key.replace("/", "_").removesuffix(".py"), self.root / key)
        module = self.module(spec)
        self.execute(module)
        return module

    def get(self, name):
        """The one copy of a module of this folder, or of `folder/file.py`."""
        key = name if "/" in name else f"rhfnband/{name}.py"
        if key not in self.kept:
            self.kept[key] = self.fresh(key)
        return self.kept[key]

    def key(self, **data):
        """sha256 of the sources, the versions and `data` (hashes of the certificate and of rho)."""
        return hashlib.sha256(json.dumps([self.hashes, self.versions, data], sort_keys=True).encode()).hexdigest()
