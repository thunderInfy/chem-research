"""An input file, read once.

A verdict names a file by its SHA-256. It holds for that file only if the hash and the parser get the same bytes, and a path does
not promise that: a file can be replaced between two readings, and a named pipe gives what its writer likes each time. So whoever
hashes and parses a file reads it here, once, and passes this object on, not the path."""
import hashlib
import re
import sys
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path


def stray_return(text):
    """The line of the first carriage return that stands alone in a text that also has line feeds, or None. A program that ends lines at
    line feeds only takes what follows it as part of the same line, or of its comment."""
    stray = re.search(r"\r(?!\n)", text) if "\n" in text else None
    return stray and text.count("\n", 0, stray.start()) + 1


@dataclass(frozen=True)
class Source:
    path: str  # only for its name; nothing opens it again
    data: bytes

    @classmethod
    def read(cls, path):
        """A Source stays as it is, so a function that takes a path also takes a file that is already read."""
        return path if isinstance(path, cls) else cls(str(path), Path(path).read_bytes())

    def __str__(self):
        return self.path

    @property
    def name(self):
        return Path(self.path).name

    @cached_property
    def sha256(self):
        return hashlib.sha256(self.data).hexdigest()

    @property
    def columns(self):
        """The text of a CHEMKIN file: one byte is one column."""
        if stray := stray_return(self.data.decode("latin-1")):
            raise ValueError(f"{self.name}, line {stray}: a carriage return alone, in a file with line feeds")
        return self._decoded("latin-1")

    @property
    def text(self):
        return self._decoded("utf-8")

    def _decoded(self, encoding):
        """With every line ended by \\n, as `open` in text mode gives it."""
        return self.data.decode(encoding).replace("\r\n", "\n").replace("\r", "\n")


def run(main):
    """Run the main() of a command and exit with its code. A file that cannot be opened is one line with its name on stderr and exit
    code 2, not a traceback. The commands read their input files before they print a verdict. Any other error is raised as before."""
    try:
        code = main()
    except OSError as err:
        if err.filename is None:
            raise
        print(f"{err.filename}: {err.strerror}", file=sys.stderr)
        code = 2
    sys.exit(code)
