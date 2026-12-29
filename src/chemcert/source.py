"""An input file, read once.

A verdict names a file by its SHA-256. It holds for that file only if the hash and the parser get the same bytes, and a path does
not promise that: a file can be replaced between two readings, and a named pipe gives what its writer likes each time. So whoever
hashes and parses a file reads it here, once, and passes this object on, not the path."""
import hashlib
import re
import sys
import unicodedata
from contextlib import contextmanager
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path


def stray_return(text):
    """The line of the first carriage return that stands alone in a text that also has line feeds, or None. A program that ends lines at
    line feeds only takes what follows it as part of the same line, or of its comment."""
    stray = re.search(r"\r(?!\n)", text) if "\n" in text else None
    return stray and text.count("\n", 0, stray.start()) + 1


class InputError(ValueError):
    """An input file that opens but cannot be used as it is: what `run` reports in one line. Only a reader raises it, at the place that
    finds the defect. `file` is the path if it is known; a reader that gets a text does not know it, and `Source.named` adds it."""
    ours = False  # a check of a reader on itself failed: a bug in our code, not a defect of the file

    def __init__(self, reason, file=None):
        super().__init__(f"{Path(file).name}, {reason}" if file else reason)
        self.reason, self.file = reason, file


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

    @contextmanager
    def named(self):
        """For the code that reads this file: an InputError from it gets the path."""
        try:
            yield
        except InputError as err:
            if err.file is None and not err.ours:
                err.file = self.path
            raise

    @property
    def columns(self):
        """The text of a CHEMKIN file: one byte is one column."""
        if stray := stray_return(self.data.decode("latin-1")):
            raise InputError(f"line {stray}: a carriage return alone, in a file with line feeds", self.path)
        return self._decoded("latin-1")

    @property
    def text(self):
        try:
            return self._decoded("utf-8")
        except UnicodeDecodeError as err:
            line = self.data.count(b"\n", 0, err.start) + 1
            raise InputError(f"line {line}: not UTF-8 text (byte 0x{self.data[err.start]:02x})", self.path) from None

    def _decoded(self, encoding):
        """With every line ended by \\n, as `open` in text mode gives it."""
        return self.data.decode(encoding).replace("\r\n", "\n").replace("\r", "\n")


def one_line(text):
    """The text with control characters and the line and paragraph separators of Unicode written as in a Python string: \\n, \\x1b,
    \\u2028. A file name may hold any of them. Everything else stays as it is, also a backslash."""
    return "".join(repr(c)[1:-1] if unicodedata.category(c) in ("Cc", "Zl", "Zp") else c for c in text)


def run(main):
    """Run the main() of a command and exit with its code. A file that cannot be opened is one line with its name on stderr and exit
    code 2, not a traceback, and so is a file that a reader cannot use. The commands read their input files before they print a
    verdict. Any other error is raised as before: it is a bug in our code, also an InputError that names no file."""
    try:
        code = main()
    except OSError as err:
        if err.filename is None:
            raise
        print(one_line(f"{err.filename}: {err.strerror}"), file=sys.stderr)
        code = 2
    except InputError as err:
        if err.file is None:
            raise
        print(one_line(f"{err.file}: {err.reason}"), file=sys.stderr)
        code = 2
    sys.exit(code)
