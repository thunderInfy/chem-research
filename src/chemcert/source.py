"""An input file, read once.

A verdict names a file by its SHA-256. It holds for that file only if the hash and the parser get the same bytes, and a path does
not promise that: a file can be replaced between two readings, and a named pipe gives what its writer likes each time. So whoever
hashes and parses a file reads it here, once, and passes this object on, not the path."""
import hashlib
import os
import re
import sys
import traceback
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
        """The text of a UTF-8 file. Other bytes are a UnicodeDecodeError, which each reader puts into its own words."""
        return self._decoded("utf-8")

    def _decoded(self, encoding):
        """With every line ended by \\n, as `open` in text mode gives it."""
        return self.data.decode(encoding).replace("\r\n", "\n").replace("\r", "\n")


TURNS = "LRE", "RLE", "LRO", "RLO", "PDF", "LRI", "RLI", "FSI", "PDI"


def one_line(text):
    """The text with every character that could change the line it stands in written as in a Python string: control characters, the
    line and paragraph separators of Unicode, characters that turn the direction of the text, and lone surrogates, which cannot be
    printed: \\n, \\x1b, \\u2028, \\u202e. A file name may hold any of them. Everything else stays as it is, also a backslash."""
    return "".join(repr(c)[1:-1] if unicodedata.category(c) in ("Cc", "Zl", "Zp", "Cs") or unicodedata.bidirectional(c) in TURNS
                   else c for c in text)


def say(*lines):
    """Print each of these on one line, whatever text of a certificate or an input file is in it: no such text can add a line that
    looks like a verdict."""
    for line in lines:
        print(one_line(line))


def internal_error(err):
    """Report an error that is not a defect of the input: the traceback on stderr, then one line that says that nothing was proven. Returns
    the exit code of all our checkers for it, 3. An uncaught exception would give 1, which is also an answer."""
    traceback.print_exception(err)
    print(one_line(f"INTERNAL ERROR, nothing proven: {err!r}"), file=sys.stderr)
    try:
        sys.stdout.flush()
    except OSError:  # stdout is what failed; Python would try it again at the end and turn the code into 120
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
    return 3


@contextmanager
def imports(name):
    """Around the imports of a program with this __name__: one that fails is an internal error. In a module that another program imports it
    is raised, and that program reports it."""
    try:
        yield
    except Exception as err:
        if name != "__main__":
            raise
        sys.exit(internal_error(err))


def run(main):
    """Run the main() of a command and exit with its code. A file that cannot be opened is one line with its name on stderr and exit
    code 2, not a traceback, and so is a file that a reader cannot use. The commands read their input files before they print a
    verdict. Any other error is internal, also an InputError that names no file: exit code 3."""
    try:
        code = main()
        sys.stdout.flush()  # an answer that cannot be written is an internal error too
    except Exception as err:
        if isinstance(err, OSError) and err.filename is not None:
            print(one_line(f"{err.filename}: {err.strerror}"), file=sys.stderr)
            code = 2
        elif isinstance(err, InputError) and err.file is not None:
            print(one_line(f"{err.file}: {err.reason}"), file=sys.stderr)
            code = 2
        else:
            code = internal_error(err)
    sys.exit(code)
