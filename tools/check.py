#!/usr/bin/env python3
"""Merge check, run locally and on CI: the test suite, in the environment pinned by uv.lock, and the LaTeX build of the papers.

Usage: python3 -I tools/check.py
Needs uv, and PyPI for packages that are not cached. Tests of downloaded files are skipped, and listed as skipped, when
cache/ lacks the file (see tools/fetch.py).

The tests run in 2 pytest processes. The environment variable CHECK_PROCESSES sets another number, or "auto" for one
per core. A test may start processes of its own: the largest certificate of experiments/band1 and the well depth of H2 use 3. The slowest tests and
fixtures ("setup") are listed at the end, so that a jump in the time shows in the log of the run that caused it.

Beside the tests, every papers/*/main.tex is built with tectonic, from a copy of its directory alone, so a file from elsewhere in the
repo is not found (one given by an absolute path would be). The build must leave no undefined reference or citation and no label
defined twice. If there is a paper, tectonic must be installed. It downloads the TeX files it does not have in its cache. Built with
another version than TECTONIC, a paper still counts, but the version is printed.

There are no options. An unknown argument ends with exit code 2 before any test starts."""
import argparse
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parent.parent
TECTONIC = "0.17.0"
COMPLAINT = re.compile(r"(?:Reference|Citation) `.*?' (?:on page .*? )?undefined|There were undefined \w+|"
                       r"Label `.*?' multiply defined|There were multiply-defined labels")
DOWNLOAD = re.compile(r"failed to (?:download|fetch|get|retrieve)|error sending request|couldn't (?:get|probe|connect)|connection refused|"
                      r"dns error|timed out|HTTP status", re.I)


def complaints(log):
    """The complaints of LaTeX about undefined references and citations and about labels defined twice. TeX breaks the lines of its log
    after 79 characters, also inside a word, and adds nothing, so the line ends are taken out first."""
    return COMPLAINT.findall(log.replace("\r", "").replace("\n", ""))


def build_paper(directory, env=None):
    """Builds a copy of `directory` in a temporary directory. Returns what is wrong, or None."""
    with tempfile.TemporaryDirectory(prefix="paper-") as tmp:
        work = pathlib.Path(tmp) / "papers" / pathlib.Path(directory).name
        shutil.copytree(directory, work, symlinks=True)                        # a link to a file outside is broken in the copy
        for old in ("main.pdf", "main.log"):
            (work / old).unlink(missing_ok=True)
        try:
            run = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", "main.tex"], cwd=work, capture_output=True, text=True,
                                 errors="replace", timeout=600, env=env)
        except FileNotFoundError:
            return f"tectonic is not installed. The papers need version {TECTONIC}: https://github.com/tectonic-typesetting/tectonic/releases"
        except subprocess.TimeoutExpired:
            return "tectonic took more than 10 minutes"
        said, log = (run.stdout + run.stderr).strip(), work / "main.log"
        if run.returncode:
            if DOWNLOAD.search(said):
                return f"tectonic could not download its TeX files. This is not an error in the paper.\n{said[-3000:]}"
            return f"tectonic exit code {run.returncode}\n{said[-3000:]}"
        if not (work / "main.pdf").exists() or not log.exists():
            return f"tectonic wrote no PDF or no log\n{said[-3000:]}"
        found = complaints(log.read_text(errors="replace"))
        return "\n".join(["undefined references or citations, or labels defined twice:", *dict.fromkeys(found)]) if found else None


def build_papers(root):
    """{name: what is wrong, or None} for every papers/*/main.tex."""
    return {tex.parent.name: build_paper(tex.parent) for tex in sorted(root.glob("papers/*/main.tex"))}


def report_papers(results):
    """Prints the results. True if every paper was built."""
    for name, problem in results.items():
        print(f"check FAILED: papers/{name}: {problem}" if problem else
              f"papers/{name}: built, no undefined reference or citation, no label defined twice")
    if results and shutil.which("tectonic"):
        version = subprocess.run(["tectonic", "--version"], capture_output=True, text=True).stdout.strip()
        if TECTONIC not in version:
            print(f"note: the papers were built with {version}, not {TECTONIC}")
    return not any(results.values())


def main():
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    # Tests with the same xdist_group mark share a process. The order is the one set in tests/conftest.py.
    parallel = ["-n", os.environ.get("CHECK_PROCESSES") or "2", "--dist", "loadgroup", "--no-loadscope-reorder"]
    with ThreadPoolExecutor(1) as pool:                                        # the papers beside the tests
        papers = pool.submit(build_papers, ROOT)
        try:
            code = subprocess.run(["uv", "run", "--locked", "pytest", "-q", "-rs", "--no-fold-skipped", "--durations=12", *parallel,
                                   "tests"], cwd=ROOT).returncode
        except FileNotFoundError:
            code = "uv is not installed"
        built = report_papers(papers.result())
    if code:
        print(f"check FAILED: {code}" if isinstance(code, str) else f"check FAILED: pytest exit code {code}")
    if code or not built:
        return 1
    print("check ok: no test failed and every paper was built; any skipped tests are listed above")
    return 0


if __name__ == "__main__":
    sys.exit(main())
