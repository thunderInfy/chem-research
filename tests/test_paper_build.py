"""tools/check.py: its arguments, and the build step on tiny papers: one good, and faults that it must refuse."""
import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("tools_check", Path(__file__).parents[1] / "tools" / "check.py")
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)

needs_tectonic = pytest.mark.skipif(shutil.which("tectonic") is None, reason="tectonic is not installed: the build of papers is not tested")
DOWNLOAD_FAILED = "could not download its TeX files"
LONG = "a-long-label-" * 12
GOOD = r"Section~\ref{s} and \cite{k}. \begin{thebibliography}{1}\bibitem{k} A book.\end{thebibliography}"


def paper(root, body):
    directory = root / "papers" / "tiny"
    directory.mkdir(parents=True)
    (directory / "main.tex").write_text("\\documentclass{article}\n\\begin{document}\n\\section{One}\\label{s}\n" + body + "\n\\end{document}\n")
    (root / "outside.tex").write_text("Text from outside.\n")
    return directory


@pytest.mark.parametrize("arguments, code", [(["--help"], 0), (["--fast"], 2), (["tests"], 2), ([], 1)])
def test_arguments_are_read_before_anything_runs(tmp_path, arguments, code):
    """With a `uv` that only leaves a file and fails, and no tectonic. Without arguments it is called, so the file is a fair sign."""
    (tmp_path / "uv").write_text(f"#!/bin/sh\n: > '{tmp_path}/called'\nexit 3\n")
    (tmp_path / "uv").chmod(0o755)
    run = subprocess.run([sys.executable, "-I", check.__file__, *arguments], env={**os.environ, "PATH": str(tmp_path)},
                         capture_output=True, text=True)
    assert run.returncode == code
    assert (tmp_path / "called").exists() == (not arguments)
    assert ("usage: check.py" in run.stdout + run.stderr) == bool(arguments)


@needs_tectonic
def test_good_paper_leaves_nothing_behind(tmp_path):
    directory = paper(tmp_path, GOOD)
    assert check.build_papers(tmp_path) == {"tiny": None}
    assert [x.name for x in directory.iterdir()] == ["main.tex"]


@needs_tectonic
@pytest.mark.parametrize("body, message", [
    (r"See \ref{nowhere}.", "Reference `nowhere' on page 1 undefined"),
    (rf"See \ref{{{LONG}}}.", f"Reference `{LONG}' on page 1 undefined"),
    (r"See \cite{nobody}.", "Citation `nobody' on page 1 undefined"),
    (rf"See \cite{{{LONG}}}.", f"Citation `{LONG}' on page 1 undefined"),
    (r"\section{Two}\label{s}", "Label `s' multiply defined"),
    (rf"\section{{Two}}\label{{{LONG}}}\section{{Three}}\label{{{LONG}}}", f"Label `{LONG}' multiply defined"),
    (r"\begin{thebibliography}{1}\bibitem{k} A.\bibitem{k} B.\end{thebibliography}", "Label `k' multiply defined"),
    (r"\nosuchcommand", "Undefined control sequence"),
    (r"\input{../../outside}", "outside"),
], ids=["ref", "long ref", "cite", "long cite", "label", "long label", "bibitem", "command", "input from outside"])
def test_faults_are_refused(tmp_path, body, message):
    paper(tmp_path, body)
    problem = check.build_papers(tmp_path)["tiny"]
    assert problem and message in problem
    assert DOWNLOAD_FAILED not in problem


@needs_tectonic
def test_fault_is_not_a_failed_download_with_an_empty_cache(tmp_path):
    """Needs the network. The report then has lines such as "note: downloading size10.clo" beside the fault."""
    problem = check.build_paper(paper(tmp_path, r"\nosuchcommand"), {**os.environ, "TECTONIC_CACHE_DIR": str(tmp_path / "cache")})
    assert "Undefined control sequence" in problem and "note: downloading" in problem
    assert DOWNLOAD_FAILED not in problem


@needs_tectonic
def test_link_to_a_file_outside_is_refused(tmp_path):
    directory = paper(tmp_path, r"\input{inside}")
    (directory / "inside.tex").symlink_to("../../outside.tex")
    assert "inside" in check.build_paper(directory)


@needs_tectonic
def test_failed_download_is_named(tmp_path):
    """An empty cache and no network: a proxy on a port where nothing listens."""
    env = {**os.environ, "TECTONIC_CACHE_DIR": str(tmp_path / "cache"), "HTTPS_PROXY": "http://127.0.0.1:9", "https_proxy": "http://127.0.0.1:9"}
    problem = check.build_paper(paper(tmp_path, GOOD), env)
    assert DOWNLOAD_FAILED in problem


def test_missing_tectonic_fails_only_if_there_is_a_paper(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert check.report_papers(check.build_papers(tmp_path))
    paper(tmp_path, GOOD)
    assert not check.report_papers(check.build_papers(tmp_path))
    assert "check FAILED: papers/tiny: tectonic is not installed" in capsys.readouterr().out


@pytest.mark.parametrize("text", [
    "LaTeX Warning: Reference `s' on page 1 undefined on input line 3.", "LaTeX Warning: Label `s' multiply defined.",
    "LaTeX Warning: There were multiply-defined labels."])
def test_message_broken_over_lines_is_found(text):
    for i in range(len(text)):
        assert check.complaints(text[:i] + "\n" + text[i:]), i


def test_harmless_message_is_not_a_complaint():
    assert not check.complaints("LaTeX Warning: Label(s) may have changed. Rerun to get cross-references right.")
