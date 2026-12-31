"""tools/fetch.py must never leave a file with the wrong hash under its own name. No network is used."""
import hashlib
import http.client
import io
from pathlib import Path

import pytest
from plain_imports import PlainImports

with PlainImports(Path(__file__).parent.parent / "tools"):
    import fetch

GOOD, WRONG = b"the pinned bytes", b"something else"


@pytest.fixture
def cache(tmp_path, monkeypatch):
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "inputs.toml").write_text(
        f'[[file]]\nname = "a.dat"\nurl = "http://example.invalid/a.dat"\n'
        f'sha256 = "{hashlib.sha256(GOOD).hexdigest()}"\n')
    monkeypatch.setattr(fetch, "ROOT", tmp_path)
    (tmp_path / "cache").mkdir()
    return tmp_path / "cache"


def serve(monkeypatch, answer):
    def urlopen(request, timeout):
        if isinstance(answer, Exception):
            raise answer
        return io.BytesIO(answer)
    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)


def names(cache):
    return sorted(p.name for p in cache.iterdir())


def test_good_download_replaces_a_wrong_cached_file(cache, monkeypatch):
    (cache / "a.dat").write_bytes(WRONG)
    serve(monkeypatch, GOOD)
    assert fetch.main() == 0
    assert (cache / "a.dat").read_bytes() == GOOD


@pytest.mark.parametrize("answer", [WRONG, OSError("down"), http.client.IncompleteRead(b"")])
@pytest.mark.parametrize("already_cached", [False, True])
def test_wrong_file_is_never_left_under_its_name(cache, monkeypatch, answer, already_cached):
    if already_cached:
        (cache / "a.dat").write_bytes(WRONG)
    serve(monkeypatch, answer)
    assert fetch.main() == 1
    assert names(cache) == (["a.dat.unverified"] if already_cached or answer == WRONG else [])
