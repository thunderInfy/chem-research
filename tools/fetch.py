#!/usr/bin/env python3
"""Fetch third-party input files listed in data/inputs.toml into the git-ignored cache/ directory.

Usage: python3 -I tools/fetch.py
Each file is pinned by sha256. A file whose hash differs, downloaded or already in cache/, is
reported and kept only as NAME.unverified, which nothing reads."""
import hashlib
import http.client
import pathlib
import sys
import tomllib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent


def main() -> int:
    cache = ROOT / "cache"
    cache.mkdir(exist_ok=True)
    bad = 0
    for entry in tomllib.loads((ROOT / "data" / "inputs.toml").read_text())["file"]:
        dest = cache / entry["name"]
        unverified = cache / (entry["name"] + ".unverified")
        if dest.exists():
            if hashlib.sha256(dest.read_bytes()).hexdigest() == entry["sha256"]:
                print(f"cached   {entry['name']}")
                continue
            dest.replace(unverified)
            print(f"MISMATCH {entry['name']} in cache/: moved to {unverified.name}; downloading it again")
        try:
            request = urllib.request.Request(entry["url"], headers={"User-Agent": "chemcert-fetch"})
            data = urllib.request.urlopen(request, timeout=60).read()
        except (OSError, http.client.HTTPException) as err:
            print(f"FAILED   {entry['name']}: {entry['url']}: {err}")
            bad += 1
            continue
        digest = hashlib.sha256(data).hexdigest()
        if digest != entry["sha256"]:
            print(f"MISMATCH {entry['name']}: got sha256 {digest} ({len(data)} bytes), "
                  f"expected {entry['sha256'] or '(none recorded)'}; kept as {unverified.name}")
            unverified.write_bytes(data)
            bad += 1
            continue
        dest.write_bytes(data)
        print(f"fetched  {entry['name']}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
