#!/usr/bin/env python3
"""Fetch third-party input files listed in data/inputs.toml into the git-ignored cache/ directory.

Usage: python3 -I tools/fetch.py [NAME ...]
NAME is a name in data/inputs.toml, e.g. grimech30.dat; without names, all files are fetched. An unknown
name or option ends the program with exit code 2, before anything is created or downloaded.
Each file is pinned by sha256. A file whose hash differs, downloaded or already in cache/, is
reported and kept only as NAME.unverified, which nothing reads."""
import argparse
import hashlib
import http.client
import pathlib
import sys
import tomllib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent


def main(arguments=()) -> int:
    """`arguments` are those of the command line, without the name of the program."""
    parser = argparse.ArgumentParser(prog="fetch.py", allow_abbrev=False,
                                     description="Fetch the input files listed in data/inputs.toml into cache/ and check their sha256.")
    parser.add_argument("names", nargs="*", metavar="NAME", help="fetch only the file of this name (default: all files)")
    names = parser.parse_args(arguments).names
    entries = tomllib.loads((ROOT / "data" / "inputs.toml").read_text())["file"]
    if unknown := [name for name in names if name not in {entry["name"] for entry in entries}]:
        parser.error(f"not in data/inputs.toml: {', '.join(unknown)}")
    cache = ROOT / "cache"
    cache.mkdir(exist_ok=True)
    bad = 0
    for entry in entries:
        if names and entry["name"] not in names:
            continue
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
    sys.exit(main(sys.argv[1:]))
