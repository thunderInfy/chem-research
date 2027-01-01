"""Write the public manifest and audit of the clean-room session from the raw files, which stay outside the repo.

    python3 -I experiments/argon_blind/public_manifest.py RAW_FOLDER

RAW_FOLDER holds manifest.json and audit.txt as the clean room wrote them. Left out or shortened: the name of the desk
that staged the files, the text of the prompt (prompt.md has the question, its sha256 is `brief_sha256`), local paths, and
the list of the staged package files, which becomes one entry.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKAGES = "/work/pkgs/"
TEAM = "founders"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def packages(files):
    """One entry for the staged packages: sha256 over the lines `<sha256>  <path>` sorted by path, each ended by \\n."""
    files = sorted(files, key=lambda f: f["path"])
    found = {re.fullmatch(r"(.+)-([^-]+)\.dist-info", f["path"][len(PACKAGES):].split("/")[0]) for f in files}
    lines = "".join(f"{f['sha256']}  {f['path']}\n" for f in files)
    return {"path": PACKAGES, "packages": dict(sorted(m.groups() for m in found if m)), "number_of_files": len(files),
            "sha256_of_list": sha256(lines.encode()),
            "list": "lines `<sha256>  <path>` sorted by path, each ended by a line feed"}


def scrub(value, room, home):
    if isinstance(value, str):
        return value.replace(room + "/", "<clean-room>/").replace(home, "~")
    if isinstance(value, list):
        return [scrub(v, room, home) for v in value]
    if isinstance(value, dict):
        return {k: scrub(v, room, home) for k, v in value.items()}
    return value


def public(raw, room, home):
    out = {"team": TEAM, **{k: v for k, v in raw.items() if k not in ("owner", "prompt")}}
    staged = [f for f in raw["files"] if f["path"].startswith(PACKAGES)]
    others = [{**f, "from": "local:" + Path(f["from"]).name} for f in raw["files"] if not f["path"].startswith(PACKAGES)]
    out["files"] = others + [packages(staged)]
    out["session_log"] = Path(raw["session_log"]).name
    return scrub(out, room, home)


def main():
    folder = Path(sys.argv[1]).resolve()
    home = str(Path.home())
    raw = (folder / "manifest.json").read_bytes()
    manifest = public(json.loads(raw), str(folder.parent), home)
    (HERE / "reading.md.clean.json").write_text(json.dumps(manifest, indent=2) + "\n")
    audit = (folder / "audit.txt").read_bytes()
    log = json.loads(raw)["session_log"]
    (HERE / "audit.txt").write_text(audit.decode().replace(log, Path(log).name))
    print("raw manifest.json sha256", sha256(raw))
    print("raw audit.txt     sha256", sha256(audit))


if __name__ == "__main__":
    main()
