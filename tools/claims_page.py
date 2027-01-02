"""Write notes/claims.md from the parts under notes/claims/: python3 tools/claims_page.py [--check]

With --check nothing is written; the exit code is 1 if the page differs from its parts, or if a part is wrong.

To add a claim
  1. Write claims/<name>.md, in the form of a file that is there. Links are relative to notes/, as on the page. For its number take
     that of the block it should follow plus 5, and use that number again if it is taken: branches made at the same time then agree.
  2. Add a row in exit-codes/ for a new checker, and a file in not-checkers/ for a program that the test takes for a checker and that
     is not one. Their numbers are found in the same way.
  3. Run this program without an option and commit the parts and the page. tests/test_claims.py says what is missing.
  4. After a rebase run the test again. If the page differs from its parts, run this program and commit the page.
To change a claim, change its file and go on with step 3.

The parts
  exit-codes/*.md     one row of the table under "Exit codes" each
  claims/*.md         one claim each: its row in the table under "Overview", an empty line, its block "### ..."
  not-checkers/*.md   one entry each of "Programs that look like a checker and are not one"
  the files in TEXTS  the fixed text around them, without a head, in the order of TEXTS

The first line of a part in the three folders is its head, for example "Number: 120". It is not copied to the page. The parts of a folder
stand in the order of their numbers. Two parts may have the same number, because two branches that do not know of each other will pick the
same one. They stay in the order in which the page has them; those that are not in the page come last, by file name. No empty line is put
between two blocks with the same number, because git leaves none there (below).

Git merges the page by itself (`merge=union` in .gitattributes): where two branches insert lines at the same place it keeps both. An
empty line at the end of both is kept once, hence the rule above. Union can go wrong without a conflict, and then --check fails:
  - the branches changed the same line or neighbouring lines: the page has both versions;
  - two new blocks at the same place end with the same line, or have four or more equal lines in a row: these lines are kept once,
    and the blocks are mixed up;
  - the two branches chose different numbers at the same place.
The parts are right in all these cases, and running this program repairs the page. A part itself is merged as usual."""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PARTS, PAGE = ROOT / "notes" / "claims", ROOT / "notes" / "claims.md"
TEXTS = ["1-introduction.md", "2-after-the-exit-codes.md", "3-after-the-overview.md", "4-not-checkers.md"]
RUN = "run tools/claims_page.py"
KEYS = {"exit-codes": r"\|[^|\n]+\|", "claims": r"\| \[[^\n]+?\]\(#[^)\n]+\) \|", "not-checkers": r"- `[^`\n]+`"}    # how a part begins: what it is about


class Wrong(Exception):
    """A part that cannot be used. The message names the file and what to do."""


def read(path):
    return path.read_bytes().decode()        # no translation of line ends


def read_folder(folder, page):
    """[(number, text, name of the file)] in the order of the page."""
    parts, seen = [], {}
    for path in sorted(folder.glob("*.md")):
        name = f"{folder.name}/{path.name}"
        head, _, text = read(path).partition("\n")
        text = text.strip("\n")
        if not head.startswith("Number:"):
            raise Wrong(f'{name}: no number. Write "Number: 120" in the first line; the parts stand in this order')
        if not re.fullmatch(r"Number: [0-9]+", head):
            raise Wrong(f'{name}: "{head}" has no number that we can read. Write it like "Number: 120", with digits only')
        key = re.match(KEYS[folder.name], text)
        titles = re.findall(r"^### .*", text, re.M)
        if folder.name == "claims":
            if not key:
                raise Wrong(f'{name}: no index row. Write "| [title](#anchor) | answer | checker |" under the number')
            if len(titles) != 1 or not text.partition("\n")[2].startswith("\n### "):
                raise Wrong(f'{name}: needs one block. Write an empty line and then "### title" under the index row, and one claim per file')
        elif not key or "\n" in text:
            raise Wrong(f"{name}: has to be one line that begins like those of the other files in {folder.name}/")
        for what in [key[0], *titles]:
            if what in seen:
                raise Wrong(f'{name}: "{what}" stands in {seen[what]} too. Remove one of them or change it')
            seen[what] = name
        place = page.find("\n" + key[0])
        parts.append((int(head[8:]), place if place >= 0 else len(page), name, text))
    return [(number, text, name) for number, _, name, text in sorted(parts)]


def assemble(folder, page=""):
    """The text of the page. The present page only gives the order of parts with equal numbers."""
    for path in folder.rglob("*"):
        place = path.relative_to(folder).parts
        good = place[0] in TEXTS if len(place) == 1 else len(place) == 2 and place[0] in KEYS and path.suffix == ".md"
        if path.is_file() and not good:
            raise Wrong(f"{path.relative_to(folder)}: would not be in the page. Put it into one of {', '.join(KEYS)}, with a name in .md, or remove it")
    if gone := [name for name in TEXTS if not (folder / name).is_file()]:
        raise Wrong(f"{gone[0]}: this file is missing. Restore it")
    exits, claims, others = (read_folder(folder / name, page) for name in KEYS)
    before, after_exits, after_index, before_others = (read(folder / name).strip("\n") for name in TEXTS)
    blocks, last = "", None
    for number, text, _ in claims:
        blocks += ("" if last is None else "\n" if number == last else "\n\n") + text.partition("\n\n")[2]
        last = number
    return "\n".join([before, *(text for _, text, _ in exits), "", after_exits, *(text.partition("\n")[0] for _, text, _ in claims), "", after_index, "",
                      blocks, "", before_others, "", *(text for _, text, _ in others), ""])


def difference(folder, page):
    """What is wrong with the page, in words; "" if it is equal to its parts."""
    text = assemble(folder, page)
    if text == page:
        return ""
    out = []
    for name in KEYS:
        for _, part, file in read_folder(folder / name, page):
            pieces = part.split("\n\n", 1) if name == "claims" else [part]
            if any("\n" + piece + "\n" not in page for piece in pieces):
                out.append(f"{file}: is not in the page as it stands there")
    wanted, lines = text.split("\n"), page.split("\n")
    known = set(wanted)
    out += [f"line {n} of the page is in no part: {line[:100]}" for n, line in enumerate(lines, 1) if line not in known]
    if not out:
        n = next((n for n, (a, b) in enumerate(zip(lines, wanted), 1) if a != b), min(len(lines), len(wanted)))
        out.append(f"from line {n} on, the page has the lines of its parts in another order or number: {lines[n - 1][:100]}")
    return "\n".join([*out, f"The page differs from its parts in notes/claims/. Change the parts, not the page, and {RUN}"])


def main(arguments):
    if arguments not in ([], ["--check"]):
        print("usage: python3 tools/claims_page.py [--check]", file=sys.stderr)
        return 2
    page = read(PAGE) if PAGE.is_file() else ""
    try:
        if arguments:
            wrong = difference(PARTS, page)
            print(wrong or "notes/claims.md is equal to its parts")
            return 1 if wrong else 0
        PAGE.write_bytes(assemble(PARTS, page).encode())
    except Wrong as error:
        print(f"notes/claims/{error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
