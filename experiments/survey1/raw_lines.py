"""python experiments/survey1/raw_lines.py [--write]

Counts of lines in the raw text of the 13 mechanisms (reactions, thermo and transport file), without our reader. A comment, from "!" to the end
of the line, is cut off first. Counted:

- "(+HV)": photons written as a falloff collider;
- "HV": lines with HV as a word, in any case;
- "1 after &": lines with 1 in column 80 right after a line that ends in "&". There "&" announces a line with more elements, so
  a first card of the next species in that place would be ambiguous;
- "ends in &", "1 in column 80": how many lines there are of each kind, to see that a 0 above is not an empty search.

--write: results/raw_lines.json."""
import json
import re
import sys

from mechanisms import MECHANISMS, ROOT, paths

STORED = ROOT / "experiments" / "survey1" / "results" / "raw_lines.json"
COLLIDER, WORD = re.compile(r"\(\s*\+\s*HV\s*\)", re.I), re.compile(r"(?<![A-Z0-9])HV(?![A-Z0-9])", re.I)


def count(text):
    """{what: line numbers} for the text of one file."""
    lines = [line.split("!")[0].rstrip() for line in text.splitlines()]
    first = [line[79:80] == "1" for line in lines]
    more = [line.endswith("&") for line in lines]
    numbers = {"(+HV)": map(COLLIDER.search, lines), "HV": map(WORD.search, lines),
               "1 after &": (a and b for a, b in zip([False, *more], first)), "ends in &": more, "1 in column 80": first}
    return {what: [n for n, there in enumerate(found, 1) if there] for what, found in numbers.items()}


def compute(key):
    """The counts of one mechanism over its files, each file once, with the places of the first three kinds."""
    total = {}
    for path in dict.fromkeys(paths(key)):
        for what, lines in count(path.read_text(encoding="latin-1")).items():
            total.setdefault(what, []).extend(f"{path.name}:{n}" for n in lines)
    return {what: len(places) if what in ("ends in &", "1 in column 80") else places for what, places in total.items()}


def main():
    found = {key: compute(key) for key in MECHANISMS}
    for key, kinds in found.items():
        print(key, *(f"{what}: {n if isinstance(n, int) else ' '.join(n) or 0}" for what, n in kinds.items()), sep="; ")
    if "--write" in sys.argv:
        STORED.write_text(json.dumps(found, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
