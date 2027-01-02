"""notes/claims.md has one block for each kind of claim that a program here decides or bounds. These tests compare it with the code.

What is compared:
  - the names of the claims, taken from the constants and comparisons of each checker (`constants` in `TRACER`);
  - the list of checkers, found by `looks_like_a_checker` in src/chemcert and experiments/;
  - the files of ours that each checker runs, recorded in a fresh process while it is loaded (`TRACER`), and the outside packages;
  - every link in claims.md and in README.md, with its section anchor;
  - the page with its parts under notes/claims/, from which tools/claims_page.py makes it, byte for byte.

To add or change a claim, edit the parts and not the page: the head of tools/claims_page.py says how.

What is not compared, because no program can: whether the sentences are true, whether a file called "not trusted" really cannot make a
false claim pass, and who read a proof.

What the search for checkers misses: a program that has no "check" in its name, whose first line does not begin with "Check" or "Prove",
and that gives its answer in other words than those in WORDS. It also misses a word of WORDS that is neither printed, returned, assigned,
passed as a keyword nor stored in a dict: one that is only an argument of a function other than `print`, `out` and `log`
(`sys.stdout.write("PROVED")`, `lines.append("PROVED")`), a default value of a parameter, a word put together from pieces, or one that comes
from another file. A word that is only compared with something does not count. Files named test_*.py are left out. The search finds too much
as well: claims.md has the list of programs that match and decide nothing. What the search for names misses:
a claim whose name is neither in a constant called ...CLAIM, ...CLAIMS, MODELS, KINDS, FORMAT or FIXED, nor compared with a variable
`claim` or with the field "format" of a certificate. What the tracer misses: a file loaded inside a function through a path that is not
written there as `folder / "file.py"`, a load inside a lambda, and a file that is started as another program."""
import ast
import functools
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CLAIMS = ROOT / "notes" / "claims.md"
WORDS = re.compile(r"\b(VERIFIED|PROVEN|PROVED|REJECTED|REFUSED)\b")
PACKAGES = {"flint": "python-flint", "numpy": "numpy", "scipy": "scipy", "ruamel": "ruamel.yaml"}  # import name: name in claims.md

# Runs in a fresh process: python -c TRACER ROOT PROGRAM..., one line of JSON per program. Each program is loaded in its own fork, so
# nothing of ours is loaded before it. Python reports each module it executes to the audit hook, with the name of its file.
TRACER = r'''
import ast, importlib, importlib.util, json, os, re, sys, traceback
from pathlib import Path
import flint, numpy, ruamel.yaml, scipy.linalg, scipy.sparse.linalg

ROOT = Path(sys.argv[1])
seen = []


def hook(event, args):
    code = args[0] if event == "exec" else None
    if getattr(code, "co_name", "") == "<module>" and code.co_names:      # an empty module has no names
        path = Path(os.path.realpath(code.co_filename))
        if path.is_relative_to(ROOT) and ".venv" not in path.parts and path.is_file():
            seen.append(path.relative_to(ROOT).as_posix())


def by_path(path):
    spec = importlib.util.spec_from_file_location("traced_" + re.sub(r"\W", "_", str(path)), path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def tail(node):
    """HERE.parent / "folder" / "file.py" -> folder/file.py"""
    out = []
    while isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div) and isinstance(node.right, ast.Constant):
        out.insert(0, str(node.right.value))
        node = node.left
    return "/".join(out)


def later(path):
    """What the functions of a file load when they are called: ("module", name), ("path", file, also a file next to it that is imported by name) or
    ("key", file under experiments/)."""
    text = (ROOT / path).read_text()
    if not re.search(r"""^[ \t]+(.*(chemcert|\.py["'])|(import|from) )""", text, re.M):     # saves the time to parse it
        return
    tree = ast.parse(text)
    methods = [x for c in tree.body if isinstance(c, ast.ClassDef) for x in c.body]
    for function in [*tree.body, *methods]:
        if not isinstance(function, ast.FunctionDef):
            continue
        for node in ast.walk(function):
            names = [x.name for x in node.names] if isinstance(node, ast.Import) else [node.module] if isinstance(node, ast.ImportFrom) and not node.level else []
            yield from (("path", x) for name in names if (x := (ROOT / path).with_name(name + ".py")).is_file())
            if isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] == "chemcert":
                yield from (("module", name) for name in [node.module] + [f"{node.module}.{x.name}" for x in node.names])
            elif isinstance(node, ast.Import):
                yield from (("module", x.name) for x in node.names if x.name.split(".")[0] == "chemcert")
            elif isinstance(node, ast.BinOp) and tail(node).endswith(".py"):
                here = (ROOT / path).parent
                yield from (("path", x / tail(node)) for x in (here, *here.parents) if x.is_relative_to(ROOT) and (x / tail(node)).is_file())
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "get" and node.args:
                key = getattr(node.args[0], "value", None)
                if type(key) is str and re.fullmatch(r"\w+/\w+\.py", key):
                    yield "key", key


def constants(module, tree):
    """The names of the claims, see the head of tests/test_claims.py."""
    found = set()

    def add(value):
        if type(value) is str:
            found.add(value)
        elif isinstance(value, (dict, tuple, list, set)):
            for x in value:
                add(x)

    def is_claim(node):
        return (isinstance(node, ast.Name) and node.id == "claim") or (
            isinstance(node, ast.Subscript) and getattr(node.slice, "value", None) in ("format", "claim"))

    def value(node):
        if isinstance(node, ast.Constant):
            add(node.value)
        elif isinstance(node, ast.Name) and node.id.isupper():
            add(getattr(module, node.id))
        elif isinstance(node, (ast.Tuple, ast.List, ast.Set)):
            for x in node.elts:
                value(x)

    own = {t.id for s in tree.body if isinstance(s, ast.Assign) for x in s.targets for t in ast.walk(x) if isinstance(t, ast.Name)}
    for name in own:
        if re.search(r"(^|_)(CLAIMS?|MODELS|KINDS|FORMAT)$", name):
            add(getattr(module, name))
        elif name == "FIXED":
            add(module.FIXED["kind"])
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare) and any(map(is_claim, [node.left, *node.comparators])):
            for x in [node.left, *node.comparators]:
                value(x)
        elif isinstance(node, ast.FunctionDef) and node.name == "claims_for":
            for x in ast.walk(node):
                if isinstance(x, ast.Name) and x.id.isupper():
                    value(x)
    return sorted(found)


def trace(program):
    sys.addaudithook(hook)
    path, loader = ROOT / program, None
    if program.startswith("src/"):
        module = importlib.import_module(".".join(Path(program).relative_to("src").with_suffix("").parts))
    elif (path.parent / "load.py").is_file():                            # rhfnband compiles its files itself
        loader = by_path(path.parent / "load.py").Loader(ROOT / "experiments")
        module = loader.get(path.stem)
    elif 'raise ImportError("explicit/check.py is loaded by rhfnband/load.py")' in path.read_text():   # the same loader, its own list of files
        load = by_path(ROOT / "experiments" / "rhfnband" / "load.py")
        own = [f"{path.parent.name}/{x}.py" for x in ("bound", "check")]
        loader = load.Loader(ROOT / "experiments", files=[x for x in load.FILES if x not in ("rhfnband/strip.py", "rhfnband/check.py")] + own)
        module = loader.get(own[1])
    else:
        sys.path.insert(0, str(path.parent))
        module = by_path(path)
    at_once, done = set(seen), set()
    while set(seen) - done:
        for file in sorted(set(seen) - done):
            done.add(file)
            for how, what in later(file):
                if how == "module":
                    if importlib.util.find_spec(what.rpartition(".")[0]) and (ROOT / "src" / (what.replace(".", "/") + ".py")).is_file():
                        importlib.import_module(what)
                elif how == "key" and loader:
                    loader.get(what)
                elif how == "path":
                    name = what.relative_to(ROOT).as_posix()
                    if name in seen:
                        continue
                    if loader:
                        loader.get(what.relative_to(ROOT / "experiments").as_posix())
                    else:
                        by_path(what)
    return {"program": program, "at once": sorted(at_once), "later": sorted(set(seen) - at_once), "names": constants(module, ast.parse(path.read_bytes()))}


for program in sys.argv[2:]:
    read, write = os.pipe()
    if os.fork() == 0:
        try:
            out = trace(program)
        except BaseException:
            out = {"program": program, "error": traceback.format_exc()}
        with open(write, "w") as f:
            json.dump(out, f)
        os._exit(0)
    os.close(write)
    with open(read) as f:
        print(f.read(), flush=True)
    os.wait()
'''


# --- reading claims.md ---

def section(text, title):
    """The text under a heading of level 2, without the headings of code blocks in mind: claims.md has none that look like one."""
    return re.search(rf"^## {re.escape(title)}\n(.*?)(?=^## |\Z)", text, re.M | re.S)[1]


def blocks(text):
    """[{"title": ..., field: text}] for each `### ` heading under "The claims"; a field is a line `- **Name:** text`."""
    out = []
    for part in re.split(r"^### ", section(text, "The claims"), flags=re.M)[1:]:
        title, _, body = part.partition("\n")
        out.append({"title": title} | dict(re.findall(r"^- \*\*(.+?):\*\* (.*)$", body, re.M)))
    return out


def ticked(text):
    return re.findall(r"`([^`]+)`", text)


def program_of(block):
    return ticked(block["Program"])[0]


@functools.cache
def documented():
    return blocks(CLAIMS.read_text())


@functools.cache
def traced():
    programs = sorted({program_of(b) for b in documented()})
    run = subprocess.run([sys.executable, "-c", TRACER, str(ROOT), *programs], capture_output=True, text=True, cwd=ROOT)
    assert run.returncode == 0, run.stderr
    out = {x["program"]: x for x in map(json.loads, run.stdout.splitlines())}
    assert not (errors := [x["error"] for x in out.values() if "error" in x]), errors[0]
    return out


# --- recognising a checker ---

def looks_like_a_checker(path):
    if path.name.startswith("test_"):
        return False
    text = path.read_text()
    if "check" in path.stem.lower() or re.match(r'\s*(#.*\n\s*)*r?"""\s*(check|prove)', text, re.I):
        return True
    if not WORDS.search(text):
        return False
    tree = ast.parse(text)
    printed = [x for x in ast.walk(tree) if isinstance(x, ast.Call) and isinstance(x.func, ast.Name) and x.func.id in ("print", "out", "log")]
    keeps = (ast.Return, ast.Assign, ast.AnnAssign, ast.AugAssign, ast.NamedExpr, ast.keyword)
    kept = [x.value for x in ast.walk(tree) if isinstance(x, keeps) and x.value]
    kept += [value for x in ast.walk(tree) if isinstance(x, ast.Dict) for value in x.values]
    compared = {id(y) for k in kept for x in ast.walk(k) if isinstance(x, ast.Compare) for y in ast.walk(x)}
    said = [x for call in printed for x in ast.walk(call)] + [x for k in kept for x in ast.walk(k) if id(x) not in compared]
    return any(isinstance(x, ast.Constant) and type(x.value) is str and WORDS.search(x.value) for x in said)


@pytest.mark.parametrize("code, found", [
    ("verdict = 'PROVED'", True), ("verdict: str = 'PROVED'", True), ("text += 'PROVED'", True), ("f(verdict='PROVED')", True),
    ("if (verdict := 'PROVED'): pass", True), ("answers = {True: 'PROVED'}", True), ("print('PROVED')", True), ("def f(): return 'PROVED'", True),
    ("good = verdict == 'PROVED'", False), ("def f(x): return x == 'PROVED'", False), ("f(good=verdict == 'PROVED')", False),
    ("if verdict == 'PROVED': pass", False), ("verdict = 'IMPROVED'", False),
    ("lines.append('PROVED')", False), ("def f(verdict='PROVED'): pass", False)])      # the last two: known misses, see the head of this file
def test_what_the_search_for_checkers_finds(tmp_path, code, found):
    (tmp_path / "program.py").write_text(code + "\n")
    assert looks_like_a_checker(tmp_path / "program.py") is found


@functools.cache
def candidates():
    files = [*(ROOT / "src" / "chemcert").rglob("*.py"), *(ROOT / "experiments").rglob("*.py")]
    return {path.relative_to(ROOT).as_posix() for path in files if looks_like_a_checker(path)}


# --- links ---

def without_code(text):
    return re.sub(r"^```.*?^```", "", text, flags=re.M | re.S)


def anchors(text):
    """The anchors that GitHub gives to the headings: small letters, no punctuation, a hyphen for each space, -1, -2 for repetitions."""
    out = set()
    for heading in re.findall(r"^#{1,6} +(.+?)\s*$", without_code(text), re.M):
        heading = re.sub(r"\[([^]]*)\]\([^)]*\)", r"\1", heading)
        slug = base = re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-")
        n = 0
        while slug in out:
            n += 1
            slug = f"{base}-{n}"
        out.add(slug)
    return out


def broken_links(path):
    out = []
    for link in re.findall(r"\]\(([^)\s]+)\)", without_code(path.read_text())):
        if re.match(r"https?://", link):
            continue
        name, _, anchor = link.partition("#")
        target = (path.parent / name).resolve() if name else path
        if not target.exists() or not target.is_relative_to(ROOT) or (anchor and anchor not in anchors(target.read_text())):
            out.append(link)
    return out


# --- the tests ---

def test_every_name_of_a_claim_has_a_block_and_every_block_names_a_claim_that_exists():
    for program, found in traced().items():
        named = [name for b in documented() if program_of(b) == program for name in ticked(b["Names in the code"])]
        assert len(named) == len(set(named)), f"{program}: a name stands in two blocks"
        assert not (missing := set(found["names"]) - set(named)), f"{program}: in the code, not in claims.md: {missing}"
        assert not (gone := set(named) - set(found["names"])), f"{program}: in claims.md, not in the code: {gone}"


def rows_and_others(text):
    """The programs that have a block, and those on the list of programs that are no checkers."""
    others = section(text, "Programs that look like a checker and are not one").splitlines()
    return {program_of(b) for b in blocks(text)}, {ticked(line)[0] for line in others if line.startswith("- ")}


def test_every_checker_has_a_block():
    rows, others = rows_and_others(CLAIMS.read_text())
    assert not rows & others
    assert not (missing := candidates() - rows - others), f"no block in claims.md: {missing}"
    assert not (gone := {x for x in rows | others if not (ROOT / x).is_file()}), f"in claims.md, but no such file: {gone}"
    assert not (idle := others - candidates()), f"does not look like a checker any more, take it off the list: {idle}"


@pytest.mark.parametrize("name", [
    "gaproute_bands/gap.py", "gaproute_bands/energy.py", "gaproute_bands/join.py", "second_checker/second_gap.py", "second_checker/second_energy.py"])
def test_a_missing_block_is_noticed(name):
    """Two of these had no block and older searches for checkers passed: gaproute_bands/gap.py returns its verdict from a function and
    says PROVED; second_gap.py assigns it to a variable (`verdict='PROVED'`) and prints the variable."""
    program = f"experiments/{name}"
    text = CLAIMS.read_text()
    block = next(part for part in re.split(r"^(?=### |## )", text, flags=re.M) if f"- **Program:** `{program}`" in part)
    rows, others = rows_and_others(text.replace(block, ""))
    assert candidates() - rows - others == {program}


def test_the_trusted_files_are_those_that_the_checker_runs():
    for b in documented():
        found, trusted = traced()[program_of(b)], set(ticked(b["Our files"]))
        loaded, search = set(ticked(b.get("Can be loaded, not trusted", ""))), set(ticked(b.get("Search, not trusted", "")))
        reached = set(found["at once"]) | set(found["later"])
        assert not (missing := set(found["at once"]) - trusted), f"{b['title']}: runs, but is not in the list of trusted files: {missing}"
        assert not (gone := (trusted | loaded) - reached), f"{b['title']}: listed, but the checker does not load it: {gone}"
        assert not (missing := reached - trusted - loaded), f"{b['title']}: loaded by a function, but in neither list: {missing}"
        assert not (both := trusted & (loaded | search)), f"{b['title']}: trusted and not trusted: {both}"
        assert not (used := search & reached), f"{b['title']}: a search program that the checker loads: {used}"
        assert not (gone := {x for x in search if not (ROOT / x).is_file()}), f"{b['title']}: no such file: {gone}"


def test_the_outside_packages_are_those_that_the_trusted_files_import():
    for b in documented():
        names = set()
        for path in ticked(b["Our files"]):
            for node in ast.walk(ast.parse((ROOT / path).read_bytes())):
                if isinstance(node, ast.Import):
                    names |= {x.name.split(".")[0] for x in node.names}
                elif isinstance(node, ast.ImportFrom) and not node.level:
                    names.add(node.module.split(".")[0])
        ours = {"chemcert"} | {Path(x).stem for x in ticked(b["Our files"]) + ticked(b.get("Can be loaded, not trusted", ""))}
        outside = {PACKAGES.get(x, x) for x in names - set(sys.stdlib_module_names) - ours}
        assert outside == set(ticked(b["Outside packages"])), b["title"]


def test_the_overview_has_one_line_per_block():
    text = CLAIMS.read_text()
    linked = re.findall(r"^\| \[[^]]+\]\(#([^)]+)\)", section(text, "Overview"), re.M)
    assert linked == [anchors(f"### {b['title']}").pop() for b in documented()]


@pytest.mark.parametrize("path", [CLAIMS, ROOT / "README.md"], ids=lambda p: p.name)
def test_links_and_anchors_exist(path):
    assert re.search(r"\]\(", path.read_text())
    assert broken_links(path) == []


def test_anchors_follow_the_rule_of_github():
    text = "# A `b`: c, d!\n```\n# not a heading\n```\n## 2.1 G → 0 rest\n## A b c d\n## [x y](z.md) (w)\n"
    assert anchors(text) == {"a-b-c-d", "21-g--0-rest", "a-b-c-d-1", "x-y-w"}


# --- the page and its parts ---

spec = importlib.util.spec_from_file_location("claims_page", ROOT / "tools" / "claims_page.py")
claims_page = importlib.util.module_from_spec(spec)
spec.loader.exec_module(claims_page)


def test_the_page_is_equal_to_its_parts():
    page = CLAIMS.read_bytes()
    assert not (wrong := claims_page.difference(claims_page.PARTS, page.decode())), wrong
    assert claims_page.assemble(claims_page.PARTS, page.decode()).encode() == page


@pytest.fixture
def copy(tmp_path):
    """A copy of the page, its parts and the program, to be changed."""
    (tmp_path / "tools").mkdir()
    shutil.copy(ROOT / "tools" / "claims_page.py", tmp_path / "tools")
    shutil.copytree(ROOT / "notes" / "claims", tmp_path / "notes" / "claims")
    shutil.copy(CLAIMS, tmp_path / "notes")
    shutil.copy(ROOT / ".gitattributes", tmp_path)
    return tmp_path


def run_page(copy, *arguments):
    run = subprocess.run([sys.executable, "-I", "tools/claims_page.py", *arguments], cwd=copy, capture_output=True, text=True)
    return run.returncode, run.stdout + run.stderr


def add_claim(copy, name, number=355, shared="", last=""):
    """A made-up claim, as an author would add it: three new files."""
    title, parts = f"Made-up claim {name}", copy / "notes" / "claims"
    (parts / "claims" / f"{name}.md").write_text(
        f"Number: {number}\n\n| [{title}](#made-up-claim-{name}) | interval | `{name}/check.py` |\n\n### {title}\n\n{shared}"
        f"- **Names in the code:** none; the program is the kind.\n- **Meaning:** That of {name}.\n- **Answer:** an interval, or UNKNOWN.\n"
        f"- **Program:** `experiments/{name}/check.py`\n- **Outside packages:** `python-flint`\n"
        f"- **Not printed:** {last or f'the lemma of {name}.'}\n")
    (parts / "exit-codes" / f"{name}.md").write_text(f"Number: {number}\n\n| `{name}/check.py` | proven | UNKNOWN | wrong usage | |\n")
    (parts / "not-checkers" / f"{name}.md").write_text(f"Number: {number}\n\n- `experiments/{name}/compare.py`: prints floats of {name}.\n")


CLAIM, EXIT, OTHER = "claims/ignition-delay-boxes.md", "exit-codes/band1.md", "not-checkers/chemcert-balance.md"


@pytest.mark.parametrize("name, change, message", [
    (CLAIM, lambda t: t.partition("\n\n")[2], "no number. Write"),
    (EXIT, lambda t: t.partition("\n\n")[2], "no number. Write"),
    (CLAIM, lambda t: re.sub("Number: .*", "Number: ten", t), '"Number: ten" has no number that we can read'),
    (OTHER, lambda t: re.sub("Number: .*", "Number: 1.5", t), '"Number: 1.5" has no number that we can read'),
    (CLAIM, lambda t: re.sub(r"\| \[.*\n\n", "", t), "no index row. Write"),
    (CLAIM, lambda t: t.partition("### ")[0], "needs one block. Write"),
    (CLAIM, lambda t: t + "\n### Another title\n", "needs one block. Write"),
    (EXIT, lambda t: t + "| `x.py` | | | | |\n", "has to be one line that begins like"),
    (OTHER, lambda t: t.replace("- `", "`"), "has to be one line that begins like")])
def test_a_wrong_part_is_named(copy, name, change, message):
    path = copy / "notes" / "claims" / name
    path.write_text(change(path.read_text()))
    for arguments in ([], ["--check"]):
        code, said = run_page(copy, *arguments)
        assert code == 1 and said.startswith(f"notes/claims/{name}: {message}"), said
    assert (copy / "notes" / "claims.md").read_bytes() == CLAIMS.read_bytes()


@pytest.mark.parametrize("folder, old, new, what", [
    ("claims", "### Made-up claim b", "### Made-up claim a", "### Made-up claim a"),
    ("claims", "| [Made-up claim b](#made-up-claim-b)", "| [Made-up claim a](#made-up-claim-a)", "| [Made-up claim a](#made-up-claim-a) |"),
    ("exit-codes", "`b/check.py`", "`a/check.py`", "| `a/check.py` |"),
    ("not-checkers", "b/compare.py", "a/compare.py", "- `experiments/a/compare.py`")])
def test_what_stands_twice_is_named(copy, folder, old, new, what):
    add_claim(copy, "a")
    add_claim(copy, "b")
    path = copy / "notes" / "claims" / folder / "b.md"
    path.write_text(path.read_text().replace(old, new))
    code, said = run_page(copy, "--check")
    assert code == 1 and said.startswith(f'notes/claims/{folder}/b.md: "{what}" stands in {folder}/a.md too'), said


def test_a_file_that_would_not_be_in_the_page_is_named(copy):
    folder = copy / "notes" / "claims"
    for name in ("new.md", "claims/new.txt", "claim/new.md"):
        (folder / name).parent.mkdir(exist_ok=True)
        (folder / name).write_text("Number: 10\n")
        code, said = run_page(copy, "--check")
        assert code == 1 and said.startswith(f"notes/claims/{name}: would not be in the page"), said
        (folder / name).unlink()
    (folder / "4-not-checkers.md").unlink()
    code, said = run_page(copy, "--check")
    assert code == 1 and said.startswith("notes/claims/4-not-checkers.md: this file is missing"), said


def test_a_page_that_differs_is_noticed_and_written_again(copy):
    page = copy / "notes" / "claims.md"
    good = page.read_bytes()
    row = next(line for line in good.splitlines() if line.startswith(b"| `band1`"))
    for bad, message in [
            (good.replace(row + b"\n", b""), f"{EXIT}: is not in the page"),
            (good + b"One more line.\n", f"line {good.count(b'\n') + 1} of the page is in no part: One more line."),
            (good.replace(row, row + b"\n" + row), "in another order or number: | `band1`"),
            (good[:-1], "is not in the page"), (good.replace(b"\n", b"\r\n"), "is in no part")]:
        assert bad != good
        page.write_bytes(bad)
        code, said = run_page(copy, "--check")
        assert code == 1 and message in said and said.endswith("and run tools/claims_page.py\n"), said
        assert page.read_bytes() == bad
        assert run_page(copy) == (0, "")
        assert page.read_bytes() == good
    assert run_page(copy, "--check")[0] == 0
    assert run_page(copy, "--chekc")[0] == 2


def test_parts_stand_in_the_order_of_their_numbers_and_equal_numbers_in_that_of_the_page(copy):
    add_claim(copy, "m")
    run_page(copy)
    add_claim(copy, "b")
    add_claim(copy, "z", number=354)
    add_claim(copy, "a", number=100000)
    run_page(copy)
    text = (copy / "notes" / "claims.md").read_text()
    for start in ("### Made-up claim ", r"\| \[Made-up claim ", r"\| `(?=./check)", r"- `experiments/(?=./compare)"):
        assert re.findall(rf"^{start}(\w)", text, re.M) == ["z", "m", "b", "a"]        # m was in the page before b
    assert run_page(copy, "--check")[0] == 0


# --- two branches, with git ---

def git(copy, *arguments, good=True):
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env |= {"GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1", "GIT_EDITOR": "true"}
    run = subprocess.run(["git", "-c", "user.name=test", "-c", "user.email=test@localhost", *arguments], cwd=copy, capture_output=True, text=True, env=env)
    assert not good or run.returncode == 0, run.stdout + run.stderr
    return run


def rebase(copy, one, two):
    """Two branches from one commit, each with a change of the parts and the page that follows from it. The second is put on the first."""
    git(copy, "init", "-q", "-b", "main")
    git(copy, "add", "-A")
    git(copy, "commit", "-q", "-m", "base")
    for name, change in (("one", one), ("two", two)):
        git(copy, "checkout", "-q", "-b", name, "main")
        change()
        assert run_page(copy) == (0, "")
        git(copy, "add", "-A")
        git(copy, "commit", "-q", "-m", name)
    return git(copy, "rebase", "one", good=False)


def test_two_branches_that_each_add_a_claim_need_no_hand(copy):
    run = rebase(copy, lambda: add_claim(copy, "b"), lambda: add_claim(copy, "a"))
    assert run.returncode == 0, run.stdout + run.stderr
    assert run_page(copy, "--check") == (0, "notes/claims.md is equal to its parts\n")
    page = copy / "notes" / "claims.md"
    merged = page.read_bytes()
    assert re.findall(rb"^### Made-up claim (\w)", merged, re.M) == [b"b", b"a"]
    assert run_page(copy) == (0, "") and page.read_bytes() == merged


@pytest.mark.parametrize("two", [{"shared": "Read by a model of another family.\n\n"}, {"last": "nothing."}, {"number": 354}], ids=["lines", "last line", "number"])
def test_a_page_that_git_mixed_up_is_noticed_and_written_again(copy, two):
    """The known cases in which union gives a wrong page without a conflict, see the head of tools/claims_page.py."""
    one = {k: v for k, v in two.items() if k != "number"}
    assert rebase(copy, lambda: add_claim(copy, "b", **one), lambda: add_claim(copy, "a", **two)).returncode == 0
    code, said = run_page(copy, "--check")
    assert code == 1 and said.endswith("and run tools/claims_page.py\n"), said
    assert run_page(copy) == (0, "")
    assert run_page(copy, "--check")[0] == 0


def change_row(copy, name, word):
    path = copy / "notes" / "claims" / name
    path.write_text(re.sub(r"^(\|[^|]+\| )", rf"\1{word}; ", path.read_text(), flags=re.M))


def test_two_branches_that_change_neighbouring_rows(copy):
    """Git reports no conflict, and the page has each of the two rows twice."""
    (_, _, first), (_, _, second) = claims_page.read_folder(copy / "notes" / "claims" / "exit-codes", CLAIMS.read_text())[:2]
    assert rebase(copy, lambda: change_row(copy, first, "word one"), lambda: change_row(copy, second, "word two")).returncode == 0
    page = (copy / "notes" / "claims.md").read_text()
    assert page.count("| word one; ") == page.count("| word two; ") == 1
    code, said = run_page(copy, "--check")
    assert code == 1 and len(re.findall(r"^line \d+ of the page is in no part: \| ", said, re.M)) == 2, said
    assert run_page(copy) == (0, "")
    assert run_page(copy, "--check")[0] == 0


def test_two_branches_that_change_the_same_row(copy):
    """The part has a conflict, as it should. The page has none and keeps both versions, so it has to be written again."""
    assert rebase(copy, lambda: change_row(copy, EXIT, "word one"), lambda: change_row(copy, EXIT, "word two")).returncode != 0
    assert git(copy, "diff", "--name-only", "--diff-filter=U").stdout.split() == [f"notes/claims/{EXIT}"]
    git(copy, "checkout", "--theirs", f"notes/claims/{EXIT}")
    git(copy, "add", "-A")
    git(copy, "rebase", "--continue")
    code, said = run_page(copy, "--check")
    assert code == 1 and re.search(r"^line \d+ of the page is in no part: \| `band1`.*word one", said, re.M) and "word two" not in said, said
    assert run_page(copy) == (0, "")
    assert run_page(copy, "--check")[0] == 0
