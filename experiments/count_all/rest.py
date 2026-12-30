"""uv run python experiments/count_all/rest.py

The count on the iso-octane entries whose equation is not tested in n-heptane (README.md, "Added later"). It uses the program and the
options of run.py, with the shared entries left out by --leave-out, and writes to the same places."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run  # noqa: E402
from overlap import keys, lines_of, problem  # noqa: E402

REST = "isooctane-rest-1000"
SHARED, LEFT = 1270, 1793  # entries, as in the rule
LIMIT = 25 * 60  # seconds of wall time


def shared_lines(small, large):
    """The lines of all tested entries of `large` whose equation is also that of a tested entry of `small`, as overlap() compares them."""
    known = set(keys(small)[0])
    shared = [entry for entry, equation in zip(large.entries, keys(large)[0]) if equation in known]
    if (len(shared), len(large.entries) - len(shared)) != (SHARED, LEFT):
        raise SystemExit(f"{len(shared)} entries are shared, which is not the number in README.md")
    return sorted(line for entry in shared for line in lines_of(entry))


def add():
    """Put this run into run.RUNS."""
    run.RUNS[REST] = "isooctane", (1000,), shared_lines(problem("heptane"), problem("isooctane"))


def main():
    record = run.OUT / "runs.json"
    done = json.loads(record.read_text(encoding="utf-8")) if record.exists() else {}
    if REST in done:
        raise SystemExit(f"{REST} was run before: {done[REST]}")
    run.OUT.mkdir(parents=True, exist_ok=True)
    add()
    print(f"{REST}: starts, {LIMIT} s left", flush=True)
    done[REST] = run.run(REST, LIMIT)
    record.write_text(json.dumps(done, indent=1) + "\n", encoding="utf-8")
    print(f"{REST}: {done[REST]}", flush=True)


if __name__ == "__main__":
    main()
