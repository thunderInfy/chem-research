"""python experiments/survey1/balance.py search|check KEY [KEY ...]

search: run `python -m chemcert.balance` on 500-2000 K with F = 2; certificates and reports go to out/survey1/.
check: run the separate checker on them and add a summary to experiments/survey1/results/balance.json.

Meant for mechanisms with explicit reverse rates: llnl-h2, dlr, heptane, isooctane, creck."""
import json
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import MECHANISMS, OUT, options, paths  # noqa: E402

from chemcert.balance_check import check_file  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results" / "balance.json"


def run_search(key):
    OUT.mkdir(parents=True, exist_ok=True)
    flags = ["--duplicates", options(key)["duplicates"]] if "duplicates" in options(key) else []
    flags += ["--repair-columns"] if options(key).get("repair_columns") else []
    command = [sys.executable, "-m", "chemcert.balance", *paths(key)[:2], "--range", 500, 2000, "--factor", 2,
               "--top", 10, *flags, "--out", OUT / f"{key}-balance.json"]
    with open(OUT / f"{key}-balance.txt", "w", encoding="utf-8") as report:
        subprocess.run(list(map(str, command)), stdout=report, check=True)


def run_check(key):
    path = OUT / f"{key}-balance.json"
    accepted, problems, problem = check_file(path, *paths(key)[:2])
    certificates = json.loads(path.read_text(encoding="utf-8"))
    if problems or len(accepted) != len(certificates):
        raise SystemExit(f"{key}: {problems}")
    whole_range, per_t = {}, {}
    for c in certificates:
        if "T" in c:
            per_t.setdefault(c["claim"], Counter())[c["verdict"]] += 1
        else:
            size = [float(Fraction(c[end])) for end in ("lower", "upper")]
            whole_range[c["claim"]] = {"verdict": c["verdict"], "size": size}
    lines = len(problem.mechanism.reactions)
    return {"range": certificates[0]["range"], "factor": certificates[0]["factor"], "certificates": len(accepted),
            "lines": lines, "lines tested": lines - len(problem.excluded), "entries": len(problem.entries),
            "excluded": Counter(reason for *_, reason in problem.excluded), "whole range": whole_range,
            "verdicts at the listed T": per_t}


if __name__ == "__main__":
    for mechanism_key in sys.argv[2:]:
        if sys.argv[1] == "search":
            run_search(mechanism_key)
            continue
        summary = run_check(mechanism_key)
        known = json.loads(RESULTS.read_text(encoding="utf-8")) if RESULTS.exists() else {}
        known[mechanism_key] = summary
        ordered = {k: known[k] for k in MECHANISMS if k in known}
        RESULTS.write_text(json.dumps(ordered, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"{mechanism_key}: every balance certificate accepted", flush=True)
