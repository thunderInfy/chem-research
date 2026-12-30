"""Writes the certificates for h2_depth_check.py: one per distance, for h2_check.py (R <= 6) or h2plus_check.py (R >= 7). Not trusted.

    uv run python experiments/h2_depth/find.py OUT [R ...]      (all distances if none is given; existing files are skipped)

The float fit of scan.py is rounded to 15 decimals. Three processes, one per distance; prints the CPU time of each.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")       # before numpy is loaded
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twoel"))
import cost
import scan
from h2plus_find import text

DENOMINATOR = 10**15
FULL, WEAK = "6", "7:2"                                                 # sizes of scan.py: 138 and 186 functions
PAIRS = {"9/10": (FULL, "1"), "6/5": (FULL, "1"), "13/10": (FULL, "1"), "27/20": (FULL, "1"), "7/5": (FULL, "1"), "29/20": (FULL, "1"),
         "11/8": (FULL, "1"), "57/40": (FULL, "1"), "3/2": (FULL, "1"),  # added later, to narrow the chords near the minimum
         "8/5": (FULL, "1"), "2": (FULL, "1"), "3": (WEAK, "9/10"), "4": (WEAK, "11/20"), "5": (WEAK, "7/25"), "6": (WEAK, "7/50")}
IONS = {"7": (11, 5), "10": (11, 5), "16": (5, 14), "24": (5, 14)}      # powers of x and of y^2


def ion(R, M=11, K=5):
    levels = [{"exponent": str(a), "terms": [[i, j, int(c)] for (i, j), c in p.items()]} for p, a in cost.ion_vectors(Fraction(R), M, K)]
    return {"format": "h2plus-1", "R": R, "even": levels[0], "odd": levels[1]}


def pair(R, size, s):
    terms, best = scan.main(float(Fraction(R)), size, [float(Fraction(s))])
    a, c = best[float(Fraction(s))]
    rows = [[*map(int, t), round(x / max(abs(c)) * DENOMINATOR)] for t, x in zip(terms, c, strict=True)]
    head = {"format": "h2-2", "R": R, "s": s, "exponent": str(Fraction(a).limit_denominator(1000)), "denominator": DENOMINATOR}
    lines = ",\n".join("  " + json.dumps(row) for row in rows)
    return json.dumps(head)[:-1] + ',\n "terms": [\n' + lines + '\n ],\n "h2plus": ' + json.dumps(ion(R)) + "}\n"


def name(R):
    return ("h2" if R in PAIRS else "h2plus") + f"-depth-R{float(Fraction(R)):g}.json"


def work(R, out):
    start = time.process_time()
    data = pair(R, *PAIRS[R]) if R in PAIRS else text(ion(R, *IONS[R]))
    part = out / (name(R) + ".part")
    part.write_text(data)
    part.rename(out / name(R))                                          # a run that is stopped leaves no half certificate
    return time.process_time() - start


def main(out, *distances):
    out = Path(out)
    todo = [R for R in distances or (*PAIRS, *IONS) if not (out / name(R)).exists()]
    total = 0
    with ProcessPoolExecutor(3, max_tasks_per_child=1) as pool:
        jobs = {pool.submit(work, R, out): R for R in todo}
        for job in as_completed(jobs):
            total += job.result()
            print(f"R = {jobs[job]}: {name(jobs[job])}, CPU {job.result():.1f} s", flush=True)
    print(f"{len(todo)} certificates, CPU {total:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
