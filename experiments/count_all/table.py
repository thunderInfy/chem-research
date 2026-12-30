"""python experiments/count_all/table.py [--write]

The tables of notes/count-survey.md, made from results.json. Prints the note with its tables filled in; --write changes the note."""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NOTE = HERE.parents[1] / "notes" / "count-survey.md"
NAMES = {"llnl-h2": "LLNL hydrogen (earlier note)", "dlr": "DLR C1-C4", "creck": "CRECK C1-C16", "heptane": "LLNL n-heptane 3.1 (earlier note)",
         "isooctane": "LLNL iso-octane 3"}
MODES = "as printed", "within digits"
FACTORS = 2, 10, 1000


def interval(bounds):
    return "did not end" if bounds is None else f"[{bounds[0]}, {bounds[1]}]"


def share(bounds, entries):
    if bounds is None:
        return "-"
    low, high = (f"{100 * n / entries:.1f}" for n in bounds)
    return (f"{low} %" if low == high else f"{low} to {high} %") + f" of {entries}"


def markdown(head, rows):
    return "\n".join("| " + " | ".join(map(str, row)) + " |" for row in [head, ["---"] * len(head), *rows]) + "\n"


def tables(results):
    mechanisms, without, runs = results["mechanisms"], results["heptane_without"], results["runs"]
    shared = {"isooctane": f" ({results['overlap']['same_equation_and_parameters']} of them also in n-heptane)"}
    result = [[NAMES[key], f"{(m := mechanisms[key])['entries']}{shared.get(key, '')}", m["lines"] - m["lines_tested"],
               *(interval(m["bounds"][MODES[0]][f"1000 {F}"]) for F in FACTORS), share(m["bounds"][MODES[0]]["1000 2"], m["entries"])]
              for key in NAMES]
    everything = [[NAMES[key], T, *(interval(mechanisms[key]["bounds"][mode][f"{T} {F}"]) for mode in MODES for F in FACTORS)]
                  for key in NAMES for T in (500, 1000, 1500, 2000)]
    not_tested = [[NAMES[key], m["lines"], m["lines_tested"], m["entries"],
                   "; ".join(f"{count} {reason.split(': its')[0]}" for reason, count in m["not_tested"].items())]
                  for key in NAMES for m in [mechanisms[key]]]
    left = [[F, mode, interval(without["bounds"][mode][f"1000 {F}"]), without["lower_by_subtraction"][mode][f"1000 {F}"]]
            for F in FACTORS for mode in MODES]
    rest, before, full = results["isooctane_rest"], mechanisms["heptane"]["bounds"], mechanisms["isooctane"]["bounds"]
    both = [[F, mode, interval(rest["bounds"][mode][case]), interval(before[mode][case]), rest["lower_with_heptane"][mode].get(case, "-"),
             interval(full[mode][case])] for F in FACTORS for case in [f"1000 {F}"] for mode in MODES]
    cost = [[name, r["end"], *(r.get(k, "-") for k in ("wall_s", "cpu_s", "memory_MB", "check_s", "certificates_MB"))]
            for name, r in runs.items()]
    return {
        "result": markdown(["Mechanism", "tested entries", "lines not tested", "F = 2", "F = 10", "F = 1000", "N / tested, F = 2"], result),
        "all": markdown(["Mechanism", "T/K", *(f"{mode}, F = {F}" for mode in MODES for F in FACTORS)], everything),
        "not tested": markdown(["Mechanism", "lines", "lines tested", "as entries", "not tested, and why"], not_tested),
        "without": markdown(["F", "mode", "direct bounds", "lower bound by subtraction"], left),
        "rest": markdown(["F", "mode", f"the {rest['entries']} entries", f"n-heptane, {mechanisms['heptane']['entries']} entries",
                          "at least, both together", f"all {mechanisms['isooctane']['entries']} entries of iso-octane"], both),
        "cost": markdown(["run", "end", "wall/s", "CPU/s", "memory/MB", "check/s", "certificates/MB"], cost)}


def filled(text):
    for name, table in tables(json.loads((HERE / "results.json").read_text(encoding="utf-8"))).items():
        text, count = re.subn(rf"(<!-- table {re.escape(name)} -->\n).*?(<!-- end -->)", lambda m: m[1] + table + m[2], text, flags=re.S)
        if count != 1:
            raise SystemExit(f"the note has {count} places for the table {name}")
    return text


if __name__ == "__main__":
    text = filled(NOTE.read_text(encoding="utf-8"))
    if "--write" in sys.argv[1:]:
        NOTE.write_text(text, encoding="utf-8")
    else:
        print(text, end="")
