"""Collect the runs in out/ignition1/ into results.csv, and print what the note says about them.

    uv run experiments/ignition1/table.py"""
import csv
import json
import sys
from pathlib import Path

import run

HERE = Path(__file__).resolve().parent
RUNS, RESULTS = HERE.parents[1] / "out" / "ignition1", HERE / "results.csv"
COLUMNS = ["variant", "T", "atm", "label", "delay", "delay_oh", "delay_400", "first_stage", "T_after_first",
           "element_drift", "energy_drift", "steps"]


def percent(value, reference):
    return 100 * (value / reference - 1)


def main():
    runs = [json.loads(p.read_text()) for p in sorted(RUNS.glob("*.json"))]
    delays = [r for r in runs if r["label"] != "end"]
    named = sorted((r for r in delays if ":" not in r["variant"]),
                   key=lambda r: (r["label"], r["variant"], r["atm"], r["T"]))
    with RESULTS.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows([f"{r[c]:.7g}" if isinstance(r[c], float) else r[c] for c in COLUMNS] for r in named)
    of = {(r["variant"], r["T"], r["atm"], r["label"]): r for r in delays}
    plain = [key for key in of if key[3] == "" and ":" not in key[0]]
    names = sorted({v for v, *_ in plain} - {"A"})
    print(f"{len(named)} runs; largest relative change of an element {max(r['element_drift'] for r in delays):.1e}, "
          f"of the internal energy {max(r['energy_drift'] for r in delays):.1e} RT\n")

    print("change of the delay against A in %, by definition: min (at T/K, atm), max (at T/K, atm)")
    for name in names:
        for what in ("delay", "delay_oh", "delay_400", "first_stage"):
            found = [(percent(of[name, t, p, ""][what], of["A", t, p, ""][what]), t, p) for v, t, p, _ in plain
                     if v == name and of[v, t, p, ""][what] and of["A", t, p, ""][what]]
            low, high = min(found), max(found)
            print(f"  {name:4} {what:11} {low[0]:+7.2f} ({low[1]:g}, {low[2]:g})   {high[0]:+7.2f} ({high[1]:g}, "
                  f"{high[2]:g})   of {len(found)}; above 5 % in size at {sum(abs(x[0]) > 5 for x in found)}")

    for p in sorted({key[2] for key in plain}):
        print(f"\n{p:g} atm\nT/K | A: delay/ms | first stage/ms | " + " | ".join(f"{n}/%" for n in names))
        for t in sorted({key[1] for key in plain}):
            a = of["A", t, p, ""]
            first = f"{1e3 * a['first_stage']:.4g}" if a["first_stage"] else "-"
            print(f"{t:g} | {1e3 * a['delay']:.4g} | {first} | "
                  + " | ".join(f"{percent(of[n, t, p, '']['delay'], a['delay']):+.2f}" for n in names))

    print("\nchange in % against the same run with the default tolerances and solver: delay, first stage")
    for (v, t, p, label), r in sorted(of.items()):
        if label:
            base = of[v, t, p, ""]
            first = f"{percent(r['first_stage'], base['first_stage']):+.4f}" if r["first_stage"] else "-"
            print(f"  {label} {v} {t:g} K {p:g} atm: {percent(r['delay'], base['delay']):+.4f}  {first}")

    print("\nB10 (B10f if the name has an f) restricted to (swap) or without (keep) some entries: change of the delay "
          "against A in %, and that of B10 (B10f)")
    for name in sorted({key[0] for key in of if ":" in key[0]}):
        found = [(percent(r["delay"], of["A", t, p, ""]["delay"]), t, p) for (v, t, p, label), r in of.items()
                 if v == name and not label]
        whole, high = "B10f" if name.split(":")[0].endswith("f") else "B10", max(found, key=lambda x: abs(x[0]))
        print(f"  {name}: largest {high[0]:+.2f} ({high[1]:g} K, {high[2]:g} atm) of {len(found)}, above 5 % in size at "
              f"{sum(abs(x[0]) > 5 for x in found)}")
        for change, t, p in found:
            if (t, p) in run.RANKED:
                b10 = percent(of[whole, t, p, ""]["delay"], of["A", t, p, ""]["delay"])
                print(f"    {t:g} K {p:g} atm: {change:+.2f}, {whole} {b10:+.2f}")

    print("\nend states against the equilibrium at the same U, V and elements")
    for r in runs:
        if r["label"] == "end":
            ratios = ", ".join(f"{n} {x:.4g}" for n, x in r["ratios"].items())
            print(f"  {r['variant']} {r['T']:g} K {r['atm']:g} atm: T - T_eq = {r['T_end'] - r['T_equilibrium']:+.3f} K at "
                  f"{r['end'] if 'end' in r else 100:g} s, half the sum of |x - x_eq| {r['distance']:.2e}; x/x_eq: {ratios}")


if __name__ == "__main__":
    sys.exit(main())
