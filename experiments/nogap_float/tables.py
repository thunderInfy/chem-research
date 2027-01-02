"""The tables of notes/no-gap-route.md, section 6, from results/*.json. Prints markdown.

    python3 experiments/nogap_float/tables.py
"""
import json
from pathlib import Path

RESULTS = Path(__file__).parent / "results"
CASES = [("Si", "si-12-8", 12), ("Si", "si-24-8", 24), ("Na", "na-10-16", 10), ("Na", "na-20-16", 20)]


def load(name):
    path = RESULTS / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else []


def sci(x):
    return f"{x:.1e}" if abs(x) < 0.01 else f"{x:.4f}"


def cells():
    yield "| | cutoff, Ry | L | orbits | ν | grid | density | n̄ | below | above | lower end | upper end | width |"
    yield "|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    for name, key, cut in CASES:
        for x in load(f"cells-{key}"):
            below = min(x["loss below"], x["loss below, primal"])
            yield (f"| {name} | {cut} | {x['L']} | {x['orbits']} | {x['nu']:.5f} | {x['grid']:.6f} | {x['density term']:.1e} | {x['count']:.3f} | "
                   f"{below:.5f} | {x['loss above']:.5f} | {x['lower']:.5f} | {x['upper']:.5f} | {x['upper'] - x['lower']:.5f} |")


def frames():
    yield "| | cutoff, Ry | L | points per cell | columns | smallest c₀ | Fermi cells | A up | B up | C up | D up | D low | E up | E low |"
    yield "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    for name, key, cut in CASES:
        rows = [x for suffix in ("", "-q4", "-q6") for x in load(f"frames-{key}{suffix}")]
        for x in sorted(rows, key=lambda x: (x["L"], x["points"])):
            values = [v for k, v in x.items() if k[:2] in ("A ", "B ", "C ", "D ", "E ")]
            yield (f"| {name} | {cut} | {x['L']} | {x['points']} | {x['columns'][0]}–{x['columns'][1]} | {x['smallest c']:.2f} | "
                   f"{x['parts']['Fermi share']:.2f} | " + " | ".join(map(sci, values)) + " |")


if __name__ == "__main__":
    print("\n".join(cells()), "\n")
    print("\n".join(frames()))
