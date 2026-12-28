"""Draw delay.png from results.csv: the delay against 1000/T, and below it the change against A.

    uv run experiments/ignition1/plot.py"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
STYLE = {"A": ("#0b0b0b", "-", "A: as published"),
         "B10": ("#257de0", "-", "B10: entries off by > 10, kr replaced"),
         "B10f": ("#257de0", "--", "B10f: the same entries, kf replaced"),
         "C": ("#f47230", "-", "C: control, entries within 2, kr replaced"),
         "Cf": ("#f47230", "--", "Cf: the same entries, kf replaced")}


def main():
    delay = {}
    for row in csv.DictReader((HERE / "results.csv").open()):
        if not row["label"]:
            delay[row["variant"], float(row["atm"]), float(row["T"])] = float(row["delay"])
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                         "axes.spines.right": False})
    figure, axes = plt.subplots(2, 2, figsize=(9, 6.4), sharex=True, sharey="row", height_ratios=[1.5, 1],
                                layout="constrained")
    for column, p in enumerate((13.5, 41.0)):
        top, below = axes[:, column]
        temperatures = sorted({t for _, q, t in delay if q == p})
        x = [1000 / t for t in temperatures]
        for name, (colour, dash, label) in STYLE.items():
            values = [delay[name, p, t] for t in temperatures]
            top.semilogy(x, [1e3 * v for v in values], dash, color=colour, lw=1.6, label=label)
            changes = [100 * (v / delay["A", p, t] - 1) for v, t in zip(values, temperatures)]
            below.plot(x, changes, dash, color=colour, lw=1.2 if name == "A" else 1.8)
        top.set_title(f"{p:g} atm", loc="left")
        below.set_xlabel("1000 K / T")
        for ax in (top, below):
            ax.grid(color=GRID, lw=0.6)
            ax.set_axisbelow(True)
        above = top.secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
        above.set_xticks([1000 / t for t in (700, 800, 900, 1000, 1200)], ["700 K", "800", "900", "1000", "1200"])
        above.spines["top"].set_visible(False)
    axes[0, 0].set_ylabel("ignition delay / ms")
    axes[1, 0].set_ylabel("change against A / %")
    figure.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False)
    figure.savefig(HERE / "delay.png", dpi=150, metadata={"Software": None})


if __name__ == "__main__":
    main()
