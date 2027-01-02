"""Tables of the saved records, and where the width of the occupied levels comes from. Floats; nothing here is part of a proof.

    uv run python experiments/nogap_sodium/losses.py            the tables of notes/no-gap-sodium.md from results/
    uv run python experiments/nogap_sodium/losses.py --split 8  the split of the level width at L = 8, each point computed again"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import certificate as cert  # noqa: E402
import sodium as s  # noqa: E402


def tables():
    rows = [json.loads(p.read_text()) for p in sorted((HERE / "results").glob("L*.json"), key=lambda p: int(p.stem[1:]))]
    print("| L | orbits | lower | upper | width, mRy | lower end by Theorem 1 | lower end by Lemma 3 | CPU, s |\n|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['L']} | {r['orbits']} | {s.math.floor(r['lower'] * 1e7) / 1e7:.7f} | {s.math.ceil(r['upper'] * 1e7) / 1e7:.7f} | {1e3 * r['width']:.3f} "
              f"| {r['below']['Theorem 1']['lower']:.7f} | {r['window']['lower']:.7f} | {r['cpu']:.0f} |")
    print("\n| L | nu | count | grid, lower end | cells, lower end | grid, upper end | cells, upper end | density | levels | largest R*R/c0 |\n"
          "|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        t, u = r["below"][r["theorem"]], r["above"]
        print(f"| {r['L']} | {t['nu']:.5f} | {t['count']:.4f} | {t['grid']:.7f} | {t['cells']:.7f} | {u['grid']:.7f} | {u['cells']:.7f} "
              f"| {u['density']:.1e} | {r['levels']:.1e} | {r['window']['largest']:.1e} |")


def split(L):
    """2 <sum f (up - low)> in three parts: the matrix F against H on the block, the vectors of F in H, and the rest (rounding, SLACK, tau)."""
    r = json.loads((HERE / "results" / f"L{L}.json").read_text())
    na = s.Sodium(s.read_sigma(HERE / "sigma.json"), r["cut"], Fr(r["eta"]), Fr(r["C2"]))
    points = [(p, p["size"]) for p in r["points"]]
    share, parts = cert.fill(points, L), [0.0, 0.0, 0.0]
    for j, (p, n) in enumerate(points):
        mine = [(i, 2 * float(f) * n / L**3) for (k, i), f in share.items() if k == j]
        if not mine:
            continue
        x = na.matrices(tuple(p["K"]), L)
        m = len(p["low"])
        H, F = ((X.M + X.M.T) / 2 for X in (x["H"], x["F"]))
        e, (a, Y) = s.eigh(H, eigvals_only=True, subset_by_index=[0, m - 1]), s.eigh(F, subset_by_index=[0, m - 1])
        b = ((H @ Y) * Y).sum(0)
        for i, w in mine:
            parts[0] += w * (e[i] - a[i])
            parts[1] += w * (b[i] - e[i])
            parts[2] += w * (p["up"][i] - p["low"][i] - b[i] + a[i])
    print(f"L = {L}: F against H {parts[0]:.2e}, vectors {parts[1]:.2e}, rounding {parts[2]:.2e}; together {sum(parts):.2e}, saved {r['levels']:.2e}")


if __name__ == "__main__":
    split(int(sys.argv[2])) if sys.argv[1:2] == ["--split"] else tables()
