"""Lemma 7 of notes/gap-route-general.md for diamond in reduced Hartree-Fock (no exchange, no correlation), in floats with all its terms: the
coupling E to Q, b, r, one T per cell and the loss (1 + C2/2) L with C2 = 1.8, a float. Nothing here is an enclosure.

    uv run python experiments/diamond_float/mesh.py LABEL M P J SHARE ETAS [ball|note]

LABEL: a run of diamond.py whose band edges are in results.json (diamond.py edges). M: the mesh. P, J: the block and the waves that carry T, in
Ry. SHARE: beta' = top + SHARE (next - top), with the refined edges and not those of the k-grid. ETAS: 0.5,0.7,..: tried in turn on every
cell until one holds. The matrix W is that of ../argon_float/lemma7.py. What differs: every cell tries its own eta and three choices of T
(the lowest vectors of W at the centre, of the mean of W over the vertices, and at the vertex where the next level is lowest), because the
lowest empty level of diamond lies on the line from Gamma to X and not at Gamma. A beta' above that level shows as a negative margin.
"""
import json
import sys
import time

import numpy as np

from diamond import lemma7, scf

LOSS = {"note": lambda x: 3 / 8 * lemma7.longest(x), "ball": lambda x: lemma7.longest(x) / 4}


def lowest(W, count):
    return lemma7.sl_eigh(W, subset_by_index=[0, count - 1])


def one_cell(c, b, cell, beta, loss, P, J, etas):
    """The best margin of the cell over etas and T; stops at the first that holds."""
    n, x, j, X_Q = lemma7.cell_waves(c, cell, P, J)
    best = {"waves": len(n), "J": j, "X_Q": X_Q, "margin": None}
    for eta in etas:
        at = [lemma7.form(c, b, n, j, x, k, X_Q, beta + loss, eta) for k in (*cell, cell.mean(0))]
        level, r = min(y[1] for y in at), max(y[3] for y in at)
        if any(y[0] is None for y in at):
            best.setdefault("c", level)
            continue
        *W, centre = (y[0] for y in at)
        weak = min(W, key=lambda w: lowest(w, c.N + 1)[0][-1])
        for kind, form in (("centre", centre), ("mean", sum(W) / len(W)), ("vertex", weak)):
            T = np.round(lowest(form, c.N)[1], 6)
            margin = min(lowest(w + lemma7.HEIGHT * T @ T.T, 1)[0][0] for w in W)
            if best["margin"] is None or margin > best["margin"]:
                best |= {"margin": margin, "eta": eta, "T": kind, "c": level, "r": r, "a": min(y[2] for y in at)}
        if best["margin"] > 0:
            break
    return best


def main(words):
    label, m, P, J, share, etas, *kind = words
    m, P, J, share, kind, begin = int(m), float(P), float(J), float(share), (kind or ["ball"])[0], time.process_time()
    edge = json.loads(scf.RESULTS.read_text())["edges"][label]
    c, top, gap = scf.load(label, False), edge["top"], edge["indirect gap"]
    beta, b, cells = top + share * gap, lemma7.Block(c, c.Q, P**0.5 + 2.5), scf.mesh_points(c, m)[0]
    if kind == "ball" and max(np.linalg.norm(x - lemma7.middle(x), axis=1).max()**2 - lemma7.longest(x) / 4 for x in cells) > 1e-9:
        raise ValueError("the ball on the longest edge does not contain the cell")
    L = max(map(LOSS[kind], cells))
    loss, rows = (1 + lemma7.C2 / 2) * L, []
    print(json.dumps({"cells": len(cells), "L": L, "loss": loss, "beta'": beta, "b": b.b}), flush=True)
    for i, cell in enumerate(cells):
        rows.append(one_cell(c, b, cell, beta, loss, P, J, list(map(float, etas.split(",")))))
        print(json.dumps({"cell": i} | rows[-1], default=float), flush=True)
    done = [x for x in rows if x["margin"] is not None]
    out = {"cells": len(cells), "mesh points": len(scf.mesh_points(c, m)[1]), "L": L, "loss": loss, "beta'": beta, "gap": gap, "b": b.b,
           "holds": len(done) == len(rows) and all(x["margin"] > 0 for x in done), "cells not decided": len(rows) - len(done),
           "cells that fail": sum(x["margin"] <= 0 for x in done), "smallest c": min(x["c"] for x in rows), "largest block": max(x["waves"] for x in rows)}
    if done:
        worst = min(done, key=lambda x: x["margin"])
        out |= {"smallest margin": worst["margin"], "eta there": worst["eta"], "T there": worst["T"], "largest r": max(x["r"] for x in done),
                "smallest a": min(x["a"] for x in done), "largest J": max(x["J"] for x in done),
                "kinds of T": {k: sum(x["T"] == k for x in done) for k in ("centre", "mean", "vertex")}}
    scf.save("lemma7", f"{label}, m = {m}, block {P:g} Ry, J {J:g} Ry, share {share:g}, loss {kind}", out | {"CPU s": round(time.process_time() - begin)})


if __name__ == "__main__":
    main(sys.argv[1:])
