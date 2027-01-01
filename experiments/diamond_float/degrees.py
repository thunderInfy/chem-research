"""The part of R that comes from the polynomial degrees, inside the span of the r columns: a quick scan, in floats. No enclosure.

    uv run python experiments/diamond_float/degrees.py LABEL K TOP STEPS POINTS R DEGREES      DEGREES: 8-6-4,10-8-6,..

With H_r(k) = U* H(k) U and the interpolated frame C(k), D = < || H_r C - C M ||^2 >, M = C* H_r C. That needs r x r matrices only. The full R
is close to D plus the R of the exact frames of the same columns; diamond.py R computes it without this shortcut for the shapes that matter.
POINTS: Gauss points per axis.
"""
import sys
import time

import numpy as np

from diamond import fl, frame, scf


def scan(f, r, shapes, points):
    """For every shape D, q and the lowest and highest eigenvalue of M."""
    (x, weight), H = fl.gauss(points), None
    for degrees in shapes:
        R, q, total, low, top, begin = 0.0, 0.0, 0.0, np.inf, -np.inf, time.process_time()
        rows = list(f.frames(r, degrees, x))
        if H is None:                                                         # the points are those of every shape
            H = [np.stack([f.reduced(y, r) for y in k]) for k, _, _ in rows]
        for (_, density, C), h in zip(rows, H):
            C, t = np.asarray(C), weight * density
            HC = h @ C
            M = C.transpose(0, 2, 1) @ HC
            M = (M + M.transpose(0, 2, 1)) / 2
            e = np.linalg.eigvalsh(M)
            R += (t * ((HC - C @ M)**2).sum((1, 2))).sum()
            q += (t * ((C.transpose(0, 2, 1) @ C - np.eye(C.shape[2]))**2).sum((1, 2))).sum()
            total, low, top = total + t.sum(), min(low, e.min()), max(top, e.max())
        yield {"R of the degrees": R / total, "q": q / total, "bottom": low, "top": top, "CPU s": round(time.process_time() - begin, 1)}


def main(words):
    label, K, top, steps, points, r, shapes = words
    f, shapes = frame.Columns(label, float(K), int(top), int(steps)), shapes.split(",")
    for d, row in zip(shapes, scan(f, int(r), [tuple(map(int, d.split("-"))) for d in shapes], int(points))):
        scf.save("degrees", f"{label}, K = {K}, r = {r}, {d}, {points} points", row)


if __name__ == "__main__":
    main(sys.argv[1:])
