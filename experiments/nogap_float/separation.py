"""Where c0 of Lemma 4 is small or not positive (`c0 Lemma 4` is null if M reaches the level m + 1): compare it with the smallest
eigenvalue on the complement of Y, minus nu (the best c0 of Lemma 3), and the loss of the lower end with either. First-order windows, 4^3 points per cell. Floats.

    uv run experiments/nogap_float/separation.py NAME ECUT M L [LIMIT]      points with c0 < LIMIT (0.1) by Lemma 4, one line each
"""
import json
import sys

import nogap
import numpy as np
import scipy.linalg as sl


def main(name, ecut, M, L, limit=0.1):
    ecut, M, L, limit = float(ecut), int(M), int(L), float(limit)
    key = f"{name}-{ecut:g}-{M}"
    c, nu = nogap.ground(name, ecut, M), nogap.load(f"cells-{key}")[-1]["nu"]
    ks, sizes = nogap.base.grid(c.ops, (L,) * 3)
    fraction, shift = nogap.cell_points(c.B / L, 4)
    out = []
    for k, size in zip(ks, sizes):
        n, e, U = nogap.solve(c, k)
        m = nogap.choose(e, max(int((e < nu).sum()), 1), nu)
        D = nogap.first_order(c, n, k, e, U, m)
        V = c.W.ravel()[c.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
        for x, y in zip(fraction / L, shift):
            H = nogap.hamiltonian(c, n, np.array(k) + x, V)
            low = sl.eigvalsh(H, subset_by_index=[0, m])
            Y = np.linalg.qr(U[:, :m] + np.tensordot(y, D, 1))[0]
            _, b, _, bound = nogap.window(H, Y, nu, low[m])
            if bound is None or bound < limit:
                _, best, true, _ = nogap.window(H, Y, nu)
                exact = nogap.negative(low, nu)
                out.append({"k": list(map(float, k)), "weight": size / sizes.sum() / len(shift), "m": m, "level m - nu": low[m - 1] - nu,
                            "level m+1 - nu": low[m] - nu, "c0 Lemma 4": bound, "c0 complement": true,
                            "low Lemma 4": 2 * (b - exact) if bound is not None and bound > 0 else None, "low complement": 2 * (best - exact)})
                print(json.dumps(out[-1], default=float), flush=True)
    nogap.save(f"separation-{key}-{L}", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
