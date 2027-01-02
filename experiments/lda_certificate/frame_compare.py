"""frame_make.py against ../lda_modified_gap/study.py (dense matrices): same crystal, same potential, same energy and level. Floats, Ry.

    frame_compare.py ECUT MESH      plane waves |G+k|^2 <= ECUT Ry, MESH^3 k-points"""

import json
import sys

import frame_make as fm
import numpy as np
import residual

study = residual.study


def compare(ecut, m):
    c = study.crystal("he-fcc", ecut, m).scf_dense(m, tol=1e-15)                     # its own default stops at 1e-10
    assert np.allclose(c.B @ c.B.T, fm.KAPPA * fm.METRIC, rtol=1e-9) and abs(c.omega - fm.OMEGA) < 1e-9, "another lattice"
    # the local potential of study.py: W without density
    rho, c.rho = c.rho, np.zeros_like(c.rho)
    bare = c.W
    c.rho = rho
    box = fm.Box(c.rho_cut, c.shape[0])                                      # its grid and its cutoff of the density
    there = bare.ravel()[c.index(box.g)]
    potential = float(np.abs(there - box.v)[1:].max())
    # energy and levels of study.py by its own matrices; Omega rho_G is its rho
    W, one, levels = c.W, 0.0, []
    weight = c.sizes / c.sizes.sum()
    for a, k in zip(weight, c.ks, strict=True):
        n, T, H = c.hamiltonian(k, W)
        e, U = np.linalg.eigh(H)
        levels.append(e[0])
        one += 2 * a * (e[0] - U[:, 0] @ c.matrix(W - bare, n) @ U[:, 0])
    r = c.rho_real()
    energy = one + c.dual2(c.rho) / 2 - study.CX * c.omega * float((r ** (4 / 3)).mean())
    sets = [c.ball(ecut, k)[0] for k in c.ks]
    x = fm.scf(box, sets, c.ks, weight, cut=1e9, tol=1e-14)
    shift = W.ravel()[c.index(np.zeros((1, 3), dtype=int))][0]                # H here has no coefficient at G = 0
    bare0 = bare.ravel()[c.index(np.zeros((1, 3), dtype=int))][0]
    return {"ecut Ry": ecut, "mesh": m, "waves at the first k": len(sets[0]), "largest difference of V_G Ry": potential,
            "E study Ry": float(energy - 2 * bare0), "E here Ry": float(x["energy"]), "level study Ry": [float(e - shift) for e in levels],
            "level here Ry": [float(e) for e in x["levels"]], "k": [[float(y) for y in k] for k in c.ks]}


if __name__ == "__main__":
    print(json.dumps(compare(float(sys.argv[1]), int(sys.argv[2])), indent=1))
