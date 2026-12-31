"""Our plane-wave eigenvalues of H(k) at the reading's density s, at a few random k, against its trial orbitals and its beta. SAMPLED.

H(k) = |-i grad + k|^2 + V0 + V_H[s], built here from the statement of the model in prompt.md. From the reading's side we take the numbers
s_G (f3.npz, h3.npz), and, only for the values we compare with, its matrices in the span of its trial orbitals (fmat.npz, hmat.npz) and its
interpolation (integ.py). Our solver is block LOBPCG with plane waves |k+G| <= CUT and complex fields; no symmetry is used. The span of its
trial orbitals (plane waves |G| <= 39) lies in ours when CUT >= 39 + |k|, so lambda_j(ours) <= Ritz_j(its) must hold up to rounding.

    uv run python experiments/fcchcp_blind/planewaves.py DIR [--out FILE]      DIR: where its programs ran
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.fft
from scipy.sparse.linalg import LinearOperator, lobpcg

SEED, POINTS, CUT, COARSE, BETA = 301, 5, 41.0, 34.0, 0.05
Z, R, C1, C2 = 2, 0.2, -9.11202340, 1.69836797


def crystal(name):
    """Rows: direct basis; atoms in Cartesian coordinates; both from the statement."""
    if name == "fcc":
        return 3.7 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0.0]]), np.zeros((1, 3))
    a = 27.38 ** 0.5
    basis = np.array([[a, 0, 0], [-a / 2, a * 3 ** 0.5 / 2, 0], [0, 0, a * (8 / 3) ** 0.5]])
    atom = basis[0] / 3 + 2 * basis[1] / 3 + basis[2] / 4
    return basis, np.array([atom, -atom])


def random_points(name, rng):
    """Uniform in the irreducible wedge. fcc: cut into three tetrahedra from the origin; hcp: a triangular prism."""
    if name == "fcc":
        G, X, W, L, K, U = 2 * np.pi / 7.4 * np.array(
            [[0, 0, 0], [1, 0, 0], [1, .5, 0], [.5, .5, .5], [.75, .75, 0], [1, .25, .25]])
        cells = [(G, L, K, W), (G, L, U, W), (G, X, U, W)]
        volume = np.array([abs(np.linalg.det(np.array(c[1:]))) for c in cells])
        return [rng.dirichlet(np.ones(4)) @ np.array(cells[i]) for i in rng.choice(3, POINTS, p=volume / volume.sum())]
    a = 27.38 ** 0.5
    G, M, K = 2 * np.pi / a * np.array([[0, 0, 0], [.5, 12 ** -.5, 0], [2 / 3, 0, 0]])
    height = np.pi / (a * (8 / 3) ** 0.5)
    return [rng.dirichlet(np.ones(3)) @ np.array([G, M, K]) + [0, 0, rng.uniform(0, height)] for _ in range(POINTS)]


def ball(dual, centre, radius):
    """Integer triples m with |m.dual + centre| <= radius."""
    reach = np.ceil(np.linalg.norm(np.linalg.inv(dual), axis=0) * (radius + np.linalg.norm(centre))).astype(int)
    m = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in reach], indexing="ij"), -1).reshape(-1, 3)
    return m[((m @ dual + centre) ** 2).sum(1) <= radius ** 2 * (1 + 1e-12)]


def potential(name, stored):
    """Coefficients (m, v_m) of V0 + V_H[s] on the vectors where s is stored (|G| <= 40)."""
    basis, atoms = crystal(name)
    dual, W = 2 * np.pi * np.linalg.inv(basis).T, abs(np.linalg.det(basis))
    m, s = stored["g"].astype(int), stored["rho"]
    G = m @ dual
    g2 = (G ** 2).sum(1)
    assert g2.min() > 1e-6 and g2.max() < 40.001 ** 2
    q2 = g2 * R * R
    one = 2 / W * np.exp(-q2 / 2) * (-4 * np.pi * Z / g2 + (2 * np.pi) ** 1.5 * R ** 3 * (C1 + C2 * (3 - q2)))
    return dual, m, one * np.exp(-1j * G @ atoms.T).sum(1) + 8 * np.pi / (W * g2) * s


def eigenvalues(dual, m, v, k, cut, wanted, known=None):
    """Lowest `wanted` eigenvalues in the plane waves |k+G| <= cut, with residual norms. known: (g, vectors) of a smaller cutoff to start from."""
    g = ball(dual, k, cut)
    # G - G' must not wrap onto a vector of the potential
    shape = tuple(scipy.fft.next_fast_len(int(2 * abs(g[:, i]).max() + abs(m[:, i]).max() + 1)) for i in range(3))
    field = np.zeros(shape, complex)
    field[tuple((m % shape).T)] = v
    field = scipy.fft.ifftn(field, norm="forward")
    kinetic = ((g @ dual + k) ** 2).sum(1)
    at = tuple((g % shape).T)

    def apply(x):
        x = x.reshape(len(g), -1)
        out = kinetic[:, None] * x
        for j in range(x.shape[1]):
            box = np.zeros(shape, complex)
            box[at] = x[:, j]
            out[:, j] += scipy.fft.fftn(field * scipy.fft.ifftn(box, norm="forward"), norm="backward")[at] / np.prod(shape)
        return out

    size = (len(g), len(g))
    H = LinearOperator(size, matvec=apply, matmat=apply, dtype=complex)
    P = LinearOperator(size, matvec=lambda x: x / (1 + kinetic).reshape((-1,) + (1,) * (x.ndim - 1)),
                       matmat=lambda x: x / (1 + kinetic)[:, None], dtype=complex)
    if known is None:
        rng = np.random.default_rng(1)
        start = rng.normal(size=(len(g), wanted + 2)) + 1j * rng.normal(size=(len(g), wanted + 2))
        start /= (1 + kinetic[:, None]) ** 2
    else:
        box = np.zeros(shape + (known[1].shape[1],), complex)
        box[tuple((known[0] % shape).T)] = known[1]
        start = box[at]
    values, vectors = lobpcg(H, start, M=P, tol=1e-6, maxiter=80, largest=False)
    order = np.argsort(values)
    values, vectors = values[order], vectors[:, order]
    residual = np.linalg.norm(apply(vectors[:, :wanted]) - vectors[:, :wanted] * values[:wanted], axis=0)
    return values[:wanted], residual, (g, vectors)


def its_values(folder, name, points):
    """The reading's Ritz values at k: lowest in its whole trial span, and those of its polynomial orbitals (its own code)."""
    sys.path.insert(0, str(folder))
    import integ
    import scipy.linalg as la
    c = name[0]
    H = np.load(folder / f"{c}mat.npz")["H"]
    n = {"f": 1, "h": 2}[c]
    degrees = np.array([16, 12, 10])
    pieces = [(d, integ.frame(c, d, degrees, H, n)) for d in integ.domain(c)]
    height = np.pi / crystal("hcp")[0][2, 2]
    out = []
    for k in points:
        span = la.eigh(H[0] + np.tensordot(k, H[1:4], 1), eigvals_only=True, subset_by_index=[0, n - 1]) + k @ k
        # invert k = u((1-v) d1 + v(...)), its map from the cube to the wedge
        for d, a in pieces:
            if c == "h":
                x, y = np.linalg.solve(d[1:, :2].T, k[:2])
                u, t = x + y, np.array([x + y, y / (x + y), k[2] / height])
            else:
                x, y, z = np.linalg.solve(d[1:].T, k)
                u, t = x + y + z, np.array([x + y + z, (y + z) / (x + y + z), z / (y + z)])
            if t.min() >= -1e-12 and t.max() <= 1 + 1e-12:
                break
        else:
            raise SystemExit("k outside its wedge")
        assert np.allclose(integ.cube(c, d, t[None])[0], k, atol=1e-12) and 0 < u <= 1
        w = integ.evaluate(a, [np.array([2 * x - 1]) for x in t]).reshape((1,) + a.shape[-2:])
        S, T = integ.forms(H, k[None], w)
        out.append((span.tolist(), la.eigh(T[0], S[0], eigvals_only=True).tolist()))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dir", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    folder, rng, rows = args.dir.resolve(), np.random.default_rng(SEED), []
    for name, n in ("fcc", 1), ("hcp", 2):
        points = random_points(name, rng)
        dual, m, v = potential(name, np.load(folder / f"{name[0]}3.npz"))
        for k, (span, orbitals) in zip(points, its_values(folder, name, points)):
            begin = time.time()
            coarse, _, known = eigenvalues(dual, m, v, k, COARSE, n + 1)
            fine, residual, (g, _) = eigenvalues(dual, m, v, k, CUT, n + 1, known)
            size = len(g)
            assert CUT >= 39 + np.linalg.norm(k)
            rows.append(dict(crystal=name, n=n, k=k.tolist(), plane_waves=size, ours=fine.tolist(), residual=residual.tolist(),
                             ours_at_coarse_cutoff=coarse.tolist(), its_span=span, its_orbitals=orbitals))
            print(name, np.round(k, 5), size, "ours", np.array2string(fine, precision=12), "res %.1e" % residual.max(),
                  "| cutoff", np.array2string(coarse - fine, precision=2), "| its span - ours",
                  np.array2string(np.array(span) - fine[:n], precision=2), "| its orbitals - ours",
                  np.array2string(np.array(orbitals) - fine[:n], precision=2), "| next - beta %.6f" % (fine[n] - BETA),
                  "%.0f s" % (time.time() - begin), flush=True)
    if args.out:
        args.out.write_text(json.dumps(dict(status="sampled", seed=SEED, cutoff=CUT, coarse_cutoff=COARSE, beta=BETA, rows=rows), indent=1) + "\n")


if __name__ == "__main__":
    main()
