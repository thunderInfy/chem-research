"""Direct evaluation of what bounds.py bounds for diamond, at sampled k, xi and f, in 80-bit floats. Nothing here is an enclosure.

    uv run python experiments/diamond_projectors/samples.py            print
    uv run python experiments/diamond_projectors/samples.py --write    and write samples.json next to this file

It uses the projectors as functions of q = G + k, with the factor exp(-i G.r_a) for each atom, on a finite ball of G. Nothing of the proof enters:
no function in real space, no Poisson formula. Leaving out waves restricts f, so a sample stays below a valid bound.

The second derivative is sampled in two ways: by a second difference, without any derivative of a projector, which is a mean of phi'' over the
step and so lies below the largest phi''; and from the derivatives of the columns (`series`), which is phi'' itself. The lattice, the random points and the wedges come from a private copy of ../gaproute_projectors/samples.py with the diamond lattice.
"""
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


s = load("projector_samples_for_diamond", HERE.parent / "gaproute_projectors" / "samples.py")
LD, PI = np.longdouble, s.PI
s.A = LD("3.566810") / LD("0.529177210903")
s.OMEGA, s.S = s.A**3 / 4, 2 * PI / s.A
R, H = LD("0.30455321"), 2 * LD("9.52284179")
BOND = np.array([[1, 1, 1], [-1, -1, -1]], LD) / 8                          # the two atoms in units of a, origin at the middle of the bond
STEP = LD("1e-3")


def phases(G, atoms=BOND):
    return np.exp(-1j * (G @ (atoms * s.A).T))


def series(q0, kappa, d):
    """The Taylor coefficients in t, up to t^d, of F(q0 + t kappa), one atom, without its phase: d + 1 arrays."""
    b, c = q0 @ kappa, kappa @ kappa
    out = [4 * np.sqrt(2 * R**3) / np.sqrt(4 * PI) * np.sqrt(np.sqrt(PI)) * PI / np.sqrt(s.OMEGA) * np.exp(-R * R * (q0 * q0).sum(1) / 2)]
    for j in range(d):
        out.append(-R * R * (b * out[j] + (c * out[j - 1] if j else 0)) / (j + 1))
    return out


def projectors(G, k, atoms=BOND):
    return series(G + k, np.zeros(3, LD), 0)[0][:, None] * phases(G, atoms)


def polynomial(G, middle, k, d, K, atoms=BOND):
    """P~(k): the Taylor polynomial about `middle` for |G| <= K, 0 beyond, times the phases."""
    return (sum(series(G + middle, k - middle, d)) * ((G * G).sum(1) <= K * K))[:, None] * phases(G, atoms)


def extremes(X, M):
    """Lowest and highest eigenvalue of X M X*, for M = h times a small matrix; X* X in 80 bits, the small eigenvalue problem in 64."""
    size = np.sqrt((X.real**2 + X.imag**2).sum(0))
    Y = X / size
    gram = (Y.conj().T @ Y).astype(complex)
    M = (M * size[:, None] * size).astype(float)
    e, v = np.linalg.eigh(gram)
    half = v * np.sqrt(np.maximum(e, 0))
    e = np.linalg.eigvalsh(half.conj().T @ M @ half)
    return e[0], e[-1]


def blocks(M, atoms=2):
    return np.kron(np.array(M, LD), np.eye(atoms, dtype=LD)) * H


def form(P, f):
    x = P.conj().T @ f
    return H * (x.real**2 + x.imag**2).sum()


def square(f):
    return (f.real**2 + f.imag**2).sum()


def size2(P):
    """|| P h^(1/2) ||^2."""
    return extremes(P, blocks([[1]], P.shape[1]))[1]


def curvature(G, k, xi, atoms=BOND, t=STEP):
    """The largest second difference (phi(t) - 2 phi(0) + phi(-t)) / t^2 of phi(t) = <f, V_nl(k + t xi) f> over f: a mean of phi'' over the
    segment, so a bound of phi'' for all k holds for it without an error term."""
    p, o, q = (projectors(G, k + x * t * xi, atoms) for x in (1, 0, -1))
    return extremes(np.concatenate([o, (p - q) / (2 * t), (p - 2 * o + q) / t**2], 1),
                    blocks([[0, 0, 1], [0, 2, 0], [1, 0, t * t / 2]], len(atoms)))[1]


def second_derivative(G, k, xi, atoms=BOND):
    """The largest phi''(0) over f, from the columns P, P', P'' along xi: the form 2 P' h P'* + P h P''* + P'' h P*."""
    a, b, c = (x[:, None] * phases(G, atoms) for x in series(G + k, xi, 2))
    return extremes(np.concatenate([a, b, 2 * c], 1), blocks([[0, 0, 1], [0, 2, 0], [1, 0, 0]], len(atoms)))[1]


def curvature_of(G, k, xi, f, t=STEP):
    p, o, q = (form(projectors(G, k + x * t * xi), f) for x in (1, 0, -1))
    return float((p - 2 * o + q) / t**2 / square(f))


def norm_of_difference(P, D):
    """|| P h P* - (P - D) h (P - D)* ||."""
    r = np.sqrt(square(D))
    low, high = extremes(np.concatenate([P, D / r], 1), blocks([[0, 1], [1, -r]]))
    return max(-low, high) * float(r)


def difference(G, middle, k, d, K):
    P = projectors(G, k)
    return norm_of_difference(P, P - polynomial(G, middle, k, d, K))


def vector(rng, *matrices):
    """A random f: a complex combination of the columns, and noise of a tenth of its size that falls off like the projectors."""
    def normal(n):
        return rng.normal(size=n) + 1j * rng.normal(size=n)
    f = sum(P @ normal(P.shape[1]) for P in matrices)
    noise = normal(len(f)) * abs(matrices[0][:, 0])
    return f + noise * np.sqrt(square(f) / square(noise)) / 10


def middle_of(b, w):
    return np.array([LD(x.numerator) / x.denominator for x in b.g.centre(w)[0]]) * s.S


def corners():
    """{point: the name of a wedge with this corner}; the six points of k that occur as corners of the three wedges."""
    return {tuple(k): w for w in s.CORNERS for k in s.CORNERS[w]}


def far_corner(b, w):
    return max((np.array(k, LD) * s.S for k in s.CORNERS[w]), key=lambda k: ((k - middle_of(b, w))**2).sum())


def compare_curvature(b, rng, count=30):
    C2, G, best, exact, single = float(b.curvature()), s.lattice(24.0), [], [], []
    for i in range(count):
        k, xi = s.place(rng, list(s.CORNERS)[i % 3]), s.direction(rng)
        best.append(curvature(G, k, xi))
        exact.append(second_derivative(G, k, xi))
        slope = (projectors(G, k + STEP * xi) - projectors(G, k)) / STEP
        single += [curvature_of(G, k, xi, vector(rng, *x)) for x in ((projectors(G, k), slope), (slope,))]
    o, axis = np.zeros(3, LD), np.array([1, 0, 0], LD)
    top = second_derivative(G, o, axis)
    steps = [{"step": t, "second difference": x, "(phi'' - it) / step^2": (top - x) / float(t)**2}
             for t in ("3e-2", "1e-2", "3e-3", "1e-3", "3e-4", "1e-4") for x in [curvature(G, o, axis, t=LD(t))]]
    return {"bound": C2, "samples of k and xi": count, "second difference, step": float(STEP), "smallest": min(best), "largest": max(best),
            "bound / largest": C2 / max(best), "largest at random f": max(single), "bound / largest at random f": C2 / max(single),
            "second derivative": {"smallest": min(exact), "largest": max(exact), "bound / largest": C2 / max(exact), "at k = 0 along an axis": top,
                                  "one atom there": second_derivative(G, o, axis, BOND[:1])},
            "k = 0 along an axis, by the step": steps}


def compare_norm(b, rng, count=10):
    bound, G = float(b.norm2()), s.lattice(24.0)
    found = [size2(projectors(G, k)) for k in [np.zeros(3, LD)] + [s.place(rng, w) for w in s.CORNERS for _ in range(count // 3)]]
    return {"bound of |P h^(1/2)|^2": bound, "at k = 0": found[0], "largest": max(found), "bound / largest - 1": bound / max(found) - 1}


def compare_error(b, rng, d, K, more=2):
    """At the six corners of the wedges, and at `more` random k of each wedge. Both bounds, Theorems 2 and 2'."""
    G = s.lattice(max(K + 3.0, 24.0) if K < 36 else 26.0)                     # K = 36: no tail is tested
    bounds = [float(b.g.worst(d, K)), float(b.split(d, K)) if K < 36 else None]
    inside = single = 0.0
    found = {k: difference(G, middle_of(b, w), np.array(k, LD) * s.S, d, K) for k, w in corners().items()}
    where = max(found, key=found.get)
    corner = found[where]
    for w in s.CORNERS:
        middle = middle_of(b, w)
        for _ in range(more):
            k = s.place(rng, w)
            P = projectors(G, k)
            D = P - polynomial(G, middle, k, d, K)
            inside = max(inside, norm_of_difference(P, D))
            f = vector(rng, P, D * np.sqrt(square(P) / square(D)))
            single = max(single, float(abs(form(P, f) - form(P - D, f)) / square(f)))
    top = max(corner, inside, single)
    return {"d": d, "K_p": K, "bound, Theorem 2": bounds[0], "bound, Theorem 2'": bounds[1], "largest at a corner": corner,
            "that corner, in 2 pi / a": [float(x) for x in where], "at O": found[(0, 0, 0)], "largest at random k": inside, "largest at random k and f": single, "Theorem 2 / largest": bounds[0] / top,
            "Theorem 2' / largest": bounds[1] and bounds[1] / top}


CASES = ((6, 36), (8, 36), (10, 36), (11, 36), (11, 28), (11, 27), (11, 22), (8, 20))


def main(words):
    if words not in ([], ["--write"]):
        raise SystemExit(__doc__)
    begin, out = time.process_time(), {"seed": 20270101}
    b = load("diamond_bounds", HERE / "bounds.py")
    b.g.ctx.prec = b.g.PREC
    rng = np.random.default_rng(out["seed"])
    out["C2"], out["norm"], out["e"] = compare_curvature(b, rng), compare_norm(b, rng), [compare_error(b, rng, d, K) for d, K in CASES]
    out["CPU s"] = round(time.process_time() - begin)
    text = json.dumps(out, indent=1)
    print(text)
    if words:
        (HERE / "samples.json").write_text(text + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
