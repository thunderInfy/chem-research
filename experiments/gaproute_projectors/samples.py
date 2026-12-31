"""Direct evaluation of the two quantities that bounds.py bounds, at sampled k, xi and f, in 80-bit floats. Nothing here is an enclosure.

    uv run python experiments/gaproute_projectors/samples.py degree     C2, and e for d = 4 to 12 where the tail is negligible
    uv run python experiments/gaproute_projectors/samples.py sphere     e for spheres where the tail counts
    ... --write                                                         and write samples-degree.json, samples-sphere.json next to this file

It uses the projectors as functions of q = G + k from their formulas (HGH paper, as in ../rhfnonlocal/estimate.py), on a finite ball of G.
Nothing of the proof enters: no function in real space, no Poisson formula, no derivative of a projector. Leaving out waves restricts f, so a
sample stays below a valid bound.
"""
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

LD = np.longdouble
PI = LD(4) * np.arctan(LD(1))
A, OMEGA = LD("10.04"), LD("10.04")**3 / 4
S = 2 * PI / A
R0, R1 = LD("0.31738081"), LD("0.35161921")
H = np.zeros((5, 5), LD)
H[:2, :2] = 2 * np.array([[LD("10.24948699"), LD("-2.16984522")], [LD("-2.16984522"), LD("5.60251627")]])
H[2, 2] = H[3, 3] = H[4, 4] = 2 * LD("4.97880101")
CORNERS = {"OLKW": ((0, 0, 0), (.5, .5, .5), (.75, .75, 0), (1, .5, 0)), "OLUW": ((0, 0, 0), (.5, .5, .5), (1, .25, .25), (1, .5, 0)),
           "OXUW": ((0, 0, 0), (1, 0, 0), (1, .25, .25), (1, .5, 0))}


def lattice(reach):
    top = int(reach / float(S)) + 1
    n = np.stack(np.meshgrid(*[np.arange(-top, top + 1)] * 3, indexing="ij"), -1).reshape(-1, 3)
    n = n[((n[:, 0] - n[:, 1]) % 2 == 0) & ((n[:, 0] - n[:, 2]) % 2 == 0)]
    return n[(n * n).sum(1) <= (reach / float(S))**2] * S


def series(q0, kappa, d):
    """The Taylor coefficients in t, up to t^d, of the five projectors at q0 + t kappa: a list of d + 1 arrays (waves x 5). Their sum is the
    Taylor polynomial of total degree d in kappa."""
    a, b, c = (q0 * q0).sum(1), q0 @ kappa, kappa @ kappa                    # |q|^2 = a + 2 b t + c t^2

    def gaussian(r):
        out = [np.exp(-r * r * a / 2)]
        for j in range(d):
            out.append(-r * r * (b * out[j] + (c * out[j - 1] if j else 0)) / (j + 1))
        return out

    def at(x, j):
        return x[j] if j >= 0 else 0
    s, p, out = gaussian(R0), gaussian(R1), []
    Y0, Y1, front = 1 / np.sqrt(4 * PI), np.sqrt(3 / (4 * PI)), np.sqrt(np.sqrt(PI)) * PI / np.sqrt(OMEGA)
    for j in range(d + 1):
        square = a * s[j] + 2 * b * at(s, j - 1) + c * at(s, j - 2)
        first = 4 * np.sqrt(2 * R0**3) * s[j]
        second = 8 * np.sqrt(2 * R0**3 / 15) * (3 * s[j] - R0 * R0 * square)
        rest = [8 * np.sqrt(R1**5 / 3) * (q0[:, m] * p[j] + kappa[m] * at(p, j - 1)) for m in range(3)]
        out.append(front * np.stack([Y0 * first, Y0 * second] + [Y1 * x for x in rest], 1))
    return out


def projectors(q):
    return series(q, np.zeros(3, LD), 0)[0]


def extremes(X, M):
    """Lowest and highest eigenvalue of X M X^T; X^T X in 80 bits, the small eigenvalue problem in 64."""
    size = np.sqrt((X * X).sum(0))
    G = ((X / size).T @ (X / size)).astype(float)
    M = (M * size[:, None] * size).astype(float)
    e, v = np.linalg.eigh(G)
    half = v * np.sqrt(np.maximum(e, 0))
    e = np.linalg.eigvalsh(half.T @ M @ half)
    return e[0], e[-1]


def form(P, f):
    x = P.T @ f
    return x @ H @ x


def curvature(G, k, xi, t=LD("1e-3")):
    """The largest second difference (phi(t) - 2 phi(0) + phi(-t)) / t^2 of phi(t) = <f, V_nl(k + t xi) f> over f. It is a mean of phi'' over
    the segment, so a bound of phi'' for all k holds for it without an error term."""
    p, o, q = (projectors(G + k + s * t * xi) for s in (1, 0, -1))
    Z = np.zeros((5, 5), LD)
    return extremes(np.concatenate([o, (p - q) / (2 * t), (p - 2 * o + q) / t**2], 1), np.block([[Z, Z, H], [Z, 2 * H, Z], [H, Z, t * t / 2 * H]]))[1]


def curvature_of(G, k, xi, f, t=LD("1e-3")):
    """The same for one f."""
    p, o, q = (form(projectors(G + k + s * t * xi), f) for s in (1, 0, -1))
    return float((p - 2 * o + q) / t**2 / (f @ f))


def polynomial(G, middle, k, d, K):
    """P~(k): the Taylor polynomial about `middle` for |G| <= K, 0 beyond."""
    return sum(series(G + middle, k - middle, d)) * ((G * G).sum(1) <= K * K)[:, None]


def difference(G, middle, k, d, K):
    """|| V_nl(k) - V~(k) || on the waves G."""
    P = projectors(G + k)
    D = P - polynomial(G, middle, k, d, K)
    s = np.sqrt((D * D).sum())
    low, high = extremes(np.concatenate([P, D / s], 1), np.block([[np.zeros((5, 5), LD), H], [H, -s * H]]))
    return max(-low, high) * float(s)


def difference_of(G, middle, k, d, K, f):
    return float(abs(form(projectors(G + k), f) - form(polynomial(G, middle, k, d, K), f)) / (f @ f))


def place(rng, w):
    """A random point of the wedge."""
    return (rng.dirichlet(np.ones(4)) @ np.array(CORNERS[w])).astype(LD) * S


def direction(rng):
    x = rng.normal(size=3).astype(LD)
    return x / np.sqrt(x @ x)


def vector(rng, *matrices):
    """A random f: a random combination of the columns, and noise of a tenth of its size that falls off like the projectors."""
    f = sum(P @ rng.normal(size=5) for P in matrices)
    noise = rng.normal(size=len(f)) * np.sqrt((matrices[0]**2).sum(1))
    return f + noise * np.sqrt((f @ f) / (noise @ noise)) / 10


def compare_curvature(b, rng):
    C2, G, best, single = float(b.curvature()), lattice(18.0), [], []
    for i in range(30):
        k, xi = place(rng, list(CORNERS)[i % 3]), direction(rng)
        best.append(curvature(G, k, xi))
        P, h = projectors(G + k), LD("1e-3")
        slope = (projectors(G + k + h * xi) - P) / h                        # f with a part along P mostly has a negative second derivative:
        single += [curvature_of(G, k, xi, vector(rng, *x)) for x in ((P, slope), (slope,))]                  # so f along P' alone too
    return {"bound": C2, "samples of k and xi": len(best), "smallest": min(best), "largest": max(best), "bound / largest": C2 / max(best),
            "largest at random f": max(single), "bound / largest at random f": C2 / max(single)}


def compare_error(b, rng, d, K):
    """At the corner of each wedge farthest from the Taylor centre, and at two random k of each wedge."""
    G = lattice(24.0 if K == 32 else K + 4.0)                                # beyond 24 the projectors are below 1e-8; for K = 32 no tail is tested
    bound, corner, inside, single = float(b.worst(d, b.Fr(str(K)))), 0.0, 0.0, 0.0
    for w in CORNERS:
        middle = np.array([LD(x.numerator) / x.denominator for x in b.centre(w)[0]]) * S
        far = max((np.array(k, LD) * S for k in CORNERS[w]), key=lambda k: ((k - middle)**2).sum())
        corner = max(corner, difference(G, middle, far, d, K))
        for _ in range(2):
            k = place(rng, w)
            inside = max(inside, difference(G, middle, k, d, K))
            P = projectors(G + k)
            D = P - polynomial(G, middle, k, d, K)
            f = vector(rng, P, D * np.sqrt((P * P).sum() / (D * D).sum()))
            single = max(single, difference_of(G, middle, k, d, K, f))
    return {"d": d, "K_p": K, "bound": bound, "largest at a corner": corner, "largest at random k": inside, "largest at random k and f": single,
            "bound / largest": bound / max(corner, inside, single), "bound / largest at random k and f": bound / single}


PARTS = {"degree": ((4, 32), (6, 32), (8, 32), (10, 32), (12, 32)), "sphere": ((8, 27), (8, 23.6), (12, 24), (12, 20))}


def main(words):
    if not words or words[0] not in PARTS or words[1:] not in ([], ["--write"]):
        raise SystemExit(__doc__)
    begin, part, out = time.process_time(), words[0], {"seed": 20261231}
    spec = importlib.util.spec_from_file_location("projector_bounds", Path(__file__).resolve().parent / "bounds.py")
    b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b)
    b.ctx.prec = b.PREC
    rng = np.random.default_rng(out["seed"])
    if part == "degree":
        out["C2"] = compare_curvature(b, rng)
        print(json.dumps(out["C2"]), flush=True)
    out["e"] = []
    for d, K in PARTS[part]:
        out["e"].append(compare_error(b, rng, d, K))
        print(json.dumps(out["e"][-1]), flush=True)
    out["CPU s"] = round(time.process_time() - begin)
    print("CPU s", out["CPU s"])
    if words[1:]:
        (Path(__file__).resolve().parent / f"samples-{part}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
