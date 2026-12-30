"""Float estimate of the lower bound P5 (notes/h2-well-depth.md) for H2 at any R, with the repulsion s/r12. Not a proof.

Trial functions, sampling and formulas of experiments/twoel/h2.py, whose distance is set here. For each s the vector is fitted on
one set of points, the exponent is chosen on a second one, and E_s, tau and the bound come from further sets.

    uv run python experiments/h2_depth/scan.py R omega[:pmax] [s ...]        (pmax: largest power of r12 kept)
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twoel"))
import h2
from ion import bounds

np = h2.np
FACTORS = (0.5, 0.6, 0.7, 0.8)          # exponents a = factor * R


def set_distance(R):
    h2.R, h2.NUCLEI = R, np.array([[0, 0, -R / 2], [0, 0, R / 2]])
    h2.DECAY = 1.5 if R < 2.5 else 1.2


def fit(f, h0, r12, w, s):
    """Coefficients with small int r12 |(H_s - E)u|^2 for H_s = H_0 + s/r12, starting from the lowest Ritz value."""
    f, hf = f * np.sqrt(w), (h0 + s * f / r12) * np.sqrt(w)
    scale = 1 / np.linalg.norm(f, axis=1)
    f, hf = f * scale[:, None], hf * scale[:, None]
    vals, U = np.linalg.eigh(f @ f.T)
    keep = vals > 1e-12 * vals[-1]
    T = U[:, keep] / np.sqrt(vals[keep])
    f, hf = T.T @ f, T.T @ hf
    M = f @ hf.T
    e = np.linalg.eigvalsh((M + M.T) / 2)[0]
    for _ in range(3):
        r = (hf - e * f) * np.sqrt(r12)
        c = np.linalg.eigh(r @ r.T)[1][:, 0]
        e = (c @ f) @ (c @ hf) / ((c @ f) @ (c @ f))
    return scale * (T @ c)


def measure(points, a, terms, c, s):
    """E_s and tau on the given points."""
    r1, r2, w = points
    f, hf, r12 = h2.evaluate(r1, r2, a, terms, c)
    f, hf = f[0], hf[0] - (1 - s) * f[0] / r12
    norm = (w * f * f).sum()
    e = (w * f * hf).sum() / norm
    return e, (w * r12 * (hf - e * f) ** 2).sum() / norm


def lower(e, tau, e0, rho, s):
    """The bound P5, or None if E_s is not between e0 and rho."""
    return h2.weighted_bound(e, tau / s, rho, e0) if e0 < e < rho else None


def main(R, size, strengths):
    omega, pmax = [int(x) for x in (size + ":99").split(":")[:2]]
    _, _, e0, rho, _ = bounds(R)
    set_distance(R)
    terms = [t for t in h2.basis(omega) if t[4] <= pmax]
    start = time.process_time()
    train, choose = h2.sample(14 if omega < 5 else 15, 1), h2.sample(14, 2)
    best = {}
    for a in R * np.array(FACTORS):
        f, hf, r12 = h2.evaluate(*train[:2], a, terms)
        h0 = hf - f / r12
        for s in strengths:
            c = fit(f, h0, r12, train[2], s)
            tau = measure(choose, a, terms, c, s)[1]
            if s not in best or tau < best[s][0]:
                best[s] = tau, a, c
    tests = [h2.sample(15, seed) for seed in range(10, 14)]
    for s in strengths:
        _, a, c = best[s]
        rows = np.array([measure(p, a, terms, c, s) for p in tests])
        (e, tau), error = rows.mean(0), rows.std(0, ddof=1) / 2
        low = lower(e, tau, e0, rho, s)
        shown = f"{low:.5f}  {1000 * (e - low):7.2f}" if low is not None else "E_s >= rho"
        print(f"{R:5.3f} {size:3s} {len(terms):3d} {s:5.3f} {a:5.2f}  {e:.6f} +- {error[0]:.0e}  {tau:.2e} +- {error[1]:.0e}  "
              f"{e0:.5f} {rho:.5f}  {shown}", flush=True)
    print(f"      CPU {time.process_time() - start:.0f} s", flush=True)
    return terms, dict((s, best[s][1:]) for s in strengths)


if __name__ == "__main__":
    main(float(sys.argv[1]), sys.argv[2], [float(x) for x in sys.argv[3:]] or [1.0])
