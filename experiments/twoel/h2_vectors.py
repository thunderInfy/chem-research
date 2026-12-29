"""Fixed rational trial vectors for H2, and J, E, tau of the same vectors by sampling.

`make` fits as in h2.py (small int r12 |r|^2), scales so that J is near 1, rounds the coefficients to 1e-12 and writes
vectors/h2-omega<k>.json. `sample` reads the file, draws points that the fit did not see, and prints means and
standard errors over independent scrambled Sobol sets.

The weights of h2.sample are those of the volume d^3r1 d^3r2 in bohr, so the weighted sum of u^2 estimates N = (u, u).
Printed is J = N/(4 pi^2 h^6), h = R/2, as in h2_neumann.py. E and tau are ratios of two sums over the same points.

    uv run python experiments/twoel/h2_vectors.py make 2 3 4 5
    uv run python experiments/twoel/h2_vectors.py sample 2 3 4 5       (16 sets of 2^16 points)
    uv run python experiments/twoel/h2_vectors.py more 2 3 4 5         (16 other sets of 2^18 points)
"""

import json
import sys
import time
from pathlib import Path

import h2
import h2_neumann as hn

np = h2.np
DIR = Path(__file__).resolve().parent / "vectors"
SEEDS = range(100, 116)


def make(omega):
    terms = h2.basis(omega)
    train = h2.sample(15 if omega < 5 else 16, 1)
    best = None
    for tenth in (8, 9, 10, 11, 12):
        c, _ = h2.fit(train, tenth / 10, terms, True)
        (_, _, tau), _ = h2.test(c, tenth / 10, terms, 15, (2,))
        if best is None or tau < best[0]:
            best = tau, tenth, c
    _, tenth, c = best
    r1, r2, w = h2.sample(15, 2)
    f = h2.evaluate(r1, r2, tenth / 10, terms, c)[0][0]
    c = c / np.sqrt((w * f * f).sum() / float(hn.space_factor()))
    data = {"about": "H2, R = 7/5 bohr, James-Coolidge functions (m, n, j, k, p) of h2.py plus the electrons exchanged; "
                     "made by h2_vectors.py; coefficients are exact decimals",
            "omega": omega, "a": f"{tenth}/10", "terms": terms, "coefficients": [f"{x:.12f}" for x in c]}
    DIR.mkdir(exist_ok=True)
    lines = json.dumps(data, indent=None).replace('", "', '",\n"').replace(', "terms"', ',\n"terms"')
    (DIR / f"h2-omega{omega}.json").write_text(lines + "\n")
    print(f"omega {omega}: {len(terms)} functions, a = {tenth}/10, largest coefficient {abs(c).max():.3g}", flush=True)


def read(omega):
    data = json.loads((DIR / f"h2-omega{omega}.json").read_text())
    top, bottom = map(int, data["a"].split("/"))
    return data["terms"], np.array([float(x) for x in data["coefficients"]]), top / bottom


def sample(omega, log2n=16, seeds=SEEDS):
    """Means and standard errors of J, E, tau, all three from the same points."""
    terms, c, a = read(omega)
    rows = []
    for seed in seeds:
        r1, r2, w = h2.sample(log2n, seed)
        f, hf, r12 = h2.evaluate(r1, r2, a, terms, c)
        f, hf = f[0], hf[0]
        n = (w * f * f).sum()
        e = (w * f * hf).sum() / n
        rows.append((n / float(hn.space_factor()), e, (w * r12 * (hf - e * f) ** 2).sum() / n))
    rows = np.array(rows)
    return rows.mean(0), rows.std(0, ddof=1) / np.sqrt(len(rows))


if __name__ == "__main__":
    for omega in map(int, sys.argv[2:]):
        start = time.process_time()
        if sys.argv[1] == "make":
            make(omega)
        else:
            mean, error = sample(omega) if sys.argv[1] == "sample" else sample(omega, 18, range(200, 216))
            print(f"omega {omega}: " + "  ".join(f"{name} = {m:.10g} +- {s:.1e}" for name, m, s in
                                                 zip(("J", "E", "tau"), mean, error)), flush=True)
        print(f"  CPU {time.process_time() - start:.0f} s", flush=True)
