"""Every kind of H2 integral alone, by h2_neumann.py and by sampling of the six coordinates.

The kinds: x1^a y1^b x2^c y2^d exp(-B(x1 + x2)) times (w1 w2)^m cos(m phi)/rho, or times rho^q, with weight 1 or
1/D1, D1 = x1^2 - y1^2. The sampling does not use Neumann's series or the formulas for rho: the angle comes from the
Cartesian coordinates.

    uv run python experiments/twoel/h2_singles.py
"""

import h2
import h2_neumann as hn

np = h2.np
B = 2
LOW, HIGH = ((2, 2, 1, 0), (1, 1, 2, 1)), ((5, 4, 6, 4), (6, 5, 3, 7))
KINDS = [(("m", m), over, powers) for m in range(4) for over in (False, True) for powers in LOW + HIGH]
KINDS += [(("q", q), over, powers) for q in (0, 2, 4, 1, 3) for over in (False, True) for powers in (LOW[0], HIGH[1])]


def monomial(powers):
    a, b, c, d = powers
    return hn.X1 ** a * hn.Y1 ** b * hn.X2 ** c * hn.Y2 ** d


def enclosed(kind, over, powers, bits=70):
    name, k = kind
    f = monomial(powers)
    return hn.neumann_part(k, f, B, over, bits) if name == "m" else hn.integral({k: f}, B, over, bits)


def points(log2n, seed):
    """Coordinates, w1 w2 exp(i phi), rho, and weights for the measure dx1 dy1 dx2 dy2 (average over phi) D1 D2."""
    r1, r2, w = h2.sample(log2n, seed)
    half = h2.R / 2
    coords = []
    for r in (r1, r2):
        ra, rb = (np.linalg.norm(r - A, axis=1) for A in h2.NUCLEI)
        coords += [(ra + rb) / (2 * half), (ra - rb) / (2 * half)]
    turn = (r1[:, 0] + 1j * r1[:, 1]) * (r2[:, 0] - 1j * r2[:, 1]) / half ** 2      # w1 w2 exp(i phi)
    return coords, turn, np.linalg.norm(r1 - r2, axis=1) / half, w / float(hn.space_factor())


def sampled(kinds, log2n=16, seeds=range(30, 46)):
    """Mean and standard error for every kind, all from the same points."""
    rows = []
    for seed in seeds:
        (x1, y1, x2, y2), turn, rho, w = points(log2n, seed)
        d1, d2 = x1 ** 2 - y1 ** 2, x2 ** 2 - y2 ** 2
        base = w * np.exp(-B * (x1 + x2)) / (d1 * d2)
        rows.append([(base * x1 ** a * y1 ** b * x2 ** c * y2 ** d * ((turn ** k).real / rho if name == "m" else rho ** k)
                      / (d1 if over else 1)).sum() for (name, k), over, (a, b, c, d) in kinds])
    rows = np.array(rows)
    return rows.mean(0), rows.std(0, ddof=1) / np.sqrt(len(rows))


def main():
    print("kind   weight  a b c d   enclosed                 sampled        std. error   difference / std. error")
    mean, error = sampled(KINDS)
    worst = 0
    for (kind, over, powers), m, s in zip(KINDS, mean, error):
        value = float(enclosed(kind, over, powers))
        z = (m - value) / s
        worst = max(worst, abs(z))
        print(f"{kind[0]} = {kind[1]}  {'1/D1' if over else '1   '}  {' '.join(map(str, powers))}  {value: .15e}  {m: .6e}  "
              f"{s:.1e}  {z: .2f}", flush=True)
    print(f"{len(KINDS)} integrals, largest |difference| {worst:.2f} standard errors")


if __name__ == "__main__":
    main()
