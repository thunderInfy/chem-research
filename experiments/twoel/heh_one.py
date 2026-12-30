"""Float estimate: the lowest levels of one electron and two fixed nuclei with charges ZA, ZB (HeH2+: 2, 1) and what they give for HeH+.

h = -Lap/2 - ZA/rA - ZB/rB, hartree, without the repulsion ZA ZB/R. Trial functions exp(-p x) x^m y^n, m <= M, n <= K, in
x = (rA + rB)/R, y = (rA - rB)/R, both parities of n. Lower bounds for the two lowest levels g <= g2 come from the matrices of
1, h, h^2 and the separator -(ZA + ZB)^2/8, which is below the third level for every R (lemma in notes/hehp-scoping.md).
The matrices are float quadrature: an estimate, not a proof.

    uv run python experiments/twoel/heh_one.py
"""

import numpy as np
from h2plus import quadrature
from scipy.linalg import eigh

MARGIN = 1e-6
ENERGY = {1.46: -2.978706600342, 1.463283: -2.978708310771}      # HeH+, arXiv:1203.3927v1, table II, repulsion 2/R included


def matrices(R, za, zb, p, M, K, n=100):
    """S, H, H^2 (as (h f, h g)) on the normalised trial functions, and the factors that normalise them."""
    x, wx, z, wz = quadrature(p, n)
    y, wy = np.concatenate([1 - z, z - 1]), np.concatenate([wz, wz]) / 2
    xi, eta = (1 + x)[:, None], y[None, :]
    D = x[:, None] * (2 + x[:, None]) + np.concatenate([z * (2 - z)] * 2)[None, :]           # x^2 - y^2
    weight = (wx[:, None] * wy[None, :] * np.exp(-2 * p * x)[:, None]).ravel()
    potential = -2 / R * ((za + zb) * xi - (za - zb) * eta)                                   # D * (-ZA/rA - ZB/rB)
    f, hf = [], []
    for m in range(M + 1):
        F = xi ** m
        dF = m * xi ** max(m - 1, 0) - p * F
        ddF = m * (m - 1) * xi ** max(m - 2, 0) - 2 * p * m * xi ** max(m - 1, 0) + p ** 2 * F
        for k in range(K + 1):
            G = eta ** k
            dG, ddG = k * eta ** max(k - 1, 0), k * (k - 1) * eta ** max(k - 2, 0)
            lap = ((xi ** 2 - 1) * ddF + 2 * xi * dF) * G + F * ((1 - eta ** 2) * ddG - 2 * eta * dG)
            f.append((F * G).ravel())
            hf.append((-2 / R ** 2 * lap + potential * F * G).ravel())
    f, hf, D = np.array(f), np.array(hf), D.ravel()
    scale = 1 / np.sqrt((f * f * D * weight).sum(1))
    f, hf = f * scale[:, None], hf * scale[:, None]
    S, H, HH = (f * weight * D) @ f.T, (f * weight) @ hf.T, (hf * weight / D) @ hf.T
    return S, (H + H.T) / 2, HH, scale


def levels(R, za, zb, p, M, K):
    """Three Ritz values, the variance of the first two, and the lower bounds (Lehmann-Maehly) from the first two Ritz vectors."""
    S, H, HH, _ = matrices(R, za, zb, p, M, K)
    e, c = eigh(H, S)
    c = c[:, :2]
    s, h, hh = (c.T @ A @ c for A in (S, H, HH))
    variance = [hh[i, i] - e[i] ** 2 for i in (0, 1)]
    rho = -(za + zb) ** 2 / 8
    low = None
    # Both Ritz values must be below the separator, by far more than rounding (1e-14 here). If a level equals the separator, as for charges
    # (2, 0), where -(2 + 0)^2/8 = -1/2 is the second level of He+, then (h - rho) f = 0 for its eigenfunction, the matrix of (h - rho)^2 is
    # singular, and rounding alone would decide whether e[1] < rho. No lower bound is given then.
    if e[1] < rho - MARGIN:
        # mu: eigenvalues of <f, (h - rho) g> against <(h - rho) f, (h - rho) g>, all negative; the bounds are rho + 1/mu
        mu = eigh(h - rho * s, hh - 2 * rho * h + rho ** 2 * s, eigvals_only=True)
        low = np.sort(rho + 1 / mu)
    return e[:3], variance, low


def best(R, za, zb, M, K, exponents=(1.2, 1.4, 1.6, 1.8)):
    """The exponent with the smallest sum of the two variances."""
    return min((levels(R, za, zb, p, M, K) + (p,) for p in exponents), key=lambda r: sum(r[1]))


def crude():
    """The best bound for the second level from splitting the kinetic energy c : 1 - c and one orthogonality condition."""
    c = np.linspace(0.01, 0.99, 981)
    first = lambda z, t: -z * z / (2 * t)
    return np.maximum(first(2, c) / 4 + first(1, 1 - c), first(2, c) + first(1, 1 - c) / 4).max()


def main():
    print("checks: (1,1) at 1.4:", levels(1.4, 1, 1, 1.4, 5, 6)[0][0], levels(1.4, 1, 1, 0.8, 5, 6)[0][1], " (2,0) at 1.46:", levels(1.46, 2, 0, 1.46, 5, 9)[0][0], levels(1.46, 2, 0, 0.73, 5, 9)[0][1])
    print(f"crude bound for g2 from one orthogonality condition: {crude():.4f}")
    for R, E in ENERGY.items():
        print(f"\nR = {R}, separator -9/8\n M  K   p   g (Ritz)      g2 (Ritz)     third      var g    var g2   g >=          g2 >="
              "         e0         rho        rho - E")
        for M, K in ((1, 2), (2, 3), (3, 5), (5, 8), (6, 10)):
            e, v, low, p = best(R, 2, 1, M, K)
            low = np.full(2, np.nan) if low is None else low
            e0, rho = 2 * low[0] + 2 / R, low.sum() + 2 / R
            print(f"{M:2d} {K:2d}  {p:.1f}  {e[0]:.9f}  {e[1]:.9f}  {e[2]:.5f}  {v[0]:.1e}  {v[1]:.1e}"
                  f"  {low[0]:.8f}  {low[1]:.8f}  {e0:.6f}  {rho:.6f}  {rho - E:+.5f}")


if __name__ == "__main__":
    main()
