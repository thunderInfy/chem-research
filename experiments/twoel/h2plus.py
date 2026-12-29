"""Float estimate: the levels of H2+ that bound the spectrum of H2 from below, at R = 1.4 bohr.

One electron, two protons, h = -Lap/2 - 1/a - 1/b, electronic energy without 1/R, hartree.
Trial functions exp(-p xi) xi^m eta^n in spheroidal coordinates xi = (a+b)/R, eta = (a-b)/R.
In each of the two symmetries (sigma_g: n even, sigma_u: n odd) every level but the lowest is
>= -1/2 hartree for every R (lemma in notes/two-electron-scoping.md, section 3), so Temple's
inequality with separator -1/2 gives a lower bound on the lowest level.

Float quadrature: an estimate, not a proof.

    uv run python experiments/twoel/h2plus.py
"""

import numpy as np
from scipy.linalg import eigh

SEPARATOR = -0.5


def quadrature(p, n=160):
    """Nodes in x = xi - 1 and in 1 - |eta|, both squeezed towards the nuclei."""
    s, w = np.polynomial.legendre.leggauss(n)
    s, w = (s + 1) / 2, w / 2
    top = np.sqrt(45 / p)                       # xi - 1 = y^2, exp(-2p y^2) negligible beyond
    x, wx = (top * s) ** 2, 2 * top ** 2 * s * w
    one_minus, we = s ** 2, 2 * s * w           # 0 <= eta <= 1; eta < 0 by symmetry
    return x, wx, one_minus, 2 * we


def levels(R, parity, p, M, K):
    """Lowest two Ritz values and the variance of the lowest; powers m <= M, n = parity + 2k, k <= K."""
    x, wx, z, we = quadrature(p)
    xi, eta = (1 + x)[:, None], (1 - z)[None, :]
    D = x[:, None] * (2 + x[:, None]) + z[None, :] * (2 - z[None, :])       # xi^2 - eta^2
    weight = (wx[:, None] * we[None, :] * np.exp(-2 * p * x)[:, None]).ravel()
    f, hf = [], []
    for m in range(M + 1):
        for n in range(parity, parity + 2 * K + 1, 2):
            F = xi ** m
            dF = m * xi ** max(m - 1, 0) - p * F
            ddF = m * (m - 1) * xi ** max(m - 2, 0) - 2 * p * m * xi ** max(m - 1, 0) + p ** 2 * F
            G = eta ** n
            dG = n * eta ** max(n - 1, 0)
            ddG = n * (n - 1) * eta ** max(n - 2, 0)
            lap = ((xi ** 2 - 1) * ddF + 2 * xi * dF) * G + F * ((1 - eta ** 2) * ddG - 2 * eta * dG)
            # h f = N / D, as 1/a + 1/b = 4 xi / (R D)
            f.append((F * G * np.ones_like(D)).ravel())
            hf.append((-2 / R ** 2 * lap - 4 * xi / R * F * G).ravel())
    f, hf, D = np.array(f), np.array(hf), D.ravel()
    scale = 1 / np.sqrt((f * f * D * weight).sum(1))
    f, hf = f * scale[:, None], hf * scale[:, None]
    S = (f * weight * D) @ f.T
    H = (f * weight) @ hf.T
    e, c = eigh((H + H.T) / 2, S)
    r = c[:, 0] @ hf - e[0] * D * (c[:, 0] @ f)
    return e[0], e[1], (r * r / D * weight).sum()


def temple(e, variance, separator=SEPARATOR):
    assert e < separator
    return e - variance / (separator - e)


def main(R=1.4):
    print("sector    M K  p     upper bound     variance  Temple bound (separator -1/2)   second Ritz value")
    best = {}
    for name, parity in (("sigma_g", 0), ("sigma_u", 1)):
        for M, K in ((0, 1), (1, 1), (2, 2), (4, 3), (6, 4)):
            e, e2, var, p = min(levels(R, parity, p, M, K) + (p,) for p in np.arange(0.6, 2.01, 0.1))
            low = temple(e, var)
            print(f"{name}  {M:3d} {K}  {p:.1f}  {e:.10f}  {var:.2e}  {low:.8f}  {e2:.6f}")
            best[name] = low, e, e2
    (g, g_up, g2), (u, _, _) = best["sigma_g"], best["sigma_u"]
    print(f"\nH2 without 1/r12, plus 1/R = {1 / R:.6f}:")
    print(f"  1sigma_g^2           >= {2 * g + 1 / R:.6f}   lowest level")
    print(f"  1sigma_g 2sigma_g    >= {g - 0.5 + 1 / R:.6f}   provable separator (2sigma_g >= -1/2)")
    print(f"  1sigma_g 2sigma_g    ~  {g_up + g2 + 1 / R:.6f}   with the Ritz value of 2sigma_g")
    print(f"  1sigma_u^2           >= {2 * u + 1 / R:.6f}")
    print(f"  1sigma_g 1sigma_u    ~  {g + u + 1 / R:.6f}   not in the 1Sigma_g+ sector")


if __name__ == "__main__":
    main()
