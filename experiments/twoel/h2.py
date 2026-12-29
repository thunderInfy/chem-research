"""Float estimate for H2 at R = 1.4 bohr: upper bound, variance, and two lower bounds.

Trial functions of James and Coolidge,
    exp(-a (xi1 + xi2)) xi1^m xi2^n eta1^j eta2^k r12^p + (1 <-> 2),   j + k even,
with m + n + j + k + p <= omega. All integrals are done by quasi-Monte Carlo sampling of the six
coordinates (scrambled Sobol points, a density that takes up the singularities 1/a^2 and 1/r12^2).
The coefficients are fitted on one set of points and all printed numbers come from other sets; the
spread over these sets gives the error bars. The residual (H - E)u is small everywhere, so its
square is well determined by sampling.

Lower bounds (notes/two-electron-scoping.md, section 2), u normalised, r = (H - E)u:
    Temple:    E - |r|^2 / (rho - E)
    weighted:  uses int r12 r^2 instead of |r|^2, so that no integral contains 1/r12^2

An estimate, not a proof.

    uv run python experiments/twoel/h2.py [omega ...]
"""

import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")   # the machine is shared; set before numpy loads

import numpy as np
from scipy.special import gammaincinv
from scipy.stats import qmc

R = 1.4
EXACT = -1.174475714220     # Sims and Hagstrom 2006, for comparison only
SIGMA_G = -1.284270         # lower bound on 1sigma_g of H2+, from h2plus.py, rounded down
E0 = 2 * SIGMA_G + 1 / R    # H >= E0 + 1/r12
RHO = SIGMA_G - 0.5 + 1 / R # second level of the 1Sigma_g+ sector is >= RHO
NUCLEI = np.array([[0, 0, -R / 2], [0, 0, R / 2]])
DECAY = 1.5


def temple(e, variance, rho=RHO):
    return e - variance / (rho - e)


def weighted_bound(e, tau, rho=RHO, e0=E0):
    """Lower bound from tau = int r12 |(H - e)u|^2, when H - e0 >= 1/r12 and e < rho."""
    a, nu = e - e0, rho - e0
    assert 0 < a < nu
    return e0 + a ** 2 * (nu - a) / (a * (nu - a) + nu * tau)


# ---------------------------------------------------------------- sampling

def cloud_density(r):
    """Half exp(-cr)/r^2, half exp(-cr), each normalised in three dimensions."""
    c = DECAY
    return np.exp(-c * r) * (c / (8 * np.pi * r ** 2) + c ** 3 / (16 * np.pi))


def cloud(u):
    """Vectors with cloud_density, from four uniform numbers each."""
    r = np.where(u[:, 0] < 0.5, -np.log1p(-u[:, 1]), gammaincinv(3, u[:, 1])) / DECAY
    r = np.maximum(r, 1e-12)
    z = 2 * u[:, 2] - 1
    s = np.sqrt(1 - z * z)
    return r[:, None] * np.stack([s * np.cos(2 * np.pi * u[:, 3]), s * np.sin(2 * np.pi * u[:, 3]), z], 1)


def one_density(r):
    return 0.5 * sum(cloud_density(np.linalg.norm(r - A, axis=1)) for A in NUCLEI)


def sample(log2n, seed):
    """Points r1, r2 and their weights 1/(n density)."""
    u = qmc.Sobol(11, seed=seed).random_base2(log2n)
    u = np.clip(u, 1e-13, 1 - 1e-13)
    r1 = NUCLEI[(u[:, 0] < 0.5).astype(int)] + cloud(u[:, 1:5])
    free = NUCLEI[(u[:, 5] < 0.5).astype(int)] + cloud(u[:, 6:10])
    near = r1 + cloud(u[:, 6:10])
    r2 = np.where((u[:, 10] < 0.5)[:, None], free, near)
    g1, g2 = one_density(r1), one_density(r2)
    # r1 is always drawn first; H and u are symmetric in 1 <-> 2, so this is enough
    density = g1 * (0.5 * g2 + 0.5 * cloud_density(np.linalg.norm(r1 - r2, axis=1)))
    return r1, r2, 1 / (len(u) * density)


# ---------------------------------------------------------------- basis

def basis(omega):
    out = []
    for m in range(omega + 1):
        for n in range(omega + 1 - m):
            for j in range(omega + 1 - m - n):
                for k in range(j % 2, omega + 1 - m - n - j, 2):
                    if (m, j) >= (n, k):
                        out += [(m, n, j, k, p) for p in range(omega + 1 - m - n - j - k)]
    return out


class Electron:
    """Powers of xi and eta at the points of one electron, with what the Laplacian needs."""

    def __init__(self, r, d, a, top):
        va, vb = r - NUCLEI[0], r - NUCLEI[1]
        ra, rb = np.linalg.norm(va, axis=1), np.linalg.norm(vb, axis=1)
        xi, eta = (ra + rb) / R, (ra - rb) / R
        ua, ub = va / ra[:, None], vb / rb[:, None]
        cos = (ua * ub).sum(1)
        self.nuclear = -1 / ra - 1 / rb
        self.gx, self.ge = 2 * (1 + cos) / R ** 2, 2 * (1 - cos) / R ** 2
        self.lx, self.le = 2 * (1 / ra + 1 / rb) / R, 2 * (1 / ra - 1 / rb) / R
        self.dx = (d * (ua + ub)).sum(1) / R                                # d . grad xi
        self.de = (d * (ua - ub)).sum(1) / R
        self.x = np.exp(-a * xi) * xi ** np.arange(top + 1)[:, None]
        self.e = eta ** np.arange(top + 1)[:, None]
        self.a = a

    def orbital(self, m, j):
        """f, Laplacian of f, d . grad f for f = exp(-a xi) xi^m eta^j."""
        X, E, a = self.x, self.e, self.a
        F, G = X[m], E[j]
        dF = m * X[max(m - 1, 0)] - a * F
        ddF = m * (m - 1) * X[max(m - 2, 0)] - 2 * a * m * X[max(m - 1, 0)] + a * a * F
        dG = j * E[max(j - 1, 0)]
        ddG = j * (j - 1) * E[max(j - 2, 0)]
        lap = (ddF * self.gx + dF * self.lx) * G + F * (ddG * self.ge + dG * self.le)
        return F * G, lap, dF * G * self.dx + F * dG * self.de


def evaluate(r1, r2, a, terms, weights=None):
    """Values f and Hf of every basis function (rows), or of their combination with the given weights."""
    d = r1 - r2
    r12 = np.linalg.norm(d, axis=1)
    top = max(max(t[:4]) for t in terms)
    one, two = Electron(r1, d, a, top), Electron(r2, -d, a, top)
    keys = {(t[0], t[2]) for t in terms} | {(t[1], t[3]) for t in terms}
    o1 = {k: one.orbital(*k) for k in keys}
    o2 = {k: two.orbital(*k) for k in keys}
    v = one.nuclear + two.nuclear + 1 / r12 + 1 / R
    n = len(terms) if weights is None else 1
    f, hf = np.zeros((n, len(r12))), np.zeros((n, len(r12)))
    for i, (m, n_, j, k, p) in enumerate(terms):
        w = 1 if weights is None else weights[i]
        row = i if weights is None else 0
        for x, y in (((m, j), (n_, k)), ((n_, k), (m, j))):
            (g, lg, dg), (h, lh, dh) = o1[x], o2[y]
            rp = r12 ** p
            f[row] += w * g * h * rp
            hf[row] += w * rp * (-0.5 * (lg * h + g * lh) + v * g * h)
            if p:
                hf[row] -= w * r12 ** (p - 2) * (p * (p + 1) * g * h + p * (dg * h + g * dh))
    return f, hf, r12


# ---------------------------------------------------------------- fit and test

def fit(points, a, terms, weighted):
    """Coefficients that minimise |r|^2, or int r12 r^2, on the given points."""
    r1, r2, w = points
    f, hf, r12 = evaluate(r1, r2, a, terms)
    f, hf = f * np.sqrt(w), hf * np.sqrt(w)
    scale = 1 / np.linalg.norm(f, axis=1)
    f, hf = f * scale[:, None], hf * scale[:, None]
    s, U = np.linalg.eigh(f @ f.T)
    keep = s > 1e-13 * s[-1]
    T = U[:, keep] / np.sqrt(s[keep])
    f, hf = T.T @ f, T.T @ hf
    e = EXACT                      # any number near the energy will do as a starting point
    for _ in range(3):
        r = (hf - e * f) * (np.sqrt(r12) if weighted else 1)
        c = np.linalg.eigh(r @ r.T)[1][:, 0]
        e = (c @ f) @ (c @ hf) / ((c @ f) @ (c @ f))
    return scale * (T @ c), s[-1] / s[0]


def test(c, a, terms, log2n, seeds):
    """E, |r|^2 and int r12 r^2 with their standard errors, on independent points."""
    rows = []
    for seed in seeds:
        r1, r2, w = sample(log2n, seed)
        f, hf, r12 = evaluate(r1, r2, a, terms, c)
        f, hf = f[0], hf[0]
        norm = (w * f * f).sum()
        e = (w * f * hf).sum() / norm
        r = hf - e * f
        rows.append((e, (w * r * r).sum() / norm, (w * r12 * r * r).sum() / norm))
    rows = np.array(rows)
    error = rows.std(0, ddof=1) / np.sqrt(len(rows)) if len(rows) > 1 else np.full(3, np.nan)
    return rows.mean(0), error


def main(omegas):
    print(f"E0 = {E0:.6f}, rho = {RHO:.6f}; widths = E - lower bound, in mHa; +- is one standard error")
    print("omega   n   a     fit       E                      |r|^2              int r12 r^2        Temple  weighted   s")
    for omega in omegas:
        terms = basis(omega)
        train = sample(15 if omega < 5 else 16, 1)
        for weighted in (False, True):
            start = time.process_time()
            best = None
            for a in (0.8, 0.9, 1.0, 1.1, 1.2):
                c, _ = fit(train, a, terms, weighted)
                (e, var, tau), _ = test(c, a, terms, 15, (2,))
                score = tau if weighted else var
                if best is None or score < best[0]:
                    best = score, a, c
            _, a, c = best
            (e, var, tau), err = test(c, a, terms, 16, range(10, 18))
            widths = 1000 * (e - temple(e, var)), 1000 * (e - weighted_bound(e, tau))
            print(f"{omega:4d} {len(terms):4d}  {a:.1f}  {'r12' if weighted else '1  '}  {e:.7f} +- {err[0]:.1e}  "
                  f"{var:.3e} +- {err[1]:.0e}  {tau:.3e} +- {err[2]:.0e}  {widths[0]:6.2f}  {widths[1]:6.2f}  "
                  f"{time.process_time() - start:.0f}", flush=True)


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]] or [2, 3, 4, 5])
