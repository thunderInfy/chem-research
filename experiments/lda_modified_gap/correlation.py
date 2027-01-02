"""How much correlation adds to the constant of the exchange energy in the second-order term (floats).

    uv run experiments/lda_modified_gap/correlation.py

For an energy density e(rho) = rho eps(r_s), prints q(r_s) = -(9/4) rho^(2/3) e''(rho) / c. Exchange alone has q = 1 at every density, and
-e'' <= (4/9) q c rho^(-2/3) is all that the proofs use. With x = ln r_s: q = (3/(4c)) (4 pi/3)^(1/3) r_s (eps_x - eps_xx/3).
Unpolarised fits, Hartree: Perdew and Zunger (1981), Perdew and Wang (1992), Vosko, Wilk and Nusair (1980), form 5.
"""
import math

import numpy as np

CX = 0.75 * (3 / math.pi) ** (1 / 3)


def pz_low(r):
    return -0.1423 / (1 + 1.0529 * r**0.5 + 0.3334 * r)


def pz_high(r):
    return 0.0311 * np.log(r) - 0.048 + 0.0020 * r * np.log(r) - 0.0116 * r


def pw(r):
    s = r**0.5
    return -2 * 0.0310907 * (1 + 0.21370 * r) * np.log1p(1 / (2 * 0.0310907 * (7.5957 * s + 3.5876 * r + 1.6382 * r * s + 0.49294 * r * r)))


def vwn(r):
    A, x0, b, c = 0.0310907, -0.10498, 3.72744, 12.9352
    x, Q = r**0.5, (4 * c - b * b) ** 0.5
    X, X0, at = x * x + b * x + c, x0 * x0 + b * x0 + c, np.arctan(Q / (2 * x + b))
    return A * (np.log(x * x / X) + 2 * b / Q * at - b * x0 / X0 * (np.log((x - x0) ** 2 / X) + 2 * (b + 2 * x0) / Q * at))


def q(eps, r, d=1e-3):
    up, mid, down = eps(r * math.exp(d)), eps(r), eps(r * math.exp(-d))
    return 0.75 / CX * (4 * math.pi / 3) ** (1 / 3) * r * ((up - down) / (2 * d) - (up - 2 * mid + down) / d**2 / 3)


def slope(eps, r, d=1e-4):
    """e'(rho) = eps - (1/3) d eps/d ln r_s, the potential."""
    return eps(r) - (eps(r * math.exp(d)) - eps(r * math.exp(-d))) / (6 * d)


def reach(eps, r, step=0.02):
    """sup over s of (loss of correlation from rho to s^2 rho)/(c rho^(4/3) h(s)) at the density of r_s = r: the q that the proofs
    need at a point, where the other density may be anything. s = 1 is left out of the grid; its limit is q(eps, r)."""
    s = np.concatenate([np.arange(1e-4, 1 - step / 2, step), 1 + np.geomspace(step, 100, 400)])
    rho = 3 / (4 * math.pi * r**3)
    change = s**2 * eps(r * s ** (-2 / 3)) - eps(r) - slope(eps, r) * (s**2 - 1)          # of the energy density, over rho
    return float(max((-change / (CX * rho ** (1 / 3) * (s ** (8 / 3) - 4 / 3 * s**2 + 1 / 3))).max(), q(eps, r)))


if __name__ == "__main__":
    print("exchange (check):", q(lambda r: -0.75 * (9 / (4 * math.pi**2)) ** (1 / 3) / r, np.array([0.01, 1.0, 100.0])))
    grid = np.geomspace(1e-3, 1e4, 2000)
    print("r_s        ", *(f"{r:>8g}" for r in (0.01, 0.1, 0.5, 0.99, 1.01, 2, 5, 20, 100, 1000)), "   largest q for r_s <= 10, <= 1e4")
    for name, f in (("PZ81", lambda r: np.where(r < 1, pz_high(r), pz_low(r))), ("PW92", pw), ("VWN5", vwn)):
        kinks = (lambda r: np.where(r < 1, q(pz_high, r), q(pz_low, r))) if name == "PZ81" else (lambda r: q(f, r))
        row, all_ = kinks(np.array([0.01, 0.1, 0.5, 0.99, 1.01, 2, 5, 20, 100, 1000])), kinks(grid)
        print(f"{name:11s}", *(f"{x:8.4f}" for x in row), f"   {all_[grid <= 10].max():.4f} {all_.max():.4f}")
    print("PZ81 at r_s = 1, low minus high density branch: eps", float(pz_low(1.0) - pz_high(1.0)), " e'", float(slope(pz_low, 1.0) - slope(pz_high, 1.0)))

    points = (0.5, 1.5, 3, 5, 8.5, 10, 20, 100, 1000)
    print("the same, sup over the other density:\nr_s        ", *(f"{r:>8g}" for r in points))
    for name, f in (("PW92", pw), ("VWN5", vwn)):
        print(f"{name:11s}", *(f"{reach(f, r):8.4f}" for r in points))
