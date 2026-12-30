"""The joint step of kinetic part and projectors on one plane wave, for argon. Floats, no proof.

On the wave D parallel to zeta, |D| = q, the diagonal element of T_u^(-1/2) (2 zeta.D + E(zeta)) T_u^(-1/2) is |zeta| (2 q + v'(q)) / (q^2 + u)
to first order, v(q) = v(q, q) the diagonal of the projectors in Ry. It bounds the norm from below. At q = sqrt(u) the kinetic part alone gives
|zeta| / sqrt(u), so a slope of at most 1/sqrt(u) needs v'(sqrt(u)) <= 0. This says nothing on the coupling between different waves.

The formulas for the projectors are typed again from Hartwigsen, Goedecker and Hutter (1998), not taken from estimate.py. One atom per fcc cell.
Run: uv run python experiments/rhfnonlocal/diagv.py"""
import numpy as np

OMEGA = 10.04**3 / 4                                                              # cell volume, bohr^3
R0, R1 = 0.31738081, 0.35161921
H0 = 2 * np.array([[10.24948699, -2.16984522], [-2.16984522, 5.60251627]])         # s channel, Ry
H1 = 2 * 4.97880101                                                               # p channel, Ry


def v(q, p):
    """v(q, p) for parallel waves of lengths q and p."""
    def s(q):
        return np.pi**1.25 * np.exp(-q * q * R0 * R0 / 2) * np.array([4 * (2 * R0**3)**.5, 8 * (2 * R0**3 / 15)**.5 * (3 - q * q * R0 * R0)])

    def t(q):
        return np.pi**1.25 * 8 * (R1**5 / 3)**.5 * q * np.exp(-q * q * R1 * R1 / 2)
    return (s(q) @ H0 @ s(p) + 3 * H1 * t(q) * t(p)) / (4 * np.pi * OMEGA)


def dv(q, step=1e-5):
    """Derivative of v(q, q) along q, by a central difference."""
    return (v(q + step, q + step) - v(q - step, q - step)) / (2 * step)


def slope(u):
    """Slope of the joint step on the wave q = sqrt(u), times sqrt(u). The kinetic part alone gives 1."""
    return 1 + dv(u**.5) / (2 * u**.5)


if __name__ == "__main__":
    grid = np.linspace(0.02, 12, 1199)
    print("largest dv/dq on q = 0.02 to 12:", max(dv(q) for q in grid))
    for u in (.1, .25, .5, 1, 2, 3, 4, 6, 8, 12, 20, 30):
        print(f"u {u:5}  v {v(u**.5, u**.5):.5f}  dv/dq {dv(u**.5):+.5f}  slope*sqrt(u) {slope(u):.5f}")
