"""B0, R, q, |sigma - s|^2 and bounds from below for e and tau, for trial data with few waves, in floats, for comparison with energy.py. Nothing here is
an enclosure.

    uv run python experiments/diamond_energy/direct.py          the small case, both ways

The functions of this file use numpy and no program of the repository; only `main`, which prints both ways, imports energy.py and takes the small trial
from make_trial.py. The crystal, the ion, the lattice, the decoding of the trial file and the formulas are
written here again. What is done otherwise: structure factors are sums of exp(-i G.r) over the two atoms, at any origin, in complex numbers;
the operations of the crystal are x -> x T + t with a translation t found from the positions of the atoms, and the density is averaged with exp(i G.t);
no sign rule occurs. H(k) is a dense matrix on all rows. The Taylor polynomial of exp(-R^2 |c + x|^2 / 2) comes from the recurrence in the one
variable s of exp(-R^2 |c + s x|^2 / 2). R comes from the vector H U - U X, and the Gauss rule has more points on each axis.
"""
import itertools
import sys
from pathlib import Path

import numpy as np

A = 3.566810 / 0.529177210903                                                  # bohr
UNIT, OMEGA = 2 * np.pi / A, A**3 / 4
ATOMS = A / 8 * np.array([[1.0, 1, 1], [-1, -1, -1]])                           # the origin in the middle of a bond
Z, RLOC, C1, C2 = 4, 0.34883045, -8.51377110, 1.22843203                        # GTH-PADE-q4, hartree
RS, H = 0.30455321, 2 * 9.52284179                                             # H in Ry
L, K, U, W, X = (np.array(x) for x in ((.5, .5, .5), (.75, .75, 0), (1, .25, .25), (1, .5, 0), (1.0, 0, 0)))
WEDGES = ((L, K, W), (L, U, W), (X, U, W))
CENTRE = UNIT * np.array([0.5, 0.25, 0.0])
OPERATIONS = [np.eye(3)[list(p)] * np.array(s)[:, None] for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]


def lattice(bound):
    """Integer triples m of one parity with |m|^2 <= bound; G = UNIT m. The order is that of the trial file: by |m|^2, then by the coordinates g_i with
    m = (-g1 + g2 + g3, g1 - g2 + g3, g1 + g2 - g3)."""
    k = int(bound**0.5) + 1
    m = np.array([x for x in itertools.product(range(-k, k + 1), repeat=3) if x[0] % 2 == x[1] % 2 == x[2] % 2 and sum(y * y for y in x) <= bound])
    g = np.stack((m[:, 1] + m[:, 2], m[:, 0] + m[:, 2], m[:, 0] + m[:, 1]), 1) // 2
    return m[np.lexsort((g[:, 2], g[:, 1], g[:, 0], (m * m).sum(1)))]


def integers(planes, *shape):
    """Eight planes of bytes, zigzag."""
    z = sum(planes[i].astype(object) << (8 * i) for i in range(8))
    return np.array([(x >> 1) if x % 2 == 0 else -((x + 1) >> 1) for x in z], dtype=object).reshape(shape)


def local(q2):
    """The local part of one ion, Ry, without the structure factor."""
    x = q2 * RLOC**2
    return 2 / OMEGA * np.exp(-x / 2) * (-4 * np.pi * Z / q2 + (2 * np.pi)**1.5 * RLOC**3 * (C1 + C2 * (3 - x)))


def structure(m, atoms):
    """exp(-i G.r) at each atom: rows m by atoms."""
    return np.exp(-1j * UNIT * m @ atoms.T)


def taylor(cart, k, d):
    """The Taylor polynomial of total degree d about CENTRE of exp(-R^2 |k + G|^2 / 2), at k."""
    c, x = cart + CENTRE, k - CENTRE
    b, a = RS**2 * c @ x, RS**2 * (x @ x)
    now, before = np.exp(-RS**2 * (c**2).sum(1) / 2), 0.0
    total = now.copy()
    for j in range(d):                                                          # f' = -(b + a s) f
        now, before = -(b * now + a * before) / (j + 1), now
        total += now
    return total


def projectors(m, k, atoms, d=None):
    """One column for each atom."""
    cart = UNIT * m
    g = np.exp(-RS**2 * ((cart + k)**2).sum(1) / 2) if d is None else taylor(cart, k, d)
    return (8**0.5 * np.pi**0.75 * RS**1.5 / OMEGA**0.5 * g)[:, None] * structure(m, atoms)


class Case:
    """The trial data, with the origin moved to `origin` (bohr)."""

    def __init__(self, data, origin=(0, 0, 0)):
        self.atoms = ATOMS - np.array(origin)
        self.m = lattice(int(data["nk"]))
        self.nq = int(data["nq"])
        phase = np.exp(1j * UNIT * self.m @ np.array(origin))                      # of a function moved by -origin
        self.u = (integers(data["u"], int(data["columns"]), len(self.m)).astype(float) * 2.0**-34 * 2.0**data["shift"][:, None]).T * phase[:, None]
        self.c = [data[f"c{i}"] for i in range(3)]
        # the density: the value of a star is that at m1 >= m2 >= |m3|-like representatives, moved by the operations
        self.s = {}
        s = integers(data["s"], len(data["stars"])).astype(float) * 2.0**-56
        self.moves = [(t, self.translation(t)) for t in OPERATIONS]
        for name, value in zip(data["stars"], s, strict=True):
            at = value * np.exp(1j * UNIT * name @ np.array(origin))
            for t, move in self.moves:                                            # s(G) = exp(i G T.t) s(G T)
                image = name @ t
                self.s[tuple(np.rint(image).astype(int))] = at * np.exp(-1j * UNIT * image @ move)

    def translation(self, t):
        """t with {atoms} T + t = {atoms} up to the lattice."""
        for b in self.atoms:
            move = b - self.atoms[0] @ t
            back = self.atoms[1] @ t + move
            if any(np.allclose(np.exp(1j * UNIT * lattice(3) @ (back - a)), 1) for a in self.atoms if not np.allclose(a, b)):
                return move
        raise ValueError("no operation of the crystal")

    def density(self, m):
        return np.array([self.s.get(tuple(x), 0) for x in m.tolist()])

    def potential(self, m):
        """V + h s, and 0 beyond nq and at G = 0."""
        n = (m * m).sum(1)
        q2 = UNIT**2 * np.maximum(n, 1)
        return np.where((n > 0) & (n <= self.nq), local(q2) * structure(m, self.atoms).sum(1) + 8 * np.pi / OMEGA / q2 * self.density(m), 0)


def place(wedge, t):
    """k and the density of the mean over the wedge, at t in [-1, 1]^3."""
    u, v, w = (1 + np.array(t)) / 2
    a, b, c = WEDGES[wedge]
    return UNIT * (u * (1 - v) * a + u * v * (1 - w) * b + u * v * w * c), 6 * u * u * v / 8


def share(wedge):
    return abs(np.linalg.det(np.array(WEDGES[wedge]))) / 6 * 48 / 4               # the zone has the volume 4 in these units


def bands(c, t):
    a, b, e = (np.polynomial.chebyshev.chebvander(np.array([y]), size - 1)[0] for y, size in zip(t, c.shape, strict=False))
    return np.einsum("a,b,c,abcnr->rn", a, b, e, c)


def distance(case, c):
    """|sigma - s|^2 with the weights 8 pi / (Omega |G|^2). sigma: the density of 2 c in the columns, averaged over the operations of the crystal."""
    total, left = {}, case.u @ c @ case.u.conj().T
    for i, x in enumerate(case.m):
        for j, y in enumerate(case.m):
            key = tuple(x - y)
            total[key] = total.get(key, 0) + 2 * left[i, j]
    out = 0.0
    for key in set(total) | set(case.s):
        g = np.array(key)
        if g.any():
            mean = np.mean([np.exp(1j * UNIT * (g @ t) @ move) * total.get(tuple(np.rint(g @ t).astype(int)), 0) for t, move in case.moves])
            out += 8 * np.pi / OMEGA / (UNIT**2 * (g @ g)) * abs(mean - case.s.get(key, 0))**2
    return out


def dense(case, rows, k, d=None, reach=None):
    """H(k) on the rows; d, reach: with the Taylor polynomial of the projectors on |G| <= reach."""
    diff = rows[:, None] - rows[None]
    low = diff.reshape(-1, 3)
    names, back = np.unique(low, axis=0, return_inverse=True)
    h = case.potential(names)[back].reshape(len(rows), len(rows)) + np.diag(((UNIT * rows + k)**2).sum(1))
    p = projectors(rows, k, case.atoms, d)
    if reach:
        p = np.where((UNIT**2 * (rows**2).sum(1) <= reach**2)[:, None], p, 0)
    return h + H * p @ p.conj().T


def integrate(data, nu, d, reach, extra=2, origin=(0, 0, 0)):
    """(B0, R, q, largest eigenvalue of M_nu at the Gauss points, |sigma - s|^2)."""
    case = Case(data, origin)
    top = max(int(reach**2 / UNIT**2), int((int(data["nk"])**0.5 + case.nq**0.5)**2) + 1)            # every row that H U can reach
    rows = lattice(top)
    near = UNIT**2 * (rows**2).sum(1) <= reach**2
    u = np.zeros((len(rows), case.u.shape[1]), dtype=complex)
    u[:len(case.u)] = case.u
    fixed = (dense(case, rows, np.zeros(3)) - H * (lambda p: p @ p.conj().T)(projectors(rows, np.zeros(3), case.atoms))
             - np.diag((UNIT**2 * (rows**2).sum(1)))) @ u
    total, density, most = np.zeros(4), 0, -np.inf
    cheb, gauss = np.polynomial.chebyshev, np.polynomial.legendre.leggauss
    for i, c in enumerate(case.c):
        def parts(t):
            k = place(i, t)[0]
            y = bands(c, t)
            uy = u @ y
            p = np.where(near[:, None], projectors(rows, k, case.atoms, d), 0)
            hu = fixed @ y + ((UNIT * rows + k)**2).sum(1)[:, None] * uy + H * p @ (p.conj().T @ uy)
            s = uy.conj().T @ uy
            return y, uy, hu - nu * uy, s, uy.conj().T @ hu - nu * s
        degree = [size - 1 for size in c.shape[:3]]
        sizes = [2 * m + max(2, 2 * d) + 1 for m in degree]                    # M as a polynomial, by a discrete transform
        nodes = [np.cos(np.pi * (np.arange(s) + 0.5) / s) for s in sizes]
        m = np.array([parts(t)[4] for t in itertools.product(*nodes)]).reshape(*sizes, 4, 4)
        for axis, (s, node) in enumerate(zip(sizes, nodes, strict=True)):
            f = 2 / s * cheb.chebvander(node, s - 1).T
            f[0] /= 2
            m = np.moveaxis(np.tensordot(f, m, (1, axis)), 0, axis)
        m = m[tuple(slice(2 * x + 3) for x in degree)]
        rules = [gauss((max(6 * x + 4, 2 * x + 4 * d) + jac) // 2 + 1 + extra) for x, jac in zip(degree, (2, 1, 0), strict=True)]
        for (t1, w1), (t2, w2), (t3, w3) in itertools.product(*[list(zip(*r, strict=True)) for r in rules]):
            t = (t1, t2, t3)
            w = w1 * w2 * w3 * place(i, t)[1] * share(i)
            y, uy, hu, s, mm = parts(t)
            x = np.einsum("a,b,c,abcij->ij", *(cheb.chebvander(np.array([z]), n - 1)[0] for z, n in zip(t, m.shape, strict=False)), m)
            f = s - np.eye(4)
            density = density + w * y @ (2 * np.eye(4) - s) @ y.conj().T
            total += w * np.array([np.trace((np.eye(4) - f) @ mm).real, (abs(hu - uy @ x)**2).sum(), (abs(f)**2).sum(), 1])
            most = max(most, np.linalg.eigvalsh((mm + mm.conj().T) / 2)[-1])
    assert abs(total[3] - 1) < 1e-12
    own = sum(8 * np.pi / OMEGA / (UNIT**2 * np.dot(g, g)) * abs(x)**2 for g, x in case.s.items() if any(g))
    return 8 * nu + 2 * total[0] - own / 2, total[1], total[2], most, distance(case, density)


def scalars(data, wedge, t, operation=None, origin=(0, 0, 0), d=None, reach=None):
    """S and M = U* H U at the point t of a wedge, or at its image under an operation x -> x T + move of the crystal with the frame moved by that
    operation. No sign rule: the phase is exp(-i G.move). d, reach: with the Taylor polynomial of the projectors, in the wedge only."""
    case = Case(data, origin)
    k, y = place(wedge, t)[0], bands(case.c[wedge], t)
    psi, rows = case.u @ y, case.m
    if operation is not None:
        assert d is None, "the polynomial is that of the wedge"
        turn, move = case.moves[operation]
        rows = np.rint(rows @ turn).astype(int)
        psi, k = psi * np.exp(-1j * UNIT * rows @ move)[:, None], k @ turn
    return psi.conj().T @ psi, psi.conj().T @ dense(case, rows, k, d, reach) @ psi


def below(data, d, reach, points=3):
    """Numbers that e and tau must exceed: the largest |P P* - P~ P~*| h at a few points of each wedge, by the 4 x 4 problem in the range of both, and the
    sum of |V_G| over a shell beyond nq."""
    rows = lattice(int((reach + 4)**2 / UNIT**2))
    near = UNIT**2 * (rows**2).sum(1) <= reach**2
    e = 0.0
    for i in range(3):
        for t in itertools.product(np.linspace(-1, 1, points), repeat=3):
            k = place(i, t)[0]
            p, q = projectors(rows, k, ATOMS), np.where(near[:, None], projectors(rows, k, ATOMS, d), 0)
            # p p* - q q* = (p - q) p* + q (p - q)*, so that equal digits are not subtracted in the product
            both, gap = np.concatenate((p, q), 1), p - q
            core = np.linalg.qr(both)[0]
            a, b, c = core.conj().T @ gap, core.conj().T @ p, core.conj().T @ q
            e = max(e, H * np.linalg.norm(a @ b.conj().T + c @ a.conj().T, 2))
    nq = int(data["nq"])
    m = lattice(4 * nq)
    m = m[(m * m).sum(1) > nq]
    return e, float(abs(local(UNIT**2 * (m * m).sum(1)) * structure(m, ATOMS).sum(1)).sum())


CASE = {"nk": 11, "nq": 12, "r": 10, "degrees": (1, 1, 1)}
DEGREE, REACH, NU, GAP = 2, 9, 3, 80                      # crude, so beta' only has to be large enough for the program to go on


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from fractions import Fraction

    import energy
    import make_trial
    data = make_trial.small(**CASE)
    a = energy.check(data, gap=Fraction(GAP), nu=Fraction(NU), degree=DEGREE, reach=REACH)
    for key in ("numbers", "e_parts", "terms", "lower_decimal", "upper_decimal", "gauss_points"):
        print(key, a[key])
    print("direct:", integrate(data, NU, DEGREE, REACH))
    print("origin at an atom:", integrate(data, NU, DEGREE, REACH, origin=ATOMS[0]))
    print("below e and tau:", below(data, DEGREE, REACH))
    return 0


if __name__ == "__main__":
    sys.exit(main())
