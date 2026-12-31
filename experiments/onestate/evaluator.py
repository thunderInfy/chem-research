"""The energy functional (C) of notes/theorems.md for one explicit state, in Ry per cell, in floating point. A test, not a proof.

Written from the definition: nothing is imported from the crystal programs, and no number is taken from them. Lengths in bohr.

  E = 2 mean_k Tr (-i grad + k)^2 g_k + int V rho + D(rho, rho)/2,
  V_G = (2/Omega) e^(-q^2/2) [-4 pi Z/|G|^2 + (2 pi)^(3/2) r^3 (C1 + C2 (3 - q^2))] sum_j e^(-i G t_j),  q = |G| r, G != 0,
  D(f, f) = (8 pi/Omega) sum_{G != 0} |f_G|^2/|G|^2,  f_G = int_cell f e^(-i G x) dx.

A state is a list of blocks (weight, k, G, C): plane waves k + G (G in integer coordinates) and columns C, orthonormal here. The weights add up
to 1. A block stands for the cell of the k-grid around k, with the same periodic functions at every point of it (`spread` adds its kinetic energy),
and the state is averaged over the space group, which is found here from the lattice and the atoms.

Second route for the potential and the Hartree energy, `local_real` and `hartree_real`: sums over atoms and quadrature in real space, from the
potential as a function of the distance and from 2/|x|. They contain no 4 pi/G^2, no Omega in a coefficient and no structure factor.
"""
from dataclasses import dataclass, field, replace
from itertools import product

import numpy as np
from scipy.special import erf, erfc

A_FCC, A2_HCP = 7.4, 27.38


@dataclass(frozen=True)
class Crystal:
    name: str
    a: np.ndarray                                                             # rows: primitive vectors
    atoms: np.ndarray                                                         # Cartesian
    N: int                                                                    # doubly occupied bands
    Z: float = 2.
    r: float = .2
    C1: float = -9.11202340
    C2: float = 1.69836797
    hartree_factor: float = 8 * np.pi                                         # changed only to see whether the comparison notices
    b: np.ndarray = field(init=False)
    omega: float = field(init=False)

    def __post_init__(self):
        object.__setattr__(self, "b", 2 * np.pi * np.linalg.inv(self.a).T)
        object.__setattr__(self, "omega", abs(np.linalg.det(self.a)))

    def atom(self, g2):
        """The transform of the potential of one atom, int v(x) e^(-iGx) dx, in Ry bohr^3."""
        q2 = g2 * self.r**2
        return 2 * np.exp(-q2 / 2) * (-4 * np.pi * self.Z / g2 + (2 * np.pi)**1.5 * self.r**3 * (self.C1 + self.C2 * (3 - q2)))

    def V(self, G):
        """V_G for integer coordinates G (rows), 0 at G = 0."""
        G = np.asarray(G) @ self.b
        g2 = (G**2).sum(-1)
        zero = g2 < 1e-12
        phase = np.exp(-1j * G @ self.atoms.T).sum(-1)
        return np.where(zero, 0, self.atom(np.where(zero, 1, g2)) * phase / self.omega)

    def W(self, G, f):
        """The coefficients (8 pi/Omega) f_G/|G|^2, 0 at G = 0."""
        g2 = ((np.asarray(G) @ self.b)**2).sum(-1)
        zero = g2 < 1e-12
        return np.where(zero, 0, self.hartree_factor / self.omega * f / np.where(zero, 1, g2))


def fcc():
    a = A_FCC / 2
    return Crystal("fcc", a * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0.]]), np.zeros((1, 3)), 1)


def hcp():
    a, c = A2_HCP**.5, (A2_HCP * 8 / 3)**.5
    A = np.array([[a, 0, 0], [-a / 2, a * 3**.5 / 2, 0], [0, 0, c]])
    t = np.array([1 / 3, 2 / 3, 1 / 4]) @ A
    return Crystal("hcp", A, np.array([t, -t]), 2)


def larger(crystal, S):
    """The same crystal with the cell S a, S an integer matrix: |det S| times the atoms and the bands."""
    S = np.array(S)
    n, inverse = round(abs(np.linalg.det(S))), np.linalg.inv(S)
    shifts = np.array([x for x in product(range(-6, 7), repeat=3) if ((np.array(x) @ inverse > -1e-9) & (np.array(x) @ inverse < 1 - 1e-9)).all()])
    assert len(shifts) == n
    atoms = (shifts[:, None] @ crystal.a + crystal.atoms[None]).reshape(-1, 3)
    return replace(crystal, name=f"{crystal.name}, {n} cells", a=S @ crystal.a, atoms=atoms, N=n * crystal.N)


# --- states -----------------------------------------------------------------------------------------------------------------------------------

E1, E2, E3 = np.array([.36, .48, .8]), np.array([.8, -.6, 0]), np.array([.48, .64, -.6])      # three unit vectors along no axis of the crystals


def formula(crystal, p, alpha=.35):
    """The columns of the test state at the Cartesian momenta p = k + G, one formula for both crystals:
    e^(-alpha p^2) (1 + p.e1/4 + (p.e2)(p.e3)/10) times cos(p.t), and in hcp also times sin(p.t) (1 + p.e2/5); t is the first atom."""
    t = crystal.atoms[0]
    f = np.exp(-alpha * (p**2).sum(1)) * (1 + p @ E1 / 4 + (p @ E2) * (p @ E3) / 10)
    out = [f * np.cos(p @ t)]
    if crystal.N == 2:
        out.append(f * np.sin(p @ t) * (1 + p @ E2 / 5))
    return np.stack(out, 1)


def orthonormal(X):
    return np.linalg.qr(np.asarray(X, float))[0]


def kinetic(crystal, blocks):
    return 2 * sum(w * (((k + G @ crystal.b)**2).sum(1) @ (abs(C)**2)).sum() for w, k, G, C in blocks)


def spread(crystal, m):
    """The kinetic energy of the cells of the grid, 2 N mean of |d|^2 over the Voronoi cell of the lattice b_i/m_i: the function is a polynomial
    on the simplices between 0 and the faces, integrated exactly."""
    from scipy.spatial import ConvexHull, HalfspaceIntersection
    b = crystal.b / np.array(m)[:, None]
    n = np.array([x for x in product(range(-2, 3), repeat=3) if any(x)]) @ b
    corners = HalfspaceIntersection(np.column_stack([n, -(n**2).sum(1) / 2]), np.zeros(3)).intersections
    corners = np.unique(corners.round(10), axis=0)
    total = volume = 0
    for s in ConvexHull(corners).simplices:
        v = corners[s]
        size = abs(np.linalg.det(v)) / 6
        volume += size
        total += size * ((v**2).sum() + (v.sum(0)**2).sum()) / 20             # mean of |x|^2 over the simplex 0, v1, v2, v3
    assert abs(volume - abs(np.linalg.det(b))) < 1e-8 * volume
    return 2 * crystal.N * total / volume


def grid_of(crystal, blocks):
    """Numbers of points for which the products of two functions of a block have no aliasing."""
    return tuple(int(4 * max(abs(G[:, i]).max() for _, _, G, _ in blocks) + 2) for i in range(3))


def density(crystal, blocks, shape=None):
    """rho_G on an FFT box, before the average over the group: index G mod shape."""
    shape = shape or grid_of(crystal, blocks)
    out = np.zeros(shape)
    for w, _, G, C in blocks:
        for c in C.T:
            u = np.zeros(shape, complex)
            u[tuple(G.T)] = c
            out += 2 * w * abs(np.fft.ifftn(u) * u.size)**2
    return np.fft.fftn(out) / out.size                                        # int_cell |psi|^2 = 1: rho_0 = 2 N


def box(shape):
    """The integer vectors of an FFT box, one row each, in the order of ravel."""
    return np.stack(np.meshgrid(*(np.rint(np.fft.fftfreq(n) * n).astype(int) for n in shape), indexing="ij"), -1).reshape(-1, 3)


def group(crystal):
    """All (M, tau): x -> R x + tau maps the atoms onto the atoms; M acts on integer vectors G (rows): R G = (G M) b."""
    a, inverse, out = crystal.a, np.linalg.inv(crystal.a), []
    metric = a @ a.T
    cell = lambda x: x - np.rint(x)
    vectors = [np.array(x) for x in product((-1, 0, 1), repeat=3)]
    rows = [[v for v in vectors if abs(v @ metric @ v - metric[i, i]) < 1e-8] for i in range(3)]
    for rows_ in product(*rows):
        S = np.array(rows_)                                                   # R a_i = sum S_ij a_j
        if abs(S @ metric @ S.T - metric).max() > 1e-8:
            continue
        R = (inverse @ S @ a).T                                               # columns: R x
        M = np.rint(crystal.b @ R.T @ np.linalg.inv(crystal.b)).astype(int)
        moved = crystal.atoms @ R.T
        for t in crystal.atoms:
            tau = t - moved[0]
            away = cell((moved[:, None] + tau - crystal.atoms[None]) @ inverse)
            if (abs(away).max(2).min(1) < 1e-8).all():
                out.append((M, tau))
    return out


def symmetrised(crystal, rho):
    """The mean over the group: (R f)_(RG) = f_G e^(-i RG.tau)."""
    G, out = box(rho.shape), np.zeros(rho.shape, complex)
    values = rho.ravel()
    keep = abs(values) > 1e-15
    G, values = G[keep], values[keep]
    operations = group(crystal)
    for M, tau in operations:
        moved = G @ M
        inside = (2 * abs(moved) < np.array(rho.shape)).all(1)
        assert abs(values[~inside]).max(initial=0) < 1e-12
        np.add.at(out, tuple(moved[inside].T), values[inside] * np.exp(-1j * moved[inside] @ crystal.b @ tau))
    return out / len(operations)


def local(crystal, rho):
    """int V rho = sum V_G conj(rho_G)."""
    return (crystal.V(box(rho.shape)) @ rho.ravel().conj()).real


def D(crystal, f, g=None):
    g = f if g is None else g
    return (crystal.W(box(f.shape), f.ravel()) @ g.ravel().conj()).real


def energy(crystal, blocks, m=None, shape=None):
    """The terms of E in Ry per cell. m: the grid; without it the state is the sum over the points themselves."""
    rho = symmetrised(crystal, density(crystal, blocks, shape))
    out = {"kinetic": kinetic(crystal, blocks) + (spread(crystal, m) if m else 0), "local": local(crystal, rho), "Hartree": D(crystal, rho) / 2}
    return {**out, "total": sum(out.values())}, rho


# --- the second route, in real space ------------------------------------------------------------------------------------------------------------

def lattice_sum(crystal, kernel, centres, shape, reach):
    """sum over R and centres t of kernel(|x - R - t|) at the points of a grid over the cell."""
    x = np.stack(np.meshgrid(*(np.arange(n) / n for n in shape), indexing="ij"), -1).reshape(-1, 3) @ crystal.a
    far = reach + np.linalg.norm(crystal.a, axis=1).sum()
    n = [int(far * np.linalg.norm(b) / (2 * np.pi)) + 1 for b in crystal.b]
    R = np.stack(np.meshgrid(*(np.arange(-i, i + 1) for i in n), indexing="ij"), -1).reshape(-1, 3) @ crystal.a
    out = np.zeros(len(x))
    for t in centres:
        for y in R + t:
            if np.linalg.norm(y - crystal.a.sum(0) / 2) < far:
                d = np.sqrt((x[:, 0] - y[0])**2 + (x[:, 1] - y[1])**2 + (x[:, 2] - y[2])**2)
                near = d < reach
                out[near] += kernel(np.maximum(d[near], 1e-9))
    return out


def radial(f, top, pieces=60, order=20):
    """int_0^top f(r) dr by Gauss-Legendre on pieces that are finer near 0."""
    x, w = np.polynomial.legendre.leggauss(order)
    edge = top * np.linspace(0, 1, pieces + 1)**2
    half = np.diff(edge)[:, None] / 2
    r = edge[:-1, None] + half * (1 + x)
    return (half * w * f(r)).sum()


def on_grid(rho, omega, shape):
    """The values rho(x) = (1/Omega) sum rho_G e^(iGx) on a finer grid."""
    fine, G = np.zeros(shape, complex), box(rho.shape)
    keep = (2 * abs(G) < np.array(shape)).all(1)
    assert abs(rho.ravel()[~keep]).max(initial=0) < 1e-12
    fine[tuple(G[keep].T)] = rho.ravel()[keep]
    return (np.fft.ifftn(fine) * fine.size).real / omega


def smooth(crystal, centres, shape, s, close):
    """The lattice sum of 2 (erf(r/close) - erf(r/s))/r."""
    return lattice_sum(crystal, lambda r: 2 * (erf(r / close) - erf(r / s)) / r, centres, shape, 5 * s)


def points(crystal, step, least=(1, 1, 1)):
    return tuple(max(int(np.ceil(np.linalg.norm(a) / step)), n) for a, n in zip(crystal.a, least))


def local_real(crystal, rho, step=.15, s=7., close=1.5):
    """int_cell V rho from v(r) = 2 (-Z erf(r/(sqrt 2 r_loc))/r + e^(-(r/r_loc)^2/2) (C1 + C2 (r/r_loc)^2)) in Ry, summed over the atoms, without
    the mean of V. The sum converges because 2 Z erf(r/s)/r is added, whose periodic sum is constant up to e^(-|G|^2 s^2/4). Two grids: a fine
    one for r < 5 close, where v is sharp, and a coarse one for the rest."""
    def sharp(r):
        x = r / crystal.r
        return 2 * (crystal.Z * (erf(r / close) - erf(x / 2**.5)) / r + np.exp(-x**2 / 2) * (crystal.C1 + crystal.C2 * x**2))
    fine, coarse = points(crystal, step), points(crystal, .2, rho.shape)
    volume = lambda shape: crystal.omega / np.prod(shape)
    out = lattice_sum(crystal, sharp, crystal.atoms, fine, 6 * close) @ on_grid(rho, crystal.omega, fine).ravel() * volume(fine)
    out -= crystal.Z * smooth(crystal, crystal.atoms, coarse, s, close) @ on_grid(rho, crystal.omega, coarse).ravel() * volume(coarse)
    v = lambda r: sharp(r) - 2 * crystal.Z * (erf(r / close) - erf(r / s)) / r
    mean = len(crystal.atoms) * radial(lambda r: 4 * np.pi * r**2 * v(r), 7 * s) / crystal.omega
    return out - mean * rho.flat[0].real


def hartree_real(crystal, rho, s=7., close=1.5):
    """1/2 int int rho rho' 2/|x - x'| without the mean of the potential: with C(y) = int_cell rho(x) rho(x + y) dx it is 1/2 int C(y) 2/|y| dy over
    all space, 1/|y| replaced by erfc(|y|/s)/|y| (exact up to e^(-|G|^2 s^2/4)). Near 0 in polar coordinates, the smooth rest on a grid."""
    shape = points(crystal, .2, rho.shape)
    f = on_grid(rho, crystal.omega, shape)
    C = (np.fft.ifftn(abs(np.fft.fftn(f))**2)).real * crystal.omega / f.size  # a sum over the points x of the grid, for every y of the grid
    far = (smooth(crystal, np.zeros((1, 3)), shape, s, close) @ C.ravel()) * crystal.omega / f.size
    G = box(shape)
    c = np.fft.fftn(C).ravel().real / C.size
    keep = abs(c) > 1e-12 * abs(c).max()
    G, c = G[keep] @ crystal.b, c[keep]
    z, wz = np.polynomial.legendre.leggauss(48)
    phi = np.pi * np.arange(96) / 48
    u = np.stack([np.outer((1 - z**2)**.5, np.cos(phi)), np.outer((1 - z**2)**.5, np.sin(phi)), np.outer(z, np.ones(96))], -1)[24:].reshape(-1, 3)
    wu = np.repeat(wz[24:], 96) * 2 * np.pi / 96 * 2                          # C is even: half of the sphere, twice
    x, wr = np.polynomial.legendre.leggauss(40)
    r, wr = 3 * close * (1 + x), 3 * close * wr
    phase = u @ G.T
    near = sum(wi * ri * 2 * erfc(ri / close) * (wu @ (np.cos(ri * phase) @ c)) for ri, wi in zip(r, wr))
    mean = (rho.flat[0].real)**2 / crystal.omega * radial(lambda r: 4 * np.pi * r * 2 * erfc(r / s), 7 * s)
    return (near + far - mean) / 2


# --- the constant left out -----------------------------------------------------------------------------------------------------------------------

def omitted(crystal):
    """The constant left out at G = 0, Ry per ATOM: electrons per cell times the mean of sum_j (v(x - t_j) + 2 Z/|x - t_j|), over the atoms.
    From v(r) by quadrature, and from the limit of the transform of one atom without its 1/|G|^2 at a small G."""
    n, r = len(crystal.atoms), crystal.r
    short = radial(lambda x: 4 * np.pi * x**2 * 2 * (crystal.Z * erfc(x / (2**.5 * r)) / x + np.exp(-(x / r)**2 / 2) * (crystal.C1 + crystal.C2 * (x / r)**2)), 14 * r)
    g2 = 1e-4
    limit = crystal.atom(g2) + 8 * np.pi * crystal.Z / g2
    return 2 * crystal.N * short / crystal.omega, 2 * crystal.N * limit / crystal.omega
