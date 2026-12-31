"""B0, R and q of trial data with few waves by direct integration in floats, for comparison with energy.py. Nothing here is an enclosure.

    uv run experiments/gaproute_bands/direct.py          the small case of make_argon.py, both ways

What it shares with energy.py: the reader of the trial data and the integers v. What it does otherwise: H(k) is a dense matrix on all rows; the
projectors are those of ../rhfnonlocal/estimate.py, and their Taylor polynomial comes from values on a circle: for p(s) = P(c + s x) the sum of the
first d + 1 Taylor coefficients at s = 0 is the polynomial of total degree d at c + x. M is integrated as a matrix, R from the vector H U - U X, and
the Gauss rule has two points more on each axis.
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import core  # noqa: E402
import energy  # noqa: E402
import make_argon as mk  # noqa: E402
import numpy as np  # noqa: E402
import taylor  # noqa: E402

CENTRE = mk.UNIT * np.array([0.5, 0.25, 0.0])


def polynomial(cart, k, d, circle=0):
    """The Taylor polynomial of total degree d about W/2 of the projectors on the rows cart, at k. With c points on the circle the terms of
    degree c and above are aliased; they fall like (|x| r)^c / sqrt(c!) with |x| r < 0.3, below 1e-14 at d + 14 points."""
    x, total, circle = k - CENTRE, 0, circle or d + 14
    for j in range(circle):
        s = np.exp(2j * np.pi * j / circle)
        total = total + mk.projectors(cart + CENTRE + s * x)[0] * sum(s**-a for a in range(d + 1))
    return (total / circle).real


def fitted(cart, d):
    """polynomial() as a function of k that is cheap to call: its coefficients in x = k - W/2 from its values at random points."""
    powers = [a for a in np.ndindex(d + 1, d + 1, d + 1) if sum(a) <= d]

    def basis(x):
        return np.array([np.prod(x**np.array(a)) for a in powers])
    x = np.random.default_rng(0).uniform(-1, 1, (3 * len(powers), 3)) * mk.UNIT / 2
    scale = np.array([(mk.UNIT / 2)**sum(a) for a in powers])
    values = np.stack([polynomial(cart, CENTRE + y, d) for y in x])
    c, *_ = np.linalg.lstsq(np.array([basis(y) for y in x]) / scale, values.reshape(len(x), -1), rcond=None)
    test = CENTRE + np.array([0.3, -0.2, 0.1])
    assert np.abs((basis(test - CENTRE) / scale @ c).reshape(values.shape[1:]) - polynomial(cart, test, d)).max() < 1e-12
    return lambda k: (basis(k - CENTRE) / scale @ c).reshape(values.shape[1:])


def distance(g, u, c, n_v, s):
    """|sigma - s|^2 in the norm with weights 8 pi / (Omega |G|^2), sigma the density of the matrix 2 c in the columns u, averaged over the 48
    operations. s on the vectors 0 < N <= n_v in the order of core.lattice."""
    e, z = np.linalg.eigh(c)
    b = u @ (z * np.sqrt(np.clip(e, 0, None)))
    big, n, cart = mk.waves(max(n_v, 4 * int((((g @ taylor.RECIPROCAL)**2).sum(1)).max())))
    shape = [mk.sf.next_fast_len(int(x), real=True) for x in np.abs(g).max(0) + np.abs(big).max(0) + np.abs(g).max(0) + 2]
    total = 0
    for column in b.T:
        f = np.zeros(shape)
        f[tuple((g % shape).T)] = column
        total = total + np.abs(mk.sf.rfftn(f))**2
    total = 2 * mk.sf.irfftn(total, shape)
    # a vector whose image leaves the box holds 0: the density vanishes there
    half = np.abs(g).max(0) * 2

    def at(x):
        return np.where((np.abs(x) <= half).all(1), total[tuple((x % shape).T)], 0.0)
    sigma = np.mean([at(big @ t) for t in core.group(energy.AR)], axis=0)[1:]
    sigma[:len(s)] -= s
    return float((8 * np.pi / mk.OMEGA / (cart[1:]**2).sum(1) * sigma**2).sum())


def integrate(data, nu, d, reach, extra=2):
    """(B0, R, q, largest eigenvalue of M_nu at the Gauss points, |sigma - s|_h^2)."""
    from flint import ctx
    ctx.prec = energy.PREC
    t = energy.read(data)
    pot = energy.potential(energy.AR, energy.ARGON, t.nq, t.stars)
    v = np.ldexp(pot.v.astype(float), -core.V_BITS)
    far = max(int(reach**2 / mk.UNIT**2), int((int(data["nk"])**0.5 + t.nq**0.5)**2) + 1)       # every row that H U can reach
    g, n, cart = mk.waves(far)
    near = (cart**2).sum(1) <= reach**2
    u = np.zeros((len(g), len(t.u)))
    u[:t.u.shape[1]] = np.ldexp(t.u.T.astype(float), -core.U_BITS)
    vu = mk.convolve(g[:t.u.shape[1]], u[:t.u.shape[1]], g, pot.g, v)
    h = np.array([[float(x) for x in row] for row in taylor.bounds.columns()[1]])
    assert np.allclose(h, mk.projectors(cart[:1])[1], atol=1e-6), "the h of the two programs"
    p_of = fitted(cart[near], d)
    total, density = np.zeros(4), 0
    top = -np.inf
    for wedge, share, c in zip(energy.AR.wedges, core.shares(energy.AR), t.frames, strict=True):
        cheb, gauss = np.polynomial.chebyshev, np.polynomial.legendre.leggauss

        def bands(x):
            a, b, e = (cheb.chebvander(np.array([y]), size - 1)[0] for y, size in zip(x, c.shape, strict=False))
            return np.einsum("a,b,c,abcnr->rn", a, b, e, c)

        def parts(x):
            k = mk.place(wedge, (1 + np.array(x)) / 2)
            y = bands(x)
            p = p_of(k)
            uy = u @ y
            hu = vu @ y + ((cart + k)**2).sum(1)[:, None] * uy
            hu[near] += p @ (h @ (p.T @ uy[near]))
            s = uy.T @ uy
            return uy, hu - nu * uy, s, uy.T @ hu - nu * s
        # X: the Chebyshev coefficients of M_nu up to 2 m + 2, by a discrete transform on enough points
        sizes = [2 * (size - 1) + max(2, 2 * d) + 1 for size in c.shape[:3]]
        nodes = [np.cos(np.pi * (np.arange(s) + 0.5) / s) for s in sizes]
        m = np.array([parts(x)[3] for x in mk.fl.cube(*nodes)]).reshape(*sizes, 4, 4)
        for axis, (s, node) in enumerate(zip(sizes, nodes, strict=True)):
            f = 2 / s * cheb.chebvander(node, s - 1).T
            f[0] /= 2
            m = np.moveaxis(np.tensordot(f, m, (1, axis)), 0, axis)
        m = m[tuple(slice(2 * (size - 1) + 3) for size in c.shape[:3])]
        orders = [k + extra for k in energy.gauss_orders(energy.AR, c.shape[:3], d)]
        rules = [gauss(k) for k in orders]
        points = mk.fl.cube(*[r[0] for r in rules])
        weights = np.einsum("i,j,k->ijk", *[r[1] for r in rules]).ravel() / 8
        for x, w in zip(points, weights, strict=True):
            w = w * 6 * ((1 + x[0]) / 2)**2 * (1 + x[1]) / 2 * float(share)
            uy, hu, s, mm = parts(x)
            xx = np.einsum("a,b,c,abcij->ij", *(cheb.chebvander(np.array([y]), k - 1)[0] for y, k in zip(x, m.shape, strict=False)), m)
            f = s - np.eye(4)
            y = bands(x)
            density = density + w * y @ (2 * np.eye(4) - s) @ y.T
            total += w * np.array([np.trace((np.eye(4) - f) @ mm), ((hu - uy @ xx)**2).sum(), (f**2).sum(), 1])
            top = max(top, np.linalg.eigvalsh((mm + mm.T) / 2)[-1])
    assert abs(total[3] - 1) < 1e-12
    m = t.u.shape[1]
    away = distance(g[:m], u[:m], density, t.nq, np.ldexp(pot.s.astype(float), -core.V_BITS))
    return 8 * nu + 2 * total[0] - float(pot.s_norm2.mid()) / 2, total[1], total[2], top, away


CASE = {"nk": 11, "nq": 12, "r": 10, "degrees": (1, 1, 1), "width": 0.9}


def main():
    data = mk.small(**CASE)
    d, reach, nu = 2, 9, Fr(3)                    # so crude that e = 31 Ry: beta' only has to be large enough for the program to go on
    a = energy.check(data, gap=nu + 60, nu=nu, degree=d, reach=reach)
    print({k: a[k] for k in ("B0", "R", "q", "mu", "eps", "e", "e_parts", "terms", "lower_decimal", "upper_decimal", "gauss_points")})
    print("direct:", integrate(data, float(nu), d, reach))
    return 0


if __name__ == "__main__":
    sys.exit(main())
