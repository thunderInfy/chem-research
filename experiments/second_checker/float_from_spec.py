"""A float test of SPEC.md. It proves nothing.

Written from SPEC.md alone, in numpy, without our checkers: it reads a trial file, builds H(k) at single k, and computes the energy of
the trial state and the numbers B0, q and R of Theorems A and B by Gauss points in k. If a convention in SPEC.md is missing or wrong,
the numbers here differ from those in expected.md.

    python float_from_spec.py cases/argon-a.xz --nu 0.5 --points 5
"""
import argparse
import io
import lzma
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

CORNER = {"O": (0, 0, 0), "X": (1, 0, 0), "W": (1, 0.5, 0), "K": (0.75, 0.75, 0), "L": (0.5, 0.5, 0.5), "U": (1, 0.25, 0.25)}
WEDGES = (("OLKW", 3 / 8), ("OLUW", 3 / 8), ("OXUW", 1 / 4))
N = 4


def sphere(nmax):
    """All m of equal parity with |m|^2 <= nmax, in the order of the files: by |m|^2, then by the reduced coordinates g."""
    b = int(nmax**0.5) + 1
    m = np.stack(np.meshgrid(*[np.arange(-b, b + 1)] * 3, indexing="ij"), -1).reshape(-1, 3)
    m = m[((m[:, 0] - m[:, 1]) % 2 == 0) & ((m[:, 0] - m[:, 2]) % 2 == 0) & ((m**2).sum(1) <= nmax)]
    g = np.stack([m[:, 1] + m[:, 2], m[:, 0] + m[:, 2], m[:, 0] + m[:, 1]], 1) // 2
    return m[np.lexsort((g[:, 2], g[:, 1], g[:, 0], (m**2).sum(1)))]


def sign(m):
    """The sign eps(m) of diamond: s_m = eps(m) s_rep."""
    minus = m < 0
    odd = minus.sum(1) % 2 == 1
    e = np.where(odd[:, None], ~minus, minus)
    return 1 - 2 * ((np.abs(m) * e).sum(1) // 2 % 2)


def unplane(b):
    """Byte planes to int64."""
    z = np.zeros(b.shape[1:], np.uint64)
    for j in range(8):
        z |= b[j].astype(np.uint64) << np.uint64(8 * j)
    return (z >> np.uint64(1)).astype(np.int64) ^ -((z & np.uint64(1)).astype(np.int64))


class Argon:
    name, a, Z, r, C1, C2 = "ar", 10.04, 8, 0.4, -7.1, 0.0
    h = np.zeros((5, 5))
    h[:2, :2] = 2 * np.array([[10.24948699, -2.16984522], [-2.16984522, 5.60251627]])
    h[2:, 2:] = 2 * 4.97880101 * np.eye(3)
    volume, u = a**3 / 4, 2 * np.pi / a

    def columns(self, q, m):
        r0, r1, x = 0.31738081, 0.35161921, (q**2).sum(1)
        s = np.exp(-(r0**2) * x / 2) * np.pi**1.25 / (4 * np.pi) ** 0.5
        p = np.exp(-(r1**2) * x / 2) * np.pi**1.25 * (3 / (4 * np.pi)) ** 0.5 * 8 * (r1**5 / 3) ** 0.5
        out = [s * 4 * (2 * r0**3) ** 0.5, s * 8 * (2 * r0**3 / 15) ** 0.5 * (3 - r0**2 * x), *(p * q[:, i] for i in range(3))]
        return np.stack(out, 1) / self.volume**0.5

    def factor(self, m):
        return np.ones(len(m))

    sign = factor


class Diamond:
    name, a, Z, r, C1, C2 = "diamond", 3.566810 / 0.529177210903, 4, 0.34883045, -8.51377110, 1.22843203
    h = 2 * 9.52284179 * np.eye(2)
    volume, u = a**3 / 4, 2 * np.pi / a

    def columns(self, q, m):
        r = 0.30455321
        f = (2 / self.volume) ** 0.5 * 8**0.5 * np.pi**0.75 * r**1.5 * np.exp(-(r**2) * (q**2).sum(1) / 2)
        t = np.pi * m.sum(1) / 4
        return np.stack([f * np.cos(t), f * np.sin(t)], 1)

    def factor(self, m):
        return 2 * np.cos(np.pi * m.sum(1) / 4)

    def sign(self, m):
        return sign(m)


CRYSTALS = {"ar": Argon, "diamond": Diamond}


def local(cr, m):
    """V_G in Ry, and 0 at G = 0."""
    q2 = (m**2).sum(1) * cr.u**2
    safe = np.where(q2 > 0, q2, 1)
    v = -4 * np.pi * cr.Z / safe + (2 * np.pi) ** 1.5 * cr.r**3 * (cr.C1 + cr.C2 * (3 - q2 * cr.r**2))
    return np.where(q2 > 0, 2 / cr.volume * np.exp(-q2 * cr.r**2 / 2) * v * cr.factor(m), 0)


class Operator:
    """H(k) = |G+k|^2 + v + V_nl(k), with v from a density given by one number for each star up to nq, and v = 0 beyond nq."""

    def __init__(self, cr, nq, stars):
        self.cr, self.nq, self.m = cr, nq, sphere(nq)
        self.reps, self.star = self.order(np.sort(np.abs(self.m), 1)[:, ::-1])
        if len(stars) != len(self.reps):
            raise ValueError((len(stars), len(self.reps)))
        self.s = np.concatenate([[0.0], stars])[self.star] * cr.sign(self.m)
        q2 = (self.m**2).sum(1) * cr.u**2
        self.coulomb = np.where(q2 > 0, 8 * np.pi / cr.volume / np.where(q2 > 0, q2, 1), 0)
        ion = local(cr, self.m)
        self.v, self.v_ion = self.table(ion + self.coulomb * self.s), self.table(ion)

    def order(self, key):
        """Stars numbered from 1 in file order, 0 for G = 0. Argon: by the first member in wave order. Diamond: by |m|^2, then m."""
        reps, first, back = np.unique(key, axis=0, return_index=True, return_inverse=True)
        if self.cr.name == "diamond":
            first = np.argsort(np.lexsort((reps[:, 2], reps[:, 1], reps[:, 0], (reps**2).sum(1))))
        order = np.argsort(first)
        return reps[order][1:], np.argsort(order)[back.ravel()]

    def table(self, x):
        b = int(self.nq**0.5) + 1
        t = np.zeros((2 * b + 1,) * 3)
        t[tuple((self.m + b).T)] = x
        return t

    def block(self, rows, cols, table=None):
        """The matrix v_{G-G'}."""
        t = self.v if table is None else table
        b = t.shape[0] // 2
        d = rows[:, None] - cols[None]
        d = np.where((np.abs(d) <= b).all(-1)[..., None], d, b)  # the corner of the table is 0
        return t[d[..., 0] + b, d[..., 1] + b, d[..., 2] + b]

    def h(self, k, m, v=None):
        """The matrix of H(k) on the waves m; k in units of 2 pi / a."""
        q = self.cr.u * (m + np.asarray(k))
        p = self.cr.columns(q, m)
        return np.diag((q**2).sum(1)) + (self.block(m, m) if v is None else v) + p @ self.cr.h @ p.T

    def star_mean(self, w, gamma):
        """The density of the matrix 2 gamma on the waves w, averaged over the 48 operations, on the vectors up to nq."""
        b = int(2 * (w**2).sum(1).max() ** 0.5) + 1
        t = np.zeros((2 * b + 1,) * 3)
        np.add.at(t, tuple((w[:, None] - w[None] + b).reshape(-1, 3).T), 2 * gamma.ravel())
        pad = max(0, int(self.nq**0.5) + 1 - b)
        t, b = np.pad(t, pad), b + pad
        rho, sg = t[tuple((self.m + b).T)], self.cr.sign(self.m)
        mean = np.bincount(self.star, rho * sg) / np.bincount(self.star)
        if self.cr.name == "diamond":  # the stars that symmetry sets to 0
            reps = np.concatenate([[[0, 0, 0]], self.reps])
            mean[(reps.sum(1) % 4 == 2) & (reps == 0).any(1)] = 0
        return mean[self.star] * sg


def corner(wedge, x):
    """The point k (units 2 pi / a) of the cube coordinates x = (p, v, w)."""
    p, v, w = x
    o, a, b, c = (np.array(CORNER[j], float) for j in WEDGES[wedge][0])
    return o + p * ((1 - v) * a + v * ((1 - w) * b + w * c))


def gauss(points):
    """(wedge, x, k, weight): Gauss points in the cube of each wedge. The weights add up to 1."""
    x, w = np.polynomial.legendre.leggauss(points)
    x, w = (x + 1) / 2, w / 2
    for i, (_, share) in enumerate(WEDGES):
        for j in np.ndindex(points, points, points):
            y = x[list(j)]
            yield i, y, corner(i, y), share * 6 * y[0] ** 2 * y[1] * w[list(j)].prod()


class Trial:
    def __init__(self, path):
        with lzma.open(path) as f, np.load(io.BytesIO(f.read()), allow_pickle=False) as z:
            d = {k: z[k] for k in z.files}
        self.cr = CRYSTALS[str(d["crystal"])]()
        self.nk, self.nq = int(d["nk"]), int(d["nq"])
        self.op = Operator(self.cr, self.nq, unplane(d["s"]) * 2.0**-56)
        if "stars" in d and not np.array_equal(d["stars"], self.op.reps):
            raise ValueError("the stars are not in the order of the spec")
        self.waves = sphere(self.nk)
        self.u = (unplane(d["u"]).reshape(int(d["columns"]), -1) << d["shift"][:, None]).T * 2.0**-34
        self.c = [d[f"c{i}"] for i in range(3)]
        if self.u.shape != (len(self.waves), int(d["columns"])):
            raise ValueError(self.u.shape)

    def coefficients(self, wedge, x):
        """The r x n matrix c(k): a Chebyshev series in 2x - 1."""
        c = self.c[wedge]
        t = [np.cos(np.arange(n) * np.arccos(2 * y - 1)) for n, y in zip(c.shape[:3], x, strict=True)]
        return np.einsum("i,j,l,ijlbr->rb", *t, c)

    def ritz(self, wedge, x):
        """Eigenvalues of H(k) in the span of the four trial orbitals, and the eigenvalues of S."""
        f = self.u @ self.coefficients(wedge, x)
        s = np.linalg.eigh(f.T @ f)
        y = f @ s[1] / s[0] ** 0.5
        return np.linalg.eigvalsh(y.T @ self.op.h(corner(wedge, x), self.waves) @ y), s[0]

    def integrals(self, points=5, nu=0.0):
        """Energy of the trial state, and B0, q, R and the extreme numbers in k, all over Gauss points."""
        op, cr, w, u = self.op, self.cr, self.waves, self.u
        outer = sphere(int((self.nk**0.5 + self.nq**0.5) ** 2) + 1)  # every row where v U can be nonzero
        number = {tuple(x): i for i, x in enumerate(outer.tolist())}
        place = [number[tuple(x)] for x in w.tolist()]
        v, v_ion = op.block(w, w), op.block(w, w, op.v_ion)
        vu = np.concatenate([op.block(part, w) @ u for part in np.array_split(outer, 50)])
        every = sphere(int((30 / cr.u) ** 2))
        gram = cr.columns(cr.u * every, every)
        gram = gram.T @ gram  # of whole projector columns; its change with k is far below rounding
        linear = trace = q = big_r = norm = 0.0
        c1, c2 = np.zeros((2, u.shape[1], u.shape[1]))
        eps, top = 0.0, -np.inf
        for i, x, k, weight in gauss(points):
            c = self.coefficients(i, x)
            frame = u @ c
            s, hk = frame.T @ frame, op.h(k, w, v)
            uhu = frame.T @ hk @ frame
            m, inv, f = uhu - nu * s, np.linalg.inv(s), s - np.eye(N)
            linear += weight * 2 * np.trace(inv @ (uhu - frame.T @ (v - v_ion) @ frame))
            trace += weight * np.trace((np.eye(N) - f) @ m)
            q += weight * (f**2).sum()
            c1 += weight * c @ inv @ c.T
            c2 += weight * c @ (np.eye(N) - f) @ c.T
            norm = max(norm, np.abs(np.linalg.eigvalsh(m)).max())
            eps, top = max(eps, np.abs(np.linalg.eigvalsh(f)).max()), max(top, np.linalg.eigvalsh(m).max())
            p = cr.columns(cr.u * (outer + k), outer)
            hp = cr.h @ (p[place].T @ frame)
            res = vu @ c + p @ hp
            res[place] += ((cr.u * (w + k)) ** 2).sum(1)[:, None] * frame - frame @ (inv @ uhu)
            big_r += weight * ((res**2).sum() + np.trace(hp.T @ (gram - p.T @ p) @ hp))
        rho, sigma = op.star_mean(w, u @ c1 @ u.T), op.star_mean(w, u @ c2 @ u.T)
        hartree = 0.5 * (op.coulomb * rho**2).sum()
        return {
            "energy": linear + hartree,
            "linear": linear,
            "hartree": hartree,
            "charge": 2 * np.trace(u @ c1 @ u.T),
            "B0": 2 * nu * N + 2 * trace - (op.coulomb * op.s**2).sum() / 2,
            "q": q,
            "R": big_r,
            "distance": (op.coulomb * (sigma - op.s) ** 2).sum() ** 0.5,
            "eps": eps,
            "top of M": top,
            "norm of M": norm,
        }


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("file")
    p.add_argument("--points", type=int, default=5, help="Gauss points in each direction of each wedge")
    p.add_argument("--nu", type=float, default=0.0)
    p.add_argument("--waves", type=int, default=100, help="largest |m|^2 of the basis for the levels")
    a = p.parse_args()
    t = Trial(a.file)
    print(f"{t.cr.name}: {len(t.waves)} waves, {t.u.shape[1]} columns, {len(t.op.reps)} stars. Floats; a test of the spec only.")
    m = sphere(a.waves)
    v = t.op.block(m, m)
    print(f"lowest levels of H(k), basis of {len(m)} waves")
    for name, k in CORNER.items():
        print(f"  {name} {k}", *(f"{x:.7f}" for x in np.linalg.eigvalsh(t.op.h(k, m, v))[:6]))
    for name, x in t.integrals(a.points, a.nu).items():
        print(f"{name:>10} {x:.14g}")


if __name__ == "__main__":
    main()
