"""Checks a certificate of the gap route and prints an interval for E(fcc) or E(hcp) of definition (C), rounding included.

    uv run experiments/gaproute/check.py experiments/gaproute/certificates/fcc.xz [--record out.json]

The theorem is in notes/gap-route.md: Theorem A (lower end), Theorem B (upper end), Lemma 6 (gap). The certificate holds numbers only;
its maker (make.py) is not trusted. Exit code 0: an interval was proved. 1: the certificate does not pass or is not one. 2: usage, for
example no such file. A traceback is an error of the program and says nothing about the certificate.
"""
import argparse
import hashlib
import io
import json
import lzma
import resource
import sys
import time
import zipfile
import zlib
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import core  # noqa: E402
import numpy as np  # noqa: E402
from core import Bad, ball, half_power, largest, need, norm, upper  # noqa: E402
from flint import arb, arb_mat, ctx, fmpq  # noqa: E402

START = time.time()


def log(*x):
    print(f"[{time.time() - START:7.1f} s]", *x, flush=True)


def fraction(x):
    """The exact value of a ball of radius 0."""
    man, exp = x.man_exp()
    return Fr(int(man)) * Fr(2)**int(exp)


def ends(x):
    return fraction(x.lower()), fraction(x.upper())


def load(path):
    """The arrays of a certificate and the digest of the file. Bad if it cannot be decoded: the try holds library calls for decoding only."""
    raw = Path(path).read_bytes()
    try:
        data = np.load(io.BytesIO(lzma.decompress(raw)), allow_pickle=False)
        if isinstance(data, np.lib.npyio.NpzFile):          # numpy would read the last of two entries of one name
            need(len(set(data.files)) == len(data.files), "two entries of one name")
        data = {k: data[k] for k in data.files} if isinstance(data, np.lib.npyio.NpzFile) else None
    except (lzma.LZMAError, zipfile.BadZipFile, zlib.error, EOFError, ValueError, KeyError, OverflowError, MemoryError, RuntimeError) as e:
        raise Bad(f"the file cannot be decoded: {type(e).__name__}: {e}") from e
    need(data is not None, "the file is not an npz archive")
    return data, hashlib.sha256(raw).hexdigest()


def save(path, data):
    f = io.BytesIO()
    np.savez(f, **data)
    Path(path).write_bytes(lzma.compress(f.getvalue(), preset=6))


def shuffle(x):
    """int64 array -> bytes in planes (small when compressed)."""
    z = (x.astype(np.int64) << 1) ^ (x.astype(np.int64) >> 63)
    return np.ascontiguousarray(z).view(np.uint8).reshape(-1, 8).T.copy()


def unshuffle(b, shape):
    z = np.ascontiguousarray(b.T).view(np.uint64).reshape(shape)
    return (z >> np.uint64(1)).view(np.int64) ^ -(z & np.uint64(1)).view(np.int64)


# --- (H2), (H3): the frame is nearly orthonormal and M is negative, at every k --------------------------------------------------------------

def transform(values, sizes):
    """Chebyshev coefficients from the values at the points cos(pi j / N), N = size - 1, in each direction. Exact for degree <= N."""
    a = values
    for axis in range(3):
        size, top = sizes[axis], sizes[axis] - 1
        ends_ = [arb(1) / 2 if j in (0, top) else arb(1) for j in range(size)]
        t = arb_mat(size, size, [ends_[i] * ends_[j] * 2 / top * arb.cos_pi_fmpq(fmpq(i * j, top)) for i in range(size) for j in range(size)])
        a = along(a, t, sizes, axis)
    return a


def along(a, t, sizes, axis):
    """Applies the matrix t to one direction of a flat list of numbers with the given sizes; the sizes of that axis change to t.nrows()."""
    idx = np.moveaxis(np.arange(len(a)).reshape(sizes), axis, 0)
    m = t * arb_mat(idx.shape[0], idx[0].size, [a[i] for i in idx.ravel()])
    new = np.moveaxis(np.arange(m.nrows() * m.ncols()).reshape((m.nrows(), *idx.shape[1:])), 0, axis)
    e = m.entries()
    return [e[i] for i in new.ravel()]


def grid(cr, wedge, gr, frame, axes):
    """S and M on a product grid, by pairs."""
    pairs, s, m = None, {}, {}
    for i, bands in enumerate(frame.slices(axes)):
        z = [core.momenta(cr, core.wedge_point(cr, wedge, (axes[0][i], b, c))) for b in axes[1] for c in axes[2]]
        pairs, si, mi = core.small_forms(cr, gr, bands, z)
        for p in pairs:
            s.setdefault(p, []).extend(si[p])
            m.setdefault(p, []).extend(mi[p])
    return pairs, s, m


def frame_bounds(cr, wedge, gr, frame, steps=40):
    """(eps, mu, mbar) of (H2) and (H3) on one wedge."""
    sizes = [2 * (d - 1) + 3 for d in frame.shape[:3]]
    axes = [[arb.cos_pi_fmpq(fmpq(j, n - 1)) for j in range(n)] for n in sizes]
    pairs, s, m = grid(cr, wedge, gr, frame, axes)
    cs = {p: transform(s[p], sizes) for p in pairs}
    cm = {p: transform(m[p], sizes) for p in pairs}
    for i in range(frame.shape[3]):
        cs[i, i][0] -= 1

    def size(c, q):
        return root(sum((c[p][q] * c[p][q] * (1 if p[0] == p[1] else 2) for p in pairs), arb(0)))
    total = int(np.prod(sizes))
    eps = sum((size(cs, q) for q in range(total)), arb(0))
    sm = [size(cm, q) for q in range(total)]
    mbar = sum(sm, arb(0))
    j = np.stack(np.unravel_index(np.arange(total), sizes))
    bend = sum((sm[q] * int((j[:, q]**2).sum()) for q in range(total)), arb(0))
    values = {}
    for p in pairs:
        a, now = cm[p], list(sizes)
        for axis in range(3):
            t = arb_mat(steps + 1, sizes[axis], [arb.cos_pi_fmpq(fmpq(i * k, steps)) for i in range(steps + 1) for k in range(sizes[axis])])
            a = along(a, t, now, axis)
            now[axis] = steps + 1
        values[p] = a
    if len(pairs) == 1:
        highest = [upper_end(x) for x in values[0, 0]]
    else:
        highest = [upper_end((a + d) / 2 + root((a - d) * (a - d) / 4 + b * b))
                   for a, b, d in zip(values[0, 0], values[0, 1], values[1, 1], strict=True)]
    top = max(highest) + (arb.pi() / steps)**2 / 8 * bend
    return upper(eps), -arb(top.upper()), upper(mbar)


def upper_end(x):
    need(x.is_finite(), "not a number")                    # max() would skip a nan
    return x.upper()


def root(x):
    """An exact number >= sqrt(x). A ball around 0 has no square root in arb, so the upper end is taken before."""
    return upper(upper(x).sqrt())


# --- the integrals ----------------------------------------------------------------------------------------------------------------------

def integrals(cr, wedge, gr, frame):
    """Means over one wedge: Tr (1-F) M, q, R, and C = <c (1-F) c*>. Exact quadrature, in balls."""
    orders = [3 * (d - 1) + 4 for d in frame.shape[:3]]
    rules = [[arb.legendre_p_root(n, j, weight=True) for j in range(n)] for n in orders]
    axes = [[x for x, _ in r] for r in rules]
    n = frame.shape[3]
    energy, q, res, mass = arb(0), arb(0), arb(0), arb(0)
    density = arb_mat(frame.shape[4], frame.shape[4])
    for i, bands in enumerate(frame.slices(axes)):
        t = [(axes[0][i], b, c) for b in axes[1] for c in axes[2]]
        w = [rules[0][i][1] * b[1] * c[1] / 8 for b in rules[1] for c in rules[2]]
        w = [x * core.jacobian(cr, y) for x, y in zip(w, t, strict=True)]
        z = [core.momenta(cr, core.wedge_point(cr, wedge, y)) for y in t]
        mass += sum(w, arb(0))
        pairs, s, m = core.small_forms(cr, gr, bands, z)
        hh = squares(gr, bands, z, s, m)
        for p, wp in enumerate(w):
            sm = [[s[min(a, b), max(a, b)][p] for b in range(n)] for a in range(n)]
            mm = [[m[min(a, b), max(a, b)][p] for b in range(n)] for a in range(n)]
            keep = [[(2 if a == b else 0) - sm[a][b] for b in range(n)] for a in range(n)]     # 1 - F = 2 - S
            m2 = [[sum((mm[a][c] * mm[c][b] for c in range(n)), arb(0)) for b in range(n)] for a in range(n)]
            energy += wp * sum((keep[a][b] * mm[b][a] for a in range(n) for b in range(n)), arb(0))
            q += wp * sum(((sm[a][b] - (a == b)) * (sm[a][b] - (a == b)) for a in range(n) for b in range(n)), arb(0))
            res += wp * (hh[p] - sum((keep[a][b] * m2[b][a] for a in range(n) for b in range(n)), arb(0)))
        r = frame.shape[4]
        for a in range(n):
            for b in range(n):
                f = [wp * ((2 if a == b else 0) - s[min(a, b), max(a, b)][p]) for p, wp in enumerate(w)]
                e = bands[a].entries()
                scaled = arb_mat(len(w), r, [e[p * r + c] * f[p] for p in range(len(w)) for c in range(r)])
                density += scaled.transpose() * bands[b]
    need(abs(mass - 1) < arb("1e-25"), "the weights do not add up to 1")
    return energy, q, res, density


def squares(gr, bands, z, s, m):
    """Tr U* H^2 U at each point: |P u + sum z_a g_a u + t u|^2."""
    out = [arb(0)] * len(z)
    for j, c in enumerate(bands):
        pp = core.row_dots(c * gr.pp, c)
        pg = [core.row_dots(c * x, c) for x in gr.pg]
        gg = {k: core.row_dots(c * x, c) for k, x in gr.gg.items()}
        for p, (z1, z2, z3, t) in enumerate(z):
            y = (z1, z2, z3)
            # <h, h> with h = (P + z.g) u + t u: 2 t <u, h - t u> + t^2 <u, u> = 2 t M - t^2 S
            v = pp[p] + 2 * t * m[j, j][p] - t * t * s[j, j][p]
            for a in range(3):
                v += 2 * y[a] * pg[a][p]
                for b in range(a, 3):
                    v += (1 if a == b else 2) * y[a] * y[b] * gg[a, b][p]
            out[p] += v
    return out


# --- the density of the trial state -----------------------------------------------------------------------------------------------------

def density_distance(cr, pot, g, n, u, c, u_norm, bits=44):
    """(a, c_K): a >= |sigma - s|_h, c_K^2 = sum of h_G over 0 < |G| <= 2K. Note, section 6, 'The density'."""
    r = len(u)
    mid = np.array([float(x.mid()) for x in c.entries()]).reshape(r, r)
    need(np.isfinite(mid).all(), "the density matrix is not finite")
    e, z = guess(np.linalg.eigh, (mid + mid.T) / 2)
    z = np.ldexp(np.rint(np.ldexp(z[:, e > 1e-22] * np.sqrt(e[e > 1e-22]), 62)), -62)
    need(z.size and np.isfinite(z).all() and np.abs(z).max() < 2, "the root of the density matrix is out of range")
    zz = arb_mat(r, z.shape[1], [arb(float(x)) for x in z.ravel()])
    defect = frobenius(c - zz * zz.transpose())
    # b is u Z rounded. The float product is a guess: err = |b - u Z| (Frobenius) is measured in integers
    b = np.ldexp(np.ldexp(u.T.astype(np.float64), -core.U_BITS) @ z, bits)
    need(np.isfinite(b).all() and np.abs(b).max() < 2.0**50, "the orbitals of the density are out of range")
    b = np.rint(b).astype(np.int64)
    err = arb(residual_square(b, u, np.ldexp(z, 62).astype(np.int64), 62 + core.U_BITS - bits)).sqrt() * half_power(62 + core.U_BITS)
    b_f = arb(sum(int(x)**2 for x in b.ravel())).sqrt() * half_power(bits)
    eta = 2 * u_norm**2 * arb(r).sqrt() * defect + 2 * (2 * b_f * err + err**2)
    box = core.Box.of(g)
    big = core.Box(2 * box.reach)
    nmax = int(n.max())
    gd, nd = core.lattice(cr, 4 * nmax)
    hit = np.all(np.abs(gd) <= big.reach, axis=1)          # elsewhere the products are exactly 0
    place = big.index(gd[hit])
    # The slots of 96 bits are wide enough: Convolver tests that with Cauchy-Schwarz.
    # No sum below wraps. A coefficient of column j is at most sum_i b_ij^2 2^-32 by Cauchy-Schwarz, rounded: an integer <= most[j]. So
    # |total| <= sum_j most[j], and |mean| <= order * that, being a sum of order terms +-total; the partial sums too.
    most = [(sum(x * x for x in col.tolist()) + (1 << 31)) >> 32 for col in b.T]
    need(len(pot.chi) * sum(most) < 1 << 63, "the density is too large for its integers")
    total = np.zeros(len(gd), dtype=np.int64)
    for j in range(b.shape[1]):
        x = box.fill(g, b[:, j])
        full = core.Convolver(x, x.shape).rounded(x[::-1, ::-1, ::-1])
        need(np.count_nonzero(full) == np.count_nonzero(full[place]), "a density outside its sphere")
        total[hit] += full[place]
    scale = 2 * bits - 32
    need(scale == core.V_BITS, "scales")
    eta += 2 * b.shape[1] * half_power(scale + 1)
    # sigma = 2 total 2^-scale, then the mean over the group with characters, as an integer over the order
    lookup = core.Box.of(gd)
    where = np.full(int(np.prod(lookup.shape)), -1, dtype=np.int64)
    where[lookup.index(gd)] = np.arange(len(gd))
    sign = 1 - 2 * (gd[:, 2] % 2)
    mean = np.zeros(len(gd), dtype=np.int64)
    for t, chi in pot.chi:
        mean += total[where[lookup.index(gd @ t)]] * (1 if chi == 1 else sign)
    order = len(pot.chi)
    near = nd <= int(pot.n.max())
    m = near.sum()
    need(np.array_equal(gd[1:m], pot.g[:m - 1]) and len(pot.g) >= m - 1, "order of the density")
    diff = 2 * mean[1:].astype(object)
    diff[:m - 1] -= order * pot.s[:m - 1].astype(object)
    sums = {}
    for k, d in zip(nd[1:], diff, strict=True):
        sums[int(k)] = sums.get(int(k), 0) + int(d)**2
    counts = np.bincount(nd)
    ck2 = sum((core.coulomb(cr, k) * int(counts[k]) for k in sums), arb(0))
    a2 = sum((core.coulomb(cr, k) * x for k, x in sums.items()), arb(0)) * half_power(scale)**2 / order**2
    # s beyond 2K
    for k, x in zip(pot.n[m - 1:], pot.s[m - 1:], strict=True):
        a2 += core.coulomb(cr, k) * (int(x) * half_power(core.V_BITS))**2
    ck = ck2.sqrt()
    charge = 2 * arb(int(total[0])) * half_power(scale)
    log(f"|sigma - s|_h^2 = {a2.str(6)}, eta = {upper(eta).str(3)}, charge of sigma {charge.str(15)}")
    return upper(root(a2) + ck * eta), upper(ck)


def guess(f, *x):
    """A result of numpy's linear algebra, which is verified afterwards. Bad if LAPACK gives up."""
    try:
        return f(*x)
    except np.linalg.LinAlgError as e:
        raise Bad(f"no guess from {f.__name__}: {e}") from e


def residual_square(b, u, z, shift, rows=4096):
    """The sum of the squares of the entries of 2^shift b - u^T z, a Python integer. b, u, z: int64 arrays, |u| <= 2^35, |z| < 2^63.
    u = 2^18 u1 + u0 and z = 2^31 z1 + z0 with 0 <= u0 < 2^18, |u1| <= 2^17, 0 <= z0 < 2^31, |z1| <= 2^32, so that each of the four
    products of matrices is a sum of r < 2^10 terms below 2^50: int64 is enough. numpy multiplies integer matrices without BLAS."""
    need(largest(u) <= 1 << 35 and len(u) < 1 << 10, "columns too large for the residual")
    z1, z0, total = z >> 31, z & ((1 << 31) - 1), 0
    for start in range(0, len(b), rows):
        part = np.ascontiguousarray(u[:, start:start + rows].T)
        u1, u0 = part >> 18, part & ((1 << 18) - 1)
        x = (b[start:start + rows].astype(object) << shift) - ((u1 @ z1).astype(object) << 49) - ((u0 @ z1).astype(object) << 31)
        x -= ((u1 @ z0).astype(object) << 18) + (u0 @ z0).astype(object)
        total += sum(y * y for y in x.ravel().tolist())
    return total


def frobenius(m):
    return root(sum((x * x for x in m.entries()), arb(0)))


# --- the gap at every k -----------------------------------------------------------------------------------------------------------------

def positive(m, slack):
    """Proves m >= 0 for a symmetric matrix of balls: L L* + slack is compared with m; L comes from LAPACK and need not be right."""
    n = m.nrows()
    mid = np.array([float(x.mid()) for x in m.entries()]).reshape(n, n)
    try:
        low = np.linalg.cholesky(mid - slack * np.eye(n))
    except np.linalg.LinAlgError:
        return False
    a = arb_mat(n, n, [arb(float(x)) for x in low.ravel()])
    rest = m - a * a.transpose()
    for i in range(n):
        rest[i, i] -= arb(slack)
    return bool(frobenius(rest) <= arb(slack))


def mesh(cr, wedge, m, mz):
    """Points whose convex hull cells cover the wedge, and the variance loss (note, section 5)."""
    k2 = cr.kappa
    if cr.top is None:
        o, a, b, c = wedge
        e = [a, *(tuple(y - x for x, y in zip(p, q, strict=True)) for p, q in ((a, b), (b, c)))]
        pts = [(i, j, k) for i in range(m + 1) for j in range(i + 1) for k in range(j + 1)]
        xi = {tuple(sum(Fr(p[i], m) * e[i][q] for i in range(3)) for q in range(3)) for p in pts}
        sets = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (1, 1, 1)]
        long = max(norm(cr, [sum(s[i] * e[i][q] for i in range(3)) for q in range(3)]) for s in sets)
        return xi, k2 * ball(Fr(3, 8) * long / m**2)
    o, a, b = wedge
    e = [a, tuple(y - x for x, y in zip(a, b, strict=True))]
    xi = {tuple(Fr(i, m) * e[0][q] + Fr(j, m) * e[1][q] + Fr(k, mz) * cr.top[q] for q in range(3))
          for i in range(m + 1) for j in range(i + 1) for k in range(mz + 1)}
    long = max(norm(cr, [s[0] * e[0][q] + s[1] * e[1][q] for q in range(3)]) for s in ((1, 0), (0, 1), (1, 1)))
    return xi, k2 * ball(Fr(1, 3) * long / m**2 + norm(cr, cr.top) / (4 * mz**2))


def gap(cr, pot, beta, far=None, near=None, floor=3.0, m=5, mz=3, slack=1e-3, sizes=None):
    """Proves lambda_{n+1}(H(k)) >= beta for every k (Lemma 6), or raises Bad. x_G >= kappa far outside P, x_G < kappa near on J.
    far, near, floor (= a), m, mz, slack are free choices in the ranges tested here: they cannot make a false statement pass."""
    kappa = cr.kappa
    far = int(64 / float(kappa.mid())) if far is None else far
    near = int(6.25 / float(kappa.mid())) if near is None else near
    need(all(type(x) is int and x > 0 for x in (far, near, m, mz)) and 0 < floor < np.inf and 0 < slack < np.inf, "options of the gap")
    corners = {p for w in cr.wedges for p in w}
    if cr.top is not None:
        corners |= {tuple(x + y for x, y in zip(p, cr.top, strict=True)) for p in corners}
    # x_G >= |G|^2 - 2 |G| k_max, so x_G < kappa far needs |G|/sqrt(kappa) < k + sqrt(far + k^2); squares of rational bounds
    k2 = max(norm(cr, p) for p in corners)
    root = Fr(int(np.ceil(1000 * (np.sqrt(float(k2)) + np.sqrt(far + float(k2))))) + 1, 1000)
    need((root - Fr(int(np.sqrt(float(k2)) * 1000) + 1, 1000))**2 >= far + k2, "the search radius")
    need(Fr(int(np.sqrt(float(k2)) * 1000) + 1, 1000)**2 >= k2, "the search radius")
    g, n = core.lattice(cr, int(root**2) + 1)
    den = int(np.lcm.reduce([x.denominator for p in corners for x in p]))
    dots = np.stack([g @ cr.m @ np.array([int(x * den) for x in p]) for p in corners])
    x = n * den + 2 * dots.min(axis=0)                     # x_G = kappa x / den, integers
    order = np.argsort(x, kind="stable")
    order = order[x[order] < far * den]
    g, n, x = g[order], n[order], x[order]
    nj = int((x < near * den).sum())
    np_ = len(g)
    need(0 < nj < np_, "the sets P and J of the gap")
    cq = kappa * far - pot.b - ball(beta)
    need(cq > 0, "c_Q is not positive")
    log(f"gap: |P| = {np_}, |J| = {nj}, b = {pot.b.str(8)}, c_Q = {cq.str(6)}")
    diff = g[:, None, :] - g[None, :, :]
    reach = np.abs(diff).max(axis=(0, 1))
    full = core.Box(np.maximum(reach, np.abs(pot.g).max(axis=0)))
    v = full.fill(pot.g, pot.v)
    unit = half_power(core.V_BITS)
    where = full.index(diff)
    values = v.ravel()[where]
    table = {int(y): arb(int(y)) * unit for y in np.unique(values)}
    vpp = arb_mat(np_, np_, [table[y] for y in values.ravel().tolist()])
    box = core.Box.of(pot.g)
    small = box.fill(pot.g, pot.v)
    conv = core.Convolver(small, small.shape, words=4)
    big = core.Box(2 * box.reach)
    spots, back = np.unique(big.index(diff), return_inverse=True)
    v2 = [arb(int(y)) * unit * unit for y in conv.exact(small, spots)]
    log("gap: v*v done")
    e = arb_mat(np_, np_, [v2[i] for i in back.ravel().tolist()]) - vpp * vpp
    log("gap: v_PP^2 done")
    a = vpp - e * (1 / cq)
    del e
    el = a.entries()

    def block(r, c):
        return arb_mat(len(r), len(c), [el[i * np_ + j] for i in r for j in c])
    jj, ii = range(nj), range(nj, np_)
    aii, b, w0 = block(ii, ii), block(ii, jj), block(jj, jj)
    for p, i in enumerate(ii):
        aii[p, p] += kappa * ball(Fr(int(x[i]), den)) - ball(beta)
    del a, el
    shifted = aii - arb(floor) * identity(len(ii))
    need(positive(shifted, slack), "the middle block is not above its floor")
    log(f"gap: middle block >= {floor}")
    del shifted
    af = np.array([float(y.mid()) for y in aii.entries()]).reshape(len(ii), -1)
    bf = np.array([float(y.mid()) for y in b.entries()]).reshape(len(ii), -1)
    xf = guess(np.linalg.solve, af, bf)
    need(np.isfinite(xf).all(), "the guess for the Schur complement is not finite")
    del af
    xx = arb_mat(len(ii), nj, [arb(float(y)) for y in xf.ravel()])
    ax = aii * xx
    xb = xx.transpose() * b
    rest = frobenius(b - ax)
    w0 = w0 - xb - xb.transpose() + xx.transpose() * ax
    phase = 2 * np.pi * ((g[:nj] @ np.array(cr.twelfths)) % 12) / 12
    t = np.stack((np.cos(phase), np.sin(phase))[:cr.atoms], axis=1)
    tm = arb_mat(nj, cr.atoms, [arb(float(y)) for y in t.ravel()])
    w0 += tm * tm.transpose() * (arb(1) / 2)
    worst, points = None, 0
    for wedge in cr.wedges:
        xi, loss = mesh(cr, wedge, m, mz)
        for p in xi:
            w = w0 + identity(nj) * (-ball(beta) - rest**2 / arb(floor) - upper(loss))
            for i in range(nj):
                gm = sum(Fr(int(g[i, r])) * sum(cr.metric[r][q] * p[q] for q in range(3)) for r in range(3))
                w[i, i] += kappa * ball(Fr(int(n[i])) + 2 * gm + norm(cr, p))
            low = float(guess(np.linalg.eigvalsh, np.array([float(y.mid()) for y in w.entries()]).reshape(nj, nj))[0])
            worst = low if worst is None else min(worst, low)
            need(low > 0 and positive(w, min(slack, low / 4)), f"no gap above beta: matrix not positive at a mesh point (lowest eigenvalue about {low:.4f})")
            points += 1
    log(f"gap: proved at {points} mesh points; lowest eigenvalue after the loss about {worst:.4f}")
    if sizes is not None:
        sizes.update(P=np_, J=nj, points=points, lowest_float=worst)


def identity(n):
    m = arb_mat(n, n)
    for i in range(n):
        m[i, i] = arb(1)
    return m


# --- all together -----------------------------------------------------------------------------------------------------------------------

def field(data, key, dtype, *shape):
    """data[key] if it is an array of this type and shape. A shape is a list of sizes or ranges."""
    x = data[key]
    need(isinstance(x, np.ndarray) and x.dtype == dtype and x.ndim == len(shape), f"{key}: type or number of dimensions")
    need(all(size in want if isinstance(want, range) else size == want for size, want in zip(x.shape, shape, strict=True)), f"{key}: shape {x.shape}")
    return x


def read(data):
    """The certificate as (crystal, bound of v, stars of s, plane waves, their N, columns, beta, coefficients per wedge). Every field is
    tested for type, shape and range before it is used; |s| < 2^62 is tested in core.potential."""
    need({"crystal", "nk", "nq", "columns", "beta1024", "s", "shift", "u"} <= set(data), "a field is missing")
    need(isinstance(data["crystal"], np.ndarray) and data["crystal"].dtype.kind == "U" and data["crystal"].shape == (), "crystal")
    name = str(data["crystal"])
    need(name in core.CRYSTALS, "crystal")
    cr = core.CRYSTALS[name]
    names = [f"c{i}" for i in range(len(cr.wedges))]
    need(set(data) == {"crystal", "nk", "nq", "columns", "beta1024", "s", "shift", "u", *names}, "the fields are not those of a certificate")
    nk, nq, r, beta = (int(field(data, k, np.int64)) for k in ("nk", "nq", "columns", "beta1024"))
    need(0 < nk < 100000 and 0 < nq < 100000 and 0 < r < 1000, "sizes")        # N times a column stays below 2^53
    need(0 < beta <= 1 << 20, "beta")
    g, n = core.lattice(cr, nk)
    # each column has its own number of bits: the integers of the file times 2^shift, in units of 2^-U_BITS. The size after the shift is
    # tested before the shift, in Python integers
    shift = field(data, "shift", np.int64, r)
    need(shift.min() >= 0 and shift.max() <= core.U_BITS, "shift")
    u = unshuffle(field(data, "u", np.uint8, 8, r * len(g)), (r, len(g)))
    need(all(largest(row) << int(k) <= 1 << (core.U_BITS + 1) for row, k in zip(u, shift, strict=True)), "a column is too large")
    frames = [field(data, k, np.float64, *[range(1, 65)] * 3, cr.atoms, r) for k in names]
    need(all(np.isfinite(c).all() for c in frames), "a frame is not finite")
    s = unshuffle(field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,))
    return cr, nq, s, g, n, u << shift[:, None], Fr(beta, 1024), frames


def check(data, *, hartree=1, inside=False, skip_gap=False):
    """The interval, a dictionary with exact ends "lower" and "upper". The keyword arguments break the checker on purpose, for the tests: then
    nothing is proved, the dictionary says so and has "test_low" and "test_high" instead."""
    default = type(hartree) is int and hartree == 1 and inside is False and skip_gap is False
    ctx.prec = 128
    cr, nq, stars, g, n, u, beta, frames = read(data)
    shares = core.shares(cr)
    pot = core.potential(cr, nq, stars, hartree)
    log(f"{cr.name}: {len(pot.g)} coefficients of v, {len(g)} plane waves, {len(u)} columns; tau = {pot.tau.str(6)}, |s|_h^2/2 = {(pot.s_norm2 / 2).str(20)}")
    out = {"crystal": cr.name, "columns": len(u), "plane_waves": len(g), "beta": str(beta), "tau": float(pot.tau)}
    if not skip_gap:
        gap(cr, pot, beta, sizes=out)
    gr = core.grams(cr, pot, g, n, u, inside, log)
    log("inner products done")
    u_norm = upper(frobenius(gr.s - identity(len(u))) + 1).sqrt()       # |u|^2 = |S| <= 1 + |S - 1|
    eps, mu, mbar = arb(0), None, arb(0)
    energy, q, res, dens = arb(0), arb(0), arb(0), arb_mat(len(u), len(u))
    for wedge, share, c in zip(cr.wedges, shares, frames, strict=True):
        f = core.Frame(c)
        e1, m1, m2 = frame_bounds(cr, wedge, gr, f)
        need(e1 < 1, "(H2): the frame is far from orthonormal")
        eps, mu, mbar = eps.max(e1), m1 if mu is None else mu.min(m1), mbar.max(m2)
        x = integrals(cr, wedge, gr, f)
        w = ball(share)
        energy, q, res, dens = energy + w * x[0], q + w * x[1], res + w * x[2], dens + x[3] * w
        log(f"wedge: share {share}, eps {e1.str(3)}, M <= -{m1.str(5)}, |M| <= {m2.str(5)}, energy {x[0].str(18)}, R {x[2].str(6)}, q {x[1].str(4)}")
    need(mu > 0, "(H3): M is not negative")
    a, ck = density_distance(cr, pot, g, n, u, dens, u_norm)
    b0 = 2 * energy - pot.s_norm2 / 2
    delta = ball(beta) + mu / (1 + eps)
    frame_loss = 2 * mbar * upper(q) / (1 - eps)
    residual = 2 * upper(res) / (delta * (1 - eps))
    theta = 2 * cr.atoms * pot.tau
    low = b0 - frame_loss - residual - theta
    high = b0 + frame_loss + (a + 2 * ck * upper(q))**2 / 2 + theta
    need(low.is_finite() and high.is_finite(), "the ends are not finite")
    lo, hi = ends(low)[0], ends(high)[1]
    need(lo <= hi, "an empty interval: the program is wrong")
    if default:
        out |= {"lower": str(lo), "upper": str(hi), "lower_decimal": decimal(lo, 14, False), "upper_decimal": decimal(hi, 14, True)}
    else:
        out |= {"test_only": "nothing is proved", "test_low": float(lo), "test_high": float(hi)}
    out |= {"B0": b0.str(20), "R": res.str(8), "q": q.str(5), "eps": eps.str(4), "mu": mu.str(6), "mbar": mbar.str(5), "delta": delta.str(6),
            "a": a.str(5), "c_K": ck.str(5)}
    log(f"B0 = {b0.str(20)}; losses: residual {residual.str(4)}, frame {frame_loss.str(3)}, tail {theta.str(3)}, density {(a**2 / 2).str(4)}")
    if not default:
        log("TEST RUN with a switch that breaks the checker: nothing is proved")
    return out


def decimal(x, digits, up):
    """x rounded outward to a decimal string."""
    y = x * 10**digits
    k = -((-y.numerator) // y.denominator) if up else y.numerator // y.denominator
    sign, k = "-" if k < 0 else "", abs(k)
    return f"{sign}{k // 10**digits}.{k % 10**digits:0{digits}d}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("certificate")
    p.add_argument("--record")
    args = p.parse_args()
    if not Path(args.certificate).is_file():
        p.error(f"no such file: {args.certificate}")
    try:
        data, sha = load(args.certificate)
        out = check(data)
    except Bad as e:
        log("NOT PROVED:", e)
        return 1
    use = resource.getrusage(resource.RUSAGE_SELF)
    out |= {"certificate_sha256": sha, "cpu_seconds": round(use.ru_utime + use.ru_stime), "peak_GB": round(use.ru_maxrss / 2**20, 2),
            "program_sha256": {f: hashlib.sha256((Path(__file__).parent / f).read_bytes()).hexdigest() for f in ("check.py", "core.py")}}
    log(f"PROVED, rounding included: {out['lower_decimal']} <= E({out['crystal']}) <= {out['upper_decimal']} Ry per primitive cell")
    log(f"width {float(Fr(out['upper']) - Fr(out['lower'])):.4g} Ry; {out['cpu_seconds']} s CPU, {out['peak_GB']} GB")
    if args.record:
        Path(args.record).write_text(json.dumps(out, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
