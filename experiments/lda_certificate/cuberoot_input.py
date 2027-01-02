"""Writes the densities that cuberoot.py takes as input. What it writes is a declared input, not a result.

    nice -n 10 uv run experiments/lda_certificate/cuberoot_input.py lda OUT.json [ECUT M]      self-consistent LDA exchange, floats, rounded
    nice -n 10 uv run experiments/lda_certificate/cuberoot_input.py frame OUT.json             the frame of ../gaproute, with an error bound

Format (json): `stars` are integers, one for the first g of each star in the order of core.lattice(crystal, bound); the mean Fourier
coefficient of the density, rho_G = (1/Omega) int rho exp(-iGx), is stars * unit, in bohr^-3. `sup_error` bounds |density - this polynomial|
at every point, in bohr^-3: 0 for `lda`, where the rounded polynomial itself is the input. `unit` and `sup_error` are text, an exact fraction
or decimal number. So is `frame_defect`, only for `frame`: a proved bound of sup|F|.

lda: fcc helium, exchange only, from ../lda_modified_gap/study.py, through residual.larger. No error control at all.
frame: the density of U(1-F)U* for the certificate ../gaproute/certificates/fcc.xz, made WITHOUT exchange. The steps are those of
density_distance in ../gaproute/check.py, which returns only a norm; the coefficients are needed here. margin.py and frame_make.py call `frame`
with the contents of another certificate, which they have read.
"""
import json
import os
import sys
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import core  # noqa: E402
import numpy as np  # noqa: E402
from cuberoot import up  # noqa: E402

FCC = core.FCC


def first_of_star(g, ops):
    """For each g of the list, the place of the first element of its star."""
    box = core.Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    return np.min([place[box.index(g @ t)] for t in ops], axis=0)


def write(path, bound, values, unit, sup, source, **more):
    """values: integers on core.lattice(FCC, bound), equal on each star."""
    g, _ = core.lattice(FCC, bound)
    first = first_of_star(g, core.group(FCC))
    core.need(np.array_equal(values[first], values), "the density has not the symmetry of the crystal")
    stars = [int(x) for x in values[np.flatnonzero(first == np.arange(len(g)))]]
    Path(path).write_text(json.dumps({"crystal": "fcc", "pairs": 1, "bound": bound, "unit": str(unit), "sup_error": str(sup),
                                      "source": source, **more, "stars": stars}) + "\n")
    print(f"{len(g)} coefficients in {len(stars)} stars, charge {float(values[0] * unit * FCC.omega):.12f}, sup error at most {up(core.ball(Fr(sup)), 3)}")


def lda(path, ecut=80.0, m=2, bits=60):
    import residual
    before = None
    for e in [x for x in (20.0, 40.0) if x < ecut] + [ecut]:
        cache = residual.HERE.parents[1] / "cache" / f"lda-modified-gap-he-fcc-{e:g}-{m}.npz"
        if before is not None and not cache.exists():
            c = residual.larger(before, "he-fcc", e)
            c.scf_dense(m, tol=1e-12)
            np.savez(cache, rho=c.rho)
        before = residual.study.crystal("he-fcc", e, m)
    c = before
    metric = c.B @ c.B.T
    assert np.allclose(metric, float(FCC.kappa.mid()) * FCC.m, rtol=1e-9), "the two programs use different bases"
    assert abs(c.omega - float(FCC.omega)) < 1e-9
    bound = int(c.rho_cut / float(FCC.kappa.mid()))
    g, _ = core.lattice(FCC, bound)
    a = c.rho.ravel()[c.index(g)] / c.omega
    first = first_of_star(g, core.group(FCC))
    mean = np.bincount(first, a) / np.maximum(np.bincount(first), 1)
    values = np.rint(np.ldexp(mean[first], bits)).astype(np.int64)
    write(path, bound, values, Fr(1, 2**bits), 0,
          f"self-consistent LDA exchange, fcc helium, {ecut:g} Ry, {m}x{m}x{m} k-points, floats rounded to 2^-{bits}; declared as the input")


def coefficients(cr, ops, c, u, g, n, u_norm, bits=46):
    """The density of u^T c u, c a matrix of balls: (integers on core.lattice(cr, 4 max n), averaged over ops, their unit, a bound of the error at
    every point, eta). eta bounds the error of every coefficient of Omega rho~. u_norm >= ||u||. The steps are those of check.density_distance:
    c = zz^T + defect, b = u z + err, products of b exactly, rounded to 2^-scale = 2^-(2 bits - 32), which is 2^-60 for 46 bits."""
    import check
    from core import arb, arb_mat, ball, half_power, need, upper
    r = len(u)
    mid = np.array([float(x.mid()) for x in c.entries()]).reshape(r, r)
    e, z = np.linalg.eigh((mid + mid.T) / 2)
    z = np.ldexp(np.rint(np.ldexp(z[:, e > 1e-22] * np.sqrt(e[e > 1e-22]), 62)), -62)
    need(np.isfinite(z).all() and np.abs(z).max() < 2, "the root of the density matrix is out of range")
    zz = arb_mat(r, z.shape[1], [arb(float(x)) for x in z.ravel()])
    defect = check.frobenius(c - zz * zz.transpose())
    b = np.ldexp(np.ldexp(u.T.astype(np.float64), -core.U_BITS) @ z, bits)
    need(np.isfinite(b).all() and np.abs(b).max() < 2.0**50, "the orbitals are out of range")
    b = np.rint(b).astype(np.int64)
    err = arb(check.residual_square(b, u, np.ldexp(z, 62).astype(np.int64), 62 + core.U_BITS - bits)).sqrt() * half_power(62 + core.U_BITS)
    b_f = arb(sum(int(x)**2 for x in b.ravel())).sqrt() * half_power(bits)
    eta = 2 * u_norm**2 * arb(r).sqrt() * defect + 2 * (2 * b_f * err + err**2)
    box = core.Box.of(g)
    big = core.Box(2 * box.reach)
    gd, nd = core.lattice(cr, 4 * int(n.max()))
    hit = np.all(np.abs(gd) <= big.reach, axis=1)
    place = big.index(gd[hit])
    most = [(sum(x * x for x in col.tolist()) + (1 << 31)) >> 32 for col in b.T]
    need(sum(most) < 1 << 62, "the density is too large for its integers")
    total = np.zeros(len(gd), dtype=np.int64)
    for j in range(b.shape[1]):
        x = box.fill(g, b[:, j])
        full = core.Convolver(x, x.shape).rounded(x[::-1, ::-1, ::-1])
        need(np.count_nonzero(full) == np.count_nonzero(full[place]), "a density outside its sphere")
        total[hit] += full[place]
    scale = 2 * bits - 32
    eta += 2 * b.shape[1] * half_power(scale + 1)
    where = core.Box.of(gd)
    table = where.fill(gd, np.arange(len(gd))).ravel()
    mean = sum(total[table[where.index(gd @ t)]].astype(object) for t in ops)          # Python integers: 48 terms may pass 2^63
    unit = Fr(2, 2**scale * len(ops)) / cr.omega
    sup = len(gd) * upper(eta) / ball(cr.omega)
    sup = Fr(int((upper(sup) * arb(2)**100).ceil().unique_fmpz()) + 1, 2**100)
    return mean, unit, sup, upper(eta)


def frame(path, bits=46, given=None):
    """given: (decoded certificate, its digest, the start of the source line). Then no certificate is read here. The digest must be named in the text."""
    import check
    from core import arb, arb_mat, ball, need, upper
    if given is None:
        data, sha = check.load(HERE.parent / "gaproute" / "certificates" / "fcc.xz")
        made = f"density of U(1-F)U* of experiments/gaproute/certificates/fcc.xz (sha256 {sha}), made without exchange"
    else:
        data, sha, made = given
        need(f"(sha256 {sha})" in made, "the source line does not name the digest of the certificate")
    cr, nq, stars, g, n, u, _, frames = check.read(data)
    pot = core.potential(cr, nq, stars)
    gr = core.grams(cr, pot, g, n, u)
    check.log("inner products done")
    r = len(u)
    u_norm = upper(check.frobenius(gr.s - check.identity(r)) + 1).sqrt()
    c, eps = arb_mat(r, r), arb(0)
    for wedge, share, x in zip(cr.wedges, core.shares(cr), frames, strict=True):
        f = core.Frame(x)
        eps = eps.max(check.frame_bounds(cr, wedge, gr, f)[0])
        c += check.integrals(cr, wedge, gr, f)[3] * ball(share)
        check.log("wedge done")
    need(all(chi == 1 for _, chi in pot.chi), "characters")                    # fcc has one atom: no signs
    mean, unit, sup, eta = coefficients(cr, [t for t, _ in pot.chi], c, u, g, n, u_norm, bits)
    check.log(f"eta at most {up(eta, 3)}")
    text, exact = frame_defect(eps)
    write(path, 4 * int(n.max()), mean, unit, sup, f"{made}; {text}", frame_defect=exact)


def frame_defect(eps):
    """A bound of sup|F| for the source line, rounded up, and the same bound exactly."""
    import check
    return f"its frame defect is at most {up(eps, 4)}", str(check.fraction(core.upper(eps)))


if __name__ == "__main__":
    words = sys.argv[1:]
    if words[:1] == ["lda"] and len(words) in (2, 4):
        lda(words[1], *([float(words[2]), int(words[3])] if len(words) == 4 else []))
    elif words[:1] == ["frame"] and len(words) == 2:
        frame(words[1])
    else:
        sys.exit(__doc__)
