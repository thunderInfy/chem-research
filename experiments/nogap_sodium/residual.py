"""The second way to the lower end: Lemma 3 of notes/no-gap-route.md with a proved bound of R*R in matrix order (notes/no-gap-sodium.md,
Lemma 2). certificate.py uses it with --window, as a check of the first way: both use the same test of one matrix for the levels above nu."""
from sodium import Bad, Mat, arb, ball, below, ctx, gf, need, negative_part, np
import sodium as s


def square(x, Y):
    """A Mat B with R*R <= B for R = (1 - projector on Y) H Y, all waves included. x: Sodium.matrices at this k. Y: floats, supported in P.

    R*R <= (HY - YC)* (HY - YC) for every matrix C. In P this is finite. Outside P it is (v Y + P_Q B)* (v Y + P_Q B) with B = h P_P* Y, and
    that is <= 2 Y^T E Y + 2 B^T (P_Q* P_Q) B, E = v_PQ v_QP, P_Q* P_Q <= gram - P_P* P_P."""
    y = Mat(Y)
    HY = x["H"] @ y
    C = np.linalg.lstsq(Y, HY.M, rcond=None)[0]
    inside = HY + (y @ Mat(C)).times(arb(-1))
    return inside.T @ inside + outside(x, y)


def outside(x, y):
    small = [[x["missing"][i, j] for j in range(5)] for i in range(5)]
    P = Mat.balls([[x["P"][a, b] for b in range(5)] for a in range(len(y.M))])
    B = x["h"] @ (P.T @ y)
    return ((y.T @ (x["E"] @ y)) + (B.T @ (Mat.balls(small) @ B))).times(arb(2))


def matrices(na, K, L):
    x = na.matrices(K, L)
    h = na.C * na.C.transpose()
    return x | dict(h=Mat.balls([[h[i, j] for j in range(5)] for i in range(5)]))


def window(x, Y, nu, c0):
    """(upper bound of Tr(H - nu)_-, of |R*R|/c0) by Lemma 3, if <w, (H - nu) w> >= c0 |w|^2 for all w orthogonal to the columns of Y.

    Y need not be orthonormal: with S = Y^T Y and X = Y^T (H - nu) Y - R*R/c0 the matrix of Lemma 3 is S^(-1/2) X S^(-1/2), and its negative
    part has trace <= |S^(-1)| Tr X_-."""
    need(c0 > 0, f"c0 > 0 (c0 = {c0:.3g})")
    y = Mat(Y)
    S = y.T @ y
    delta = gf.up(gf.norm(S.M - np.eye(Y.shape[1])) + gf.up(S.e + 2.0**-53 * Y.shape[1]))
    need(delta <= 0.25, f"the columns are far from orthonormal ({delta:.2g})")
    RR = square(x, Y).times(1 / arb(c0))
    X = y.T @ (x["H"] @ y) + S.times(-arb(nu)) + RR.times(arb(-1))
    return gf.above(arb(negative_part(X)) / (1 - arb(delta))), gf.up(gf.norm(RR.M) + RR.e)


def point(na, K, L, nu, floor):
    """(upper bound of Tr(H - nu)_-, |R*R|/c0) at K/L. The test F - alpha + T T^T > 0 in `levels`, with T = Y sqrt(D), gives <w, H w> >= alpha
    for w orthogonal to Y; it is Lemma 5. The potential error tau is added to nu."""
    x = matrices(na, K, L)
    Y, alpha, low = na.levels(x["F"], floor)
    # T is Y sqrt(D) rounded in every entry, so |T^T w| <= 2^-52 |T|_F |w| for w orthogonal to Y; |T|_F^2 <= 2^20 costs less than 2^-60.
    # alpha has -tau already.
    need(sum(alpha - e for e in low) < 2.0**19, "|T|_F")
    c0 = below(arb(alpha) - arb(nu) - arb(2)**-60)
    return window(x, Y, gf.above(arb(nu) + na.pot.tau), c0)


def lower_end(na, points, L, nu):
    """Theorem 2 with the traces of Lemma 3 and the counts of the first way."""
    import certificate as cert
    ctx.prec = s.PREC
    mean, top, _ = s.mesh(L)
    c = 1 + ball(na.c2) / 2
    trace, count, largest = arb(0), s.Fr(0), 0.0
    for p, n in points:
        t, r = point(na, tuple(p["K"]), L, nu, p["alpha"] - 0.01)
        trace += n * arb(t)
        largest = max(largest, r)
        if not arb(p["alpha"]) >= nu + c * top:
            raise Bad("the levels below nu + c S_max are not all known")
        count += n * sum(not arb(e) >= nu + c * top for e in p["low"])
    value = 2 * ball(s.PAIRS) * nu - cert.dual2(na.sigma) / 2 - 2 * trace / L**3 - 2 * c * mean * ball(count / L**3)
    return dict(nu=nu, lower=below(value), largest=largest)
