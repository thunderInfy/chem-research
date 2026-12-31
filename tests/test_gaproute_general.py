"""The float programs behind notes/gap-route-general.md: the helium energy of T10, the projectors, the mesh. No enclosure anywhere.
Then Lemma 7 of the note against exact eigenvalues of finite matrices, with wrong versions of it, and the degrees of the integrands."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest
from flint import arb, arb_mat, ctx

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("gaproute_general_floats", ROOT / "experiments" / "gaproute_general" / "floats.py")
f = importlib.util.module_from_spec(spec)
before = set(sys.modules)
sys.modules[spec.name] = f
spec.loader.exec_module(f)
for name in set(sys.modules) - before:                                              # our own programs only; libraries stay
    if "experiments" in str(getattr(sys.modules[name], "__file__", "")):
        del sys.modules[name]

T10 = (-1.40582179996821, -1.40582178656702)                                       # notes/theorems.md, fcc helium, Ry per cell


def helium(ecut, m=2):
    A, atoms, N = f.base.CRYSTALS["he-fcc"]()
    return f.Crystal(A, atoms, N, ecut).scf((m,) * 3, 1e-8, lambda *a, **b: None)


def diamond(ecut=20.0):
    A, atoms, N = f.DIAMOND
    return f.Crystal(A, atoms, N, ecut, table={f.C: f.C_NL})


def test_helium_energy_of_t10_within_the_shown_error():
    """Two cutoffs on the 3^3 grid. What is left after the second is less than what the second gained; the grid may add its own error,
    shown by the 4^3 grid at a low cutoff."""
    coarse, fine = helium(110.0, 3).energy, helium(170.0, 3).energy
    grid = abs(helium(40.0, 3).energy - helium(40.0, 4).energy)
    assert grid < 2e-3
    assert coarse > fine > T10[0] - grid
    assert fine - T10[1] < coarse - fine


def test_polynomial_frame_reproduces_the_exact_frame():
    c = helium(40.0)
    columns = f.Columns(c, 7.0, 9.0, 30, steps=2)
    exact, coarse, fine = columns.rehearse(30, None, 3), columns.rehearse(30, (2, 2, 2), 3), columns.rehearse(30, (6, 6, 4), 3)
    assert abs(fine["B0"] - exact["B0"]) < 1e-5 < abs(coarse["B0"] - exact["B0"])
    assert fine["R inside"] < coarse["R inside"] / 10 and exact["q"] < 1e-20 and fine["R inside"] < fine["R"]


def test_pair_of_atoms_gives_the_same_operator_as_two_complex_projectors():
    c, k = diamond(), (0.1, 0.23, -0.31)
    n = c.ball(20.0, k)[0]
    P, h = c.beta(n, k)
    one, h1 = f.nl.projectors(c.channels, (n + np.array(k)) @ c.B, c.omega)
    direct = sum((np.exp(-2j * np.pi * (n @ x))[:, None] * one) @ h1 @ (np.exp(-2j * np.pi * (n @ x))[:, None] * one).conj().T
                 for _, x in c.atoms)
    assert np.abs(direct - P @ h @ P.T).max() < 1e-13


def test_taylor_polynomials_of_the_projectors():
    A, atoms, N = f.nl.CRYSTALS["ar"][0]()
    c = f.Crystal(A, atoms, N, 14.0, table={f.nl.AR: f.nl.AR_NL})                    # s and p channels, two projectors for s
    centre, d = np.array([0.1, -0.2, 0.05]), np.array([0.21, 0.13, -0.17])
    errors = []
    for degree in (3, 5, 7):
        n, powers, X = f.taylor(c, centre, degree, 8.0)
        exact = c.beta(n, (centre + d) @ c.A.T / (2 * np.pi))[0]
        errors.append(np.abs(X @ np.array([np.prod(d**np.array(p)) for p in powers]) - exact).max())
    assert errors[0] < 1e-3 and errors[1] < errors[0] / 50 and errors[2] < errors[1] / 50


def test_cells_fill_the_wedges_and_the_loss_is_that_of_the_note():
    c = diamond()
    for w in f.wedges(c):
        t, = f.tetrahedra(w)
        cells = list(f.cells(t, 3))
        volume = [abs(np.linalg.det(np.diff(x, axis=0))) for x in cells]
        assert len(cells) == 27 and np.isclose(sum(volume), abs(np.linalg.det(np.diff(t, axis=0))))
        E = np.diff(t, axis=0)
        longest = max(((np.array(s) @ E)**2).sum() for s in np.ndindex(2, 2, 2))
        assert max(map(f.chord, cells)) <= 3 / 8 * longest / 9 + 1e-12
    assert np.isclose(sum(w[2] for w in f.wedges(c)), 1)


def test_curvature_bounds_the_chord_of_the_nonlocal_term():
    c = diamond()
    t = f.tetrahedra(f.wedges(c)[0])[0] * 0.5
    C2 = max(f.second(c, k @ c.A.T / (2 * np.pi)) for k in list(t) + [t.mean(0)])
    n = c.ball(40.0)[0]
    V = lambda k: (lambda P, h: P @ h @ P.T)(*c.beta(n, k @ c.A.T / (2 * np.pi)))
    gap = sum(V(k) for k in t) / 4 - V(t.mean(0))
    assert np.linalg.eigvalsh(gap)[-1] <= C2 / 2 * ((t - t.mean(0))**2).sum(1).mean() * 1.1


# Lemma 7 of the note, on finite matrices.

def split(h):
    e, u = np.linalg.eigh(h)
    return (u * np.maximum(e, 0)) @ u.T, (u * np.maximum(-e, 0)) @ u.T


def lemma7(kin, x, v, P, h, J, I, Q, T, alpha, eta=0.1, zeta=0.1, c_level=None, coupling=True, margin=0.0):
    """W >= margin with c > 0 and A >= a > 0, at one vertex. The wrong versions: c_level other than alpha in c, coupling=False."""
    F, i, j = J + I, range(len(J), len(J + I)), range(len(J))
    plus, minus = (P @ s @ P.T for s in split(h))
    norm = lambda M: np.linalg.norm(M[np.ix_(Q, Q)], 2)
    if coupling:
        Z, r = (1 - eta) * plus - (1 + zeta) * minus, (1 / eta - 1) * norm(plus) + (1 + 1 / zeta) * norm(minus)
    else:
        Z, r = plus - minus, 0.0
    c = x[Q].min() - norm(v) - (alpha if c_level is None else c_level) - r
    if c <= 0:
        return False
    M = (v + Z)[np.ix_(F, F)] - v[np.ix_(F, Q)] @ v[np.ix_(Q, F)] / c
    A, B = M[np.ix_(i, i)] + np.diag(x[I] - alpha), M[np.ix_(i, j)]
    a = 0.99 * np.linalg.eigvalsh(A)[0]
    if a <= 0:
        return False
    X = np.round(np.linalg.solve(A, B), 3)                                            # any X will do
    W = M[np.ix_(j, j)] + np.diag(kin[J] - alpha) + T @ T.T / 2 - (X.T @ B + B.T @ X - X.T @ A @ X)
    return np.linalg.eigvalsh(W)[0] - np.linalg.norm(B - A @ X)**2 / a >= margin


def largest(check, low=-60.0, high=60.0):
    """The largest level that `check` accepts, by bisection, rounded down; None if it refuses the lowest."""
    if not check(low):
        return None
    for _ in range(45):
        mid = (low + high) / 2
        low, high = (mid, high) if check(mid) else (low, mid)
    return low


def lowest_on_subspace(H, J, T):
    """The exact lowest eigenvalue of H on {f : T* f_J = 0}."""
    full = np.zeros((len(H), T.shape[1]))
    full[J] = T
    N = np.linalg.svd(full)[0][:, T.shape[1]:]
    return np.linalg.eigvalsh(N.T @ H @ N)[0]


def line(rng, size):
    """Waves -6..6 on a line, a random v, two sites of each of two projectors, h of either sign: H(k), P(k), and the pieces."""
    G = np.arange(-6, 7)
    s = rng.normal(size=13) * 0.4 / (1 + np.arange(13.0))**2
    s[0] = 0
    v, h = s[np.abs(G[:, None] - G)], rng.normal(size=(2, 2))
    h, site = size * np.kron(np.eye(2), h + h.T), rng.uniform(0, 0.5)

    def P(k, order=0):
        q, e = G + k, np.exp(-0.3 * (G + k)**2)
        p = [[e, q * e], [-0.6 * q * e, (1 - 0.6 * q**2) * e], [(0.36 * q**2 - 0.6) * e, (0.36 * q**3 - 1.8 * q) * e]][order]
        return np.array([w * b for w in (np.cos(2 * np.pi * G * site), np.sin(2 * np.pi * G * site)) for b in p]).T

    return G, v, h, P, lambda k: np.diag((G + k)**2.0) + v + P(k) @ h @ P(k).T


def test_lemma7_is_below_the_exact_form_and_holds_between_the_vertices():
    rng, J, I, Q, n = np.random.default_rng(7), [5, 6, 7], [3, 4, 8, 9], [0, 1, 2, 10, 11, 12], 2
    slack, signs = [], set()
    for sample in range(40):
        G, v, h, P, H = line(rng, rng.choice([0.05, 0.3, 1.0]))
        signs.add(tuple(np.sign(np.linalg.eigvalsh(h)[[0, -1]])))
        a = rng.uniform(-0.5, 0.35)
        ends, inside = (a, a + 0.15), np.linspace(a, a + 0.15, 9)
        d2 = lambda k: (lambda p0, p1, p2: p2 @ h @ p0.T + 2 * p1 @ h @ p1.T + p0 @ h @ p2.T)(*(P(k, i) for i in range(3)))
        near = P(a + 1e-3) @ h @ P(a + 1e-3).T + P(a - 1e-3) @ h @ P(a - 1e-3).T - 2 * P(a) @ h @ P(a).T
        assert np.abs(near / 1e-6 - d2(a)).max() < 1e-4                                # the curvature is the right one
        C2 = 1.05 * max(0.0, *(np.linalg.eigvalsh(d2(k))[-1] for k in inside))
        loss = (1 + C2 / 2) * 0.15**2 / 4
        x = np.min([(G + k)**2 for k in ends], axis=0)
        T = 30 * np.linalg.eigh(H(a + 0.075)[np.ix_(J, J)])[1][:, :n]
        level = []
        for k in ends:
            best = max((largest(lambda al: lemma7((G + k)**2, x, v, P(k), h, J, I, Q, T, al, e, e)) or -99.0) for e in (0.03, 0.1, 0.3))
            exact = lowest_on_subspace(H(k), J, T)
            assert best <= exact + 1e-9
            slack.append(exact - best)
            level.append(best)
        for k in inside:
            assert np.linalg.eigvalsh(H(k))[n] >= min(level) - loss - 1e-9
    assert (-1, 1) in signs and np.median(slack) < 0.25                                # not empty: the bound is near the exact value


def test_wrong_versions_of_lemma7_certify_too_much():
    """One wave in Q and x = |G+k|^2, where the lemma is sharp for h = 0. `loss` stands for (1 + C2/2) L."""
    rng, J, I, Q, loss = np.random.default_rng(16), [0, 1], [2], [3], 0.4
    wrong = dict(threshold=0, coupling=0, margin=0)
    for sample in range(60):
        kin = np.array([0.1, 0.4, 2.5, 4.0]) + rng.uniform(0, 0.3, 4)
        v = rng.normal(size=(4, 4)) * 0.5
        v, T = v + v.T, 40 * np.linalg.qr(rng.normal(size=(2, 1)))[0]
        v[3, 3] = 0
        P, h = rng.normal(size=(4, 1)) * 0.6, np.array([[rng.choice([-1.0, 0.0, 1.0])]])
        exact = lowest_on_subspace(np.diag(kin) + v + P @ h @ P.T, J, T)
        run = lambda al, **kw: lemma7(kin, kin, v, P, h, J, I, Q, T, al, **kw)
        right = largest(run)
        assert right is None or right <= exact + 1e-9
        if h[0, 0] == 0:
            assert right > exact - 0.01
        for name, got in (("threshold", largest(lambda al: run(al, c_level=al - loss))), ("coupling", largest(lambda al: run(al, coupling=False))),
                          ("margin", largest(lambda al: run(al - loss, margin=loss)))):
            wrong[name] += got is not None and got > exact + 1e-3
    assert min(wrong.values()) >= 10, wrong


def test_two_subspaces_in_one_cell_prove_a_false_gap():
    """Free waves on a line, cell [-a, a], n = 2: each end with its own subspace passes at (1+a)^2, yet the third level at 0 is 1."""
    a, G, J, I, Q = 0.2, np.arange(-3, 4), [2, 3, 4], [1, 5], [0, 6]
    none = np.zeros((7, 1)), np.zeros((1, 1))
    x = np.min([(G + k)**2 for k in (-a, a)], axis=0)
    passes = lambda k, T, al: lemma7((G + k)**2, x, np.zeros((7, 7)), *none, J, I, Q, T, al)
    own = {a: 10 * np.eye(3)[:, [0, 1]], -a: 10 * np.eye(3)[:, [1, 2]]}                # waves -1, 0 and waves 0, 1
    alpha = (1 + a)**2 - 1e-9
    claimed = alpha - a**2                                                             # L = a^2, C2 = 0
    assert all(passes(k, T, alpha) for k, T in own.items())
    assert np.sort(G**2)[2] == 1 < claimed
    rng = np.random.default_rng(15)
    common = list(own.values()) + [10 * np.linalg.qr(rng.normal(size=(3, 2)))[0] for _ in range(200)]
    assert not any(passes(a, T, alpha) and passes(-a, T, alpha) for T in common)
    assert all(passes(k, own[a], 1 - 2 * a + a**2 - 1e-9) for k in (a, -a))              # one subspace: a smaller, true statement


# Degrees: section 3 of the note, along one cube coordinate.

def gauss(g, points):
    """The integral over [0, 1] of g(u) u^2, u^2 being the Jacobian's degree."""
    total = arb(0)
    for i in range(points):
        node, weight = arb.legendre_p_root(points, i, weight=True)
        u = (1 + node) / 2
        total += weight / 2 * g(u) * u * u
    return total


@pytest.mark.parametrize("m, d", [(1, 1), (2, 1), (1, 3)])
def test_gauss_points_for_r_and_for_proposition_2(m, d):
    """Random integer polynomials: enough points agree with six more in 200 bits, one fewer does not."""
    rng, rows, n = np.random.default_rng(10 * m + d), 5, 2
    old = ctx.prec
    ctx.prec = 200
    try:
        mat = lambda *shape: arb_mat([[int(z) for z in row] for row in rng.integers(1, 5, shape)])
        poly = lambda degree, *shape: [mat(*shape) for _ in range(degree + 1)]
        at = lambda p, u: sum((c * u**i for i, c in enumerate(p[1:], 1)), p[0])
        tr = lambda M: sum((M[i, i] for i in range(M.nrows())), arb(0))
        one = arb_mat([[int(i == j) for j in range(rows)] for i in range(rows)])
        U, K, V, Pt, h, X = poly(m, rows, n), poly(1, rows, rows), mat(rows, rows), poly(d, rows, 1), mat(1, 1), poly(2 * m + 2, n, n)

        def parts(u):
            Uk, Pk = at(U, u), at(Pt, u)
            HU = (one * (u * u) + at([k + k.transpose() for k in K], u) + V + V.transpose() + Pk * h * Pk.transpose()) * Uk
            D = HU - Uk * at(X, u)
            return D.transpose() * D, Uk.transpose() * Uk * 3 - Uk.transpose() * HU     # G, and Delta = beta S - M with beta = 3

        eye = arb_mat([[7, 0], [0, 7]])                                                # d + d'
        b = max(2, 2 * d)
        cases = ((lambda u: tr(parts(u)[0]), 2 * m + 2 * max(b, 2 * m + 2)),
                 (lambda u: tr((eye - parts(u)[1]) * parts(u)[0]), (2 * m + b) + 2 * m + 2 * max(b, 2 * m + 2)))
        for g, degree in cases:
            enough = (degree + 2) // 2 + 1
            exact = gauss(g, enough + 6)
            assert abs(gauss(g, enough) - exact) < arb(10)**-35 < arb(10)**-25 < abs(gauss(g, enough - 1) - exact)
        r_points, p2_points = ((c[1] + 2) // 2 + 1 for c in cases)
        assert r_points == max(3 * m + 4, m + 2 * d + 2)
        if d <= m + 1:
            assert p2_points == 4 * m + d + 4 > r_points
    finally:
        ctx.prec = old
