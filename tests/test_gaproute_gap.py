"""The gap check of experiments/gaproute_bands (Lemma 7 with verified arithmetic): a family of small matrices whose levels are known, the gap
check of helium, direct sums and integrals, and errors made on purpose."""
import hashlib
import json
import math
import random
import struct
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, arb_mat, ctx
from plain_imports import PlainImports
from scipy.integrate import quad
from scipy.special import gamma, spherical_jn

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENTS = ROOT / "experiments"
ENERGY = EXPERIMENTS / "gaproute_bands" / "energy.py"                        # the energy checker; not on main yet when this was written


with PlainImports(EXPERIMENTS / "gaproute_bands"):
    import gap
    import gap_cells as cells
    import gap_floats as gf
    import gap_lemma7 as lemma
    import gap_model as model
with PlainImports(EXPERIMENTS / "gaproute"):
    import check
    import core
Bad, ball = model.Bad, model.ball


@pytest.fixture(autouse=True)
def precision():
    with ctx.workprec(128):
        yield


def exact(rows):
    return gf.Mat.balls([[ball(Fr(x)) if not isinstance(x, arb) else x for x in row] for row in rows])


# --- the four waves of the general note ("Equality with all couplings present"): lambda_2(t) = tau + t^2 exactly ---------------------------------

ETA, ZETA, S, TAU, D = Fr(1, 2), Fr(1), Fr(3, 4), Fr(1, 8), Fr(1, 4)


def four(beta, wrong="", frames=None):
    """Lemma 7 at t = -d and t = d for the claim lambda_2 >= beta on [-d, d]. `wrong` leaves something out."""
    z = 1 - ETA - (1 + ZETA) * S**2
    d1, d2 = 1 - TAU + z, 4 - TAU + z
    c0 = 9 - TAU - 4 * ETA * (1 - ETA) - 4 * ZETA * (1 + ZETA) * S**2
    e, f, g = (d1 + d2 - c0) / 2, (d1 + c0 - d2) / 2, (d2 + c0 - d1) / 2
    v = [[0, 0, 0, 0], [0, 0, -e - z, -f], [0, -e - z, 0, -g], [0, -f, -g, 0]]
    square = [[sum(v[i][k] * v[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    plus, minus = (Fr(0), Fr(1), Fr(1), -2 * ETA), (Fr(0), S, S, 2 * ZETA * S)
    alpha = beta + D**2                                                     # C2 = 0 and L = d^2, attained at t = 0
    r = (1 / ETA - 1) * plus[3]**2 + (1 + 1 / ZETA) * minus[3]**2
    kin = [Fr(w * w) + D**2 for w in range(4)]                               # the family has D(t) = diag(0, 1, 4, 9) + t^2
    c = kin[3] - (beta if wrong == "alpha in c" else alpha) - (0 if wrong == "r" else r)
    diagonal = [kin[0] - (beta if wrong == "alpha on J" else alpha), kin[1] - (beta if wrong == "alpha on J" else alpha),
                kin[2] - (beta if wrong == "alpha on I" else alpha)]
    vp, v2 = exact([row[:3] for row in v[:3]]), exact([row[:3] for row in square[:3]])
    E = gf.Mat(np.zeros((3, 3))) if wrong == "E" else lemma.leak(vp, v2)
    up = exact([[ball(x) * ball(1 - ETA).sqrt()] for x in plus[:3]])
    down = exact([[ball(x) * ball(1 + ZETA).sqrt()] for x in minus[:3]])
    if wrong == "sign of h":                                                 # h = diag(1, 1) for diag(1, -1)
        r = (1 / ETA - 1) * (plus[3]**2 + minus[3]**2)
        c = kin[3] - alpha - r
        up, down = exact([[ball(x) * ball(1 - ETA).sqrt(), ball(y) * ball(1 - ETA).sqrt()] for x, y in zip(plus[:3], minus[:3])]), None
    F = lemma.form(gf.diagonal([ball(x) for x in diagonal]), 2, vp, E, up, down, ball(c))
    return [lemma.vertex(F, np.array(T, float), 1) for T in (frames or [[[1000], [0]]] * 2)]


def test_four_waves_pass_up_to_the_level():
    four(TAU - Fr(1, 10**4))
    with pytest.raises(Bad, match="W >= 0"):
        four(TAU + Fr(1, 10**4))


@pytest.mark.parametrize("wrong", ["alpha in c", "alpha on I", "alpha on J", "E", "r", "sign of h"])
def test_four_waves_wrong_versions_accept_a_false_claim(wrong):
    """Each term left out proves something false, so the test above would catch a program without it."""
    four(TAU + Fr(1, 10**4), wrong)


def free(alpha, frames, d=Fr(1, 4)):
    """Free waves on a line, n = 2, J = {0, 1, -1}, I = {2, -2}, vertices k = -d and d."""
    out = []
    for k, T in zip((-d, d), frames, strict=True):
        diagonal = [(w + k)**2 - alpha for w in (0, 1, -1)] + [min((w + d)**2, (w - d)**2) - alpha for w in (2, -2)]
        zero = gf.Mat(np.zeros((5, 5)))
        F = lemma.form(gf.diagonal([ball(x) for x in diagonal]), 3, zero, zero, None, None, ball((3 - d)**2 - alpha))
        out.append(lemma.vertex(F, np.array(T, float), 2))
    return out


def test_one_frame_for_the_whole_cell():
    """lambda_3(k = 0) = 1. With another T at each end the hypotheses hold for the claim 3/2, which is false: the frames of the cell must be one
    array, and with one array the claim is refused."""
    alpha = Fr(3, 2) + Fr(1, 16)
    left, right = [[2, 0], [0, 2], [0, 0]], [[2, 0], [0, 0], [0, 2]]
    assert min(x["margin"] for x in free(alpha - Fr(1, 100), [left, right])) > 0
    for T in (left, right):
        with pytest.raises(Bad, match="W >= 0"):
            free(alpha - Fr(1, 100), [T, T])
    source = Path(gap.__file__).read_text()
    assert source.count("lemma.frame(") == 1 and source.index("lemma.frame(") < source.index("for i in range(4):\n            f, r")


def test_frame_has_at_most_n_columns():
    F = lemma.form(gf.diagonal([arb(1)] * 3), 2, gf.Mat(np.zeros((3, 3))), gf.Mat(np.zeros((3, 3))), None, None, arb(1))
    with pytest.raises(Bad, match="n columns"):
        lemma.vertex(F, np.eye(2), 1)


# --- helium: V_nl = 0, C2 = 0 --------------------------------------------------------------------------------------------------------------------

def helium(name, beta, top=44, compare=True, m=2, mz=1):
    """The setting of check.gap (its J, P, X_Q, T and mesh points; the loss on J only, since its x_G hold for every k) through our Lemma 7,
    on fewer waves and points than there.
    Returns the lowest eigenvalue of W, and that of check.gap."""
    cr, nq, stars, *_ = check.read(check.load(ROOT / f"tests/data/gaproute-{name}-small.xz")[0])
    pot, sizes = core.potential(cr, nq, stars), {}
    kappa = cr.kappa
    far, near = int(top / float(kappa.mid())), int(6.25 / float(kappa.mid()))
    corners = {p for w in cr.wedges for p in w}
    if cr.top is not None:
        corners |= {tuple(x + y for x, y in zip(p, cr.top)) for p in corners}
    g, n = core.lattice(cr, 6 * far)
    den = math.lcm(*(x.denominator for p in corners for x in p))
    x = n * den + 2 * np.stack([g @ cr.m @ np.array([int(y * den) for y in p]) for p in corners]).min(0)
    order = np.argsort(x, kind="stable")
    order = order[x[order] < far * den]
    g, n, x = g[order], n[order], x[order]
    J, P = int((x < near * den).sum()), len(g)
    # v and v^2 on the differences in floats, v^2 by FFT without wrapping: here two numbers are compared, nothing is proved
    names, back = np.unique((g[:, None] - g[None]).reshape(-1, 3), axis=0, return_inverse=True)
    side = tuple(int(a + 2 * b) + 1 for a, b in zip(np.abs(names).max(0), np.abs(pot.g).max(0)))
    box = np.zeros(side)
    box[tuple((pot.g % side).T)] = [math.ldexp(int(x), -core.V_BITS) for x in pot.v]
    products = np.fft.irfftn(np.fft.rfftn(box)**2, side, axes=(0, 1, 2))                       # the convolution theorem
    v, v2 = (gf.Mat(y[tuple((names % side).T)][back.ravel()].reshape(P, P)) for y in (box, products))
    E = lemma.leak(v, v2)
    phase = 2 * np.pi * ((g[:J] @ np.array(cr.twelfths)) % 12) / 12
    T = np.stack((np.cos(phase), np.sin(phase))[:cr.atoms], axis=1)
    c, low = kappa * far - pot.b - ball(beta), []
    for wedge in cr.wedges:
        points, loss = check.mesh(cr, wedge, m, mz)
        for p in points:
            metric = [sum(cr.metric[a][b] * p[b] for b in range(3)) for a in range(3)]
            d = [kappa * ball(Fr(int(n[i])) + 2 * sum(int(g[i, a]) * metric[a] for a in range(3)) + core.norm(cr, p)) - ball(beta) - loss
                 for i in range(J)] + [kappa * ball(Fr(int(x[i]), den)) - ball(beta) for i in range(J, P)]
            low.append(lemma.vertex(lemma.form(gf.diagonal(d), J, v, E, None, None, c), T, cr.atoms)["guess"])
    if not compare:
        return min(low)
    check.gap(cr, pot, beta, far=far, near=near, m=m, mz=mz, sizes=sizes)
    assert (sizes["P"], sizes["J"], sizes["points"]) == (P, J, len(low))
    return min(low), sizes["lowest_float"]


@pytest.mark.parametrize("name", ["fcc", "hcp"])
def test_helium_agrees_with_its_own_gap_check(name):
    """hcp has n = 2. The same lowest eigenvalue at the certificate's level; 1 Ry is refused, as tests/test_gaproute.py shows for the other.
    check.gap takes a minute for hcp, so its number there (2026-12-31, the same waves and points: helium("hcp", beta)) is written here."""
    beta = check.read(check.load(ROOT / f"tests/data/gaproute-{name}-small.xz")[0])[6]
    ours, theirs = helium(name, beta) if name == "fcc" else (helium(name, beta, compare=False), 0.02998836687596303)
    assert ours == pytest.approx(theirs, abs=1e-7) and ours > 0
    with pytest.raises(Bad):
        helium(name, Fr(1), compare=False)


# --- cells --------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("m,count,points", [(1, 3, 6), (2, 24, 18), (3, 81, 40)])
def test_cells(m, count, points):
    mesh = cells.mesh(m)
    assert sum(map(len, mesh.values())) == count and len({x for parts in mesh.values() for t in parts for x in t}) == points
    L = cells.check(mesh)
    assert L == Fr(15, 32) / m**2
    rng = random.Random(m)
    for parts in mesh.values():
        for t in parts:
            w = [Fr(rng.randrange(1, 100)) for _ in range(4)]
            w = [x / sum(w) for x in w]
            k = [sum(a * p[c] for a, p in zip(w, t)) for c in range(3)]
            assert sum(a * sum((x - y)**2 for x, y in zip(p, k)) for a, p in zip(w, t)) <= L


def test_a_wrong_mesh_is_refused():
    """Doubled: one cell of OLKW at m = 2. This is no general rule: a facet on the boundary is not counted."""
    def broken(change):
        mesh = cells.mesh(2)
        change(mesh)
        with pytest.raises(Bad):
            cells.check(mesh)

    def move(mesh):
        t = mesh["OLUW"][3]
        mesh["OLUW"][3] = (tuple(x + Fr(1, 100) for x in t[0]), *t[1:])
    for name in cells.WEDGES:
        for i in range(8):
            broken(lambda mesh: mesh[name].pop(i))
        broken(lambda mesh: mesh.pop(name))
    broken(move)
    broken(lambda mesh: mesh["OLKW"].append(mesh["OLKW"][0]))
    broken(lambda mesh: mesh["OLKW"].__setitem__(0, (*mesh["OLKW"][0][:3], mesh["OLKW"][0][0])))


def test_a_half_space_without_a_normal_is_refused():
    """0.x + 0 >= 0 holds everywhere, so it changes no body; but then every facet lies "in a face", and a mesh with a hole would pass."""
    name = "OLUW"
    parts, faces = cells.mesh(2)[name], cells.planes(cells.WEDGES[name])
    nothing = ((Fr(0), Fr(0), Fr(0)), Fr(0))
    cells.tiles(parts, faces, name)
    for some in (parts, parts[1:]):
        with pytest.raises(Bad, match="without a normal"):
            cells.tiles(some, [*faces, nothing], name)


def test_every_point_has_an_image_in_the_region():
    """The proof in gap_cells.py, step by step, at random points."""
    rng = np.random.default_rng(0)
    near = model.lattice(12)
    for k in rng.uniform(-3, 3, (300, 3)):
        y = min((k - g for g in model.lattice(48)), key=lambda x: x @ x)
        y = min((y - g for g in near), key=lambda x: x @ x)
        y = np.sort(abs(y))[::-1]
        assert y[0] <= 1 + 1e-12 and y.sum() <= 1.5 + 1e-12


# --- matrices with an error radius ----------------------------------------------------------------------------------------------------------------

def error(M, X):
    """|| M - X ||_F for a float matrix and an exact one, as a ball."""
    n, k = M.shape
    return sum(((arb(float(M[i, j])) - X[i, j])**2 for i in range(n) for j in range(k)), arb(0)).sqrt()


def test_the_radii_hold():
    rng = np.random.default_rng(1)
    A, B = (rng.normal(size=(40, 40)) * 10.0**rng.integers(-6, 6, (40, 40)) for _ in range(2))
    a, b = (arb_mat(40, 40, [arb(x) for x in y.ravel().tolist()]) for y in (A, B))
    x, y = gf.Mat(A), gf.Mat(B)
    third = arb(1) / 3
    for ours, theirs in ((x @ y, a * b), (x + y, a + b), (x.times(third), a * third), ((x @ y) @ x.T, a * b * a.transpose()),
                         (gf.Mat.balls([[third * t for t in row] for row in A.tolist()]), a * third)):
        distance = error(ours.M, theirs)
        assert 0 < distance < ours.e < 1e-6 * np.linalg.norm(ours.M)
    assert Fr(gf.above(Fr(1, 3))) >= Fr(1, 3) and arb(gf.above(-third)) >= -third


def test_up():
    """The lemma of gap_floats.up at its edge: up(x) >= t if x >= (1 - 2^-41) t - 2^-901. And why it needs this hypothesis: the computed
    sqrt(y * y) is 0 at y = 2^-600, and up of it is far below y."""
    rng = random.Random(5)
    for e in (*range(-1074, -880, 3), *range(-880, 900, 40)):
        t = Fr(rng.randrange(2**52, 2**53)) * Fr(2)**(e - 52)
        x = max(Fr(0), (1 - Fr(1, 2**41)) * t - Fr(1, 2**901))
        near = float(x)
        near = near if Fr(near) >= x else math.nextafter(near, math.inf)     # the smallest float the lemma allows
        assert Fr(near) >= x and Fr(gf.up(near)) >= t
    y = 2.0**-600
    assert math.sqrt(y * y) == 0 and gf.up(math.sqrt(y * y)) < y


def test_positive():
    rng = np.random.default_rng(2)
    q = np.linalg.qr(rng.normal(size=(60, 60)))[0]
    for low, answer in ((1e-3, True), (-1e-3, False), (1e-12, False)):
        d = np.linspace(low, 50, 60)
        d[0] = low
        found = gf.positive(gf.Mat((q * d) @ q.T, 1e-10), 2.0**-20)
        assert (found is not None) == answer and (found is None or 0 < found < low)
    assert gf.positive(gf.Mat(np.eye(3), 1e-3), 2.0**-20) is None              # the radius counts


# --- the model ------------------------------------------------------------------------------------------------------------------------------------------

TABLE = {0: (0.31738081, [[10.24948699, -2.16984522], [-2.16984522, 5.60251627]]), 1: (0.35161921, [[4.97880101]])}       # Hartree


def by_integration(p, q):
    """V_nl between two plane waves, from the radial functions of the table by quadrature: 4 pi/Omega (2l+1) P_l(cos) f_i(p) h_ij f_j(q)."""
    omega, out = 10.04**3 / 4, 0.0
    a, b = np.linalg.norm(p), np.linalg.norm(q)
    cos = p @ q / (a * b)
    for l, (r, h) in TABLE.items():
        def f(i, x):
            power = l + (4 * i + 3) / 2                                       # i = 0, 1
            size = math.sqrt(2) / (r**power * math.sqrt(gamma(power)))
            return quad(lambda t: t * t * size * t**(l + 2 * i) * math.exp(-t * t / (2 * r * r)) * spherical_jn(l, x * t), 0, 8, epsabs=1e-13)[0]
        n = range(len(h))
        out += 4 * math.pi / omega * (2 * l + 1) * (cos if l else 1) * sum(f(i, a) * 2 * h[i][j] * f(j, b) for i in n for j in n)
    return out


def test_nonlocal_entries_against_integrals():
    m, k = np.array([[0, 0, 0], [1, 1, 1], [-2, 0, 0], [3, -1, 5], [0, 4, -8]]), (Fr(3, 8), Fr(1, 4), Fr(1, 8))
    PC = arb_mat(5, 5, [x for row in model.rows(m, k) for x in row]) * model.root_of_h()
    V = PC * PC.transpose()
    q = (m + np.array(k, float)) * 2 * np.pi / 10.04
    for i in range(5):
        for j in range(5):
            assert float(V[i, j]) == pytest.approx(by_integration(q[i], q[j]), abs=1e-11)


@pytest.mark.parametrize("change", ["h11", "h12", "h22", "p"])
def test_a_wrong_sign_of_h_is_caught(monkeypatch, change):
    """A diagonal sign: h is not positive, and the proof of h > 0 fails. The sign off the diagonal: h stays positive, but the curvature is above C2."""
    (l0, r0, h), (l1, r1, p) = model.bounds.CHANNELS
    s = [[-x if change == f"h{min(i, j) + 1}{max(i, j) + 1}" else x for j, x in enumerate(row)] for i, row in enumerate(h)]
    monkeypatch.setattr(model.bounds, "CHANNELS", ((l0, r0, s), (l1, r1, [[-p[0][0]]] if change == "p" else p)))
    if change == "h12":
        model.root_of_h()
        assert model.bounds.curvature() > model.C2
    else:
        with pytest.raises(Bad, match="h > 0 is not proved"):
            model.root_of_h()


def test_table():
    got = {l: (float(r), [[float(x) for x in row] for row in h]) for l, r, h in model.bounds.CHANNELS}
    assert got == TABLE and (model.ZION, model.RLOC, model.CLOC, model.BANDS) == (8, Fr("0.4"), Fr("-7.1"), 4)


def test_norm_of_the_rows_left_out():
    """Above the direct value from many waves, and close to it."""
    k, C = (Fr(1), Fr(1, 2), Fr(0)), model.root_of_h()
    m = model.lattice(40)
    PC = arb_mat(len(m), 5, [x for row in model.rows(m, k) for x in row]) * C
    bound = float(model.outer_norm(PC, C, model.gram_of_all_rows()))
    far = model.lattice(2500)
    far = far[(far * far).sum(1) > 40]
    q = (far + np.array(k, float)) * 2 * np.pi / 10.04
    x = (q * q).sum(1)
    P = np.empty((len(q), 5))
    for col, (l, i, axis) in enumerate(((0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 0, 1), (1, 0, 2))):
        r = TABLE[l][0]
        t = x * r * r
        P[:, col] = math.pi**1.25 / math.sqrt(10.04**3 / 4) * np.exp(-t / 2) * (
            math.sqrt(3 / 4 / math.pi) * q[:, axis] * 8 * math.sqrt(r**5 / 3) if l else
            math.sqrt(1 / 4 / math.pi) * (8 * math.sqrt(2 * r**3 / 15) * (3 - t) if i else 4 * math.sqrt(2 * r**3)))
    direct = np.linalg.norm(P @ np.array([[float(C[i, j]) for j in range(5)] for i in range(5)]), 2)**2
    assert direct <= bound <= direct * (1 + 1e-6) + 1e-7


# --- density, potential, one cell of argon -------------------------------------------------------------------------------------------------------------

# |G|^2 (bohr^-2) and rho_G of the SCF density of ../experiments/argon_float at |G| <= 11, to two digits. The Gaussians we tried give bands in
# another order than argon's, with no gap above the fourth.
SHELL = ([0, 1.17, 1.57, 3.13, 4.31, 4.7, 6.27, 7.44, 9.4, 12.5, 15.7, 20, 25, 28, 40, 60],
         [8, 3.92, 3.18, 1.39, 0.71, 0.55, 0.13, -0.05, -0.2, -0.27, -0.25, -0.19, -0.12, -0.084, -0.02, 0])


def made_up(m):
    """A made-up density (floats) at the reciprocal vectors m: SHELL with straight lines between its points and a small change on some stars."""
    n2 = (m * m).sum(1)
    return np.interp(n2 * (2 * math.pi / 10.04)**2, *SHELL) * (1 + 0.01 * np.cos(np.abs(m).max(1)) * (n2 > 0))


def star_starts(nq):
    """The first member of every star but G = 0, as the energy checker orders them, computed without gap_model: the orbits under core.group of the
    vectors of core.lattice."""
    g, _ = core.lattice(core.FCC, nq)
    code = np.array([10**8, 10**4, 1])
    orbit = np.min([(g @ T) @ code for T in core.group(core.FCC)], axis=0)
    begin = np.sort(np.unique(orbit, return_index=True)[1])
    return g[begin[1:]] @ np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])


def write(path, nq, s, /, **change):
    """A trial file with the fields of the energy checker for argon. What the gap check does not use is a dummy; None leaves a field out."""
    d = np.zeros(1)
    data = {"crystal": np.array("ar"), "nk": np.int64(1), "nq": np.int64(nq), "columns": np.int64(1), "s": check.shuffle(s), "shift": d, "u": d,
            "c0": d, "c1": d, "c2": d} | change
    check.save(path, {k: v for k, v in data.items() if v is not None})
    return path


def sha(nq, s):
    """The digest, typed in again: sha256 of nq and the integers, 8 bytes each, little-endian."""
    return hashlib.sha256(struct.pack(f"<{len(s) + 1}q", nq, *s.tolist())).hexdigest()


@pytest.fixture(scope="module")
def density(tmp_path_factory):
    nq = int((15 * 10.04 / 2 / math.pi)**2)                                    # |G| <= 15
    s = np.rint(np.ldexp(made_up(star_starts(nq)), 56)).astype(np.int64)
    return SimpleNamespace(nq=nq, s=s, path=write(tmp_path_factory.mktemp("argon") / "trial.xz", nq, s))


@pytest.fixture(scope="module")
def argon(density):
    with ctx.workprec(128):
        return gap.Argon(model.read_trial(density.path))


@pytest.fixture
def easy(monkeypatch):
    """`Argon.cell` replaced: it notes the call and returns `margin`. So the verdict is tested without the hour of matrices."""
    seen = SimpleNamespace(margin=1.0, calls=0, v=None)

    def cell(self, *_):
        seen.calls, seen.v = seen.calls + 1, self.pot.v
        return {"waves": 1, "J": 1, "vertices": [{"r": 0.0}], "margin": seen.margin, "c": 1.0}
    monkeypatch.setattr(gap.Argon, "cell", cell)
    return seen


def quiet(*words, **more):
    return gap.run(*words, log=lambda *_: None, **more)


def matrix(m, k, v, C):
    """H(k) in floats on the waves m."""
    PC = arb_mat(len(m), 5, [x for row in model.rows(m, k) for x in row]) * C
    PC = np.array([[float(PC[i, j]) for j in range(5)] for i in range(len(m))])
    q = (m + np.array(k, float)) * 2 * np.pi / 10.04
    return np.diag((q * q).sum(1)) + v + PC @ PC.T


def test_potential(density, argon):
    """v is symmetric exactly and equals the formulas typed in again here, up to tau in the sum of the moduli; v^2 equals direct sums."""
    pot, u = argon.pot, 2 * math.pi / 10.04
    m = pot.m
    table = {tuple(a): b for a, b in zip(m.tolist(), pot.v.tolist())}
    assert all(table[-x, -y, -z] == table[y, x, z] == table[z, -y, x] == b for (x, y, z), b in table.items()) and table[0, 0, 0] == 0
    assert len(m) == len(model.lattice(density.nq)) and not m[0].any()
    n2 = (m * m).sum(1)[1:] * u * u
    omega = 10.04**3 / 4
    want = (2 / omega * np.exp(-0.08 * n2) * (-32 * math.pi / n2 + (2 * math.pi)**1.5 * 0.064 * -7.1)
            + 8 * math.pi / omega / n2 * made_up(m)[1:])
    off = np.abs(pot.v[1:] * 2.0**-model.V_BITS - want)
    assert off.max() < 1e-12
    assert float(pot.b) == pytest.approx(np.abs(want).sum(), abs=1e-9)
    far = model.lattice(6000)
    x = (far * far).sum(1) * u * u
    x = x[x > n2.max() + 1e-9]
    tail = (2 / omega * np.exp(-0.08 * x) * (32 * math.pi / x + (2 * math.pi)**1.5 * 0.064 * 7.1)).sum()
    assert off.sum() + tail <= float(pot.tau) < 1000 * tail                          # the count of vectors in local_tail is crude
    for g in ([0, 0, 0], [1, -1, 3], [4, 0, -2], [9, 9, 1]):
        direct = sum(b * table.get((g[0] - x, g[1] - y, g[2] - z), 0) for (x, y, z), b in table.items())
        assert model.squares(pot, np.array([g])) == [direct]


def test_every_star_has_its_integer(density):
    """The k-th integer of the file belongs to the star of the k-th first member in the order of the energy checker."""
    s = np.arange(1, len(density.s) + 1)
    m, where, names, values = model.spread(model.Trial(density.nq, s))
    at = {tuple(x): v for x, v in zip(m.tolist(), values[where].tolist())}
    assert [at[tuple(x)] for x in star_starts(density.nq).tolist()] == s.tolist() and at[0, 0, 0] == 0
    for x, y, z in ((3, 1, 1), (4, 2, 0), (5, 3, 1)):
        assert len({at[p] for p in ((x, y, z), (z, x, y), (-y, z, -x), (x, -z, y))}) == 1


def test_an_incomplete_lattice_is_refused(density):
    m, where, names, values = model.spread(model.read_trial(density.path))
    for keep in (slice(None, -1), slice(1, None)):
        with pytest.raises(Bad, match="incomplete star|vectors are missing"):
            model.potential(m[keep], where[keep], names, values)
    whole = where != where[-1]                                                 # a whole star left out
    names2, where2 = np.unique(where[whole], return_inverse=True)
    if (m[whole]**2).sum(1).max() == (m**2).sum(1).max():
        with pytest.raises(Bad, match="vectors are missing"):
            model.potential(m[whole], where2, names[names2], values[names2])
    wrong = where.copy()
    wrong[[5, 200]] = wrong[[200, 5]]
    with pytest.raises(Bad, match="the table of the stars"):
        model.potential(m, wrong, names, values)


# --- the trial file and the verdict ------------------------------------------------------------------------------------------------------------------

def test_the_verdict_names_the_digest_of_the_integers(density, easy, tmp_path):
    """The digest is that of the integers, computed here without the program; the same density in another file has the same one."""
    want = sha(density.nq, density.s)
    other = write(tmp_path / "other.xz", density.nq, density.s, nk=np.int64(7))
    assert other.read_bytes() != density.path.read_bytes()
    for path in (density.path, other):
        last, rows = quiet(path)
        assert last.startswith("PROVED: lambda_5(H(k)) >= 128469/200000 Ry (about 0.642345) for all k") and want in last and len(rows) == 24
        assert f"|G|^2 <= {density.nq} (2 pi/a)^2" in last
    s = density.s.copy()
    s[-1] += 1                                                               # the last bit of one integer
    assert model.read_trial(write(tmp_path / "x.xz", density.nq, s)).digest == sha(density.nq, s) != want


@pytest.mark.skipif(not ENERGY.exists(), reason="the energy checker (experiments/gaproute_bands/energy.py) is not in this tree yet")
def test_the_same_h_as_the_energy_checker(density, argon):
    """The digest of energy.density_digest, and tau covers the potential of the energy checker: the sum of |its v_G - ours| and of the local
    part beyond its sphere. Skipped only while the file is missing."""
    with PlainImports(ENERGY.parent, EXPERIMENTS / "gaproute"):
        import energy
        assert energy.density_digest(density.nq, density.s) == model.read_trial(density.path).digest
        theirs = energy.potential(energy.AR, energy.ARGON, density.nq, density.s)
    ours = {tuple(a): b for a, b in zip(argon.pot.m.tolist(), argon.pot.v.tolist())}
    m = np.array(theirs.g) @ np.array(model.RECIPROCAL)
    assert len(m) == len(ours) - 1 and (0, 0, 0) not in set(map(tuple, m.tolist()))
    off = sum(abs(int(b) - (ours[tuple(a)] << 16)) for a, b in zip(m.tolist(), theirs.v))
    assert 0 < Fr(off, 2**56) + Fr(float(model.local_tail(density.nq))) <= Fr(float(argon.pot.tau))


def test_the_record_needs_no_directory_and_holds_the_verdict(density, easy, tmp_path):
    record = tmp_path / "new" / "record.json"
    last, rows = quiet(density.path, record=record)
    data = json.loads(record.read_text())
    assert data["verdict"] == last and data["trial density"] == sha(density.nq, density.s) and len(data["cells"]) == len(rows) == 24
    (tmp_path / "file").write_text("")
    easy.calls = 0
    with pytest.raises(OSError):                                             # before the first cell
        quiet(density.path, record=tmp_path / "file" / "record.json")
    assert easy.calls == 0


def test_a_planted_state_file_has_no_effect(density, easy, tmp_path):
    """Rows with margins that nobody computed, where the old program looked for them and where the new one writes its record: every cell is
    computed, and a margin -1 or nan is not accepted wherever it comes from. The option is gone."""
    state = tmp_path / "state.jsonl"
    state.write_text("".join(json.dumps({"key": "x", "cell": i, "margin": 1.0, "c": 1.0, "vertices": [{"r": 0.0}], "CPU s": 0}) + "\n" for i in range(24)))
    with pytest.raises(SystemExit) as stop:
        gap.main([str(density.path), "--state", str(state)])
    assert stop.value.code == 2 and easy.calls == 0
    for margin in (-1.0, 0.0, math.nan, math.inf):
        easy.margin, easy.calls = margin, 0
        last, rows = quiet(density.path, beta=Fr(1000), record=state)
        assert last.startswith("UNKNOWN: margin > 0 (cell 0") and easy.calls == 24
        state.write_text(json.dumps(json.loads(state.read_text()) | {"verdict": "PROVED"}))
    rows = [{"cell": i, "margin": 1.0} for i in range(24)]
    trial = model.read_trial(density.path)
    assert gap.verdict(rows, 24, Fr(1), trial).startswith("PROVED")
    for some in (rows[1:], rows[1:] + rows[1:2], rows + rows[:1], []):               # a cell missing, one twice
        assert gap.verdict(some, 24, Fr(1), trial).startswith("PART")


def test_a_file_swapped_after_it_was_read(density, easy, tmp_path, monkeypatch):
    """The file changes as soon as it has been read once. Digest, sha256 and potential are those of the first bytes."""
    path = tmp_path / "trial.xz"
    path.write_bytes(density.path.read_bytes())
    other = write(tmp_path / "other.xz", density.nq, density.s // 2).read_bytes()
    first, read, reads = hashlib.sha256(path.read_bytes()).hexdigest(), Path.read_bytes, []

    def swap(self):
        raw = read(self)
        if self == path:
            reads.append(self)
            path.write_bytes(other)
        return raw
    monkeypatch.setattr(Path, "read_bytes", swap)
    lines = []
    last, _ = gap.run(path, log=lines.append)
    assert last.startswith("PROVED") and sha(density.nq, density.s) in last and first in "\n".join(lines) and len(reads) == 1
    assert (easy.v == gap.gm.potential(*model.spread(model.Trial(density.nq, density.s))).v).all()
    assert path.read_bytes() == other


def test_malformed_trial_files(density, easy, tmp_path):
    """Faults in the archive, in its names and in the fields the proof uses (crystal, nq, s): UNKNOWN with the reason, never PROVED, although every
    cell would pass. The contents of the other fields are not tested by the program."""
    nq, s, d = density.nq, density.s, np.zeros(1)
    large = s.copy()
    large[7] = 2**62
    planes = check.shuffle(s)
    cases = {
        "s of another type": ({"s": s}, "s: type"),
        "s in floats": ({"s": planes.astype(float)}, "s: type"),
        "s of objects": ({"s": np.array([None])}, "cannot be decoded"),
        "s without planes": ({"s": planes.ravel()}, "s: type"),
        "one integer missing": ({"s": check.shuffle(s[:-1])}, "integers for"),
        "one integer more": ({"s": check.shuffle(np.r_[8 << 56, s])}, "integers for"),
        "no integers": ({"s": planes[:, :0]}, "s: shape"),
        "2^62": ({"s": check.shuffle(large)}, "2^62"),
        "nq = 0": ({"nq": np.int64(0)}, "0 < nq"),
        "nq = -1": ({"nq": np.int64(-1)}, "0 < nq"),
        "nq = 2^62": ({"nq": np.int64(2**62)}, "0 < nq"),
        "nq = 8000": ({"nq": np.int64(8000)}, "0 < nq"),
        "nq a float": ({"nq": np.float64(nq)}, "nq: type"),
        "nq a list": ({"nq": np.array([nq, nq])}, "nq: type"),
        "another nq": ({"nq": np.int64(nq - 20)}, "integers for"),
        "helium": ({"crystal": np.array("fcc")}, "crystal: not ar"),
        "crystal a number": ({"crystal": np.int64(1)}, "crystal: not ar"),
        "no crystal": ({"crystal": None}, "fields"),
        "no s": ({"s": None}, "fields"),
        "a field more": ({"rho": d}, "fields"),
    }
    for name, (change, reason) in cases.items():
        last, rows = quiet(write(tmp_path / "bad.xz", nq, s, **change))
        assert last.startswith("UNKNOWN: ") and reason in last and not rows, (name, last)
    good = density.path.read_bytes()
    for raw in (b"", b"PROVED", good[:-40], good[:200] + b"x" + good[201:]):
        (tmp_path / "bad.xz").write_bytes(raw)
        assert quiet(tmp_path / "bad.xz")[0].startswith("UNKNOWN: trial file: the file cannot be decoded")
    assert quiet(tmp_path / "missing.xz")[0].startswith("UNKNOWN: trial file")
    assert easy.calls == 0


def test_a_big_endian_machine_is_refused(density, easy, monkeypatch):
    """The byte planes of s are read in the machine's order."""
    monkeypatch.setattr(model.sys, "byteorder", "big")
    assert quiet(density.path)[0] == "UNKNOWN: trial file: it is read on little-endian machines only" and easy.calls == 0


def test_the_numbers_a_user_may_choose(density, easy):
    for change, reason in (({"m": 0}, "1 <= m"), ({"m": 13}, "1 <= m"), ({"eta": Fr(1)}, "0 < eta < 1"), ({"eta": Fr(0)}, "0 < eta < 1"),
                           ({"eta": Fr(1, 2**21)}, "2^-20 <= eta"), ({"inner": 63.0}, "0 < inner <= block"), ({"inner": 0.0}, "0 < inner <= block"),
                           ({"outer": 1e9}, "0 < inner <= block"), ({"outer": math.nan}, "0 < inner <= block"), ({"beta": Fr(10**7)}, "beta'"),
                           ({"c2": Fr(-1)}, "C2"), ({"only": {24}}, "--cells: numbers from 0 to 23"), ({"only": {-1}}, "--cells: numbers from 0 to 23")):
        last, _ = quiet(density.path, **change)
        assert last.startswith("UNKNOWN: ") and reason in last, (change, last)
    assert easy.calls == 0
    assert quiet(density.path, only=set(range(24)))[0].startswith("PROVED")                 # all of them is the zone
    assert quiet(density.path, only=set(range(23)))[0].startswith("PART: 23 of 24")


def test_the_exit_code(density, easy, capsys):
    path = str(density.path)
    assert gap.main([path]) == 0 and capsys.readouterr().out.splitlines()[-1].startswith("PROVED")
    assert gap.main([path, "--cells", "0,1"]) == 1 and gap.main([path, "--m", "0"]) == 1
    easy.margin = 0.0
    assert gap.main([path]) == 1


def test_printed_bounds_are_bounds():
    rng = random.Random(1)
    for x in [0.0, -0.0, 0.020058, -0.020058, 1e-9, -1e-9, 9.62554664, *(rng.uniform(-20, 20) for _ in range(300))]:
        for digits in (3, 5):
            low, high = Fr(gap.decimal(x, digits)), Fr(gap.decimal(x, digits, up=True))
            assert low <= Fr(x) <= high and high - low <= Fr(1, 10**digits)
    assert (gap.decimal(9.62554664, 3), gap.decimal(-0.00001, 3), gap.decimal(math.inf, 3)) == ("9.625", "-0.001", "inf")


def test_one_cell_of_argon(argon):
    """beta' = 0.13 Ry below the lowest lambda_5 of the vertices passes (0.040 of it is the loss of the mesh); beta' above
    lambda_5 at Gamma is refused."""
    mesh = cells.mesh(3)
    t, L = mesh["OLKW"][0], cells.check(mesh)
    args = L, Fr("0.03"), 15.0, 62.0
    m, *_ = argon.block(t, 15.0, 62.0)
    argon.tables(32)
    v = argon.v[argon.box.index(m[:, None] - m[None])]
    levels = [np.linalg.eigvalsh(matrix(m, k, v, argon.root))[4] for k in t]
    assert max(levels) - min(levels) > 0.1                                   # four different points
    beta = Fr(round((min(levels) - 0.13) * 1000), 1000)
    out = argon.cell(t, args[0], beta, *args[1:])
    assert out["margin"] > 0 and out["c"] > 0 and len(out["vertices"]) == 4
    with pytest.raises(Bad, match="W >= 0"):
        argon.cell(t, args[0], Fr(round((levels[0] + 0.001) * 1000), 1000), *args[1:])
    with pytest.raises(Bad, match="c > 0"):
        argon.cell(t, args[0], beta, args[1], 9.0, 40.0)


def test_failures_are_named(density):
    """C2 too small and a failing cell, with the real cells."""
    assert quiet(density.path, c2=Fr("1.9124"))[0].startswith("UNKNOWN: C2 >= the curvature")
    last, rows = quiet(density.path, outer=30.0, inner=5.0, only={3})
    assert last.startswith("UNKNOWN: 1 cells failed; cell 3: c > 0") and "margin" not in rows[0]
