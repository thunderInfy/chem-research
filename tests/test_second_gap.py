"""Direct tests of the error terms of the second gap checker (experiments/second_checker/second_gap.py), and of the norm of our own
projector columns.

On our input files the verdict of second_gap.py stays the same when one of its error terms is set to zero, or when the positivity test in
`complement` is removed. So a run on a file cannot tell that a term is wrong. The tests here compare every term with the quantity it bounds.
That quantity is computed here, from the formulas, and not with the functions of the program. Each test also damages the term (0, and half of
the direct value) and sees that the same comparison refuses it. A second group of tests makes each term large and sees that the claim is no
longer proved, so the term does enter the result.

second_gap.py is a clean-room original and is not edited (its sha256 is in second_gap.py.clean.json). Functions are replaced from outside.

What the direct values are: floats or balls of a finite part of the sums, at some points. They are lower values of the bounded quantities. They
can show that a bound is wrong; they do not prove that it is right. The proofs are in the program and in SPEC.md.

The method for Z_1 and Z_2 (exact derivatives of polynomial times Gaussian, sums over G split into sums in one dimension) was first used in a
script of the team for argon. The list of damages follows the attack on the program (experiments/second_checker/attack_gap.md)."""
import contextlib
import copy
import hashlib
import io
import itertools
import json
import math
import shutil
import tempfile
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from flint import acb, arb, arb_mat, ctx
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parent.parent
HERE = ROOT / "experiments" / "second_checker"
EXPERIMENTS = ROOT / "experiments"
ARGON = PlainImports(EXPERIMENTS / "gaproute_bands", EXPERIMENTS / "gaproute")
DIAMOND = PlainImports(*[EXPERIMENTS / x for x in ("diamond_energy", "diamond_gap", "gaproute_bands", "gaproute")])
with PlainImports(HERE):
    import second_gap as sg
with ARGON:
    import energy as argon_energy
    import gap_model
    import taylor
with DIAMOND:
    import direct as _direct  # noqa: F401  # isort: skip    (first: it puts the folders in the right order)
    import columns  # isort: skip
    import diamond_model  # isort: skip

pytestmark = pytest.mark.xdist_group("second_gap")                      # the two recorded runs are shared
BITS = 256
BETA = {"argon-a": Fr(3, 5), "diamond-a": Fr(21, 10)}                         # the claims of expected.md
NAMES = list(BETA)


# --- the program, run once for each crystal, with its intermediate results kept -------------------------------------------------------------

@pytest.fixture(scope="module", autouse=True)
def machine():
    """What `setup` does in the program, without its memory limit, its nice and its own copy of NumPy."""
    assert shutil.which("g++"), "second_gap.py compiles its transform with g++"
    with tempfile.TemporaryDirectory() as folder, np.errstate(over="raise", invalid="raise", divide="raise", under="ignore"):
        class Temp:
            name = folder
        sg.np, sg.temp = np, Temp
        yield


class Recorded:
    """One honest run. `args` and `out` have the arguments and the result of each large step."""
    STEPS = ("prepare", "complement", "poly", "proposal", "cyclic", "Reduction")

    def __init__(self, name):
        self.name, self.raw, self.args, self.out = name, (HERE / "cases" / f"{name}.xz").read_bytes(), {}, {}

        def keep(step, function):
            def call(*args):
                self.args[step], self.out[step] = args, function(*args)
                return self.out[step]
            return call
        self.verdict = self.run({step: keep(step, getattr(sg, step)) for step in self.STEPS})
        self.M, self.S = self.args["prepare"][0], self.out["Reduction"]
        self.m = self.args["complement"][1]                                  # the waves of the basis

    def run(self, replaced):
        with pytest.MonkeyPatch.context() as patch, contextlib.redirect_stdout(io.StringIO()):
            for step, function in replaced.items():
                patch.setattr(sg, step, function)
            try:
                sg.run(self.raw, BETA[self.name])
            except ValueError as error:                                      # how the program refuses
                return f"UNKNOWN: {error}"
        return "PROVED"

    def again(self, **replaced):
        """The run with functions replaced. The large steps that do not depend on the replaced function are taken from the honest run."""
        old = {step: (lambda *args, step=step: self.out[step]) for step in ("complement", "poly", "proposal", "cyclic")}
        return self.run(old | {"screen": lambda M, beta: None} | replaced)

    def reduction(self, M, *args):
        """The recorded matrices, with the terms of another M. They depend on `outside` and `cyclic`, and not on the other error terms."""
        S = copy.copy(self.S)
        S.M = M
        return S


RUNS = {}


def recorded(name):
    if name not in RUNS:
        RUNS[name] = Recorded(name)
    return RUNS[name]


@pytest.fixture(params=NAMES)
def run(request):
    return recorded(request.param)


@pytest.fixture
def direct(run):
    """The formulas for the same crystal. conftest.py resets the precision before each test, so it is set here."""
    with ctx.workprec(BITS):
        yield DIRECT[run.name]


def holds(bound, value):
    """The one comparison of these tests. No tolerance."""
    return bool(bound >= value)


def refuses_damage(bound, value):
    """The comparison holds for the bound of the program, and fails for 0 and for half of the direct value."""
    assert value > 0
    assert holds(bound, value), f"the bound {float(bound)} is below the direct value {float(value)}"
    assert not holds(0 * bound, value)
    assert not holds(value / 2, value)


# --- the formulas, a second time ------------------------------------------------------------------------------------------------------------

def q_(x):
    """A decimal number, a fraction or an integer as a ball."""
    x = Fr(x)
    return arb(x.numerator) / x.denominator


class Direct:
    """The crystal from its published numbers (SPEC.md, section 1). Ry and bohr. Columns are polynomial times Gaussian in y = k + G."""

    def __init__(self, name):
        with ctx.workprec(BITS):
            pi, self.argon = arb.pi(), name.startswith("ar")
            self.a = q_("10.04") if self.argon else q_("3.566810") / q_("0.529177210903")
            self.r0, self.r1 = q_("0.31738081" if self.argon else "0.30455321"), q_("0.35161921")
            self.u, self.omega = 2 * pi / self.a, self.a**3 / 4
            self.local = [q_(x) for x in (("0.4", "-7.1", 0, 8) if self.argon else ("0.34883045", "-8.51377110", "1.22843203", 4))]
            if self.argon:
                s, p = [[2 * q_(x) for x in row] for row in (("10.24948699", "-2.16984522"), ("-2.16984522", "5.60251627"))], 2 * q_("4.97880101")
                self.h = [s[0] + [0] * 3, s[1] + [0] * 3] + [[p * (i == j) for j in range(5)] for i in range(2, 5)]
            else:
                h = 2 * q_("9.52284179")
                self.h = [[h, 0], [0, h]]
            sf = (8 * pi * pi.sqrt() * self.r0**3 / self.omega).sqrt()
            pf = (16 * pi * pi.sqrt() * self.r1**5 / self.omega).sqrt()
            e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
            s1 = {(0, 0, 0): sf}
            s2 = {(0, 0, 0): 6 * sf / arb(15).sqrt()} | {tuple(2 * x for x in i): -2 * sf * self.r0**2 / arb(15).sqrt() for i in e}
            self.columns = [(s1, self.r0), (s2, self.r0)] + [({i: pf}, self.r1) for i in e] if self.argon else [(s1, self.r0)] * 2
            self.sums = {}

    def rows(self, m, k):
        """P(k) on the waves m, in floats. For diamond the two columns carry sqrt(2) cos(pi s/4) and sqrt(2) sin(pi s/4), s = m1 + m2 + m3."""
        y = float(self.u) * (np.asarray(m) + np.array(k, float))
        out = []
        for poly, r in self.columns:
            value = sum(float(c) * y[:, 0]**e[0] * y[:, 1]**e[1] * y[:, 2]**e[2] for e, c in poly.items())
            out.append(value * np.exp(-float(r)**2 * (y * y).sum(1) / 2))
        if not self.argon:
            angle = np.pi * (np.asarray(m).sum(1) % 8) / 4
            out = [out[0] * np.sqrt(2) * np.cos(angle), out[1] * np.sqrt(2) * np.sin(angle)]
        return np.array(out).T

    def potential(self, n):
        """The local part for one atom at |m|^2 = n > 0."""
        r, c1, c2, z = self.local
        q2 = self.u**2 * n
        x = q2 * r * r
        return 2 / self.omega * (-x / 2).exp() * (-4 * arb.pi() * z / q2 + (2 * arb.pi()).sqrt()**3 * r**3 * (c1 + c2 * (3 - x)))

    def one(self, k, axis, parity, power, width, phase):
        """sum over m = parity mod 2, |m| <= 71, of y^power exp(-width y^2) i^(phase m), y = u (k + m). What is left out is below 1e-100."""
        key = k, axis, parity, power, width.str(20), phase
        if key not in self.sums:
            total = acb(0)
            for m in range(-70 - parity, 72, 2):
                y = self.u * (q_(k[axis]) + m)
                total += y**power * (-width * y * y).exp() * acb(0, 1)**(phase * m % 4)
            self.sums[key] = total
        return self.sums[key]

    def overlap(self, left, right, k):
        """sum over all G of the product of two columns (index, polynomial, r). The waves m are all even or all odd, so it is a sum of products of
        sums in one dimension. For diamond 2 cos^2, 2 sin^2 = 1 +- cos(pi s/2) and 2 sin cos = sin(pi s/2), and i^s is a product too."""
        (i, p, rp), (j, q, rq) = left, right
        width, total = (rp**2 + rq**2) / 2, arb(0)
        product = {}                                                         # the polynomial p q, equal powers collected
        for (e, c), (f, d) in itertools.product(p.items(), q.items()):
            power = e[0] + f[0], e[1] + f[1], e[2] + f[2]
            product[power] = product.get(power, arb(0)) + c * d
        for phase in (0,) if self.argon else (0, 1) if i == j else (1,):
            part = acb(0)
            for power, c in product.items():
                for parity in (0, 1):
                    term = acb(c)
                    for axis in range(3):
                        term *= self.one(k, axis, parity, power[axis], width, phase)
                    part += term
            total += part.real if not phase else part.imag if i != j else part.real * (-1)**i
        return total

    def gram(self, columns, k):
        n = len(columns)
        out = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1):
                out[i][j] = out[j][i] = self.overlap(columns[i], columns[j], k)
        return out

    def derivatives(self, x, order):
        """The columns of Z_order: derivatives of P along the unit vector x. d/dx (p e^(-r^2 y^2/2)) = (dp/dx - r^2 (x.y) p) e^(...)."""
        out = []
        for i, (p, r) in enumerate(self.columns):
            for _ in range(order):
                new = {}
                for e, c in p.items():
                    for j in range(3):
                        up, down = (tuple(e[t] + s * (t == j) for t in range(3)) for s in (1, -1))
                        new[up] = new.get(up, arb(0)) - c * r * r * x[j]
                        if e[j]:
                            new[down] = new.get(down, arb(0)) + c * e[j] * x[j]
                p = new
            out.append((i, p, r))
        return out


DIRECT = {name: Direct(name) for name in NAMES}


def points():
    """15 k-points and 15 directions: those of the attack on the program. 5 and 3 of them have symmetry, 10 and 12 are random."""
    rng = np.random.default_rng(1)
    directions = [[1, 0, 0], [1, 1, 1], [1, 1, 0], *rng.normal(size=(12, 3)).tolist()]
    return [(0, 0, 0), (1, 0, 0), (.5, .5, .5), (1, .5, 0), (.5, .25, 0), *map(tuple, rng.uniform(-1, 1, (10, 3)).tolist())], directions


def unit(x):
    x = [q_(t) for t in x]
    size = sum(t * t for t in x).sqrt()
    return [t / size for t in x]


def real(x):
    """A ball as a fraction: its lower end. The radius, tested to be below 1e-30, is far smaller than every difference that matters here."""
    assert float(x.rad()) < 1e-30
    return Fr(int(((x.mid() - x.rad()) * arb(2)**200).lower().floor().unique_fmpz()), 2**200)


def waves(low, high):
    """The waves with low < |m|^2 <= high, from a cube."""
    side = math.isqrt(high)
    m = np.stack(np.meshgrid(*[np.arange(-side, side + 1)] * 3, indexing="ij"), -1).reshape(-1, 3)
    n = (m * m).sum(1)
    return m[((m - m[:, :1]) % 2 == 0).all(1) & (n > low) & (n <= high)]


GENERIC = [(.37, .21, .09), (.52, .31, .17), (.61, .43, .29)]                  # k-points of the sector x >= y >= z >= 0 with no symmetry


def curvature_of(direct, k, x):
    """The largest eigenvalue of the second derivative of P h P^T along x, = Y K Y^T with Y = (Z_0, Z_1, Z_2) and K the blocks h, 2h, h."""
    columns = [c for order in range(3) for c in direct.derivatives(unit(x), order)]
    gram = np.array([[float(t) for t in row] for row in direct.gram(columns, k)])
    h = np.array([[float(t) for t in row] for row in direct.h])
    return np.linalg.eigvals(np.kron([[0, 0, 1], [0, 2, 0], [1, 0, 0]], h) @ gram).real.max()


def cells(level):
    """The tetrahedra of the mesh with edges divided by `level`."""
    found = [tuple(tuple(Fr(x, 4) for x in corner) for corner in wedge) for wedge in sg.wedges]
    while level > 1:
        found, level = [small for cell in found for small in sg.split(cell)], level // 2
    return found


def shortfall(cell, weights, wave):
    """In units of u^2: how far the linear interpolation of |k + m|^2 on a cell lies above |k + m|^2, at one point of the cell."""
    k = [sum(w * corner[i] for w, corner in zip(weights, cell)) for i in range(3)]
    return sum(w * sum((c + m)**2 for c, m in zip(corner, wave)) for w, corner in zip(weights, cell)) - sum((c + m)**2 for c, m in zip(k, wave))


def sign(m):
    """Diamond: rho_m / rho_rep for the representative of the star. Both cos(pi s/4) and +-sin(pi s/4) get the same sign (SPEC.md, D1)."""
    def wave(s):
        return [(1, 1, 0, -1, -1, -1, 0, 1)[s % 8], (0, 1, 1, 1, 0, -1, -1, -1)[s % 8]]
    (c, s), (c0, s0) = wave(sum(m)), wave(sum(map(abs, m)))
    return c * c0 if c0 else s * s0 * math.prod(-1 if x < 0 else 1 for x in m)


def potential_loss(direct, M, far=1400):
    """|W(x)| at an atom for W = w - v, w a potential of the class (W) of SPEC.md: a lower value of ||w - v||, the largest |W(x)|.
    w is the exact potential of the density, moved by 2^-56 against v where that is allowed, and the sum over G stops at |m|^2 = far.
    Returns three parts: the differences w - v for |m|^2 <= nq, the values of v there that the program leaves out, and the part beyond nq."""
    used = {tuple(m): Fr(float(v)) for m, v in zip(M.vm.tolist(), M.vv.tolist())}
    phase = [Fr(1)] * 8 if direct.argon else [Fr(0) if s % 4 == 2 else real((arb.pi() * s / 4).cos()) for s in range(8)]
    shells, inside, left_out, beyond = {}, Fr(0), Fr(0), Fr(0)
    for m in map(tuple, waves(0, far).tolist()):
        n, s = sum(x * x for x in m), sum(m) % 8
        if n not in shells:
            shells[n] = real(direct.potential(n)), real(8 * arb.pi() / (direct.omega * direct.u**2 * n))
        atom, hartree = shells[n]
        exact = atom * (1 if direct.argon else 2 * phase[s])
        if n > M.trial.nq:
            beyond -= exact * phase[s]
            continue
        rep = tuple(sorted(map(abs, m), reverse=True))
        exact += hartree * Fr(int(M.trial.s.get(rep, 0)) * (1 if direct.argon else sign(m)), 2**56)
        given = used.get(m, Fr(M.v.get(rep, 0) * (1 if direct.argon else sign(m)), 2**56))
        inside += (given - exact) * phase[s] + abs(phase[s]) / 2**56
        if m not in used:
            left_out -= given * phase[s]
    return abs(inside), abs(left_out), abs(beyond)


def taylor_difference(direct, run, k, far=200):
    """||P h P^T - Q h Q^T|| on the waves with |m|^2 <= far, P from the formulas and Q the polynomial that the program uses."""
    p, powers = run.out["poly"]
    some = (run.m * run.m).sum(1) <= far
    h = np.array([[float(t) for t in row] for row in direct.h])
    value = np.prod((np.array(k) - [.5, .25, 0])**powers, axis=1)
    Q = np.einsum("gjc,j->gc", p.x[some].reshape(some.sum(), len(powers), len(h)), value)
    P = direct.rows(run.m[some], k)
    D = P - Q                                                                # P h P^T - Q h Q^T = D h P^T + Q h D^T, of low rank
    left, right = (np.linalg.qr(np.hstack(x), "r") for x in ((D @ h, Q @ h), (P, D)))
    return np.linalg.norm(left @ right.T, 2)


def outer_part(direct, run, k, c, far=1400):
    """The two parts of D^(-1/2) H R c on the waves outside the basis: v R c by a plain double sum, and P h P^T R c, as two vectors."""
    R, m = run.args["cyclic"][1].x @ c, run.m
    vm, vv = run.M.vm, run.M.vv
    side = 2 * (np.abs(m).max() + np.abs(vm).max()) + 1

    def place(x):                                                            # linear: the place of m + g is the sum of two places
        return (x[:, 0] * side + x[:, 1]) * side + x[:, 2]
    total, start, middle = np.zeros(side**3), place(m), place(np.array([[side // 2] * 3]))
    for g, v in zip(place(vm) + middle, vv):                                 # the waves m + g are different for different m
        total[start + g] += v * R
    out = waves(int((m * m).sum(1).max()), far)
    h, d = np.array([[float(t) for t in row] for row in direct.h]), run.args["Reduction"][4]
    weight = (1 + d * (out * out).sum(1))**-.5
    inside = np.abs(out).max(1) <= side // 2
    first = np.zeros(len(out))
    first[inside] = total[place(out[inside]) + middle]
    return weight * first, weight * (direct.rows(out, k) @ (h @ (direct.rows(m, k).T @ R)))


def root_of(h):
    """C with C C^T = h (Cholesky)."""
    n = len(h)
    c = [[arb(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            x = arb(h[i][j]) - sum((c[i][t] * c[j][t] for t in range(j)), arb(0))
            c[i][j] = x.sqrt() if i == j else x / c[j][j]
    return arb_mat(c)


def largest_eigenvalue(a):
    """A quotient x^T A x / x^T x in balls, x the eigenvector in floats. It is never above the largest eigenvalue, and below it by the square of the
    error of x, about 1e-32. (The eigenvalue routine of arb is not used: for argon at k = 0 along (1, 1, 1) two eigenvalues are equal by
    symmetry, and it gave balls of radius 0.03, although the entries of the matrix have radius 2e-74.)"""
    n = a.nrows()
    x = np.linalg.eigh(np.array([[float(a[i, j]) for j in range(n)] for i in range(n)]))[1][:, -1]
    x = arb_mat([[arb(float(t))] for t in x])
    return (x.transpose() * a * x)[0, 0] / (x.transpose() * x)[0, 0]


# --- the file and the honest runs -----------------------------------------------------------------------------------------------------------

def test_the_file_is_the_clean_room_original():
    manifest = (HERE / "second_gap.py.clean.json").read_text()
    json.loads(manifest)
    assert hashlib.sha256((HERE / "second_gap.py").read_bytes()).hexdigest() in manifest


def test_honest_run(run):
    """Both claims are proved, also when the large steps are taken from the record. Without this the tests below would show nothing."""
    assert run.verdict == "PROVED" and run.again() == "PROVED"


# --- each term against the quantity it bounds -----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [0, 1, 2])
def test_moments(run, direct, order):
    """moments(j) >= |Z_j h^(1/2)|^2, Z_j the j-th derivative of P along a unit vector, at 15 k and 15 directions. All three make C2; the Taylor
    error uses j = 0 and j = 7. The bound for argon is sharp: it is above the largest direct value by only 9e-20 for j = 1 and 5e-20 for j = 2.
    So the derivatives are exact here, and the numbers are balls of 256 bits. Finite differences are not good enough."""
    c, (ks, directions) = root_of(direct.h), points()
    best = 0
    for k, x in itertools.product(ks, directions if order else directions[:1]):
        gram = arb_mat(direct.gram(direct.derivatives(unit(x), order), k))
        best = max(best, real(largest_eigenvalue(c.transpose() * gram * c)))
    bound = sg.moments(run.M, order)
    print(run.name, order, float(best), float(bound), "bound - value", float(bound - best))
    refuses_damage(bound, best)


def test_curvature(run, direct):
    """C2 >= the norm of the second derivative of P h P^T in k, along any unit vector."""
    value = max(curvature_of(direct, k, x) for k in GENERIC for x in ((.3, .5, -.81), (1, .2, .4)))
    print(run.name, value, float(run.M.C2))
    refuses_damage(run.M.C2, value)


def test_interpolation_of_the_kinetic_energy(run, direct):
    """Lc >= the distance between |k + G|^2 and its linear interpolation on a cell, for every G. The largest distance is at the middle of the
    longest edge, 5/(16 n^2) in units of u^2, and Lc is this number rounded up. So half of Lc is refused too."""
    u2 = real(direct.u**2)
    for n in (1, 2, 4):
        middle = max(shortfall(c, (Fr(1, 2), 0, 0, Fr(1, 2)), (3, -5, 7)) for c in cells(n))
        inner = max(shortfall(c, (Fr(2, 5), Fr(1, 10), Fr(1, 7), Fr(5, 14)), (3, -5, 7)) for c in cells(n))
        assert 0 < inner < middle == Fr(5, 16 * n * n)
        refuses_damage(sg.lc(run.M, n), inner * u2)
        refuses_damage(sg.lc(run.M, n), middle * u2)
        assert not holds(sg.lc(run.M, n) / 2, middle * u2)
    print(run.name, float(middle * u2), float(sg.lc(run.M, 4)))


def test_interpolation_of_the_projectors(run, direct):
    """C2/2 Lc >= the norm of (P h P^T interpolated on a cell) - (P h P^T at the point), on the waves |m|^2 <= 200."""
    m, h, value = waves(-1, 200), np.array([[float(t) for t in row] for row in direct.h]), 0
    for cell in cells(4)[::16]:
        for weights in ((.5, 0, 0, .5), (.4, .1, .15, .35)):
            corners = np.array(cell, float)
            P = np.hstack([direct.rows(m, x) for x in (*corners, np.array(weights) @ corners)])
            value = max(value, abs(np.linalg.eigvals(np.kron(np.diag([*weights, -1]), h) @ (P.T @ P))).max())
    bound = run.M.C2 / 2 * sg.lc(run.M, 4)
    print(run.name, value, float(bound))
    refuses_damage(bound, value)


def test_loss_for_the_class_of_potentials(run, direct):
    """loss >= |w - v| for the potentials w of the class (W). Its parts are tested one by one: the rounding of v and the width of the class,
    and the ion tail. The direct values are |W| at one point, an atom, with the sum over G stopped at |m|^2 = 1400: lower values."""
    M = run.M
    inside, left_out, beyond = potential_loss(direct, M)
    rounding = M.loss - M.omitted - M.tail0
    print(run.name, *map(float, (inside, rounding, beyond, M.tail0, inside + beyond, M.loss)))
    assert left_out == 0 == M.omitted                                        # the box of the transform has all waves of these files
    refuses_damage(rounding, inside)
    refuses_damage(M.tail0, beyond)
    refuses_damage(M.loss, inside + beyond)


def test_loss_for_the_waves_outside_the_box(run, direct):
    """The same with the potential given up to |m|^2 = 1300. Now some waves do not fit the box of the transform and `omitted` is not 0."""
    M = copy.copy(run.M)
    M.trial = copy.copy(M.trial)
    M.trial.nq, M.trial.mq = 1300, list(map(tuple, waves(0, 1300).tolist()))
    M.v = {}
    for rep in {tuple(sorted(map(abs, m), reverse=True)) for m in M.trial.mq}:
        n, s = sum(x * x for x in rep), sum(rep) % 8
        value = real(direct.potential(n) * (1 if direct.argon else 2 * (arb.pi() * s / 4).cos()))
        hartree = real(8 * arb.pi() / (direct.omega * direct.u**2 * n))
        M.v[rep] = round(value * 2**56 + int(M.trial.s.get(rep, 0)) * hartree)
    with contextlib.redirect_stdout(io.StringIO()):
        sg.prepare(M)
    inside, left_out, beyond = potential_loss(direct, M)
    print(run.name, *map(float, (inside, M.loss - M.omitted - M.tail0, left_out, M.omitted, beyond, M.tail0)))
    refuses_damage(M.omitted, left_out)
    refuses_damage(M.tail0, beyond)
    refuses_damage(M.loss, inside + left_out + beyond)


def test_taylor_error_of_the_projectors(run, direct):
    """pe >= |P h P^T - Q h Q^T|, Q the Taylor polynomial that the program uses. Waves |m|^2 <= 200: a lower value. The error is largest at the
    corners of the wedges; the points here have no symmetry, and two of them are close to corners."""
    value = max(taylor_difference(direct, run, k) for k in (*GENERIC, (.05, .03, .01), (.97, .46, .02)))
    print(run.name, value, float(run.M.pe))
    refuses_damage(run.M.pe, value)


def test_projectors_outside_the_basis(run, direct):
    """outer >= the sum of |P(k)|^2 over the waves outside the basis. The sum stops at |m|^2 = 1400: a lower value."""
    m = waves(int((run.m**2).sum(1).max()), 1400)
    value = max((direct.rows(m, k)**2).sum() for k in GENERIC)
    print(run.name, value, float(run.M.outer))
    refuses_damage(run.M.outer, value)


def test_potential_outside_the_basis(run, direct):
    """out + tail |h P^T R c|^2 >= |D^(-1/2) H R c|^2 on the waves outside the basis, for two vectors c. The sum stops at |m|^2 = 1400: a lower
    value. (v R c is 0 beyond that.) The factor 2 in `out`, from 2ab <= a^2 + b^2, is needed: for one c half of the bound is too small."""
    S, k, halved = run.S, GENERIC[1], False
    h = np.array([[float(t) for t in row] for row in direct.h])
    for c in np.random.default_rng(3).normal(size=(3, S.r))[::2]:
        a, b = outer_part(direct, run, k, c)
        f = h @ (direct.rows(run.m, k).T @ (run.args["cyclic"][1].x @ c))
        out, tail = c @ S.out.x @ c + S.out.e * (c @ c), float(S.tail) * (f @ f)
        value = (a + b) @ (a + b)
        print(run.name, a @ a, out, b @ b, tail, value, (out + tail) / value)
        refuses_damage(out, a @ a)
        refuses_damage(tail, b @ b)
        refuses_damage(out + tail, value)
        assert not holds(tail, value)                                        # out = 0
        halved |= not holds((out + tail) / 2, value)
    assert halved


# --- each term enters the result ------------------------------------------------------------------------------------------------------------

def test_a_large_term_stops_the_proof(run):
    """Each term is made large, one at a time. The claim must not be proved any more, and the reason is the mesh: no cell passes."""
    V, out = run.out["cyclic"]
    honest = sg.prepare

    def more_loss(M):
        honest(M)
        M.loss += 1

    large = {"C2": {"curvature": lambda M: Fr(10**7)}, "Lc": {"lc": lambda M, n: Fr(1)}, "loss": {"prepare": more_loss},
             "pe": {"polynomial_error": lambda M, degree: Fr(1)}, "outer": {"outside": lambda M, n: Fr(10**9)},
             "out": {"cyclic": lambda *args: (V, out.scale(10**6))}}
    kept = {"Reduction": run.reduction}
    assert run.again(**kept) == "PROVED"
    said = {term: run.again(**(replaced if term in ("outer", "out") else replaced | kept)) for term, replaced in large.items()}
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(sg.Model, "tail", lambda M: Fr(1))
        said["tail"] = run.again(**kept)
    assert said == dict.fromkeys(said, "UNKNOWN: mesh limit")


# --- the comparison inequality of `complement` ----------------------------------------------------------------------------------------------

def local_block(run, k, Z):
    """B = D^(-1/2) (|k + G|^2 + v - cap - a D) D^(-1/2) on the block of `complement`, in floats, at one point k; and D^(1/2) Z there. The claim of
    `complement` is that B >= 0 on the vectors orthogonal to D^(1/2) Z, for all k of the wedges."""
    M, m, _, Dm, _, cap, a = run.args["complement"]
    size = np.flatnonzero(np.abs(Z).max(1)).max() + 1                        # Z is 0 outside the block
    m, root = m[:size], np.sqrt(Dm[:size])
    side = 2 * (2 * np.abs(m).max() + np.abs(M.vm).max()) + 1

    def place(x):
        return (x[..., 0] * side + x[..., 1]) * side + x[..., 2]
    v = np.zeros(side**3)
    v[place(M.vm + side // 2)] = M.vv
    B = v[place(m[:, None] - m[None] + side // 2)]
    B[np.diag_indices(size)] += float(DIRECT[run.name].u)**2 * ((m + np.array(k))**2).sum(1) - float(cap) - float(a) * Dm[:size]
    return B / root[:, None] / root, root[:, None] * Z[:size]


@pytest.mark.parametrize("lost", [0, 3])
def test_complement_refuses_a_false_inequality(run, lost):
    """One column is taken out of Z: the eigenvector number `lost` is never proposed. Then the inequality is false. A float shows it: the column
    that was lost is orthogonal to the others, and its Rayleigh quotient is negative at a real k. `complement` must refuse. Without its
    positivity test it accepts: no other line of it notices."""
    Z = run.out["complement"]
    B, Y = local_block(run, GENERIC[0], Z)
    others = np.delete(Y, lost, axis=1)
    x = Y[:, lost] - others @ np.linalg.lstsq(others, Y[:, lost], rcond=None)[0]
    assert np.abs(others.T @ x).max() < 1e-12
    quotient = x @ B @ x / (x @ x)
    print(run.name, lost, "columns", Z.shape[1], "quotient", quotient)
    assert quotient < -.2                                                    # floats: the rounding is near 1e-13
    eigh = np.linalg.eigh

    def forgets(A):
        q, vectors = eigh(A)
        assert q[lost] < 0
        q[lost] = 1
        return q, vectors

    with pytest.MonkeyPatch.context() as patch, contextlib.redirect_stdout(io.StringIO()):
        patch.setattr(np.linalg, "eigh", forgets)
        with pytest.raises(ValueError, match="complement inequality"):
            sg.complement(*run.args["complement"])
        patch.setattr(sg, "pd", lambda A: True)
        accepted = sg.complement(*run.args["complement"])
    assert accepted.shape[1] == Z.shape[1] - 1
    assert np.array_equal(accepted, np.delete(Z, lost, axis=1))


def test_complement_honest_input(run):
    """With all columns the inequality is true in floats at the same k: the lowest eigenvalue of B + 1000 Y Y^T is positive. So the refusals above
    come from the lost column."""
    B, Y = local_block(run, GENERIC[0], run.out["complement"])
    lowest = np.linalg.eigvalsh(B + 1000 * Y @ Y.T)[0]
    print(run.name, lowest)
    assert lowest > .1


# --- the norm of the projector columns of our own programs (not of second_gap.py) -----------------------------------------------------------

# A projector is a normalized function in space, so the sum of |P_i(k)_G|^2 over ALL G is 1 plus image terms, at every k (SPEC.md, 4.12). What
# the finite sums of these tests may differ from 1:
#   argon    1e-12: images below 3e-20 (gap_model.gram_of_all_rows), waves left out about 1e-14, and floats.
#   diamond  1.2e-7: the proved bound of the images in diamond_model.gram_of_all_rows is 1.16e-7. They are really 3.4e-10.
# The second comparison needs no such number for the images: `Direct.overlap` sums over all G and has them. There 1e-12 is for the waves left
# out and the floats, for both crystals. Without Omega^(-1/2) the norms are Omega = 253 (argon) and 76.6 (diamond).
ALLOWED = {"argon-a": 1e-12, "diamond-a": 1.2e-7}
CUT = 32**2                                                                  # |m|^2 of the waves of `rows`


def our_columns(name, k=None):
    """(waves, P) from the gap half of our programs at k, or from the energy half: the constant term of the Taylor table, which is P(centre)."""
    with ctx.workprec(128):
        if k is not None:
            m = waves(-1, CUT)
            rows = (gap_model if name == "argon-a" else diamond_model).rows(m, k)
            return m, np.array([[float(x) for x in row] for row in rows])
        if name == "argon-a":
            with ARGON:
                table = taylor.table(argon_energy.AR, 0, 20)                 # |G| <= 20 is |m| <= 31.9
        else:
            with DIAMOND:
                table = columns.table(columns.CRYSTAL, 0, 30)                # |m| <= 32.2
    return table.g @ taylor.RECIPROCAL, np.ldexp(table.q[:, table.alpha.index((0, 0, 0))].astype(float), -taylor.Q_BITS).T


def halves(name):
    """{name of the half: (k, waves, P)}."""
    off = (Fr(1, 7), Fr(1, 5), Fr(-1, 3))                                    # no symmetry
    return {"gap": (off, *our_columns(name, off)), "gap, centre": (taylor.CENTRE, *our_columns(name, taylor.CENTRE)),
            "energy": (taylor.CENTRE, *our_columns(name))}


def norms_are_one(name, P):
    return np.abs((P * P).sum(0) - 1).max() <= ALLOWED[name]


def halves_agree(found):
    """The two halves have the same columns at the centre, on the waves that both have."""
    (_, m, P), (_, n, Q) = found["gap, centre"], found["energy"]
    other = {tuple(x): row for x, row in zip(n.tolist(), Q)}
    both = [(row, other[tuple(x)]) for x, row in zip(m.tolist(), P) if tuple(x) in other]
    assert len(both) > 10000
    return max(np.abs(a - b).max() for a, b in both) < 1e-13


@pytest.mark.parametrize("name", NAMES)
def test_our_projector_columns_have_norm_one(name):
    found = halves(name)
    assert halves_agree(found)
    for half, (k, _, P) in found.items():
        gram = P.T @ P
        print(name, half, len(P), np.diag(gram) - 1)
        assert norms_are_one(name, P)
        with ctx.workprec(BITS):
            direct = DIRECT[name]
            exact = np.array([[float(x) for x in row] for row in direct.gram(direct.derivatives(unit((1, 0, 0)), 0), k)])
        assert np.abs(gram - exact).max() < 1e-12
    if name == "argon-a":
        assert abs(gram[0, 1] - .6**.5) < 1e-12                              # the overlap of the two s functions


@pytest.mark.parametrize("name", NAMES)
def test_a_lost_volume_factor_is_noticed(name, monkeypatch):
    """Omega^(-1/2) is dropped in both halves at once. They still agree with each other, so comparing them shows nothing. The norm shows it."""
    one = arb(1)
    if name == "argon-a":
        omega = argon_energy.AR.omega
        monkeypatch.setattr(gap_model.bounds, "omega", lambda: one)
        monkeypatch.setattr(taylor, "ball", lambda x, ball=taylor.ball: one if x == omega else ball(x))
    else:
        omega = columns.CRYSTAL.omega
        monkeypatch.setattr(diamond_model, "omega", lambda: one)
        monkeypatch.setattr(columns, "ball", lambda x, ball=columns.ball: one if x == omega else ball(x))
    found = halves(name)
    assert halves_agree(found)
    for half, (_, _, P) in found.items():
        print(name, half, (P * P).sum(0))
        assert not norms_are_one(name, P)
        assert np.allclose((P * P).sum(0), float(DIRECT[name].omega), rtol=1e-6)
