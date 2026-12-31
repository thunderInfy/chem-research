"""The checker of a proven energy interval for H2 at R = 7/5, src/chemcert/twoel/h2_check.py.

Every CHECK takes the checker as an argument, so that the same checks also run on copies with a seeded error; test_seeded_error
says which of them notice it. The checks run at 104 bits and a low tolerance; the program itself runs in test_certificate.
Literature: E(R = 1.4) = -1.174475714220(1), Sims and Hagstrom, J. Chem. Phys. 124, 094101 (2006); the electronic levels
-1.28426924 and -0.61207998 of H2+ from our own float calculation h2plus.py."""
import ast
import importlib.util
import json
import re
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import acb, arb, ctx, fmpq, fmpq_poly

from chemcert import source
from chemcert.twoel import h2_check, h2plus_check as h2plus

DIR = Path(__file__).resolve().parents[1] / "src" / "chemcert" / "twoel"
EXPERIMENTS = DIR.parents[2] / "experiments" / "twoel"
SOURCE = (DIR / "h2_check.py").read_text()
CERTIFICATE = DIR / "certificates" / "h2-R1.4.json"
LITERATURE = Fraction("-1.174475714220")
sys.path.insert(0, str(EXPERIMENTS))
try:
    import h2
    import h2_find
finally:
    sys.path.remove(str(EXPERIMENTS))


def load(source, name="h2_check_copy"):
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader(name, None))
    exec(compile(source, name, "exec"), module.__dict__)
    module.PREC, module.TOLERANCE, module.LOW, module.HIGH = 104, 34, 34, 4                     # faster, still a proof
    module.h2plus = SimpleNamespace(read=h2plus.read, shifts=h2plus.shifts,
                                    enclose=lambda p, a, R, parity: level(tuple(p.items()), a, R, parity))
    if last_integral(source) == last_integral(SOURCE):
        def enclose(table, B, low=None, high=None, compute=module.enclose):
            key = B, low, high, tuple((k, tuple(p.coeffs())) for k, p in table.items())
            if key not in INTEGRALS:
                INTEGRALS[key] = compute(table, B, low, high)
            return INTEGRALS[key]
        module.enclose = enclose
    return module


INTEGRALS = {}                                # shared by all copies whose section on the last integral is not changed


def last_integral(source):
    return source[source.index("# ---- the last integral"):source.index("# ---- the bounds")]


@lru_cache(None)
def level(p, a, R, parity):
    """h2plus_check.enclose, which has its own tests, runs once for all copies."""
    return h2plus.enclose(dict(p), a, R, parity)


checker = load(SOURCE)
SMALL = {(0, 0, 0, 0, 0): 100, (0, 0, 0, 0, 1): 35, (0, 0, 1, 1, 0): -30, (0, 0, 2, 0, 0): 20}
H_ = fmpq(7, 10)


@pytest.fixture(autouse=True)
def precision():
    before = ctx.prec
    ctx.prec = 128
    yield
    ctx.prec = before


def close(got, want, rel):
    return abs(float(got) - want) <= rel * abs(want)


def small(terms=SMALL, exponent="1", **changes):
    value = {"format": "h2-1", "R": "7/5", "exponent": exponent, "denominator": 100, "h2plus": json.loads((DIR / "certificates" / "h2plus-R1.4.json").read_text()),
             "terms": [[*k, c] for k, c in terms.items()] if type(terms) is dict else terms}
    return {**value, **changes}


def report_of(m, value):
    """(exit code, text) for a certificate given as a value or as text."""
    with tempfile.NamedTemporaryFile("w") as file:
        file.write(value if type(value) is str else json.dumps(value))
        file.flush()
        return m.report([file.name])


@lru_cache(None)
def small_report(m):
    return report_of(m, small())


def parse(text):
    """The interval, (e0, rho), and [below, above] of the norm/(4 pi^2 h^6), the norm, E, tau."""
    rows = [re.findall(r"-?\d+\.\d+", line) for line in text.splitlines()]
    return rows[1], rows[2], rows[3:7]


# ---- references that use nothing of the checker but its polynomial ring ----

@lru_cache(None)
def points(log2n=17, seed=7):
    """x1, y1, x2, y2, w1 w2 exp(i phi) and rho from Cartesian coordinates, and weights for dx1 dy1 dx2 dy2, averaged over phi."""
    r1, r2, w = h2.sample(log2n, seed)
    coords = []
    for r in (r1, r2):
        ra, rb = (np.linalg.norm(r - A, axis=1) for A in h2.NUCLEI)
        coords += [(ra + rb) / h2.R, (ra - rb) / h2.R]
    turn = (r1[:, 0] + 1j * r1[:, 1]) * (r2[:, 0] - 1j * r2[:, 1]) / 0.7**2
    x1, y1, x2, y2 = coords
    return coords, turn, np.linalg.norm(r1 - r2, axis=1) / 0.7, w / (4 * np.pi**2 * 0.7**6 * (x1**2 - y1**2) * (x2**2 - y2**2))


@lru_cache(None)
def sampled(seed=11):
    """J, E, tau of SMALL."""
    r1, r2, w = h2.sample(17, seed)
    f, hf, r12 = h2.evaluate(r1, r2, 1.0, list(SMALL), [c / 100 for c in SMALL.values()])
    f, hf = f[0], hf[0]
    norm = (w * f * f).sum()
    energy = (w * f * hf).sum() / norm
    return norm / (4 * np.pi**2 * 0.7**6), energy, (w * r12 * (hf - energy * f)**2).sum() / norm


def number(p, *at):
    return sum(float(arb(c)) * np.prod([x**int(k) for x, k in zip(at, powers)], axis=0) for powers, c in p.to_dict().items())


@lru_cache(None)
def plane(points_x=160, points_s=100):
    """x, y and weights for the integral over x > 1, |y| < 1 of f(x, y)/(x^2 - y^2): y = x tanh(s), so dy/(x^2 - y^2) = ds/x, and
    x - 1 = exp(v - exp(-v)), trapezoidal rule."""
    v = np.linspace(-3.5, 4.2, points_x)
    t = np.exp(v - np.exp(-v))
    s, ws = np.polynomial.legendre.leggauss(points_s)
    half = np.log1p(2 / t) / 2
    x = 1 + t[:, None]
    return x, x * np.tanh(half[:, None] * s), (v[1] - v[0]) * (t * (1 + np.exp(-v)) * half)[:, None] * ws / x


# ---- the checks ----

def hamiltonian_at_points(m):
    """H u, and the same with the mixed terms of r12, against the Cartesian gradients of h2.py."""
    (x1, y1, x2, y2), _, rho, _ = points()
    at = [c[:200] for c in (x1, y1, x2, y2)]
    r1, r2, _ = h2.sample(17, 7)
    terms = {**SMALL, (0, 0, 0, 0, 2): -2, (2, 1, 1, 0, 3): 7, (1, 0, 2, 1, 1): 5}                                    # any parity
    U = m.trial({k: fmpq(c, 100) for k, c in terms.items()}, H_)
    P = m.hamiltonian(U, fmpq(1), H_)
    f, hf, _ = h2.evaluate(r1[:200], r2[:200], 1.0, list(terms), [c / 100 for c in terms.values()])
    decay, rho = np.exp(-at[0] - at[2]), rho[:200]
    got_f, one, two = (decay * sum(number(p, *at) * rho**q for q, p in F.items()) for F in (U, P, m.swap(P)))
    got = one / (at[0]**2 - at[1]**2) + two / (at[2]**2 - at[3]**2)
    size = np.abs(f[0]) * (1 + 1 / (at[0]**2 - at[1]**2) + 1 / (at[2]**2 - at[3]**2) + 1 / rho) + np.abs(hf[0])
    return bool(np.all(np.abs(got_f - f[0]) <= 1e-9 * (np.abs(f[0]) + decay)) and np.all(np.abs(got - hf[0]) <= 1e-7 * (size + decay)))


def cosine(m, k):
    """w^k cos(k phi) as {q: polynomial}, from 2 w cos(phi) = S - rho^2; S and V written out here."""
    x1, y1, x2, y2 = m.RING.gens()
    s, v = x1**2 + y1**2 + x2**2 + y2**2 - 2 - 2 * x1 * y1 * x2 * y2, (x1**2 - 1) * (1 - y1**2) * (x2**2 - 1) * (1 - y2**2)
    old, new = {0: m.RING.constant(1)}, {0: s / 2, 2: m.RING.constant(-1) / 2}
    for _ in range(k):
        step = m.times({0: s, 2: m.RING.constant(-1)}, new)
        for q, p in old.items():
            m.put(step, q, -v * p)
        old, new = new, step
    return old


def poisson(m, over_D1):
    """Exact answers for m = 0 to 3, by Poisson's equation: for psi = w1^m cos(m phi) exp(-B x) c(x, y), the integral of
    (Laplace psi)(r) /|r - r'| is -4 pi psi(r'). No series and no integral formula of the checker enters."""
    x1, y1, x2, y2 = m.RING.gens()
    source, (x, y) = {}, ((x2, y2) if over_D1 else (x1, y1))
    other = (x1, y1) if over_D1 else (x2, y2)
    names = ("x2", "y2") if over_D1 else ("x1", "y1")
    X, Y, weight = plane()
    want = 0
    for k, (c, g) in enumerate((((2, 1), (1, 1)), ((1, 0), (0, 2)), ((1, 1), (2, 1)), ((0, 0), (1, 0)))):
        both = X**(c[0] + g[0]) * Y**(c[1] + g[1])
        c, g = x**c[0] * y**c[1], other[0]**g[0] * other[1]**g[1]
        dx = c.derivative(names[0]) - 2 * c                                                      # B = 2
        ddx = dx.derivative(names[0]) - 2 * dx
        dy = c.derivative(names[1])
        j = (x**2 - 1) * ddx + 2 * (k + 1) * x * dx + (1 - y**2) * dy.derivative(names[1]) - 2 * (k + 1) * y * dy
        for q, p in cosine(m, k).items():
            m.put(source, q - 1, p * j * g * (1 if over_D1 else x2**2 - y2**2))
        volume = 1 if over_D1 else (X**2 - Y**2)**2
        want -= 2 * (weight * both * ((X**2 - 1) * (1 - Y**2))**k * volume * np.exp(-4 * (X - 1))).sum()
    return close(m.enclose(m.reduce([(source, over_D1)], fmpq(2)), fmpq(2)), want, 1e-9)


def poisson_plain(m):
    return poisson(m, False)


def poisson_over_D1(m):
    return poisson(m, True)


SAMPLING = 8e-3, 2e-3, 1e-2                   # tolerances for J, E, tau: more than four standard errors, see test_spread


def sampling(m):
    """The printed norm, E and tau of four functions. Spread of one sample, measured with 12 seeds: 0.17%, 0.04%, 0.14%."""
    code, text = small_report(m)
    if code:
        return False
    norm, _, E, tau = parse(text)[2]
    return all(close(Fraction(got[0]), want, rel) for got, want, rel in zip((norm, E, tau), sampled(), SAMPLING))


def no_repulsion(m):
    """Without 1/r12 the product of two H2+ functions has the energy 2 e + 1/R and the variance 2 v. e is exact from h2plus_check.py;
    v, with a denominator, from the residual there and the quadrature of `plane`."""
    p, a, R = {(0, 0): Fraction(1), (1, 0): Fraction(1, 5), (0, 2): Fraction(1, 3)}, Fraction(1), Fraction(7, 5)
    hp, dp = h2plus.apply_h(p, a, R), h2plus.mul(h2plus.D, p)
    norm = h2plus.integral(h2plus.mul(p, dp), a)
    e = h2plus.integral(h2plus.mul(p, hp), a) / norm
    residual = h2plus.add(hp, h2plus.times(-e, dp))
    X, Y, weight = plane()
    v = (weight * np.exp(-2 * (X - 1)) * sum(float(c) * (X - 1)**i * Y**j for (i, j), c in residual.items())**2).sum() / 2 / float(norm)      # h2plus.integral: y > 0
    x1, y1, x2, y2 = m.RING.gens()
    U = {0: (1 + (x1 - 1) / 5 + y1**2 / 3) * (1 + (x2 - 1) / 5 + y2**2 / 3)}
    P = m.hamiltonian(U, fmpq(1), H_, repulsion=0)
    I = m.integrands(U, P)
    J, energy, square = (m.enclose(m.reduce(parts, fmpq(2)), fmpq(2)) for parts in
                         (I["uu"], I["uHu"], [(m.scaled(F, 1, -1), over) for F, over in I["r HuHu"]]))
    energy = energy / J
    return energy.overlaps(arb(m.exact(2 * e + 1 / R))) and close(square / J - energy**2, 2 * v, 1e-9)


def identities(m):
    """Exact: exchange of the electrons; D1/D1 = 1; P -> P + D1 K with K odd under exchange leaves H u unchanged."""
    def value(*parts):
        return m.enclose(m.reduce(parts, fmpq(2)), fmpq(2))
    x1, y1, x2, y2 = m.RING.gens()
    F = {-1: x1**2 * y1 * x2 * y2**3 + y1**2 * x2, 0: x1 * y2**2, 3: x2**2 * y2 * y1}
    U = m.trial({(0, 0, 0, 0, 0): fmpq(1), (0, 0, 0, 0, 1): fmpq(1, 2)}, H_)
    P = m.hamiltonian(U, fmpq(1), H_)
    shifted = dict(P)
    m.put(shifted, 0, m.D1 * (x1 - x2))
    plain = value((F, False))
    pairs = [(plain, value((m.swap(F), False))), (plain, value((m.scaled(F, m.D1), True))),
             (value(*m.integrands(U, P)["r HuHu"]), value(*m.integrands(U, shifted)["r HuHu"]))]
    return all(a.overlaps(b) and float(a.rad()) < 1e-8 * abs(float(a)) for a, b in pairs)


def end_bounds(m):
    """With the quadrature stopped early at both ends the ball must still contain the integral."""
    zero = fmpq_poly([0])
    for key, p in (((0, "one"), [1, 2]), ((1, "near"), [1, 1])):
        table = {(i, name): zero for i in (0, 1) for name in m.FUNCTIONS}
        table[key] = fmpq_poly(p)
        exact = m.enclose(table, fmpq(2))
        if not all(m.enclose(table, fmpq(2), low, high).contains(exact) for low, high in ((3, 4), (60, 1))):
            return False
    return True


def bound_is_sharp(m):
    """Two levels, l and rho, and a weight equal to 1/(H - e0): then the bound equals l. If E is outside (e0, rho): no bound."""
    for e0, l, rho, c2 in ((-1.85, -1.17, -1.07, 0.999), (-3.0, -1.0, 2.0, 0.7)):
        E = c2 * l + (1 - c2) * rho
        tau = c2 * (l - E)**2 / (l - e0) + (1 - c2) * (rho - E)**2 / (rho - e0)
        lower = m.weighted_bound(arb(E), arb(tau), *(m.exact(Fraction(z)) for z in (e0, rho)))
        if lower is None or not close(lower, l, 1e-12):
            return False
    return all(m.weighted_bound(arb(E), arb(1), fmpq(-2), fmpq(-1)) is None for E in ("-0.5", "-2.5", "-1 +/- 0.01", "-2 +/- 0.01"))


def report_of_a_small_vector(m):
    """The printed bound is the formula applied to the printed numbers, e0 and rho are not above the levels in the literature, and the
    interval contains the energy in the literature."""
    code, text = small_report(m)
    if code:
        return False
    (lower, upper), (e0, rho), (_, _, E, tau) = parse(text)
    e0, rho, E, tau = Fraction(e0), Fraction(rho), Fraction(E[0]), Fraction(tau[1])
    a, nu = E - e0, rho - e0
    want = e0 + a**2 * (nu - a) / (a * (nu - a) + nu * tau)
    return Fraction(lower) <= LITERATURE <= Fraction(upper) and abs(Fraction(lower) - want) < Fraction(3, 10**9) and \
        e0 <= 2 * Fraction("-1.28426924") + Fraction(5, 7) and rho <= 2 * Fraction("-0.61207997") + Fraction(5, 7) and \
        rho <= Fraction("-1.78426924") + Fraction(5, 7)


CHECKS = (hamiltonian_at_points, poisson_plain, poisson_over_D1, sampling, no_repulsion, identities, end_bounds, bound_is_sharp,
          report_of_a_small_vector)


@pytest.mark.parametrize("check", CHECKS, ids=lambda check: check.__name__)
def test_checker(check):
    assert check(checker)


SEEDED = {                                    # old text, wrong text, the checks that notice it
    "kappa without its sign": ("return (-1)**m * (2 * n + 1)", "return (2 * n + 1)", {poisson_plain, poisson_over_D1, sampling}),
    "kappa without the square": ("factorial(n + m))**2", "factorial(n + m))", {poisson_plain, poisson_over_D1, sampling}),
    "m = 1 missing": ("        for m, H in modes(F, -1).items():", "        for m, H in [z for z in modes(F, -1).items() if z[0] != 1]:", {poisson_plain, poisson_over_D1, sampling}),
    "m = 3 missing": ("        for m, H in modes(F, -1).items():", "        for m, H in [z for z in modes(F, -1).items() if z[0] != 3]:", {poisson_plain, poisson_over_D1}),
    "series one n short": ("H.degrees()[3] + 1)", "H.degrees()[3])", {poisson_over_D1}),
    "far term of (*) dropped": ('"far": minus * p / 2', '"far": 0 * p', {poisson_plain, identities}),
    "end bounds not added": ("sum((arb(0, end.upper()) for end in ends(size, B, low, high)), arb(0))", "0", {end_bounds}),
    "tau without r12": ("(scaled(times(P, P), 2 * D2, 1), True), (scaled(times(P, swap(P)), 2, 1), False)",
                        "(scaled(times(P, P), 2 * D2), True), (scaled(times(P, swap(P)), 2), False)", {sampling, no_repulsion, identities, report_of_a_small_vector}),
    "1/R missing": ("put(P, p, D1 * g / (4 * h))", "put(P, p, 0 * g)", {hamiltonian_at_points, sampling, no_repulsion, report_of_a_small_vector}),
    "no mixed term of r12": ("-(p * mixed + p", "-(0 * mixed + p", {hamiltonian_at_points, sampling, report_of_a_small_vector}),
    "rho too high": ("    if e0 is None", "    rho = rho + Fraction(1, 10**4)\n    if e0 is None", {report_of_a_small_vector}),
    "e0 too high": ("    if e0 is None", "    e0 = e0 + Fraction(1, 10**4)\n    if e0 is None", {report_of_a_small_vector}),
    "no upper limit for E": ("a > 0 and a < nu", "a > 0", {bound_is_sharp}),
}


@pytest.mark.parametrize("name", SEEDED)
def test_seeded_error(name):
    old, new, noticed_by = SEEDED[name]
    assert SOURCE.count(old) == 1
    module = load(SOURCE.replace(old, new))

    def passes(check):
        try:
            return check(module)
        except ArithmeticError:                                                                  # no number: noticed
            return False
    assert {check for check in CHECKS if not passes(check)} == noticed_by


def test_spread():
    """The tolerances of `sampling` against the spread of six seeds: at least four standard deviations of one run."""
    runs = np.array([sampled(seed) for seed in range(20, 26)])
    assert np.all(4 * runs.std(axis=0, ddof=1) < np.array(SAMPLING) * abs(runs.mean(axis=0)))


def test_one_function_in_closed_form():
    """u = r12 exp(-xi1 - xi2): the norm is (38857/2250) exp(-4) in units of 4 pi^2 h^6, by hand."""
    U = checker.trial({(0, 0, 0, 0, 1): fmpq(1, 2)}, H_)
    J, _, _ = checker.energy_and_tau(U, checker.hamiltonian(U, fmpq(1), H_), fmpq(1), H_)
    assert J.overlaps(arb(fmpq(38857, 2250)) * arb(-4).exp()) and float(J.rad()) < 1e-9


# ---- the program and its output ----

def test_certificate():
    """The program itself, with its own precision, on the certificate of 78 functions."""
    done = subprocess.run([sys.executable, str(DIR / "h2_check.py"), str(CERTIFICATE)], capture_output=True, text=True)
    assert done.returncode == 0 and done.stderr == ""
    (lower, upper), (e0, rho), (_, _, E, tau) = parse(done.stdout)
    assert (lower, upper) == ("-1.174714099", "-1.174473699")
    assert Fraction(lower) < LITERATURE < Fraction(upper)
    assert Fraction(E[0]) <= Fraction("-1.17447369962192165087455") <= Fraction(E[1])            # h2_neumann.py, same formulas
    assert Fraction(tau[0]) <= Fraction("0.00003204027171516605148") <= Fraction(tau[1])
    assert (e0, rho) == ("-1.8542527705", "-1.0699835281")


def test_certificate_of_the_headline():
    """The same for the certificate of 138 functions. E, tau and the bound from experiments/h2_vectors_blind/reading.md, where a language model
    computed them from the vector with its own programs."""
    done = subprocess.run([sys.executable, str(DIR / "h2_check.py"), str(DIR / "certificates" / "h2-depth-R1.4.json")], capture_output=True, text=True)
    assert done.returncode == 0 and done.stderr == ""
    (lower, upper), (e0, rho), (_, norm, E, tau) = parse(done.stdout)
    assert (lower, upper) == ("-1.174517191", "-1.174475425") and "from 138 functions" in done.stdout
    assert Fraction("-1.174714099") < Fraction(lower) < LITERATURE < Fraction(upper) < Fraction("-1.174473699")
    assert Fraction(E[0]) <= Fraction("-1.174475425614180793776493890618") <= Fraction(E[1])
    assert Fraction(tau[0]) <= Fraction("0.00000556488045283067454") <= Fraction(tau[1])
    assert Fraction(norm[0]) <= Fraction("10.149036488748157954859382027932") <= Fraction(norm[1])
    assert 0 < Fraction("-1.174517190540799353") - Fraction(lower) < Fraction(1, 10**9)
    assert (e0, rho) == ("-1.8542527954", "-1.0699835406")


def nine(**changes):
    vector = json.loads((EXPERIMENTS / "vectors" / "h2-omega2.json").read_text())
    terms = {tuple(k): int(Fraction(c) * 10**12) for k, c in zip(vector["terms"], vector["coefficients"])}
    return small({**terms, **changes.pop("replaced", {})}, vector["a"], denominator=10**12, **changes)


def test_one_coefficient_changed():
    """The certificate stays valid, but the interval becomes wider: the vector was chosen for a small width, not for a small E."""
    value = nine()
    first = value["terms"][1]
    other = nine(replaced={tuple(first[:5]): first[5] * 101 // 100})
    (code, text), (code2, text2) = report_of(checker, value), report_of(checker, other)
    assert code == code2 == 0
    (lower, upper), (lower2, upper2) = ([Fraction(z) for z in parse(t)[0]] for t in (text, text2))
    assert lower < LITERATURE < upper and lower2 < LITERATURE < upper2 and upper2 - lower2 > upper - lower


def test_energy_above_rho_prints_no_interval():
    code, text = report_of(checker, small(exponent="3"))
    assert code == 1 and text.startswith("UNKNOWN") and "<=" not in text and "." not in text


def test_unknown_if_the_ion_gives_no_levels(monkeypatch):
    value = small()
    value["h2plus"]["even"] = {"exponent": "40", "terms": [[0, 0, 1]]}
    monkeypatch.setattr(checker, "h2plus", h2plus)
    code, text = report_of(checker, value)
    assert code == 1 and text.startswith("UNKNOWN") and "<=" not in text


def test_rounding():
    third = arb(-1) / 3
    assert checker.between(third, 9) == ("-0.333333334", "-0.333333333")
    low, high = map(Fraction, checker.between(arb(-3, 0.25), 9))
    assert Fraction("-3.2500001") < low <= Fraction("-3.25") and Fraction("-2.75") <= high < Fraction("-2.7499999")
    with pytest.raises(ArithmeticError):
        checker.between(arb("nan"), 9)


def test_no_floats_and_no_other_imports():
    tree = ast.parse(SOURCE)
    imported = {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)} | {
        a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert imported == {"json", "sys", "fractions", "functools", "math", "flint", "chemcert.source", "chemcert.twoel", "chemcert.twoel.h2plus_check"}
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id == "float"]
    assert len(SOURCE.splitlines()) <= 400


# ---- the interval as a value ----

def test_interval_is_the_printed_one():
    ends, lines = checker.interval(checker.read(json.dumps(small()).encode())), []
    assert checker.interval(checker.read(json.dumps(small()).encode()), lines) == ends
    code, text = small_report(checker)
    assert code == 0 and ends == tuple(map(Fraction, parse(text)[0])) and {type(x) for x in ends} == {Fraction}
    assert "\n".join(lines) in text and len(lines) == 5


def test_no_interval_if_nothing_is_proven():
    assert checker.interval(checker.read(json.dumps(small(exponent="3")).encode())) is None


def test_a_term_with_coefficient_zero_changes_no_bound():
    """Of the report only the number of functions changes."""
    (code, text), (code2, text2) = small_report(checker), report_of(checker, small({**SMALL, (2, 1, 1, 1, 3): 0}))
    assert code == code2 == 0 and "from 4 functions" in text and text2 == text.replace("from 4 functions", "from 5 functions")


# ---- refused certificates ----

def other_ion(**changes):
    return {**small()["h2plus"], **changes}


ONE = [0, 0, 0, 0, 0, 100]
MALFORMED = {
    "not JSON": "{",
    "not an object": "[]",
    "not ASCII": '{"format": "\u00e9"}',
    "nested too deeply": "[" * 100000,
    "too many bytes": json.dumps(small()) + " " * 1_000_000,
    "NaN": small(R=float("nan")),
    "key given twice": json.dumps(small())[:-1] + ', "R": "7/5"}',
    "key given twice in the H2+ part": json.dumps(small())[:-2] + ', "R": "7/5"}}',
    "unknown key": small(rho="-1"),
    "missing key": {k: v for k, v in small().items() if k != "h2plus"},
    "wrong format": small(format="h2plus-1"),
    "R a float": small(R=1.4),
    "R a decimal": small(R="1.4"),
    "R negative": small(R="-7/5"),
    "other R": small(R="3/2"),
    "other R in the H2+ part": small(h2plus=other_ion(R="3/2")),
    "H2+ part a string": small(h2plus="h2plus-R1.4.json"),
    "H2+ even level of the wrong parity": small(h2plus=other_ion(even=other_ion()["odd"])),
    "exponent a float": small(exponent=1.0),
    "exponent too small": small(exponent="33/100"),
    "denominator zero": small(denominator=0),
    "denominator negative": small(denominator=-100),
    "denominator a float": small(denominator=100.0),
    "no terms": small(terms={}),
    "too many terms": small(terms=[ONE] * 201),
    "zero vector": small({(0, 0, 0, 0, 0): 0, (0, 0, 0, 0, 1): 0}),
    "odd in total": small({(0, 0, 0, 0, 0): 1, (0, 0, 1, 0, 0): 1}),
    "electrons in the other order": small({(0, 1, 0, 0, 0): 1}),
    "power negative": small({(0, 0, 0, 0, -1): 1}),
    "power too large": small({(0, 0, 0, 0, 13): 1}),
    "power a float": small(terms=[[0, 0, 0, 0, 1.0, 1]]),
    "power true": small(terms=[[0, 0, 0, 0, True, 1]]),
    "coefficient a float": small(terms=[[0, 0, 0, 0, 0, 1.0]]),
    "coefficient a string": small(terms=[[0, 0, 0, 0, 0, "1"]]),
    "coefficient too large": small({(0, 0, 0, 0, 0): 10**81}),
    "term too short": small(terms=[[0, 0, 0, 0, 1]]),
    "powers given twice": small(terms=[ONE, ONE]),
}


@pytest.mark.parametrize("name", MALFORMED)
def test_malformed_certificate_is_refused(name):
    code, text = report_of(checker, MALFORMED[name])
    assert code == 2 and text.startswith("REFUSED: ")


def test_missing_file_and_wrong_usage(capsys):
    assert checker.main(["/nonexistent/none.json"]) == 2
    assert checker.main([]) == 2 and checker.main(["a", "--repulsion=0"]) == 2


# ---- a weaker repulsion s/r12, format h2-2 ----

def weak(s, **changes):
    return small(format="h2-2", s=s, **changes)


def test_full_repulsion_in_the_format_with_s():
    """The certificate of 78 functions with s = 1, at the precision of the program."""
    value = json.loads(CERTIFICATE.read_text())
    assert h2_check.interval(h2_check.read(json.dumps({**value, "format": "h2-2", "s": "1"}).encode())) == (
        Fraction("-1.174714099"), Fraction("-1.174473699"))


def weak_bound(m):
    """The printed bound is P5 applied to the printed numbers, E_s is far below E, and no upper bound is printed or returned."""
    code, text = report_of(m, weak("1/2"))
    lines = text.splitlines()
    if code or not lines[2].startswith("  no upper bound"):
        return False
    (e0, rho), E, tau = ([Fraction(x) for x in re.findall(r"-?\d+\.\d+", line)] for line in (lines[3], *lines[6:8]))
    a, nu = E[0] - e0, rho - e0
    want = e0 + a**2 * (nu - a) / (a * (nu - a) + 2 * nu * tau[1])
    lower, upper = m.interval(m.read(json.dumps(weak("1/2")).encode()))
    return upper is None and lines[1] == f"  {lower:.9f} <= E0" and "<= E_s <=" in lines[6] and \
        abs(lower - want) < Fraction(3, 10**9) and E[1] < Fraction(parse(small_report(checker)[1])[2][2][0]) - Fraction(1, 10)


def test_weak_bound():
    assert weak_bound(checker)


def test_the_note_with_p5_is_an_assumption_only_if_it_is_used():
    used, full = (report_of(checker, value)[1].split("Assumptions:")[1] for value in (weak("1/2"), weak("1")))
    assert used == full + "\nAlso assumed, because s < 1: the proof of P5 in notes/h2-well-depth.md."


@pytest.mark.parametrize("old, new", [("tau / exact(s)", "tau"), ("hamiltonian(U, a, h, exact(s))", "hamiltonian(U, a, h)"),
                                      (" if s == 1 else None\n", "\n")], ids=["tau", "energy with the full repulsion", "upper bound"])
def test_seeded_error_in_the_weak_bound(old, new):
    assert SOURCE.count(old) == 1
    assert not weak_bound(load(SOURCE.replace(old, new)))


def test_energy_and_tau_with_half_the_repulsion():
    """Against sampling in Cartesian coordinates, and E_s = E_1 - (1 - s) <1/r12> with <1/r12> from its own integral."""
    s, a, h = fmpq(1, 2), fmpq(1), H_
    U = checker.trial({k: fmpq(c, 100) for k, c in SMALL.items()}, h)
    (_, full, _), (_, E, tau) = (checker.energy_and_tau(U, checker.hamiltonian(U, a, h, x), a, h) for x in (1, s))
    UU = checker.scaled(checker.times(U, U), checker.D1 * checker.D2)
    norm, inverse = (checker.enclose(checker.reduce([(checker.scaled(UU, 1, q), False)], 2 * a), 2 * a) for q in (0, -1))
    assert E.overlaps(full - (1 - s) * inverse / norm / arb(h)) and float(E.rad()) < 1e-7 and float(full - E) > 0.1
    r1, r2, w = h2.sample(17, 11)
    f, hf, r12 = h2.evaluate(r1, r2, 1.0, list(SMALL), [c / 100 for c in SMALL.values()])
    f, hf = f[0], hf[0] - f[0] / (2 * r12)
    energy = (w * f * hf).sum() / (w * f * f).sum()
    assert close(E, energy, SAMPLING[1]) and close(tau, (w * r12 * (hf - energy * f)**2).sum() / (w * f * f).sum(), SAMPLING[2])


@pytest.mark.parametrize("value", [weak("0"), weak("3/2"), weak("-1/2"), weak(0.5), weak("0.5"), weak(1), weak(None), small(format="h2-2"), small(s="1/2")],
                         ids=["0", "above 1", "negative", "float", "decimal", "integer", "null", "missing", "in h2-1"])
def test_s_outside_its_range_is_refused(value):
    code, text = report_of(checker, value)
    assert code == 2 and text.startswith("REFUSED: ")


# ---- internal errors: exit code 3, the error in the last line on stderr, no verdict ----

def ended(m, *arguments):
    """The exit code of the program: `main` under chemcert.source.run, as in its last line."""
    with pytest.raises(SystemExit) as end:
        source.run(lambda: m.main(list(arguments)))
    return end.value.code


def assert_internal_error(code, out, err):
    assert code == 3 and out == ""
    assert err.startswith("Traceback (most recent call last)") and err.endswith("\n")
    assert err.splitlines()[-1].startswith("INTERNAL ERROR, nothing proven: ") and err.count("INTERNAL ERROR") == 1


@pytest.mark.parametrize("name, error", (("reduce", ArithmeticError("odd power")), ("enclose", MemoryError()), ("read", RuntimeError("two\nlines")),
                                         ("weighted_bound", ArithmeticError("no finite enclosure")), ("between", ValueError("format"))))
def test_internal_error(name, error, monkeypatch, tmp_path, capsys):
    def fail(*_):
        raise error
    monkeypatch.setattr(checker, name, fail)
    path = tmp_path / "small.json"
    path.write_text(json.dumps(small()))
    code = ended(checker, str(path))
    assert_internal_error(code, *capsys.readouterr())


def test_no_number_without_an_enclosure():
    """A norm that may be zero, and a quadrature that gives up, end in an error and not in a wide interval."""
    zero = {0: checker.RING.constant(0)}
    with pytest.raises(ArithmeticError):
        checker.energy_and_tau(zero, zero, fmpq(1), H_)
    with pytest.raises(ArithmeticError):
        checker.enclose({(0, "one"): fmpq_poly([1]), **{(i, n): fmpq_poly([0]) for i in (0, 1) for n in checker.FUNCTIONS if (i, n) != (0, "one")}},
                        fmpq(1, 2))


def test_quadrature_that_misses_its_tolerance():
    """`acb.integral` does not report that it stopped at eval_limit. For exp on [0, 1] the ball is then finite, too wide and still right."""
    goal = arb(2)**-60
    ball = acb.integral(lambda z, _: z.exp(), 0, 1, rel_tol=goal, abs_tol=goal, eval_limit=1).real
    assert ball.is_finite() and ball.rad() > goal and ball.contains(arb(1).exp() - 1)


def test_flint_missing():
    program = "import runpy, sys; sys.modules['flint'] = None; sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
    done = subprocess.run([sys.executable, "-c", program, str(DIR / "h2_check.py"), str(CERTIFICATE)], capture_output=True, text=True)
    assert_internal_error(done.returncode, done.stdout, done.stderr)


def test_certificate_is_what_h2_find_writes(tmp_path):
    path = tmp_path / "h2.json"
    h2_find.write(EXPERIMENTS / "vectors" / "h2-omega5.json", DIR / "certificates" / "h2plus-R1.4.json", path)
    assert path.read_bytes() == CERTIFICATE.read_bytes()
