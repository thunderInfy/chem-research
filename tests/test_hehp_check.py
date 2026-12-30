"""The checker of a proven energy interval for HeH+ at R = 73/50, src/chemcert/twoel/hehp_check.py.

Every CHECK takes the checker as an argument and also runs on copies with a seeded error; test_seeded_error says which checks notice it.
They run at 72 bits and a low tolerance; the program itself runs in test_certificate. The integrals are those of h2_check.py, whose own
tests are in test_h2_check.py. Literature: arXiv:1203.3927v1, table II, E(HeH+, R = 1.46) = -2.978706600342; E(He) = -2.903724377034."""
import ast
import importlib.util
import json
import re
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from math import factorial
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, ctx, fmpq

from chemcert import source
from chemcert.twoel import h2_check, he_check, heh2plus_check

DIR = Path(__file__).resolve().parents[1] / "src" / "chemcert" / "twoel"
EXPERIMENTS = DIR.parents[2] / "experiments" / "twoel"
SOURCE = (DIR / "hehp_check.py").read_text()
CERTIFICATES = DIR / "certificates"
CERTIFICATE, HELIUM = CERTIFICATES / "hehp-R1.46.json", CERTIFICATES / "he-2.json"
ION = json.loads((CERTIFICATES / "heh2plus-R1.46.json").read_text())
LITERATURE, LITERATURE_HE = Fraction("-2.978706600342"), Fraction("-2.903724377034")
sys.path.insert(0, str(EXPERIMENTS))
try:
    import h2
    import heh2plus_find
    import heh_two
    import hehp_sample
finally:
    sys.path.remove(str(EXPERIMENTS))

BITS = 72                                     # enough for a relative error of 1e-9
INTEGRALS, TABLES = {}, {}                    # `reduce` and `enclose` are code of h2_check.py: the same for all copies


def enclose(table, B):
    """h2_check.enclose with a lower tolerance: faster, still a proof."""
    key = B, tuple((k, tuple(p.coeffs())) for k, p in table.items())
    if key not in INTEGRALS:
        before, h2_check.TOLERANCE = h2_check.TOLERANCE, 34
        try:
            INTEGRALS[key] = h2_check.enclose(table, B, 34, 4)
        finally:
            h2_check.TOLERANCE = before
    return INTEGRALS[key]


def reduce(parts, B):
    key = B, tuple((over_D1, tuple((q, tuple(sorted(p.to_dict().items()))) for q, p in F.items())) for F, over_D1 in parts)
    if key not in TABLES:
        TABLES[key] = h2_check.reduce(parts, B)
    return TABLES[key]


@lru_cache(None)
def levels(text):
    return heh2plus_check.for_two_electrons(heh2plus_check.read(text.encode()))


@lru_cache(None)
def helium_interval():
    return he_check.interval(he_check.read(HELIUM.read_bytes()))


def load(source):
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader("hehp_check_copy", None))
    exec(compile(source, "hehp_check_copy", "exec"), module.__dict__)
    module.PREC, module.reduce, module.enclose = BITS, reduce, enclose
    texts = {}                                                                         # each one-electron certificate is computed once

    def read(data):
        value = heh2plus_check.read(data)
        texts[repr(value)] = data.decode()
        return value
    module.ion = SimpleNamespace(read=read, for_two_electrons=lambda value: levels(texts[repr(value)]))
    module.atom = SimpleNamespace(read=he_check.read, MAX_BYTES=he_check.MAX_BYTES, Refused=he_check.Refused,
                                  interval=lambda certificate: helium_interval())
    return module


checker = load(SOURCE)
A = fmpq(7, 5)
R_, H_ = Fraction(73, 50), fmpq(73, 100)
SMALL = {(0, 0, 0, 0, 0): 100, (0, 0, 1, 0, 0): -267, (0, 0, 0, 0, 1): 17, (0, 0, 2, 0, 0): 221}                # E = -2.91, below rho


@pytest.fixture(autouse=True)
def precision():
    before = ctx.prec
    ctx.prec = BITS
    yield
    ctx.prec = before


def small(terms=SMALL, **changes):
    value = {"format": "hehp-1", "ZA": "2", "ZB": "1", "R": "73/50", "exponent": "7/5", "denominator": 100, "heh2plus": ION,
             "terms": [[*k, c] for k, c in terms.items()] if type(terms) is dict else terms}
    return {**value, **changes}


def report_of(m, value, *more):
    """(exit code, text) for a certificate given as a value or as text."""
    with tempfile.NamedTemporaryFile("w") as file:
        file.write(value if type(value) is str else json.dumps(value))
        file.flush()
        return m.report([file.name, *map(str, more)])


@lru_cache(None)
def small_report(m):
    return report_of(m, small(), HELIUM)


def parse(text):
    """All rows of decimal numbers: E0; e0, rho; J; E; tau; and with an atom: E(A); E0 - E(A)."""
    rows = [re.findall(r"-?\d+\.\d+", line) for line in text.splitlines()]
    return [[Fraction(x) for x in row] for row in rows if len(row) == 2]


def vector(m, terms, h=H_):
    return m.trial({k: fmpq(c, 100) for k, c in terms.items()}, h)


# ---- references with separate code: Cartesian coordinates, gradients of h2.py ----

SAMPLER = heh_two.sampler(float(R_), 2.0, 1.0, -2.98)


@lru_cache(None)
def sampled(seed=11):
    """J, E, tau of SMALL."""
    r1, r2, w = SAMPLER.sample(17, seed)
    f, hf, r12 = SAMPLER.evaluate(r1, r2, 1.4, list(SMALL), [c / 100 for c in SMALL.values()])
    f, hf = f[0], hf[0]
    norm = (w * f * f).sum()
    energy = (w * f * hf).sum() / norm
    return norm / (4 * np.pi**2 * 0.73**6), energy, (w * r12 * (hf - energy * f)**2).sum() / norm


# ---- the checks ----

def hamiltonian_at_points(m):
    """H u for charges 2, 1 at 200 points, with and without odd powers."""
    r1, r2, _ = (z[:200] for z in SAMPLER.sample(10, 7))
    x1, y1, x2, y2 = at = [c for r in (r1, r2) for ra, rb in [[np.linalg.norm(r - N, axis=1) for N in SAMPLER.NUCLEI]]
                           for c in ((ra + rb) / 1.46, (ra - rb) / 1.46)]
    rho = np.linalg.norm(r1 - r2, axis=1) / 0.73
    terms = {**SMALL, (0, 0, 0, 0, 2): -2, (2, 1, 1, 0, 3): 7, (1, 0, 2, 1, 1): 5}
    U = vector(m, terms)
    P = m.hamiltonian(U, A, H_, 2, 1)
    f, hf, _ = SAMPLER.evaluate(r1, r2, 1.4, list(terms), [c / 100 for c in terms.values()])

    def number(p):
        return sum(float(arb(c)) * np.prod([x**int(k) for x, k in zip(at, powers)], axis=0) for powers, c in p.to_dict().items())
    decay = np.exp(-1.4 * (x1 + x2))
    one, two = (decay * sum(number(p) * rho**q for q, p in F.items()) for F in (P, h2_check.swap(P)))
    got = one / (x1**2 - y1**2) + two / (x2**2 - y2**2)
    size = (np.abs(f[0]) + decay) * (1 + 1 / (x1**2 - y1**2) + 1 / (x2**2 - y2**2) + 1 / rho) + np.abs(hf[0])
    return bool(np.all(np.abs(got - hf[0]) <= 1e-8 * size))


SAMPLING = 1.2e-2, 3.5e-3, 1.5e-2             # tolerances for J, E, tau: at least four standard deviations, see test_spread


def sampling(m):
    """The norm, E and tau of SMALL."""
    U = vector(m, SMALL)
    got = m.energy_and_tau(U, m.hamiltonian(U, A, H_, 2, 1), A, H_)
    return all(abs(float(x) - want) <= rel * abs(want) for x, want, rel in zip(got, sampled(), SAMPLING))


def no_repulsion(m):
    """Without 1/r12 a product p p has the energy 2 e + 2/R, e the exact rational Rayleigh quotient of p from heh2plus_check.py. A p with
    a term in y needs the odd monomials of U and H u."""
    p, a = {(0, 0): Fraction(1), (0, 1): Fraction(-3, 5), (1, 0): Fraction(1, 5)}, Fraction(7, 5)
    one = heh2plus_check
    norm = one.integral(one.mul(p, one.mul(one.D, p)), a)
    e = one.integral(one.mul(p, one.apply_h(p, a, 2, 1, R_)), a) / norm
    x1, y1, x2, y2 = m.RING.gens()
    U = {0: (1 - 3 * y1 / 5 + (x1 - 1) / 5) * (1 - 3 * y2 / 5 + (x2 - 1) / 5)}
    _, E, _ = m.energy_and_tau(U, m.hamiltonian(U, A, H_, 2, 1, repulsion=0), A, H_)
    return E.overlaps(arb(m.exact(2 * e + 2 / R_))) and float(E.rad()) < 1e-8


# Exact references for odd powers of rho. psi = exp(-B x) c, c a polynomial in x, y of one electron; D Laplace psi = exp(-B x) laplace(c). By
# parts with Laplace rho^p = p (p + 1) rho^(p - 2) and Laplace 1/rho = -4 pi delta. No surface term: psi and its gradient are bounded at
# the nuclei, so the flux through a small sphere around one vanishes with its area, and psi decays at infinity.
B_ = 2 * A
X_, Y_, X2_, Y2_ = checker.RING.gens()
D_ = X_**2 - Y_**2


def laplace(c):
    flow = (X_**2 - 1) * (c.derivative("x1") - B_ * c)
    return flow.derivative("x1") - B_ * flow + ((1 - Y_**2) * c.derivative("y1")).derivative("y1")


def over_D(c):
    """laplace(D^2 c)/D, a polynomial: the function Laplace(D^2 exp(-B x) c) is again of the kind of psi."""
    return laplace(D_**2 * c) / D_


def second(c):
    return c.compose(X2_, Y2_, X_, Y_)


def plane(p, B=2 * B_):
    """Integral of p exp(-B (x - 1)) over x > 1, |y| < 1, a rational number."""
    terms = p.compose(X_ + 1, Y_, X2_, Y2_).to_dict().items()
    return sum((v * factorial(int(i)) / B**(int(i) + 1) * 2 / (int(j) + 1) for (i, j, _, _), v in terms if j % 2 == 0), fmpq(0))


def hits(ball, want, rel):
    return ball.contains(want) and float(ball.rad()) < rel * abs(float(ball))


def exact_odd(m):
    """rho^-1, rho, rho^3, rho^5 with polynomials odd in y1 and in y2, and with 1 + y, where the products odd in (y1, y2) drop out."""
    for c, g in ((Y_, X_ * Y_), (1 + Y_, 1 + 3 * Y_)):
        f, k = over_D(c), over_D(g)
        for q, F, want in ((-1, laplace(c) * second(D_ * g), -2 * plane(D_ * c * g)), (1, laplace(c) * second(laplace(g)), -4 * plane(D_ * c * g)),
                           (3, laplace(f) * second(laplace(g)), -48 * plane(D_**3 * c * g)),
                           (5, laplace(f) * second(laplace(k)), -1440 * plane(D_**5 * c * g))):
            with ctx.workprec(104):
                if not hits(enclose(reduce([(m.even({q: F}), False)], B_), B_), want, 1e-8 if q < 5 else 3e-8):
                    return False
    return True


def exact_path(m):
    """energy_and_tau with chosen U, P. J and E: U = rho w(2), P = laplace(c)(1). tau: U = 1, P = (y1 +- k(1) w(2)/100)/rho, so E = 0; the
    difference of the two tau has the products y1 k(1) w(2), with 1/D1 and in P swap(P). tau alone has squares: no exact value."""
    w, c, one = over_D(Y_), 1 + Y_ + X_ * Y_, m.RING.constant(1)
    k, r2, W = laplace(one), X_**2 + Y_**2 - 1, w * w * D_
    norm = plane(r2 * D_, B_) * plane(W, B_) + plane(D_, B_) * plane(r2 * W, B_)                  # rho^2 averaged over phi, even part
    with ctx.workprec(104):
        J, E, _ = m.energy_and_tau({1: second(w)}, {0: laplace(c)}, A, H_)
        if not (hits(J * (2 * arb(B_)).exp(), norm, 1e-8) and hits(E, -8 * plane(D_**3 * Y_ * c) / norm, 1e-8)):
            return False
        plus, minus = (m.energy_and_tau({0: one}, {-1: Y_ + sign * k * second(w) / 100}, A, H_)[2] for sign in (1, -1))
        return hits(plus - minus, -16 * H_ * (plane(D_ * Y_**2 * k) + plane(Y_ * w)) / 100 / plane(D_, B_)**2, 1e-6)


def equal_charges(m):
    """Charges 1, 1: H u is the polynomial of h2_check.py, and E and tau are its numbers."""
    h, terms = fmpq(7, 10), {(0, 0, 0, 0, 0): 100, (0, 0, 0, 0, 1): 35, (0, 0, 1, 1, 0): -30}
    U = vector(m, terms, h)
    P, Q = m.hamiltonian(U, fmpq(1), h, 1, 1), h2_check.hamiltonian(U, fmpq(1), h)
    if P != Q:
        return False
    got = m.energy_and_tau(U, P, fmpq(1), h)
    I = {name: enclose(reduce(parts, fmpq(2)), fmpq(2)) for name, parts in h2_check.integrands(U, Q).items()}
    E = I["uHu"] / I["uu"]
    tau = arb(h) * (I["r HuHu"] - 2 * E * I["r uHu"] + E**2 * I["r uu"]) / I["uu"]
    return got[1].overlaps(E) and got[2].overlaps(tau) and float(got[2].rad()) < 1e-6


def mirrored(value):
    """The nuclei exchanged and y -> -y: the same functions of space seen from the other side."""
    one = value["heh2plus"]
    return {**value, "ZA": value["ZB"], "ZB": value["ZA"], "terms": [[*t[:5], (-1)**(t[2] + t[3]) * t[5]] for t in value["terms"]],
            "heh2plus": {**one, "ZA": one["ZB"], "ZB": one["ZA"], "vectors": [[[i, j, (-1)**j * c] for i, j, c in v] for v in one["vectors"]]}}


def exchanged_nuclei(m):
    (code, text), (code2, text2) = small_report(m), report_of(m, mirrored(small()))
    return code == code2 == 0 and parse(text)[:5] == parse(text2)


def bound_of_a_small_vector(m):
    """The interval contains the literature and is the formula applied to the printed numbers; e0 and rho are those of heh2plus_check.py."""
    code, text = small_report(m)
    if code:
        return False
    (lower, upper), (e0, rho), _, (_, E), (_, tau) = parse(text)[:5]
    *_, true_e0, true_rho = levels(json.dumps(ION))
    a, nu = E - e0, rho - e0
    want = e0 + a**2 * (nu - a) / (a * (nu - a) + nu * tau)
    return tau > 0 and lower <= LITERATURE <= upper and abs(lower - want) < Fraction(3, 10**9) and abs(upper - E) < Fraction(2, 10**9) and \
        0 <= true_e0 - e0 < Fraction(2, 10**10) and 0 <= true_rho - rho < Fraction(2, 10**10)


def reaction_energy(m):
    """E0 - E(A) from the printed intervals, each end with the opposite end of the atom."""
    code, text = small_report(m)
    if code:
        return False
    (lower, upper), *_, (low, high), (first, last) = parse(text)
    return (low, high) == helium_interval() and low <= LITERATURE_HE <= high and (first, last) == (lower - high, upper - low)


def parts_must_agree(m):
    """Refused: a one-electron certificate for another R or other charges, and an atom of another nuclear charge."""
    others = [small(heh2plus={**ION, **change}) for change in ({"R": "3/2"}, {"ZA": "3"}, {"ZB": "2"})]
    return all(report_of(m, value)[0] == 2 for value in others) and report_of(m, small(), CERTIFICATES / "he-3.json")[0] == 2


CHECKS = (hamiltonian_at_points, sampling, no_repulsion, exact_odd, exact_path, equal_charges, exchanged_nuclei, bound_of_a_small_vector,
          reaction_energy, parts_must_agree)
NUMBERS = {hamiltonian_at_points, sampling, no_repulsion}


@pytest.mark.parametrize("check", CHECKS, ids=lambda check: check.__name__)
def test_checker(check):
    assert check(checker)


EVEN = "enclose(reduce([(even(F), over_D1) for F, over_D1 in parts], 2 * a), 2 * a) for name, parts in integrands(U, P).items()"
KEEP = "RING.from_dict({key: c for key, c in p.to_dict().items() if (key[1] + key[3]) % 2 == 0})"
SEEDED = {                                    # old text, wrong text, the checks that notice it
    "sign of the (ZA - ZB) y term": ("(ZA + ZB) * X1 - (ZA - ZB) * Y1", "(ZA + ZB) * X1 + (ZA - ZB) * Y1",
                                     NUMBERS | {exchanged_nuclei, bound_of_a_small_vector, reaction_energy}),        # E is above rho
    "1/R for ZA ZB/R": ("ZA * ZB * D1 * g / (4 * h)", "D1 * g / (4 * h)", NUMBERS | {bound_of_a_small_vector}),
    "odd terms dropped in U and H u": (EVEN, EVEN.replace("integrands(U, P)", "integrands(even(U), even(P))"), {sampling, no_repulsion, exact_path}),
    "odd terms kept": (EVEN, EVEN.replace("even(F)", "F"), set(CHECKS) - {hamiltonian_at_points, exact_odd, equal_charges, parts_must_agree}),
    "odd times odd 1% too large": (KEEP, KEEP.replace("key: c for", "key: c * (1 + fmpq(q * key[1] * key[3] % 2, 100)) for"), {exact_odd, exact_path, equal_charges}),
    "odd times odd dropped": (KEEP, KEEP.replace("== 0", "== 0 and q * key[1] * key[3] % 2 == 0"),
                              {exact_odd, exact_path, equal_charges, sampling, bound_of_a_small_vector}),
    "e0 and rho exchanged": ("e0, rho = levels[3:]", "rho, e0 = levels[3:]", {exchanged_nuclei, bound_of_a_small_vector, reaction_energy}),
    "e0 for rho": ("e0, rho = levels[3:]", "e0, rho = levels[3], levels[3]", {exchanged_nuclei, bound_of_a_small_vector, reaction_energy}),
    "rho too high": ("e0, rho = levels[3:]", "e0, rho = levels[3], levels[4] + Fraction(1, 10**4)", {bound_of_a_small_vector}),
    "one electron at another R": ("one[:3] == (ZA, ZB, R)", "one[:2] == (ZA, ZB)", {parts_must_agree}),
    "one electron with other charges": ("one[:3] == (ZA, ZB, R)", "one[2] == R", {parts_must_agree}),
    "atom of another charge": ("helium[0] == ZA", "True", {parts_must_agree}),
    "ends of the He interval exchanged": ("molecule[0] - separate[1], molecule[1] - separate[0]", "molecule[0] - separate[0], molecule[1] - separate[1]",
                                          {reaction_energy}),
    "tau without its last term": (" + E**2 * I[\"r uu\"]", "", {sampling, equal_charges, bound_of_a_small_vector}),
    "tau in units of h": ("tau = arb(h) * (", "tau = (", {sampling, equal_charges, exact_path}),
}


@pytest.mark.parametrize("name", SEEDED)
def test_seeded_error(name):
    old, new, noticed_by = SEEDED[name]
    assert SOURCE.count(old) == 1
    module = load(SOURCE.replace(old, new))

    def passes(check):
        try:
            return check(module)
        except (ArithmeticError, KeyError):                                                      # no number: noticed
            return False
    assert {check.__name__ for check in CHECKS if not passes(check)} == {check.__name__ for check in noticed_by}


def test_spread():
    """The tolerances of `sampling` against the spread of five seeds: at least four standard deviations of one run."""
    runs = np.array([sampled(seed) for seed in range(20, 25)])
    assert np.all(4 * runs.std(axis=0, ddof=1) < np.array(SAMPLING) * abs(runs.mean(axis=0)))


def test_odd_monomials_integrate_to_zero():
    """The parity lemma for odd and even powers of r12, also with 1/D1, by the points of h2.py and their mirror images y -> -y: the
    integrand changes sign exactly, so nothing is left to integrate."""
    r1, r2, _ = SAMPLER.sample(10, 3)
    mirror = np.array([1, 1, -1])                                                                 # z -> -z: x stays, y changes sign

    def values(r1, r2):
        x1, y1, x2, y2 = [c for r in (r1, r2) for ra, rb in [[np.linalg.norm(r - N, axis=1) for N in SAMPLER.NUCLEI]]
                          for c in ((ra + rb) / 1.46, (ra - rb) / 1.46)]
        r12 = np.linalg.norm(r1 - r2, axis=1)
        return np.array([x1 * y1 * r12**q / D for q in (-1, 0, 1) for D in (1, x1**2 - y1**2)] + [x2 * y1**2 * y2 * r12**-1])
    assert np.allclose(values(r1, r2), -values(r1 * mirror, r2 * mirror), rtol=1e-9)


# ---- the program and its output ----

def test_certificate():
    """The program itself, with its own precision, on the certificate of 416 functions: about 30 s, half of the time of this file."""
    done = subprocess.run([sys.executable, str(DIR / "hehp_check.py"), str(CERTIFICATE), str(HELIUM)], capture_output=True, text=True)
    assert done.returncode == 0 and done.stderr == ""
    (lower, upper), (e0, rho), _, E, tau, helium, reaction = parse(done.stdout)
    assert (lower, upper) == (Fraction("-2.979001498"), Fraction("-2.978704196")) and lower < LITERATURE < upper
    assert (e0, rho) == (Fraction("-4.0609035465"), Fraction("-2.7341608184"))
    assert helium == list(helium_interval()) and reaction == [Fraction("-0.075277393"), Fraction("-0.074944616")]
    assert reaction[0] < LITERATURE - LITERATURE_HE < reaction[1]
    assert "not a measured proton affinity" in done.stdout
    # the same vector by sampling, standard errors 1.2e-5 and 4e-7 when this was written
    (sampled_E, sampled_tau), _ = hehp_sample.estimate(CERTIFICATE, 15, 4, seed=2000)
    assert abs(sampled_E - float(E[0])) < 8e-5 and abs(sampled_tau - float(tau[0])) < 1.7e-6


def test_charges_one_one(monkeypatch):
    """H2 at R = 7/5: E and tau of the 9-function vector are the numbers in tests/test_h2_integrals.py. No interval: here rho holds on the whole space, where
    the level 1sg 1su of H0 is the second one and lies below E(H2). h2_check.py uses a symmetry class instead (notes/h2-exact.md, section 7)."""
    data = json.loads((EXPERIMENTS / "vectors" / "h2-omega2.json").read_text())
    terms = {tuple(k): int(Fraction(c) * 10**12) for k, c in zip(data["terms"], data["coefficients"])}
    one = heh2plus_find.search(Fraction(1), Fraction(1), Fraction(7, 5), 4, 4, [Fraction(11, 10)])
    value = checker.read(json.dumps(small(terms, ZA="1", ZB="1", R="7/5", exponent=data["a"], denominator=10**12, heh2plus=one)).encode())
    a, h = checker.exact(value[3]), fmpq(7, 10)
    U = checker.trial(value[4], h)
    with monkeypatch.context() as patch, ctx.workprec(128):                             # sharper than `enclose` above
        patch.setattr(checker, "enclose", h2_check.enclose)
        patch.setattr(h2_check, "TOLERANCE", 60)
        _, E, tau = checker.energy_and_tau(U, checker.hamiltonian(U, a, h, 1, 1), a, h)
    want = Fraction("-1.173419271714891606312292"), Fraction("0.007804539475867917348148952")
    assert all(abs(x - checker.exact(y)) < 1e-12 for x, y in zip((E, tau), want))
    assert float(checker.ion.for_two_electrons(value[5])[4]) < float(E) and checker.interval(value) is None


def test_energy_above_rho_prints_no_interval():
    code, text = report_of(checker, small({(0, 0, 0, 0, 0): 1}), HELIUM)
    assert code == 1 and text.startswith("UNKNOWN") and "<=" not in text and "." not in text


def test_unknown_if_one_electron_gives_no_levels():
    poor = {**ION, "exponent": "40", "vectors": [[[0, 0, 1]], [[0, 1, 1]]]}
    code, text = report_of(checker, small(heh2plus=poor), HELIUM)
    assert code == 1 and text.startswith("UNKNOWN") and "<=" not in text


def test_unknown_if_the_atom_has_no_interval(monkeypatch):
    monkeypatch.setattr(checker.atom, "interval", lambda certificate: None)
    code, text = report_of(checker, small(), HELIUM)
    assert code == 1 and text.startswith("UNKNOWN") and "<=" not in text


def test_interval_is_the_printed_one():
    lines = []
    ends = checker.interval(checker.read(json.dumps(small()).encode()), lines)
    assert list(ends) == parse(small_report(checker)[1])[0] and {type(x) for x in ends} == {Fraction} and len(lines) == 4


def test_no_floats_and_no_other_imports():
    tree = ast.parse(SOURCE)
    imported = {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)} | {
        a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert imported == {"json", "sys", "fractions", "flint", "chemcert.source", "chemcert.twoel", "chemcert.twoel.h2_check", "chemcert.twoel.h2plus_check"}
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id == "float"]
    assert len(SOURCE.splitlines()) <= 220


# ---- refused certificates ----

ONE = [0, 0, 0, 0, 0, 100]
MALFORMED = {
    "not JSON": "{",
    "not an object": "[]",
    "not ASCII": '{"format": "\u00e9"}',
    "nested too deeply": "[" * 100000,
    "too many bytes": json.dumps(small()) + " " * 1_000_000,
    "key given twice": json.dumps(small())[:-1] + ', "R": "73/50"}',
    "key given twice in the one-electron part": json.dumps(small(heh2plus=0)).replace('"heh2plus": 0', '"heh2plus": ' + json.dumps(ION)[:-1] + ', "R": "73/50"}'),
    "e0 and rho in the file": small(e0="-4", rho="-2"),
    "missing key": {k: v for k, v in small().items() if k != "ZB"},
    "wrong format": small(format="h2-1"),
    "R a float": small(R=1.46),
    "R negative": small(R="-73/50"),
    "charge zero": small(ZB="0"),
    "charge negative": small(ZB="-1"),
    "charge an integer": small(ZA=2),
    "charges exchanged in one part": small(ZA="1", ZB="2"),
    "other R": small(R="3/2"),
    "one-electron part a string": small(heh2plus="heh2plus-R1.46.json"),
    "exponent too small": small(exponent="33/100"),
    "denominator zero": small(denominator=0),
    "denominator a float": small(denominator=100.0),
    "no terms": small(terms={}),
    "too many terms": small(terms=[ONE] * 501),
    "zero vector": small({(0, 0, 0, 0, 0): 0}),
    "electrons in the other order": small({(0, 1, 0, 0, 0): 1}),
    "power negative": small({(0, 0, 0, 0, -1): 1}),
    "power too large": small({(0, 0, 0, 0, 13): 1}),
    "power true": small(terms=[[0, 0, 0, 0, True, 1]]),
    "coefficient a float": small(terms=[[0, 0, 0, 0, 0, 1.0]]),
    "coefficient too large": small({(0, 0, 0, 0, 0): 10**81}),
    "term too short": small(terms=[[0, 0, 0, 0, 1]]),
    "powers given twice": small(terms=[ONE, ONE]),
}


@pytest.mark.parametrize("name", MALFORMED)
def test_malformed_certificate_is_refused(name):
    code, text = report_of(checker, MALFORMED[name])
    assert code == 2 and text.startswith("REFUSED: ")


def test_wrong_files_and_usage():
    assert checker.report(["/nonexistent/none.json"])[0] == 2
    assert checker.report([])[0] == 2 and checker.report(["a", "b", "c"])[0] == 2
    assert report_of(checker, small(), CERTIFICATE)[0] == 2                                        # not a certificate of an atom
    assert report_of(checker, small(), "/nonexistent/none.json")[0] == 2


@pytest.mark.parametrize("name", ["reduce", "read", "weighted_bound", "between", "reaction"])
def test_internal_error(name, monkeypatch, tmp_path, capsys):
    def fail(*_):
        raise ArithmeticError("two\nlines")
    monkeypatch.setattr(checker, name, fail)
    path = tmp_path / "small.json"
    path.write_text(json.dumps(small()))
    with pytest.raises(SystemExit) as end:
        source.run(lambda: checker.main([str(path), str(HELIUM)]))
    out, err = capsys.readouterr()
    assert end.value.code == 3 and out == "" and err.splitlines()[-1].startswith("INTERNAL ERROR, nothing proven: ")
