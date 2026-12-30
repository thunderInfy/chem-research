"""The checker for one electron and two unequal nuclei (src/chemcert/twoel/heh2plus_check.py): other routes to the same numbers, a matrix
problem in which the bound is attained, UNKNOWN and refused input, and a table of errors put into a copy with the tests that notice them."""
import ast
import json
import subprocess
import sys
import types
from fractions import Fraction as F
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigh

from chemcert import source
from chemcert.twoel import h2plus_check

DIR = Path(__file__).resolve().parents[1] / "src" / "chemcert" / "twoel"
FIND = DIR.parents[2] / "experiments" / "twoel" / "heh2plus_find.py"
CHECKER = DIR / "heh2plus_check.py"
SOURCE = CHECKER.read_text()
FILE = DIR / "certificates" / "heh2plus-R1.46.json"


def module(text, name="heh2plus_check_copy"):
    out = types.ModuleType(name)
    exec(compile(text, name, "exec"), out.__dict__)
    return out


check = module(SOURCE)


# ------------------------------------------------------- quadrature: no formula in common with the checker

def vector(terms):
    return {k: F(v) for k, v in terms.items()}


CASES = [                                                                       # ZA, ZB, R, a, [p1, p2]; even and odd powers of y together
    # Found by a search: without the term d^2 the "bound" for the residual of the first vector is 0.48 of the true value, without the
    # term c^2 that of the second is 0.26. So these two errors break the inequality, not only the recorded ratio.
    (F(2), F(1), F(73, 50), F(1), [vector({(0, 0): 1000, (0, 1): 641, (0, 2): 550, (0, 3): 43, (1, 0): -247, (1, 1): -420}),
                                   vector({(0, 0): -157, (0, 1): 382, (0, 2): -279, (0, 3): 78, (1, 0): 1000, (1, 1): -266})]),
    (F(3, 2), F(5, 2), F(4, 5), F(7, 5), [vector({(0, 0): 5, (0, 1): -2, (1, 2): 1}), vector({(0, 1): 4, (0, 2): 3, (2, 0): -1})]),
    (F(1), F(3), F(2), F(6), [vector({(0, 0): 1}), vector({(0, 1): 1, (1, 0): 2})]),                # concentrated at the nuclei
]
RATIOS = [(4.15118, 8.11736), (4.86053, 18.1541), (6.43853, 14.8827)]        # bound / true value for the residuals, smallest and largest


def by_quadrature(ZA, ZB, R, a, p):
    """N, H, <(h - s) fi, (h - s) fj> and <ri, rj>, ri = (h - Ei) fi, in spherical coordinates around the nearer nucleus. f is a function
    of rA and rB, and h f comes from fourth-order differences in rA and rB."""
    ZA, ZB, R, a = map(float, (ZA, ZB, R, a))
    x, w = np.polynomial.legendre.leggauss(60)
    r, u, weight = [], [], []
    for lo, hi in ((0, R / 2), (R / 2, 2 * R), (2 * R, 6 * R), (6 * R, 20 * R), (20 * R, 40 * R)):
        rr = lo + (hi - lo) * (x + 1) / 2
        low = np.where(rr <= R / 2, -1, -R / (2 * rr))                          # the plane between the nuclei
        uu = low[:, None] + (1 - low)[:, None] * (x + 1) / 2
        r.append(np.broadcast_to(rr[:, None], uu.shape).ravel())
        u.append(uu.ravel())
        weight.append((2 * pi * rr[:, None] ** 2 * (w * (hi - lo) / 2)[:, None] * (1 - low)[:, None] / 2 * w).ravel())
    r, u, weight = map(np.concatenate, (r, u, weight))
    other = np.sqrt(r * r + R * R + 2 * r * R * u)
    ra, rb, weight = np.concatenate([r, other]), np.concatenate([other, r]), np.concatenate([weight, weight])
    step = min(4e-3, 0.02 / a)
    first, second = {1: 8 / 12, -1: -8 / 12, 2: -1 / 12, -2: 1 / 12}, {0: -30 / 12, 1: 16 / 12, -1: 16 / 12, 2: -1 / 12, -2: -1 / 12}

    def f_and_hf(q):
        def f(i, k):
            t, y = (ra + rb + (i + k) * step) / R - 1, (ra - rb + (i - k) * step) / R
            return np.exp(-a * t) * sum(float(c) * t**m * y**n for (m, n), c in q.items())
        fa, fb = (sum(c * f(*at(k)) for k, c in first.items()) / step for at in (lambda k: (k, 0), lambda k: (0, k)))
        faa, fbb = (sum(c * f(*at(k)) for k, c in second.items()) / step**2 for at in (lambda k: (k, 0), lambda k: (0, k)))
        fab = sum(c * d * f(k, m) for k, c in first.items() for m, d in first.items()) / step**2
        cosine = (ra * ra + rb * rb - R * R) / (2 * ra * rb)                    # between the gradients of rA and rB
        value = f(0, 0)
        return value, -(faa + fbb + 2 * cosine * fab + 2 * fa / ra + 2 * fb / rb) / 2 - ZA * value / ra - ZB * value / rb

    f, hf = map(np.array, zip(*(f_and_hf(q) for q in p)))
    s = -(ZA + ZB) ** 2 / 8
    N, H = (f * weight) @ f.T, (f * weight) @ hf.T
    rest = hf - (np.diag(H) / np.diag(N))[:, None] * f
    return N, H, ((hf - s * f) * weight) @ (hf - s * f).T, (rest * weight) @ rest.T


QUADRATURE = [by_quadrature(*case) for case in CASES]


def compared(m):
    """For every case: the relative errors of N and H, and N, H and the bound of the checker with the factor of the volume element."""
    for case, true in zip(CASES, QUADRATURE):
        volume = 2 * pi * (float(case[2]) / 2) ** 3
        yield true, [volume * np.array([[float(x[0]), float(x[1])], [float(x[1]), float(x[2])]]) for x in m.matrices(case)]


# ------------------------------------------------------- probes: used on the original and on wrong copies

find = module(FIND.read_text(), "heh2plus_find_copy")


def ritz(ZA, ZB, R, a, M, K):
    before, find.ctx.prec = find.ctx.prec, find.BITS
    try:
        return ZA, ZB, R, a, [vector(v) for v in find.ritz_vectors(ZA, ZB, R, a, M, K)]
    finally:
        find.ctx.prec = before


SMALL = ritz(F(2), F(1), F(73, 50), F(7, 5), 3, 5)                              # 24 functions
EQUAL = ritz(F(1), F(1), F(7, 5), F(6, 5), 5, 7)                                # H2+
STORED = h2plus_check.intervals(h2plus_check.read((DIR / "certificates" / "h2plus-R1.4.json").read_bytes()))


def small(m):
    """The bounds of m for SMALL, computed once for each copy."""
    if not hasattr(m, "small"):
        m.small = m.intervals(SMALL)
    return m.small


def probe_quadrature(m):
    """N and H are equal to the quadrature."""
    for (N, H, _, _), (mine, energy, _) in compared(m):
        assert mine == pytest.approx(N, rel=1e-7) and energy == pytest.approx(H, rel=1e-7, abs=1e-7 * abs(H).max())


def probe_above(m):
    """The bound minus the quadrature of <(h - s) fi, (h - s) fj> is positive definite: no combination of the vectors breaks it."""
    for (_, _, square, _), (_, _, bound) in compared(m):
        assert eigh(bound - square, square, eigvals_only=True)[0] > 0


def probe_ratio(m):
    """The bound for the residuals is as far above them as when this test was written."""
    for expected, (_, _, square, rest), (_, _, bound) in ((e, *c) for e, c in zip(RATIOS, compared(m))):
        assert eigh(bound - square + rest, rest, eigvals_only=True) == pytest.approx(expected, rel=1e-3)


def probe_h2plus(m):
    """Charges 1, 1: the intervals contain the narrower ones that h2plus_check.py proves from its own certificate."""
    for (low, high), (inner_low, inner_high), width in zip(m.intervals(EQUAL), STORED, (F(1, 10**5), F(1, 100))):
        assert low < inner_low < inner_high < high < low + width


def probe_scaling(m):
    """h with charges k ZA, k ZB at R/k is k^2 h in other units; the exponent and the polynomials stay. Exactly equal bounds."""
    ZA, ZB, R, a, p = SMALL
    k = F(3, 2)
    assert m.intervals((k * ZA, k * ZB, R / k, a, p)) == tuple((k * k * low, k * k * high) for low, high in small(m))


def probe_exchange(m):
    """The nuclei exchanged and y -> -y: exactly the same bounds."""
    ZA, ZB, R, a, p = SMALL
    assert m.intervals((ZB, ZA, R, a, [{(i, j): (-1) ** j * c for (i, j), c in q.items()} for q in p])) == small(m)


def model(m, levels, vectors, s):
    """The bounds for the diagonal matrix of `levels` and two trial vectors."""
    form = lambda g: m.symmetric(lambda i, j: sum(g(e) * x * y for e, x, y in zip(levels, vectors[i], vectors[j])))
    return m.enclose(form(lambda e: F(1)), form(lambda e: e), form(lambda e: (e - s) ** 2), s)


def probe_attained(m):
    """Levels -5, -3 and one at the separator -1: the lower bounds are the levels, up to the root, although the Ritz values are not."""
    (g, ritz1), (g2, ritz2) = model(m, (F(-5), F(-3), F(-1)), ((3, 1, 1), (-1, 3, 1)), F(-1))
    assert 0 <= -5 - g < F(1, 10**28) and 0 <= -3 - g2 < F(1, 10**28)
    assert ritz1 > F(-49, 10) and ritz2 > F(-28, 10)


def probe_model(m):
    """Levels above the separator too: the intervals contain the two lowest levels, and the bounds are not attained."""
    (g, ritz1), (g2, ritz2) = model(m, (F(-5), F(-3), F(-1), F(4)), ((5, 1, 1, 1), (-1, 6, 2, 1)), F(-1))
    assert F(-7) < g < -5 - F(1, 100) and -5 < ritz1 and F(-5) < g2 < -3 - F(1, 100) and -3 < ritz2


def probe_separator(m):
    assert m.separator(F(2), F(1)) == F(-9, 8) and m.separator(F(1), F(1)) == F(-1, 2)


def probe_third(m):
    """Charges 2, 1 at R = 1/10, near Li2+ with its levels -9/2 and four times -9/8: the third Ritz value is just above the separator."""
    ZA, ZB, R, a = F(2), F(1), F(1, 10), F(3, 40)
    one = [{(i, j): F(1)} for i in range(4) for j in range(3)]
    images = [m.apply_h(p, a, ZA, ZB, R) for p in one]
    N, H = (np.array([[float(m.integral(m.mul(p, q), a)) for q in right] for p in one]) for right in ([m.mul(m.D, p) for p in one], images))
    scale = 1 / np.sqrt(np.diag(N))
    third = eigh(H * scale * scale[:, None], N * scale * scale[:, None], eigvals_only=True)[2]
    assert m.separator(ZA, ZB) < third < m.separator(ZA, ZB) + F(3, 100)


def probe_shifts(m):
    """e0 = 2 g + ZA ZB/R and rho = g + g2 + ZA ZB/R with the lower ends."""
    assert m.shifts(F(2), F(3), F(4), ((F(-7), F(-6)), (F(-2), F(-1)))) == (F(-25, 2), F(-15, 2))


def probe_certificate(m):
    """The stored certificate and the floats of notes/hehp-scoping.md, 54 functions, rounded there to 1e-6."""
    certificate = m.read(FILE.read_bytes())
    bounds = m.intervals(certificate)
    for (low, high), value in zip(bounds, ("-2.715383", "-1.388640")):
        assert low < high < low + F(1, 10**6) and abs(low - F(value)) < F(1, 10**6)
    e0, rho = m.shifts(*certificate[:3], bounds)
    assert F("-4.060904") < e0 < F("-4.060903") and F("-2.734161") < rho < F("-2.734160")


PROBES = {name[6:]: f for name, f in list(globals().items()) if name.startswith("probe_")}


@pytest.mark.parametrize("name", PROBES)
def test_probe(name):
    PROBES[name](module(SOURCE))


ENDS = "2 * ends * (c * c2 + d * d2)"
MUTANTS = {                              # error: (text, replacement, the probes that notice it)
    "separator too high": ("** 2 / 8", "** 2 / 16", {"ratio", "separator", "third"}),
    "separator too low": ("** 2 / 8", "** 2 / 7", {"h2plus", "ratio", "separator", "third"}),
    "sign of the (ZA - ZB) y term": ("{(0, 1): ZB - ZA}", "{(0, 1): ZA - ZB}", {"certificate", "quadrature", "ratio", "scaling"}),
    "factor 2 in the kinetic term": ("times(-2 / R**2, laplace)", "times(-4 / R**2, laplace)", {"certificate", "h2plus", "quadrature", "ratio", "scaling", "third"}),
    "bound: d^2 missing": (ENDS, "2 * ends * c * c2", {"above", "ratio"}),
    "bound: c^2 missing": (ENDS, "2 * ends * d * d2", {"above", "ratio"}),
    "bound: residuals left out": ("+ W[index[i, j]])", ")", {"above", "certificate", "h2plus", "ratio"}),
    "bound: 1/D over y >= 0 alone": ("ends = 2 * inverse_d(a)", "ends = inverse_d(a)", {"ratio"}),
    "A and B exchanged": ("eigenvalues(square, minus_a)", "eigenvalues(minus_a, square)", {"attained", "certificate", "h2plus", "model", "scaling"}),
    "mu1 and mu2 exchanged": ("(_, near), (_, far) = eigenvalues(square", "(_, far), (_, near) = eigenvalues(square", {"attained", "certificate", "h2plus", "model"}),
    "root rounded the wrong way": ("half * (1 + root + step))", "half * (1 + root))", {"attained"}),
    "e0 and rho: upper ends": ("(g, _), (g2, _) = bounds", "(_, g), (_, g2) = bounds", {"shifts"}),
    "rho: g2 twice": ("g + g2 + ZA * ZB / R", "2 * g2 + ZA * ZB / R", {"certificate", "shifts"}),
}


def noticed(text):
    out, wrong = set(), module(text)
    for name, probe in PROBES.items():
        try:
            probe(wrong)
        except (AssertionError, TypeError, ValueError, ArithmeticError):        # TypeError, ValueError: a bound that must exist is UNKNOWN
            out.add(name)
    return out


@pytest.mark.parametrize("error", MUTANTS)
def test_seeded_error_is_noticed(error):
    old, new, by = MUTANTS[error]
    assert SOURCE.count(old) == 1
    assert noticed(SOURCE.replace(old, new)) == by


# ------------------------------------------------------- UNKNOWN

def test_second_ritz_value_equal_to_the_separator():
    """f1, f2 orthonormal with energies -3 and s = -1. Slightly below s there are bounds, at s and above there are none."""
    N, s = (F(1), F(0), F(1)), F(-1)
    for second, known in ((F(-1) - F(1, 10**40), True), (F(-1), False), (F(-1) + F(1, 10**40), False)):
        found = check.enclose(N, (F(-3), F(0), second), (F(5), F(0), F(1)), s)
        assert isinstance(found, tuple) if known else "not both below the separator" in found
    assert "not both below" in check.enclose(N, (F(-1), F(0), F(-3)), (F(5), F(0), F(1)), s)       # the order does not matter
    assert "not both below" in check.enclose(N, (F(-1), F(0), F(-1)), (F(5), F(0), F(1)), s)
    assert "not both below" in check.enclose(N, (F(0), F(0), F(0)), (F(5), F(0), F(1)), s)         # both above: the determinant is > 0


@pytest.mark.parametrize("square", [(F(4), F(2), F(1)), (F(0), F(0), F(1)), (F(1), F(0), F(0)), (F(0), F(0), F(0)), (F(-1), F(0), F(-1)), (F(1), F(2), F(1))])
def test_singular_or_indefinite_b(square):
    """True matrices with A < 0 cannot get here (step 8 of the note), so the function is called directly."""
    assert "not positive definite" in check.enclose((F(1), F(0), F(1)), (F(-3), F(0), F(-2)), square, F(-1))


def cert():
    return json.loads(FILE.read_text())


def run(tmp_path, content):
    path = tmp_path / "c.json"
    path.write_bytes(content if isinstance(content, bytes) else json.dumps(content).encode())
    return check.main([str(path)])


POOR = cert() | {"vectors": [[[0, 0, 1]], [[1, 0, 1]]]}
DEPENDENT = cert() | {"vectors": [cert()["vectors"][0], [[i, j, 3 * c] for i, j, c in cert()["vectors"][0]]]}


@pytest.mark.parametrize("content, reason", [(POOR, "not both below the separator -9/8"), (DEPENDENT, "linearly dependent")])
def test_unknown(tmp_path, capsys, content, reason):
    content = content | {"vectors": [v[:24] for v in content["vectors"]]}
    assert run(tmp_path, content) == 1
    said = capsys.readouterr().out
    assert "g, g2, e0, rho: UNKNOWN, " in said and reason in said and "<= g <=" not in said and "<= g2 <=" not in said and "is allowed" not in said
    assert check.for_two_electrons(check.read((tmp_path / "c.json").read_bytes())) is None


# ------------------------------------------------------- pieces

def test_pieces_are_an_identity_and_linear():
    q = vector({(0, 0): 2, (0, 1): 3, (0, 3): 5, (0, 4): -7, (2, 1): 11, (1, 0): 13})
    c, d, B, G = check.pieces(q)
    assert (c, d) == (-5, 8) and B == {(1, 1): 11, (0, 0): 13}
    assert G == {(0, 0): 7, (0, 2): 7, (0, 1): -5}


def test_a_matrix_of_h_that_is_not_symmetric_is_an_internal_error():
    p = [vector({(0, 0): 1}), vector({(1, 0): 1})]
    with pytest.raises(ArithmeticError):
        check.norm_and_energy(p, [vector({(0, 0): 1}), vector({(0, 0): 1})], F(1))


@pytest.mark.parametrize("P, Q, low, high", [((2, 0, 3), (1, 0, 1), 2, 3), ((2, 1, 2), (1, 0, 1), 1, 3), ((1, 0, 1), (1, 0, 1), 1, 1), ((8, 0, 3), (2, 0, 3), 1, 4)])
def test_eigenvalues(P, Q, low, high):
    for (a, b), true in zip(check.eigenvalues(tuple(map(F, P)), tuple(map(F, Q))), (low, high)):
        assert a <= true <= b <= a + F(1, 10**28)


def test_eigenvalues_of_an_indefinite_matrix_are_an_internal_error():
    for P, Q in (((-1, 0, 1), (1, 0, 1)), ((1, 0, 1), (1, 1, 1))):
        with pytest.raises(ArithmeticError):
            check.eigenvalues(tuple(map(F, P)), tuple(map(F, Q)))


def test_imports_and_no_floats():
    tree = ast.parse(SOURCE)
    imported = {n.module if isinstance(n, ast.ImportFrom) else n.names[0].name for n in ast.walk(tree)
                if isinstance(n, (ast.Import, ast.ImportFrom))}
    assert imported == {"json", "sys", "fractions", "math", "chemcert.source", "chemcert.twoel.h2plus_check"}
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)
                or isinstance(n, ast.Name) and n.id == "float" or isinstance(n, ast.Assert)]


# ------------------------------------------------------- files

@pytest.fixture(scope="module")
def proven():
    return check.intervals(check.read(FILE.read_bytes()))


def test_certificate_in_a_process(proven):
    done = subprocess.run([sys.executable, "-I", CHECKER, FILE], capture_output=True, text=True, timeout=60)
    assert done.returncode == 0 and not done.stderr
    lines = done.stdout.splitlines()
    assert "ZA = 2 and ZB = 1 at R = 73/50 bohr" in lines[0] and lines[2].endswith("= -9/8")
    certificate = check.read(FILE.read_bytes())
    for (low, high), line in zip(proven, lines[3:5]):
        printed = line.split()
        assert F(printed[0]) <= low < high <= F(printed[-1]) < low + F(1, 10**6)
    for exact, line in zip(check.for_two_electrons(certificate)[3:], lines[5:7]):
        assert exact - F(1, 10**9) < F(line.split()[4]) <= exact
    assert "Assumed: nuclei are fixed points" in done.stdout


@pytest.mark.parametrize("content, code", [(POOR, 1), ({}, 2)])
def test_exit_codes_of_the_process(tmp_path, content, code):
    (tmp_path / "c.json").write_text(json.dumps(content))
    done = subprocess.run([sys.executable, "-I", CHECKER, tmp_path / "c.json"], capture_output=True, text=True, timeout=60)
    assert done.returncode == code and not done.stderr


def test_a_worse_vector_gives_a_wider_interval(proven):
    old, changed = proven, cert()
    changed["vectors"][0][1][2] += 10**13
    new = check.intervals(check.read(json.dumps(changed).encode()))
    assert new[0][0] < old[0][0] < old[0][1] < new[0][1]


GOOD = FILE.read_bytes()
SMALL_FILE = json.dumps({"format": check.FORMAT} | dict(zip(("ZA", "ZB", "R", "exponent"), map(str, SMALL)))
                        | {"vectors": [[[i, j, int(c)] for (i, j), c in p.items()] for p in SMALL[4]]})


def first(*terms):
    return cert() | {"vectors": [list(terms), [[0, 1, 1]]]}


MALFORMED = {
    "a bound in the file": cert() | {"g": "-3"},
    "a separator in the file": cert() | {"separator": "-1/2"},
    "a hypothesis in the file": cert() | {"negative_definite": True},
    **{f"{name} missing": {k: v for k, v in cert().items() if k != name} for name in cert()},
    "duplicate key": GOOD.replace(b'"ZA": "2",', b'"ZA": "2", "ZA": "1",'),
    "wrong format": cert() | {"format": "h2plus-1"},
    **{f"{name} = {value!r}": cert() | {name: value} for name in ("ZA", "ZB", "R", "exponent")
       for value in ("0", "-1", "1/0", "1.5", "", 2, 1.5, True, None, ["2"], "2\n")},
    "one vector": cert() | {"vectors": cert()["vectors"][:1]},
    "three vectors": cert() | {"vectors": cert()["vectors"] + [[[0, 0, 1]]]},
    "vectors not a list": cert() | {"vectors": {"1": [[0, 0, 1]]}},
    "no terms": first(),
    "zero vector": first([0, 0, 0], [1, 0, 0]),
    "duplicate term": first([0, 0, 1], [0, 0, 2]),
    "term too short": first([0, 0]),
    "float coefficient": first([0, 0, 1.0]),
    "NaN": first([0, 0, float("nan")]),
    "boolean coefficient": first([0, 0, True]),
    "text coefficient": first([0, 0, "1"]),
    "negative power": first([-1, 0, 1]),
    "power too high": first([0, 61, 1]),
    "coefficient too large": first([0, 0, 10**80 + 1]),
    "too many terms": first(*([i, j, 1] for i in range(41) for j in range(10))),
    "a list": [],
    "empty file": b"",
    "cut off": GOOD[:-10],
    "text after the end": GOOD + b"{}",
    "not UTF-8": b"\xff\xfe" + GOOD,
    "too large": GOOD + b" " * 10**6,
    "nested deeply": b"[" * 200000,
}


@pytest.mark.parametrize("fault", MALFORMED)
def test_malformed_file_is_refused(tmp_path, capsys, fault):
    assert run(tmp_path, MALFORMED[fault]) == 2
    out, err = capsys.readouterr()
    assert out.startswith("REFUSED: ") and out.count("\n") == 1 and not err


def test_missing_file_and_wrong_usage(tmp_path, capsys):
    assert check.main([str(tmp_path / "none.json")]) == check.main([]) == check.main([str(FILE)] * 2) == 2
    assert "<=" not in capsys.readouterr().out


@pytest.mark.parametrize("broken", ["apply_h", "split", "intervals", "shifts", "up", "down"])
def test_internal_error_has_its_own_exit_code_and_prints_no_bound(tmp_path, monkeypatch, capsys, broken):
    def fail(*_):
        raise ZeroDivisionError("seeded")
    (tmp_path / "c.json").write_text(SMALL_FILE)
    assert check.main([str(tmp_path / "c.json")]) == 0 and capsys.readouterr().out
    monkeypatch.setattr(check, broken, fail)
    with pytest.raises(SystemExit) as end:
        source.run(lambda: check.main([str(tmp_path / "c.json")]))                             # as in the last line of the program
    out, err = capsys.readouterr()
    assert end.value.code == 3 and not out and err.splitlines()[-1].startswith("INTERNAL ERROR, nothing proven: ")


def test_search_writes_an_accepted_certificate(tmp_path, monkeypatch):
    path = tmp_path / "found.json"
    monkeypatch.setattr(sys, "argv", ["heh2plus_find.py", "2", "1", "73/50", str(path), "-M", "3", "-K", "5", "--grid", "7/5"])
    find.main()
    assert check.main([str(path)]) == 0
    assert check.read(path.read_bytes()) == SMALL
