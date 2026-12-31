"""The checker of proven energy intervals for two electrons and one nucleus, src/chemcert/twoel/he_check.py.

Every CHECK takes the checker as an argument, so that the same checks also run on copies with a seeded error; test_seeded_error
says which of them notice it. Nothing here compares with he.py. Reference: Z = 1, 2, 3 in Table 1 of arXiv:2608.10695
(Olivares-Pilon et al. 2026; read December 2026), which states that all digits printed are exact."""
import ast
import importlib.util
import json
import subprocess
import sys
from fractions import Fraction
from functools import lru_cache
from math import comb, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx, fmpq
from plain_imports import PlainImports
from scipy.integrate import dblquad

from chemcert import source

DIR = Path(__file__).resolve().parents[1] / "src" / "chemcert" / "twoel"
EXPERIMENTS = DIR.parents[2] / "experiments" / "twoel"
SOURCE = (DIR / "he_check.py").read_text()
LITERATURE = {1: "-0.527751016544377", 2: "-2.90372437703412", 3: "-7.27991341266931"}


def load(source, name="he_check_copy"):
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader(name, None))
    exec(compile(source, name, "exec"), module.__dict__)
    return module


checker = load(SOURCE)


@pytest.fixture(autouse=True)
def precision():
    before = ctx.prec
    yield
    ctx.prec = before


def exact(text):
    whole, _, digits = text.partition(".")
    return fmpq(int(whole + digits), 10 ** len(digits))


def close(got, want, rel=1e-9):
    return abs(got - want) <= rel * abs(want)


def number(triple):
    c0, c1, c2 = triple
    ctx.prec = 500
    return float(arb(c0) + arb(c1) * arb(2).log() + arb(c2) * arb.pi() ** 2)


# ---- the forms by quadrature in other coordinates: r1 = R cos(alpha), r2 = R sin(alpha), and the angle between them ----

def trial_and_h(terms, a, z, r1, r2, c, u):
    """f and H f without exp(-a(r1+r2)), from the Laplacians of r1^p exp(-a r1) and u^k and their cross term."""
    f = hf = 0
    for (i, j, k), coefficient in terms.items():
        for m in range(i + 1):
            for n in range(j + 1):                                             # (r1+r2)^i (r2-r1)^j, multiplied out
                p, q = m + n, i + j - m - n
                g = coefficient * comb(i, m) * comb(j, n) * (-1) ** n * r1 ** p * r2 ** q
                f = f + g * u ** k
                for r, other, e in ((r1, r2, p), (r2, r1, q)):
                    laplacian = (e * (e + 1) / r ** 2 - 2 * a * (e + 1) / r + a * a) * u ** k
                    laplacian = laplacian + k * (k + 1) * u ** (k - 2.0) + 2 * (e / r - a) * k * u ** (k - 2.0) * (r - other * c)
                    hf = hf - g * laplacian / 2
    return f, hf + (1 / u - z / r1 - z / r2) * f


@lru_cache(None)
def quadrature(terms, a, z):
    """<f|f>, <f|Hf>, <Hf|Hf>. With alpha = pi/4 - beta and cos(angle) = 1 - w^2, u^2 = R^2 (2 sin(beta)^2 + w^2 cos(2 beta)): the
    electrons meet at beta = w = 0, and splitting the rectangle into two triangles there makes the integrand smooth."""
    x, wx = np.polynomial.legendre.leggauss(40)
    x, wx = (x + 1) / 2, wx / 2
    y, wy = np.polynomial.laguerre.laggauss(24)
    far, near, y = x[:, None, None], x[None, :, None], y[None, None, :]
    out = np.zeros(3)
    for beta, w in ((far, far * near), (far * near, far)):
        beta, w = beta * pi / 4, w * sqrt(2)
        cos, sin, c = np.cos(pi / 4 - beta), np.sin(pi / 4 - beta), 1 - w ** 2
        R = y / (2 * a * (cos + sin))
        u = R * np.sqrt(2 * np.sin(beta) ** 2 + w ** 2 * np.cos(2 * beta))
        f, hf = trial_and_h(dict(terms), a, z, R * cos, R * sin, c, u)
        weight = 2 * 8 * pi ** 2 * R ** 5 * (cos * sin) ** 2 * 2 * w / (2 * a * (cos + sin)) * far * (pi / 4 * sqrt(2))
        weight = weight * wx[:, None, None] * wx[None, :, None] * wy[None, None, :]
        out += [np.sum(weight * v) for v in (f * f, f * hf, hf * hf)]
    return out


@lru_cache(None)
def double_integral(j, k, singular):
    """Over x < y < 1, x first; the checker's formulas come from the other order."""
    if singular:
        return dblquad(lambda v, y: y ** (j + k) * v ** j / (1 - (y * v) ** 2), 0, 1, 0, 1, epsabs=1e-10, epsrel=1e-10)[0]
    return dblquad(lambda x, y: x ** j * y ** k, 0, 1, 0, lambda y: y, epsabs=1e-11)[0]


# ---- the checks ----

CASES = [({(0, 0, 0): 1}, "2", 2), ({(0, 0, 1): 1}, "3/2", 2), ({(0, 2, 0): 1}, "2", 2), ({(1, 0, 0): 1}, "1", 1),
         ({(0, 0, 0): 3, (0, 0, 1): 1, (0, 2, 0): -2, (1, 0, 0): 1}, "9/5", 2),
         ({(0, 0, 0): 1, (0, 2, 1): 2, (1, 0, 2): -1, (2, 2, 0): 1, (0, 0, 3): 1}, "5/2", 3)]


def rational(text):
    top, _, bottom = text.partition("/")
    return fmpq(int(top), int(bottom or 1))


def integrals(m):
    return all(close(float(arb(m.regular_angle(j, k))), double_integral(j, k, False)) for j in (0, 2, 4) for k in range(4)) and \
        all(close(number(m.singular_angle(j, k)), double_integral(j, k, True), 1e-7) for j in (0, 2, 4) for k in range(5))


def quadratic_forms(m):
    """Each form by itself, with the factor 2 pi^2 of the volume element."""
    for terms, exponent, z in CASES:
        a = rational(exponent)
        norm, energy, square = m.forms({key: fmpq(c) for key, c in terms.items()}, a, z)
        got = 2 * pi ** 2 * np.array([number((norm, 0, 0)), number((energy, 0, 0)), number(square)])
        want = quadrature(tuple(terms.items()), float(arb(a)), z)
        if not all(close(g, w, 1e-8) for g, w in zip(got, want)):
            return False
    return True


def one_function(m):
    """By hand, for exp(-a(r1+r2)): H f = (-a^2 + (a-Z)(1/r1+1/r2) + 1/r12) f, and the averages are <1/r1> = a, <1/r1^2> = 2a^2,
    <1/(r1 r2)> = a^2, <1/r12> = 5a/8, <1/(r1 r12)> = 3a^2/4, <1/r12^2> = 2a^2/3."""
    for a, z in ((fmpq(27, 16), 2), (fmpq(2), 2), (fmpq(5, 3), 3)):
        norm, energy, square = m.forms({(0, 0, 0): fmpq(1)}, a, z)
        b = a - z
        want = a ** 4 - 2 * a ** 2 * (2 * a * b + 5 * a / 8) + 6 * a ** 2 * b ** 2 + 3 * a ** 2 * b + 2 * a ** 2 / 3
        if energy != (a ** 2 - 2 * z * a + 5 * a / 8) * norm or abs(number(square) / float(arb(norm)) - float(arb(want))) > 1e-12:
            return False
        if square[1] or square[2] or square[0] != want * norm:                 # log 2 and pi^2 cancel here
            return False
    return True


def no_repulsion(m):
    """Without 1/r12 and with a = Z the trial function is an eigenfunction: energy -Z^2, variance zero, exactly."""
    for z in (1, 2, 3):
        norm, energy, square = m.forms({(0, 0, 0): fmpq(1)}, fmpq(z), z, repulsion=0)
        if energy != -z * z * norm or square != (z ** 4 * norm, 0, 0):
            return False
    return True


def certificate(z):
    return checker.read((DIR / "certificates" / f"he-{z}.json").read_bytes())


def literature(m):
    """The proven interval contains the published energy and is narrower than 0.1 mHa."""
    for z in (2, 3):
        result = m.bounds(certificate(z))
        if result is None:
            return False
        L, U = m.below(result[0]), result[1]
        if not L < exact(LITERATURE[z]) < U or U - L > fmpq(1, 10000):
            return False
    return True


H_MINUS = {"exponent": "682/1000", "terms": [[0, 0, 0, "10000"], [1, 0, 0, "-1704"], [0, 0, 1, "2755"], [2, 0, 0, "105"],
                                             [0, 2, 0, "651"], [1, 0, 1, "-168"], [0, 0, 2, "-5"]]}


def h_minus(m):
    """E(H-) = -0.5278 is above rho = -0.625: no bound."""
    return m.bounds((1, checker.trial(H_MINUS, "upper"), checker.trial(H_MINUS, "temple"))) is None


def second_level(m):
    """rho is the second lowest sum of two levels -Z^2/(2 n^2), and is not above -Z^2/2, where the continuum starts."""
    for z in (1, 2, 3, 7):
        levels = [-fmpq(z * z, 2 * n * n) for n in range(1, 6)]
        sums = sorted({x + y for x in levels for y in levels})
        if m.separator(z) != sums[1] or not sums[1] < levels[0]:
            return False
    return True


CHECKS = (integrals, quadratic_forms, one_function, no_repulsion, literature, h_minus, second_level)


@pytest.mark.parametrize("check", CHECKS, ids=lambda check: check.__name__)
def test_checker(check):
    assert check(checker)


# ---- seeded errors ----

SEEDED = {
    "sign of the t f_t term": ("(4, times({(0, 1, 1): 1}, ft))", "(-4, times({(0, 1, 1): 1}, ft))",
                               {"quadratic_forms", "literature", "h_minus"}),
    "sign of the s f_s term": ("(-4, times({(1, 0, 1): 1}, fs))", "(4, times({(1, 0, 1): 1}, fs))",
                               {"quadratic_forms", "one_function", "no_repulsion", "literature", "h_minus"}),
    "sign of the f_su term": ("(-2, times({(1, 0, 2): 1", "(2, times({(1, 0, 2): 1", {"quadratic_forms", "literature", "h_minus"}),
    "sign of 1/r12": ("(repulsion, times(S2_T2, F))", "(-repulsion, times(S2_T2, F))",
                      {"quadratic_forms", "one_function", "literature", "h_minus"}),
    "factor 2 in the volume element, norm only": ("regular(times(times(F, F), W), a)", "2 * regular(times(times(F, F), W), a)",
                                                  {"quadratic_forms", "one_function", "no_repulsion", "literature"}),
    "factor 2 in the volume element, <Hf|Hf> only": ("singular(times(N, N), a)", "singular(times(times(N, N), {(0, 0, 0): 2}), a)",
                                                     {"quadratic_forms", "one_function", "no_repulsion", "literature"}),
    "factor 2 in the volume element, all forms": (
        "return regular(times(times(F, F), W), a), regular(times(F, N), a), singular(times(N, N), a)",
        "return 2 * regular(times(times(F, F), W), a), 2 * regular(times(F, N), a), tuple(2 * c for c in singular(times(N, N), a))",
        {"quadratic_forms"}),
    "rho too high by 0.5": ("return -fmpq(5, 8) * Z * Z", "return -fmpq(5, 8) * Z * Z + fmpq(1, 2)", {"h_minus", "second_level"}),
    "pi^2/8 replaced by pi^2/6": ("fmpq(1, 8)", "fmpq(1, 6)", {"integrals", "quadratic_forms", "literature"}),
    "one term too few before log 2": ("range(1, j + k)", "range(1, j + k - 1)",
                                      {"integrals", "quadratic_forms", "one_function", "literature"}),
}


@pytest.mark.parametrize("name", SEEDED)
def test_seeded_error(name):
    old, wrong, noticed_by = SEEDED[name]
    assert SOURCE.count(old) == 1
    mutant = load(SOURCE.replace(old, wrong))
    assert {check.__name__ for check in CHECKS if not check(mutant)} == noticed_by


# ---- the program ----

@pytest.mark.parametrize("z", (2, 3))
def test_output(z, capsys):
    assert checker.main([str(DIR / "certificates" / f"he-{z}.json")]) == 0
    lines = capsys.readouterr().out.splitlines()
    L, U = (exact(word) for word in lines[1].split() if "." in word)
    low, high = (exact(word) for word in lines[2].split()[2:7] if "." in word)
    lower, upper = checker.bounds(certificate(z))
    step = fmpq(1, 10 ** 9)
    assert L <= checker.below(lower) < L + 2 * step and U - step < upper <= U                    # rounded outwards
    assert (low, high) == (-fmpq(z * z, 2) - U, -fmpq(z * z, 2) - L)
    assert "Assumptions" in lines[3]


def test_unknown_prints_no_interval(tmp_path, capsys):
    path = tmp_path / "h-minus.json"
    path.write_text(json.dumps({"format": checker.FORMAT, "Z": 1, "upper": H_MINUS, "temple": H_MINUS}))
    norm, energy, _ = checker.forms(*checker.trial(H_MINUS, "upper"), 1)
    assert exact(LITERATURE[1]) < energy / norm < -fmpq(5, 10)                                    # a good trial function
    assert checker.main([str(path)]) == 1
    out = capsys.readouterr().out
    assert out.startswith("UNKNOWN") and "<=" not in out and "." not in out.replace("he_check.py", "")


def test_rounding():
    assert checker.decimal(fmpq(-1, 3), False) == "-0.333333334" and checker.decimal(fmpq(-1, 3), True) == "-0.333333333"
    assert checker.decimal(fmpq(2, 3), False) == "0.666666666" and checker.decimal(fmpq(2, 3), True) == "0.666666667"
    assert checker.decimal(fmpq(-1, 10 ** 12), True) == "0.000000000" and checker.decimal(fmpq(-5, 2), False) == "-2.500000000"
    wide = arb(-3, 0.25)
    assert exact("-3.26") < checker.below(wide) <= exact("-3.25")
    with pytest.raises(ArithmeticError):
        checker.below(arb("nan"))


def test_checker_has_no_floats_and_no_other_imports():
    tree = ast.parse(SOURCE)
    imported = {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)} | {
        a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert imported == {"json", "re", "sys", "math", "fractions", "flint", "chemcert.source"}
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id == "float"]
    assert len(SOURCE.splitlines()) <= 250


# ---- the interval as a value ----

@pytest.mark.parametrize("Z, L, U", ((2, "-2.903759580", "-2.903724105"), (3, "-7.279935371", "-7.279913170")))
def test_interval_is_the_printed_one(Z, L, U, capsys):
    ends = checker.interval(certificate(Z))
    assert ends == (Fraction(L), Fraction(U)) and {type(x) for x in ends} == {Fraction}
    lower, upper = checker.bounds(certificate(Z))
    assert ends[0] <= Fraction(str(checker.below(lower))) and Fraction(str(upper)) <= ends[1]
    assert checker.main([str(DIR / "certificates" / f"he-{Z}.json")]) == 0
    assert f"ground state energy  {L} <= E <= {U}\n" in capsys.readouterr().out


def test_no_interval_if_nothing_is_proven():
    value = valid()
    value["temple"] = {"exponent": "1/10", "terms": [[0, 0, 0, "1"]]}
    assert checker.interval(checker.read(json.dumps(value).encode())) is None


@pytest.mark.parametrize("part", ("upper", "temple"))
def test_a_term_with_coefficient_zero_changes_no_bound(part):
    value = valid()
    assert [3, 2, 9] not in [term[:3] for term in value[part]["terms"]]
    value[part]["terms"].append([3, 2, 9, "0"])
    changed_bounds, old = checker.bounds(checker.read(json.dumps(value).encode())), checker.bounds(certificate(2))
    assert checker.below(changed_bounds[0]) == checker.below(old[0]) and changed_bounds[1] == old[1]


# ---- changed certificates ----

def valid():
    return json.loads((DIR / "certificates" / "he-2.json").read_text())


@pytest.mark.parametrize("part", ("upper", "temple"))
def test_one_coefficient_changed(part):
    value = valid()
    term = value[part]["terms"][1]
    term[3] = str(int(term[3]) * 1001 // 1000)
    lower, upper = checker.bounds(checker.read(json.dumps(value).encode()))
    old_lower, old_upper = checker.bounds(certificate(2))
    assert checker.below(lower) < exact(LITERATURE[2]) < upper
    if part == "upper":
        assert upper > old_upper                                               # the old vector was the best one
    else:
        assert checker.below(lower) < checker.below(old_lower)


def changed(path, new):
    value = valid()
    *way, last = path
    place = value
    for step in way:
        place = place[step]
    place[last] = new
    return json.dumps(value)


TERM = ("upper", "terms", 0)
MALFORMED = {
    "not JSON": "{",
    "not an object": "[]",
    "not ASCII": '{"format": "\u00e9"}',
    "nested too deeply": "[" * 100000,
    "NaN": changed(("Z",), float("nan")),
    "NaN as the format": changed(("format",), float("nan")),
    "NaN as the exponent": changed(("temple", "exponent"), float("nan")),
    "NaN as a power": changed(TERM, [float("nan"), 0, 8, "1"]),
    "NaN as a coefficient": changed(TERM, [0, 0, 8, float("nan")]),
    "infinity as a coefficient": changed(TERM, [0, 0, 8, float("inf")]),
    "NaN as a term": changed(TERM, float("nan")),
    "unknown key": changed(("comment",), "x"),
    "unknown key inside": changed(("upper", "rho"), "-2"),
    "missing key": json.dumps({key: v for key, v in valid().items() if key != "temple"}),
    "key given twice": json.dumps(valid())[:-1] + ', "Z": 3}',
    "key given twice inside": json.dumps(valid()).replace('"upper": {', '"upper": {"exponent": "2", '),
    "wrong format": changed(("format",), "other"),
    "Z zero": changed(("Z",), 0),
    "Z negative": changed(("Z",), -2),
    "Z too large": changed(("Z",), 101),
    "Z a float": changed(("Z",), 2.0),
    "Z a string": changed(("Z",), "2"),
    "Z true": changed(("Z",), True),
    "exponent zero": changed(("temple", "exponent"), "0"),
    "exponent negative": changed(("temple", "exponent"), "-5/2"),
    "exponent a float": changed(("temple", "exponent"), 2.5),
    "exponent a decimal": changed(("temple", "exponent"), "2.5"),
    "denominator zero": changed(("temple", "exponent"), "5/0"),
    "exponent with newline": changed(("temple", "exponent"), "5/2\n"),
    "no terms": changed(("upper", "terms"), []),
    "terms an object": changed(("upper", "terms"), {}),
    "too many terms": changed(("upper", "terms"), [[0, 0, 0, "1"]] * 1001),
    "all coefficients zero": changed(("upper", "terms"), [[0, 0, 0, "0"], [1, 0, 0, "0/3"]]),
    "term too short": changed(TERM, [0, 0, "1"]),
    "power negative": changed(TERM, [-1, 0, 8, "1"]),
    "power of t odd": changed(TERM, [0, 1, 0, "1"]),
    "power too large": changed(TERM, [31, 0, 0, "1"]),
    "power absurd": changed(TERM, [10 ** 30, 0, 0, "1"]),
    "sum of powers too large": changed(TERM, [11, 10, 10, "1"]),
    "power a float": changed(TERM, [0.0, 0, 0, "1"]),
    "power true": changed(TERM, [True, 0, 8, "1"]),
    "coefficient a float": changed(TERM, [0, 0, 0, 1.0]),
    "coefficient a number": changed(TERM, [0, 0, 0, 1]),
    "coefficient in other digits": changed(TERM, [0, 0, 0, "\u0661"]),
    "coefficient too long": changed(TERM, [0, 0, 0, "1" * 201]),
    "powers given twice": changed(("upper", "terms", 1), [0, 0, 0, "1"]),
    "too many bytes": json.dumps(valid()) + " " * 1_000_000,
}


@pytest.mark.parametrize("name", MALFORMED)
def test_malformed_certificate_is_refused(name, tmp_path, capsys):
    path = tmp_path / "bad.json"
    path.write_text(MALFORMED[name], encoding="utf-8")
    assert checker.main([str(path)]) == 2
    assert capsys.readouterr().out.startswith("REFUSED: ")


def test_missing_file_and_wrong_usage(tmp_path, capsys):
    assert checker.main([str(tmp_path / "none.json")]) == 2
    assert checker.main([]) == 2 and checker.main(["a", "--repulsion=0"]) == 2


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


@pytest.mark.parametrize("name, error", (("bounds", ArithmeticError("norm not positive")), ("bounds", MemoryError()),
                                         ("read", RuntimeError("two\nlines")), ("below", ArithmeticError("no finite enclosure"))))
def test_internal_error(name, error, monkeypatch, capsys):
    def fail(*_):
        raise error
    monkeypatch.setattr(checker, name, fail)
    code = ended(checker, str(DIR / "certificates" / "he-2.json"))
    assert_internal_error(code, *capsys.readouterr())


@pytest.mark.parametrize("good", range(6))
def test_no_verdict_if_a_number_cannot_be_formatted(good, monkeypatch, capsys):
    """The first `good` of the six numbers (the two ends of the interval, then what is printed) are formatted, the next one is not."""
    calls, decimal = [], checker.decimal

    def fail_later(x, up):
        calls.append(x)
        if len(calls) > good:
            raise ValueError("cannot format")
        return decimal(x, up)
    monkeypatch.setattr(checker, "decimal", fail_later)
    code = ended(checker, str(DIR / "certificates" / "he-2.json"))
    assert_internal_error(code, *capsys.readouterr())
    assert len(calls) == good + 1


def test_flint_missing():
    program = "import runpy, sys; sys.modules['flint'] = None; sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
    done = subprocess.run([sys.executable, "-c", program, str(DIR / "he_check.py"), str(DIR / "certificates" / "he-2.json")],
                          capture_output=True, text=True)
    assert_internal_error(done.returncode, done.stdout, done.stderr)


# ---- the search ----

def test_search_makes_a_certificate(monkeypatch, tmp_path):
    with PlainImports(EXPERIMENTS):
        import he_find
    monkeypatch.setattr(he_find.he, "potential", he_find.he.potential)         # find() replaces it; undone afterwards
    path = tmp_path / "small.json"
    he_find.write(he_find.find(2, 1), path)
    lower, upper = checker.bounds(checker.read(path.read_bytes()))
    assert checker.below(lower) < exact(LITERATURE[2]) < upper < exact("-2.89")
