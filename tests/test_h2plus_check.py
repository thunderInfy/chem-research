"""The checker of exact bounds for H2+ (src/chemcert/twoel/h2plus_check.py): other routes to the same numbers, an exact case, refused
files, and a table of errors put into a copy of the checker with the tests that notice them."""
import ast
import json
import subprocess
import sys
import types
from fractions import Fraction as F
from math import atanh, exp, factorial, pi
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from chemcert import source

DIR = Path(__file__).resolve().parents[1] / "src" / "chemcert" / "twoel"
EXPERIMENTS = DIR.parents[2] / "experiments" / "twoel"
CHECKER = DIR / "h2plus_check.py"
SOURCE = CHECKER.read_text()
FILES = {F(7, 5): DIR / "certificates" / "h2plus-R1.4.json", F(2): DIR / "certificates" / "h2plus-R2.0.json"}
# R = 2, lowest even level. notes/two-electron-scoping.md quotes -1.1026342145, from arXiv:2107.01228 (there -1.1026342144949). Our interval is
# narrower than the last digit of either, so the enclosure is tested with twice the value of Liu, arXiv:2608.25760v2, Sec. 1 (unit 2 hartree).
QUOTED, SHARP = F("-1.1026342145"), 2 * F("-0.5513171072474732307544844726591705800970")


def module(source):
    out = types.ModuleType("h2plus_check_copy")
    exec(compile(source, "h2plus_check_copy", "exec"), out.__dict__)
    return out


check = module(SOURCE)


def bounds(m, path):
    R, *levels = m.read(path.read_bytes())
    return R, *(m.enclose(p, a, R, parity) for parity, (a, p) in enumerate(levels))


# ------------------------------------------------------- probes: functions of a checker, used on the original and on wrong copies

def rational_vector(terms):
    return {k: F(v) for k, v in terms.items()}


SMALL = [(F(7, 5), F(11, 10), 0, rational_vector({(0, 0): 10, (0, 2): 3, (1, 0): 1, (1, 2): -1})),
         (F(2), F(6, 5), 1, rational_vector({(0, 1): 10, (0, 3): 1, (1, 1): 3})),
         (F(7, 5), F(6), 0, rational_vector({(0, 0): 1})),                # concentrated at the nuclei, where D < 1
         # Found by a search. Without the term c^2/D the "bound" of the fourth is 0.18 of its variance, and with a norm without the
         # factor D that of the fifth is 0.75 of its variance. So these two errors break the inequality, not only the recorded ratio.
         (F(7, 5), F(1, 2), 1, rational_vector({(0, 1): 535, (0, 3): 24, (1, 1): -1000})),
         (F(7, 5), F(14), 1, rational_vector({(0, 1): 2, (0, 3): 27, (0, 5): 53, (0, 7): -456, (0, 9): 318, (1, 1): 350, (1, 3): -1000}))]
RATIOS = (22.381, 8.4542, 14.633, 9.3568, 2.6660)        # variance bound / variance: not needed to be this large, but a change must be noticed


def by_quadrature(R, a, parity, p):
    """<f, f>, E and |(h - E) f|^2/<f, f> in spherical coordinates (r, u = cos) around nucleus A, over the half of space on A's side.
    f is a function F(rA, rB), and h f comes from fourth-order differences of F in rA and rB."""
    R, a = float(R), float(a)
    x, w = np.polynomial.legendre.leggauss(60)
    r, u, weight = [], [], []
    for lo, hi in ((0, R / 2), (R / 2, 2 * R), (2 * R, 6 * R), (6 * R, 20 * R), (20 * R, 40 * R)):
        rr = lo + (hi - lo) * (x + 1) / 2
        low = np.where(rr <= R / 2, -1, -R / (2 * rr))                    # the plane between the nuclei
        uu = low[:, None] + (1 - low)[:, None] * (x + 1) / 2
        r.append(np.broadcast_to(rr[:, None], uu.shape).ravel())
        u.append(uu.ravel())
        weight.append((2 * 2 * pi * rr[:, None] ** 2 * (w * (hi - lo) / 2)[:, None] * (1 - low)[:, None] / 2 * w).ravel())
    r, u, weight = map(np.concatenate, (r, u, weight))
    s = np.sqrt(r * r + R * R + 2 * r * R * u)                            # rB
    h = min(4e-3, 0.02 / a)                                               # the step of the differences

    def f(ra, rb):
        t, y = (ra + rb) / R - 1, (ra - rb) / R
        return np.exp(-a * t) * sum(float(c) * t**i * y**j for (i, j), c in p.items())

    first, second = {1: 8 / 12, -1: -8 / 12, 2: -1 / 12, -2: 1 / 12}, {0: -30 / 12, 1: 16 / 12, -1: 16 / 12, 2: -1 / 12, -2: -1 / 12}
    fa = sum(c * f(r + k * h, s) for k, c in first.items()) / h
    fb = sum(c * f(r, s + k * h) for k, c in first.items()) / h
    faa = sum(c * f(r + k * h, s) for k, c in second.items()) / h**2
    fbb = sum(c * f(r, s + k * h) for k, c in second.items()) / h**2
    fab = sum(c * d * f(r + k * h, s + m * h) for k, c in first.items() for m, d in first.items()) / h**2
    cosine = (r * r + s * s - R * R) / (2 * r * s)                        # between the gradients of rA and rB
    laplace = faa + fbb + 2 * cosine * fab + 2 * fa / r + 2 * fb / s
    value = f(r, s)
    hf = -laplace / 2 - value / r - value / s
    norm = (weight * value**2).sum()
    energy = (weight * value * hf).sum() / norm
    return norm, energy, (weight * (hf - energy * value) ** 2).sum() / norm


QUADRATURE = [by_quadrature(*case) for case in SMALL]


def ratios(m):
    out = []
    for (R, a, parity, p), (norm, energy, variance) in zip(SMALL, QUADRATURE):
        mine, bound = m.energy_and_variance(p, a, R, parity)
        assert float(mine) == pytest.approx(energy, rel=1e-7)
        out.append(float(bound) / variance)
    return out


def probe_quadrature(m):
    """Energy equal, and the variance bound is at least the variance."""
    assert min(ratios(m)) >= 1


def probe_ratio(m):
    """The variance bound is as far above the variance as it was when this test was written."""
    assert ratios(m) == pytest.approx(RATIOS, rel=1e-3)


def probe_eigenfunction(m):
    """exp(-rA - rB) = exp(-R xi) is an eigenfunction, level -2, of h - 2 (1 - y^2)/D. The bounded extra term exists in this test only."""
    original = m.apply_h
    m.apply_h = lambda p, a, R: m.add(original(p, a, R), m.times(-2, m.mul(m.Y2, p)))
    try:
        for R in (F(7, 5), F(1, 3)):
            assert m.energy_and_variance({(0, 0): F(1)}, R, R, 0) == (-2, 0)
    finally:
        m.apply_h = original


def probe_one_nucleus(m):
    """exp(-rA) = exp(-R (xi + y)/2) with nucleus B removed: level -1/2. The Taylor polynomial of exp(-R y/2) of degree n replaces the
    factor that the ansatz lacks. Every power of y in D (h + 1/2) f up to n - 2 must then vanish exactly."""
    R, n = F(7, 5), 12
    p = {(0, k): (-R / 2) ** k / factorial(k) for k in range(n + 1)}
    back = m.times(4 / R, m.mul(m.XI, p))                                 # removes both nuclei
    only_a = m.times(-2 / R, m.mul(m.add(m.XI, {(0, 1): F(-1)}), p))      # -1/rA = -2 (xi - y)/(R D)
    q = m.add(m.apply_h(p, R / 2, R), back, only_a, m.times(F(1, 2), m.mul(m.D, p)))
    assert q and min(j for _, j in q) > n - 2


def probe_published(m):
    _, even, odd = bounds(m, FILES[F(2)])
    assert even[0] < SHARP < even[1] < even[0] + F(1, 10**11)
    assert abs(even[0] - QUOTED) < F(1, 10**10) and abs(even[1] - QUOTED) < F(1, 10**10)


def probe_separator(m):
    """-1/2 is the separator that the lemma gives: an energy of -0.470 is UNKNOWN, one of -0.547 is not, and Temple's bound uses it."""
    y = {(0, 1): F(1)}
    assert -0.48 < m.energy_and_variance(y, F(1, 8), F(1, 2), 1)[0] < -0.47
    assert m.enclose(y, F(1, 8), F(1, 2), 1) is None
    assert -0.55 < m.energy_and_variance(y, F(7, 20), F(1), 1)[0] < -0.54
    energy, variance = m.energy_and_variance(y, F(7, 20), F(1), 1)
    assert m.enclose(y, F(7, 20), F(1), 1) == (energy - variance / (F(-1, 2) - energy), energy)


def probe_shifts(m):
    R, even, odd = bounds(m, FILES[F(7, 5)])
    e0, rho = m.shifts(R, even, odd)
    assert F("-1.854254") <= e0 < F("-1.854252") and F("-1.069984") <= rho < F("-1.069983")


PROBES = {name[6:]: f for name, f in list(globals().items()) if name.startswith("probe_")}


@pytest.mark.parametrize("name", PROBES)
def test_probe(name):
    PROBES[name](module(SOURCE))


RETURN = "return energy, (2 * c * c * inverse_d(a) + rest) / norm"
MUTANTS = {                              # error: (text, replacement, the probes that notice it)
    "sign of the potential": ("times(-4 / R, mul(XI, p))", "times(4 / R, mul(XI, p))", set(PROBES)),
    "factor 2 in the kinetic term": ("times(-2 / R**2, laplace)", "times(-4 / R**2, laplace)", set(PROBES)),
    "separator -0.4": ("SEPARATOR = Fraction(-1, 2)", "SEPARATOR = Fraction(-2, 5)", {"separator", "shifts"}),
    "separator -0.6": ("SEPARATOR = Fraction(-1, 2)", "SEPARATOR = Fraction(-3, 5)", {"separator", "shifts"}),
    "separator -0.4 in Temple only": ("variance / (SEPARATOR - energy)", "variance / (Fraction(-2, 5) - energy)", {"separator"}),
    "separator -0.6 in Temple only": ("variance / (SEPARATOR - energy)", "variance / (Fraction(-3, 5) - energy)", {"separator"}),
    "variance: 1/D missing": (RETURN, "q = add(hp, times(-energy, dp)); return energy, integral(mul(q, q), a) / norm", {"quadrature", "ratio"}),
    "variance: norm without D": (RETURN, RETURN.replace("/ norm", "/ integral(mul(p, p), a)"), {"quadrature", "ratio"}),
    "variance: term c^2/D missing": (RETURN, "return energy, rest / norm", {"quadrature", "ratio"}),
}


def noticed(source):
    out = set()
    for name, probe in PROBES.items():
        try:
            probe(module(source))
        except (AssertionError, TypeError, ArithmeticError):              # TypeError: a bound that must exist is None
            out.add(name)
    return out


@pytest.mark.parametrize("error", MUTANTS)
def test_seeded_error_is_noticed(error):
    old, new, by = MUTANTS[error]
    assert SOURCE.count(old) == 1
    assert noticed(SOURCE.replace(old, new)) == by


# ------------------------------------------------------- pieces

def test_norm_against_quadrature():
    for (R, a, _, p), (norm, _, _) in zip(SMALL, QUADRATURE):
        volume = 2 * pi * (float(R) / 2) ** 3 * 2                         # angle around the axis, volume element, y < 0
        assert volume * float(check.integral(check.mul(check.D, check.mul(p, p)), a)) == pytest.approx(norm, rel=1e-9)


@pytest.mark.parametrize("a", [F(1, 1000), F(1, 20), F(1, 2), F(8, 5), F(50)])
def test_integral_of_one_over_d(a):
    def inner(t):                                                          # the integral over y
        return exp(-2 * float(a) * t) * atanh(1 / (1 + t)) / (1 + t)
    value = quad(lambda s: 2 * s * inner(s * s), 0, 1)[0] + quad(inner, 1, np.inf, limit=200)[0]
    exact_bound = pi**1.5 / (8 * float(a) ** 0.5)
    assert value < exact_bound < float(check.inverse_d(a)) < exact_bound * 1.001 + 1e-5


def test_decomposition_is_checked(monkeypatch):
    q = {(0, 0): F(1), (0, 4): F(2), (3, 2): F(5)}
    c, B, G = check.split(q, 0)
    assert c == 3 and B == {(2, 2): 5} and G == {(0, 0): -2, (0, 2): -2}
    monkeypatch.setattr(check, "Y2", {(0, 0): F(1), (0, 2): F(-2)})
    with pytest.raises(ArithmeticError):
        check.split(q, 0)
    monkeypatch.undo()
    with pytest.raises(ArithmeticError):                                  # odd powers in the even case
        check.split({(0, 3): F(1)}, 0)


def test_rounding_is_outward():
    third = F(1, 3)
    assert (check.down(third, 3), check.up(third, 3), check.down(-third, 3), check.up(-third, 3)) == ("0.333", "0.334", "-0.334", "-0.333")
    assert check.down(F(-5, 2), 2) == check.up(F(-5, 2), 2) == "-2.50"
    assert F(check.up(F(-1, 10**9), 3)) == 0


def test_only_the_standard_library_and_our_helper_and_no_floats():
    tree = ast.parse(SOURCE)
    imported = {n.module if isinstance(n, ast.ImportFrom) else n.names[0].name for n in ast.walk(tree)
                if isinstance(n, (ast.Import, ast.ImportFrom))}
    assert imported == {"json", "re", "sys", "fractions", "math", "chemcert.source"}
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)
                or isinstance(n, ast.Name) and n.id == "float" or isinstance(n, ast.Assert)]


# ------------------------------------------------------- certificates

@pytest.mark.parametrize("R", FILES)
def test_certificate(R):
    run = subprocess.run([sys.executable, "-I", CHECKER, FILES[R]], capture_output=True, text=True, timeout=60)
    assert run.returncode == 0 and not run.stderr
    _, even, odd = bounds(check, FILES[R])
    assert check.intervals(check.read(FILES[R].read_bytes())) == [even, odd] and {type(x) for x in (*even, *odd)} == {F}
    for (lower, upper), line in zip((even, odd), run.stdout.splitlines()[1:]):
        printed = line.split()
        assert F(printed[0]) <= lower < upper <= F(printed[-1]) and upper - lower < F(1, 10**9)
    assert "Assumed: nuclei are fixed points" in run.stdout


def cert():
    return json.loads(FILES[F(7, 5)].read_text())


def run(tmp_path, content):
    path = tmp_path / "c.json"
    path.write_bytes(content if isinstance(content, bytes) else json.dumps(content).encode())
    return check.main([str(path)])


def test_changed_coefficient_gives_a_wider_interval(tmp_path):
    _, *old = bounds(check, FILES[F(7, 5)])
    for parity, name in enumerate(("even", "odd")):
        changed = cert()
        changed[name]["terms"][1][2] += 10**20
        assert run(tmp_path, changed) == 0
        lower, upper = bounds(check, tmp_path / "c.json")[1 + parity]
        assert lower < old[parity][0] < old[parity][1] < upper


def test_a_term_with_coefficient_zero_changes_no_bound():
    old = check.intervals(check.read(json.dumps(cert()).encode()))
    for parity, name in enumerate(("even", "odd")):
        changed = cert()
        assert [20, 20 + parity] not in [term[:2] for term in changed[name]["terms"]]
        changed[name]["terms"].append([20, 20 + parity, 0])
        assert check.intervals(check.read(json.dumps(changed).encode())) == old


def test_unknown_at_small_distance(tmp_path, capsys):
    """R = 1/10 with p = y: energy above -1/2, no number for the odd level and none for rho."""
    c = cert() | {"R": "1/10", "odd": {"exponent": "1/50", "terms": [[0, 1, 1]]}, "even": {"exponent": "1/10", "terms": [[0, 0, 1]]}}
    assert run(tmp_path, c) == 1
    said = capsys.readouterr().out
    assert "lowest odd level: UNKNOWN" in said and "rho: UNKNOWN" in said and "<= lowest even level <=" in said
    even, odd = check.intervals(check.read((tmp_path / "c.json").read_bytes()))
    assert even[0] < even[1] and odd is None


def test_the_odd_level_itself_is_below_the_separator_at_small_distance():
    """So UNKNOWN is a statement about the vector: p = (1 + t) y, near the 2p function of He+, has an energy below -1/2 at R = 1/10."""
    xi_y = {(0, 1): F(1), (1, 1): F(1)}
    lower, upper = check.enclose(xi_y, F(1, 20), F(1, 10), 1)
    assert lower < upper < F("-0.5006")


def test_swapped_parity_is_refused(tmp_path, capsys):
    c = cert()
    c["even"], c["odd"] = c["odd"], c["even"]
    assert run(tmp_path, c) == 2
    assert "wrong parity" in capsys.readouterr().out


def level(**change):
    return cert() | {"even": cert()["even"] | change}


GOOD = FILES[F(7, 5)].read_bytes()
MALFORMED = {
    "unknown key": cert() | {"note": "x"},
    "unknown key in a level": level(note="x"),
    "missing key": {k: v for k, v in cert().items() if k != "odd"},
    "duplicate key": GOOD.replace(b'"R": "7/5",', b'"R": "7/5", "R": "7/5",'),
    "duplicate term": level(terms=[[0, 0, 1], [0, 0, 2]]),
    "wrong format": cert() | {"format": "h2plus-2"},
    "R as a float": cert() | {"R": 1.4},
    "R as a decimal": cert() | {"R": "1.4"},
    "R as an integer": cert() | {"R": 2},
    "R zero": cert() | {"R": "0"},
    "R negative": cert() | {"R": "-7/5"},
    "R with denominator 0": cert() | {"R": "7/0"},
    "R with a line end": cert() | {"R": "7/5\n"},
    "R in other digits": cert() | {"R": "\u0667/5"},
    "R too long": cert() | {"R": "1" * 13},
    "exponent negative": level(exponent="-1"),
    "exponent zero": level(exponent="0"),
    "float coefficient": level(terms=[[0, 0, 1.0]]),
    "exponent form": GOOD.replace(b"[0, 0, 9", b"[0, 0, 1e3, 9", 1),
    "NaN": level(terms=[[0, 0, float("nan")]]),
    "boolean": level(terms=[[0, 0, True]]),
    "boolean power": level(terms=[[False, 0, 1]]),
    "text coefficient": level(terms=[[0, 0, "1"]]),
    "term too short": level(terms=[[0, 0]]),
    "zero vector": level(terms=[[0, 0, 0], [1, 0, 0]]),
    "no terms": level(terms=[]),
    "terms not a list": level(terms={"0": 1}),
    "negative power": level(terms=[[-1, 0, 1]]),
    "power too high": level(terms=[[0, 1000, 1]]),
    "coefficient too large": level(terms=[[0, 0, 10**81]]),
    "very long integer": GOOD.replace(b"[0, 0, 9", b"[0, 0, 9" + b"9" * 6000, 1),
    "too many terms": level(terms=[[i, 2 * j, 1] for i in range(41) for j in range(10)]),
    "level is a list": cert() | {"even": []},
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
    assert out.startswith("REFUSED: ") and not err


def test_missing_file_and_missing_argument(tmp_path, capsys):
    assert check.main([str(tmp_path / "none.json")]) == 2
    assert check.main([]) == 2
    out, err = capsys.readouterr()
    assert out.startswith("REFUSED: ") and "usage: " in out and not err


@pytest.mark.parametrize("broken", ["enclose", "shifts", "up", "down"])
def test_internal_error_has_its_own_exit_code_and_prints_no_bound(monkeypatch, capsys, broken):
    """1 is UNKNOWN, a statement about the vector. An exception, also a late one while a number is formatted, must not look like it."""
    def fail(*_):
        raise ZeroDivisionError("seeded")
    monkeypatch.setattr(check, broken, fail)
    with pytest.raises(SystemExit) as end:
        source.run(lambda: check.main([str(FILES[F(7, 5)])]))                 # as in the last line of the program
    out, err = capsys.readouterr()
    assert end.value.code == 3 and not out and err.startswith("Traceback (most recent call last)")
    assert err.splitlines()[-1].startswith("INTERNAL ERROR, nothing proven: ") and err.count("INTERNAL ERROR") == 1


def test_search_writes_an_accepted_certificate(tmp_path, monkeypatch):
    path = tmp_path / "found.json"
    source = (EXPERIMENTS / "h2plus_find.py").read_text()
    from flint import ctx
    before = ctx.prec
    try:
        find = module(source)
        monkeypatch.setattr(sys, "argv", ["h2plus_find.py", "7/5", str(path), "-M", "2", "-K", "1", "--grid", "11/10"])
        find.main()
    finally:
        ctx.prec = before
    assert check.main([str(path)]) == 0
