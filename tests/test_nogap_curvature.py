"""The curvature certificate of silicon, sodium and argon: what it accepts, what it must refuse, its inputs and its integrals."""
import importlib.util
import re
import subprocess
import sys
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from plain_imports import PlainImports

ROOT = Path(__file__).parents[1]
PROGRAM = ROOT / "experiments" / "nogap_curvature" / "curvature.py"
spec = importlib.util.spec_from_file_location("nogap_curvature_program", PROGRAM)
cv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cv)
FLOATS = PlainImports(ROOT / "experiments" / "nogap_float")
with FLOATS:
    import nogap


def minus_h12(name):
    h = cv.CASES[name]["h"]
    return {"h": (h[0], str(-float(h[1])), *h[2:])}


def without(name, shell):
    counts = cv.shells(cv.CASES[name]["member"])
    del counts[shell]
    return counts


def test_it_runs_also_without_asserts():
    out = subprocess.run([sys.executable, "-I", "-O", str(PROGRAM)], capture_output=True, text=True, check=True).stdout
    assert all(f"C2 = {case['upper']} Ry bohr^2 is proved" in out for case in cv.CASES.values())
    assert not re.search(r"^\s*assert\b", PROGRAM.read_text(), re.M)


@pytest.mark.parametrize("name, smaller", [("si", "2.04245"), ("na", "1.3858"), ("ar", "1.9124494")])
def test_a_slightly_smaller_constant_is_refused(name, smaller):
    """For argon 1.9124496 is also the constant of our older proof, by balls, in experiments/gaproute_projectors."""
    a, case = cv.atom(name), cv.CASES[name]
    assert cv.accepts(a, case["upper"]) and not cv.accepts(a, smaller)
    assert cv.exceeded(a, case["lower"]) and not cv.exceeded(a, case["upper"])


@pytest.mark.parametrize("name, wrong", [("si", "2.04245"), ("na", "1.3858")])
def test_a_dropped_shell_changes_the_verdict(name, wrong):
    """Without the nearest shell the program would accept a number that it refuses with all shells."""
    assert cv.accepts(cv.atom(name), wrong, without(name, 3)) and not cv.accepts(cv.atom(name), wrong)


@pytest.mark.parametrize("name, changes, upper, lower", [
    ("si", {"flip": -1}, True, False), ("na", {"flip": -1}, False, True),
    ("si", {"hartree": 1}, True, False), ("na", {"hartree": 1}, True, False),
    ("si", minus_h12("si"), False, True), ("na", minus_h12("na"), False, True)])
def test_signs_and_units_of_h_change_the_verdict(name, changes, upper, lower):
    """With the right h both tests pass. Each fault loses one of them."""
    wrong, case = cv.atom(name, **changes), cv.CASES[name]
    assert cv.accepts(wrong, case["upper"]) == upper and cv.exceeded(wrong, case["lower"]) == lower


@pytest.mark.parametrize("name, rows, shifts", [
    ("si", [(0, 2, 2), (2, 0, 2), (2, 2, 0)], [(0, 0, 0), (1, 1, 1)]), ("na", [(-1, 1, 1), (1, -1, 1), (1, 1, -1)], [(0, 0, 0)]),
    ("ar", [(0, 1, 1), (1, 0, 1), (1, 1, 0)], [(0, 0, 0)])])
def test_shells_against_an_enumeration_from_basis_vectors(name, rows, shifts):
    """Not by the membership tests: integer combinations of the primitive vectors, moved by the difference of the two atoms."""
    counts = {}
    for shift in shifts:
        for c in product(range(-9, 10), repeat=3):
            n = sum((sum(c[i] * rows[i][a] for i in range(3)) + shift[a])**2 for a in range(3))
            if 0 < n <= cv.SHELLS:
                counts[n] = counts.get(n, 0) + 1
    assert cv.shells(cv.CASES[name]["member"]) == counts
    vectors = nogap.base.fcc(10.04) if name == "ar" else nogap.CRYSTALS[name][0]
    lengths = sorted((vectors**2).sum(1)), sorted(float(cv.CASES[name]["step"])**2 * sum(x * x for x in row) for row in rows)
    assert np.allclose(*lengths, rtol=1e-12)


def test_numbers_of_the_pseudopotentials():
    """Silicon and sodium as in the float program (source in its README), silicon as in rhfnonlocal/dftk.jl, argon as in gaproute_projectors."""
    for name, channels in (("si", nogap.SI_NL), ("na", nogap.NA_NL)):
        (_, rs, h), (_, rp, hp) = channels
        case = cv.CASES[name]
        assert [float(x) for x in case["radii"]] == [rs, rp] and h[0][1] == h[1][0]
        assert [float(x) for x in case["h"]] == [h[0][0], h[0][1], h[1][1], hp[0][0]]
    for name, path in (("si", "rhfnonlocal/dftk.jl"), ("ar", "gaproute_projectors/bounds.py")):
        text = (ROOT / "experiments" / path).read_text()
        for x in cv.CASES[name]["radii"] + cv.CASES[name]["h"]:
            assert re.search(r"(?<![\d.])" + re.escape(x) + r"(?!\d)", text), (path, x)


def column(a, i, x):
    """Column i = 5 j + c at the points x, by its definition."""
    j, c = divmod(i, 5)
    r = float(a.r[cv.GROUP[c]])
    p = sum(f * np.prod(x**np.array(m), axis=1) for m, f in cv.POLYNOMIALS[c].items())
    return float(a.C2[cv.GROUP[c]])**0.5 * p * x[:, 2]**j * np.exp(-(x**2).sum(1) / (2 * r * r)) / (np.pi * r * r)**0.75


def test_integrals_and_overlaps_against_quadrature():
    a = cv.atom("na")
    u = (np.arange(40) - 19.5) * 0.3
    x = np.array(np.meshgrid(u, u, u, indexing="ij")).reshape(3, -1).T
    here = np.array([column(a, i, x) for i in range(15)])
    assert np.abs(here @ here.T * 0.3**3 - np.array(cv.gram(a), float)).max() < 1e-6
    for d in ((1, 1, 1), (-1, 1, -1), (2, 0, 0), (0, 0, 2)):
        block = here @ np.array([column(a, i, x + float(a.step) * np.array(d)) for i in range(15)]).T * 0.3**3
        y = a.step**2 * sum(v * v for v in d)
        for first, second in product(cv.GROUPS, repeat=2):
            rows, columns = ([5 * j + c for c in range(5) if cv.GROUP[c] == g] for j, g in (first, second))
            assert np.linalg.norm(block[np.ix_(rows, columns)], 2) <= float(cv.overlap(a, first, second, y)) + 1e-6


def test_moment_tail_and_rounding():
    x = np.random.default_rng(0).normal(size=(400000, 3)) * 0.7**0.5 + [0.5, -0.3, 0.4]
    for n in range(5):
        assert abs(((x**2).sum(1)**n).mean() / float(cv.moment(n, Q(1, 2), Q(7, 10))) - 1) < 0.02
    for name in cv.CASES:
        a = cv.atom(name)
        more = {n: c for n, c in cv.shells(a.member, 50).items() if n > cv.SHELLS}
        for p, q in product(cv.GROUPS, repeat=2):
            assert sum(c * cv.overlap(a, p, q, n * a.step**2) for n, c in more.items()) <= cv.tail(a, p, q, cv.SHELLS)
    for y in (Q(0), Q(1, 3), Q(29, 7), Q(150)):
        assert 1 - 1e-12 < float(cv.exp_up(y)) / np.exp(-float(y)) < 1 + 1e-8
        assert cv.root_down(y)**2 <= y < cv.root_up(y)**2
    with pytest.raises(cv.Refused):
        cv.exp_up(Q(-1))
    with pytest.raises(cv.Refused):
        cv.tail(cv.Atom(("3", "3"), cv.CASES["na"]["h"], Q(1), cv.bcc), (2, 1), (2, 1), cv.SHELLS)


def sampled(name, k, direction, step=1e-2, reach=60.0):
    """Largest eigenvalue of the second difference of V_nl of the float program, over step^2, on the waves below `reach` Ry."""
    with FLOATS:
        c = nogap.crystal(name, 6.0)
        n, along = c.ball(reach)[0], np.linalg.solve(c.B.T, direction)
        parts = [c.beta(n, np.array(k) + s * step * along) for s in (-1, 0, 1)]
    D = np.kron(np.diag([1.0, -2.0, 1.0]), parts[0][1]) / step**2
    R = np.linalg.qr(np.hstack([p for p, _ in parts]), mode="r")
    return np.linalg.eigvalsh(R @ D @ R.T)[-1]


@pytest.mark.parametrize("name", ["si", "na"])
def test_the_bound_lies_above_sampled_second_derivatives(name):
    rng, case, found = np.random.default_rng(6), cv.CASES[name], []
    for _ in range(6):
        v = rng.normal(size=3)
        found.append(sampled(name, rng.uniform(-.5, .5, 3), v / np.linalg.norm(v)))
    assert max(found) < float(case["upper"]) and min(found) > float(case["lower"]) - 5e-3          # the finite basis and step lower it
    assert float(case["lower"]) < nogap.load(f"constants-{name}")["C2"] < float(case["upper"])
