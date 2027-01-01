"""The two projector bounds for diamond (experiments/diamond_projectors): above direct samples and close to them, and errors made on purpose.

samples.py has the projectors as functions of G + k with the phases exp(-i G.r_a) and knows nothing of the proof; bounds.py has them as
functions of x."""
import ast
import importlib.util
import json
import math
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1] / "experiments"
HERE = ROOT / "diamond_projectors"


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    out = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(out)
    return out


b, s = module("for_diamond_bounds", HERE / "bounds.py"), module("for_diamond_samples", HERE / "samples.py")
ORIGIN = np.zeros(3, s.LD)
SAME_SITE = np.stack([s.BOND[0], s.BOND[0]])                                # a wrong phase: both atoms at one place
AT_ATOM = np.array([[0, 0, 0], [2, 2, 2]], s.LD) / 8                        # another origin


@pytest.fixture(autouse=True)
def precision():
    with b.g.ctx.workprec(b.g.PREC):
        yield


def test_parameters():
    """Those of the float study, whose README names the source."""
    values = {t.targets[0].id: t.value for t in ast.parse((ROOT / "gaproute_general" / "floats.py").read_text()).body
              if isinstance(t, ast.Assign) and isinstance(t.targets[0], ast.Name)}
    (l, r, h), = ast.literal_eval(values["C_NL"])
    assert l == 0 and Fr(str(r)) == b.R and 2 * Fr(str(h[0][0])) == b.H
    assert ast.unparse(values["A_C"]) == "3.56681 / 0.529177210903" and b.g.A == Fr("3.56681") / Fr("0.529177210903")
    assert abs(s.R - s.LD(b.R.numerator) / b.R.denominator) < 1e-18 and abs(s.H - s.LD(b.H.numerator) / b.H.denominator) < 1e-17
    assert np.array_equal(s.BOND * 8, b.BOND) and len(b.BOND) == b.ATOMS


def test_argon_program_is_not_changed():
    argon = module("for_diamond_argon", ROOT / "gaproute_projectors" / "bounds.py")
    assert argon.A == Fr("10.04") and len(argon.CHANNELS) == 2 and argon.norm2 is not b.g.norm2


def test_displacements_between_the_atoms():
    """Lemma 1': D = (a/4) m; |m|^2 = 8j + 3, 4 of them for j = 0 and at most 16j + 8 beyond."""
    count = {}
    for n in product(range(-8, 9), repeat=3):
        if sum(n) % 2 == 0:                                                 # R = (a/2) n
            square = sum((2 * x + 1)**2 for x in n)
            count[square] = count.get(square, 0) + 1
    assert all(q % 8 == 3 for q in count)
    for j in range(25):                                                     # |m| < 15: all of them are in the box
        assert count.get(8 * j + 3, 0) <= (4 if j == 0 else 16 * j + 8)
    assert count[3] == 4
    for alpha in (Fr(1, 2), Fr(3), Fr(5)):
        direct = sum(c * math.exp(-float(alpha * b.g.A**2) * q / 32) for q, c in count.items())
        assert direct <= float(b.between(alpha)) < 1.2 * direct


def test_curvature_above_samples():
    rng, G, C2 = np.random.default_rng(7), s.s.lattice(18.0), float(b.curvature())
    found = [s.curvature(G, s.s.place(rng, w), s.s.direction(rng)) for w in s.s.CORNERS]
    assert C2 / 1.0001 < min(found) and max(found) < C2
    assert s.curvature(G, ORIGIN, s.s.direction(rng), SAME_SITE) > 1.9 * C2


def test_norm_needs_the_terms_between_the_atoms(monkeypatch):
    """At k = 0 the norm is above what one atom with its own images gives."""
    found = s.size2(s.projectors(s.s.lattice(24.0), ORIGIN))
    assert found < float(b.norm2()) < found * (1 + 1e-6)
    monkeypatch.setattr(b, "between", lambda alpha: b.arb(0))
    assert float(b.norm2()) < found * (1 - 1e-10)


def test_wrong_phase_in_the_norm():
    assert s.size2(s.projectors(s.s.lattice(24.0), ORIGIN, SAME_SITE)) > 1.9 * float(b.norm2())


@pytest.mark.parametrize("d, K", [(8, 20), (11, 28)])
def test_error_above_samples(d, K):
    found = s.compare_error(b, np.random.default_rng(3), d, K, more=1)
    assert 1 < found["Theorem 2' / largest"] < 6 and found["Theorem 2 / largest"] > found["Theorem 2' / largest"]


def corner_case(d, K, reach=24.0):
    G, w = s.s.lattice(reach), "OLKW"
    k, middle = s.far_corner(b, w), s.middle_of(b, w)
    return G, k, middle, s.projectors(G, k), float(b.g.error(w, d, K)["e"])


def test_taylor_errors_on_purpose():
    """Degree one too low; the phase of the second atom wrong in P~; the phase exp(-i k.r_a) expanded together with F."""
    G, k, middle, P, e = corner_case(8, 36)
    assert s.difference(G, middle, k, 8, 36) < e < s.difference(G, middle, k, 7, 36)
    wrong = s.polynomial(G, middle, k, 8, 36, np.stack([s.BOND[0], ORIGIN]))
    assert s.norm_of_difference(P, P - wrong) > 1e6 * e
    step, F = k - middle, s.series(G + middle, k - middle, 8)
    columns = []
    for atom in s.BOND * s.s.A:                                             # exp(-i k.r) F(G + k) in powers of k - middle, then exp(+i k.r)
        turn = [(-1j * (step @ atom))**j / math.factorial(j) for j in range(9)]
        total = sum(turn[i] * F[j] for i in range(9) for j in range(9 - i))
        columns.append(total * np.exp(-1j * (G @ atom)) * np.exp(1j * (step @ atom)))
    assert s.norm_of_difference(P, P - np.stack(columns, 1)) > 10 * e


def test_tail_left_out(monkeypatch):
    found = s.compare_error(b, np.random.default_rng(3), 8, 20, more=1)
    top = found["bound, Theorem 2'"] / found["Theorem 2' / largest"]
    monkeypatch.setattr(b.g, "tail", lambda *_: b.arb(0))
    monkeypatch.setattr(b.g, "shell_tail", lambda *_: b.arb(0))
    assert float(b.g.worst(8, 20)) < top / 100 and float(b.split(8, 20)) < top / 100


def test_tail_above_the_rows_outside():
    G = s.s.lattice(26.0)
    outside = (G * G).sum(1) > 400
    for w in s.s.CORNERS:
        found = s.size2(s.projectors(G, s.far_corner(b, w))[outside])
        assert found < float(b.shell_tail(20)) < float(b.tail(20))


def test_symmetry():
    for atoms, signs in ((b.BOND, 48), (b.SITE, 24)):
        found, good = b.symmetry(atoms)
        assert sum(found.values()) == 48 and good == signs
    # V_nl(k) is the same operator up to the phases exp(-i G.r0) for another origin, and real for the origin at the middle of the bond
    G, k = s.s.lattice(6.0), np.array([.3, .2, .1], s.LD)
    P, Q = s.projectors(G, k), s.projectors(G, k, AT_ATOM)
    V, W, turn = P @ P.conj().T, Q @ Q.conj().T, np.exp(-1j * (G @ (s.BOND[1] * s.s.A)))
    assert abs(V.imag).max() < 1e-17 and abs(W.imag).max() > 1e-3
    assert abs(V - turn[:, None] * W * turn.conj()).max() < 1e-15
    # the real columns
    angle, F = G @ (s.BOND[0] * s.s.A), abs(P[:, 0])
    real = np.sqrt(s.LD(2)) * np.stack([F * np.cos(angle), F * np.sin(angle)], 1)
    assert abs(real @ real.T - V).max() < 1e-15


def test_record():
    record = json.loads((HERE / "record.json").read_text())
    del record["CPU s"]
    assert record == json.loads(json.dumps(b.tables()))
    assert float(record["choice"]["4 n e, Theorem 2"]) < 1e-10 and float(record["choice"]["4 n e, Theorem 2'"]) < 1e-10
    samples = json.loads((HERE / "samples.json").read_text())
    assert samples["C2"]["bound"] == float(b.curvature()) <= float(record["C2"]) and samples["C2"]["largest"] < samples["C2"]["bound"]
    assert all(x["Theorem 2 / largest"] > 1 for x in samples["e"])
