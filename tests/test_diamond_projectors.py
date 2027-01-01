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


def test_argon_functions_fail_loudly_in_the_copy():
    for name in b.NOT_FOR_DIAMOND:
        for arguments in ((), (1,), (11, 28)):
            with pytest.raises(b.Bad, match="does not hold for diamond"):
                getattr(b.g, name)(*arguments)
    assert not hasattr(b.g, "ALPHA")


def test_defaults_are_those_of_diamond(monkeypatch):
    """The argon file binds the argon tail as the default of scalar(), and 1e-8 as the target of room()."""
    w = "OLKW"
    assert b.g.scalar(w, 11, 28) == b.g.scalar(w, 11, 28, 0, b.tail) == b.g.error(w, 11, 28)["e"] > b.g.scalar(w, 11, 28, 0, b.shell_tail)
    assert all(x.overlaps(y) for x, y in zip(b.g.room(w, 11, 28), b.g.room(w, 11, 28, Fr(1, 10**10))))
    assert all(x < 0 for x in b.g.room(w, 10, 26)) and all(x > 0 for x in b.g.room(w, 10, 26, Fr(1, 10**8)))
    monkeypatch.setattr(b.g, "tail", lambda *_: b.arb(0))
    assert b.g.scalar(w, 11, 28) < b.g.scalar(w, 11, 28, 0, b.tail)


def test_shell_counts_follow_the_lattice_constant(monkeypatch):
    before = b.g.waves(10)
    monkeypatch.setattr(b.g, "A", 2 * b.g.A)
    assert b.g.waves(10) > 6 * before


def test_room_must_be_positive():
    """At (10, 28) Theorem 2 misses the target and Theorem 2' meets it, so the first of the two rooms is negative; digits() would hide the sign."""
    assert not b.passes(b.g.worst(10, 28)) and b.passes(b.split(10, 28))
    assert b.g.room("OLKW", 10, 28)[0] < 0 < b.g.room("OLKW", 10, 28)[1]
    with pytest.raises(b.Bad, match="no room"):
        b.least_room(10, 28)
    assert all(x > 0 for x in b.least_room(11, 28))


def test_an_undecided_comparison_fails_loudly():
    with pytest.raises(b.Bad, match="too close"):
        b.passes(b.ball(b.TARGET) / (4 * b.BANDS))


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


def test_second_difference_lies_below_the_second_derivative():
    """On the axis at k = 0 the second difference tends to phi'' as the step squared; the value is that of reading.md, from another program."""
    G, axis = s.s.lattice(20.0), np.array([1, 0, 0], s.LD)
    top = s.second_derivative(G, ORIGIN, axis)
    assert abs(top - 1.766537780961032) < 1e-13 and top < float(b.curvature())
    for t in ("1e-2", "1e-3", "1e-4"):
        assert 0.081 < (top - s.curvature(G, ORIGIN, axis, t=s.LD(t))) / float(t)**2 < 0.083


def test_what_the_curvature_sees_of_the_terms_between_the_atoms(monkeypatch):
    """One atom gives h0 r0^2; the largest phi'' at k = 0 is 1.08e-8 above it. The program without the terms between the atoms still lies above
    that, because it rounds up in steps of 1e-8: no sample can catch this omission in its C2."""
    G, axis, one = s.s.lattice(20.0), np.array([1, 0, 0], s.LD), b.H * b.R**2
    assert one == Fr("1.766537770164001713556678")
    top = s.second_derivative(G, ORIGIN, axis)
    assert abs(s.second_derivative(G, ORIGIN, axis, s.BOND[:1]) - float(one)) < 1e-13 and 1.07e-8 < top - float(one) < 1.09e-8
    assert 5.229e-6 < float(Fr("1.7665430") - one) < 5.231e-6
    monkeypatch.setattr(b, "between", lambda alpha: b.arb(0))
    assert top < float(b.curvature()) < top + 3e-8


def test_both_atoms_at_one_site_double_one_atom():
    G, k, axis = s.s.lattice(20.0), np.array([.3, .2, .1], s.LD), np.array([1, 0, 0], s.LD)
    for value in (lambda atoms: s.size2(s.projectors(G, k, atoms)), lambda atoms: s.second_derivative(G, k, axis, atoms)):
        assert abs(value(SAME_SITE) / value(s.BOND[:1]) - 2) < 1e-13 and abs(value(SAME_SITE) / value(s.BOND) - 2) > 1e-10


def test_the_gram_matrix_can_be_made_real():
    """Columns i^j times the j-th derivative of P (z^j p in real space): one constant unitary mix, with a factor i on the odd powers, makes them
    real and leaves the form of Theorem 1 as it is. The proof does not use this."""
    G, k, xi = s.s.lattice(8.0), np.array([.3, .2, .1], s.LD), np.array([.6, 0, .8], s.LD)
    Z = np.concatenate([1j**j * math.factorial(j) * x[:, None] * s.phases(G) for j, x in enumerate(s.series(G + k, xi, 2))], 1)
    U = np.array([[1, 1j], [1, -1j]]) / np.sqrt(2)
    W = np.kron(np.diag([1, 1j, 1]), U)
    M = np.kron([[0, 0, -1], [0, 2, 0], [-1, 0, 0]], np.eye(2))
    assert abs((Z.conj().T @ Z).imag).max() > 1e-12 and abs((Z @ W).imag).max() < 1e-15 * abs(Z).max()
    assert abs(W.conj().T @ W - np.eye(6)).max() < 1e-15 and abs(W.conj().T @ M @ W - M).max() < 1e-15


def test_margins_at_the_vertices_one_by_one_do_not_give_a_gap():
    """The example of reading.md, section 8: |k|^2 + v + V_nl(k) with a diagonal v (not a local potential). At all six vertices of the mesh m = 1
    level 5 is above beta + 23 Ry, far more than the loss of 0.77 Ry; at k = (1/4, 0, 0) it is below beta."""
    G = np.concatenate([s.s.lattice(4.0), np.array([[100, 0, 0], [-100, 0, 0]], s.LD) * s.s.S])
    n, u2, beta = np.rint((G / s.s.S).astype(float)).astype(int), float(s.s.S)**2, 20.0
    special = {(0, 0, 0): -100, (0, 2, 0): -100, (0, -2, 0): -100, (100, 0, 0): -10050 * u2, (-100, 0, 0): -9950 * u2}
    v = np.array([special.get(tuple(x), 100.0) for x in n.tolist()])

    def level(k):
        k = np.array(k, s.LD) * s.s.S
        P = s.projectors(G, k).astype(complex)
        return np.linalg.eigvalsh(np.diag((((G + k)**2).sum(1)).astype(float) + v) + float(s.H) * P @ P.conj().T)[b.BANDS]
    assert len(s.corners()) == b.g.points(1) == 6
    assert min(level(k) for k in s.corners()) > beta + 23 and level((.25, 0, 0)) < 1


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
    assert s.norm_of_difference(P, P - with_the_phase(G, middle, k, 8)) > 10 * e


def with_the_phase(G, middle, k, d):
    """P~ if exp(-i k.r_a) F(G + k) is expanded about `middle`, and not F alone; then times exp(+i k.r_a)."""
    step, F = k - middle, s.series(G + middle, k - middle, d)
    columns = []
    for atom in s.BOND * s.s.A:
        turn = [(-1j * (step @ atom))**j / math.factorial(j) for j in range(d + 1)]
        total = sum(turn[i] * F[j] for i in range(d + 1) for j in range(d + 1 - i))
        columns.append(total * np.exp(-1j * (G @ atom)) * np.exp(1j * (step @ atom)))
    return np.stack(columns, 1)


def test_expanding_the_phase_too_is_not_worse_everywhere():
    """The same potential at k = (3/4, 0, 0), where k - W/2 is perpendicular to both sites, and at degree 0."""
    G, middle = s.s.lattice(20.0), s.middle_of(b, "OLKW")
    for d, k, same in ((8, (.75, 0, 0), True), (0, (1, .5, 0), True), (4, (1, .5, 0), False)):
        k = np.array(k, s.LD) * s.s.S
        P = s.projectors(G, k)
        ratio = s.norm_of_difference(P, P - with_the_phase(G, middle, k, d)) / s.difference(G, middle, k, d, 36)
        assert abs(ratio - 1) < 1e-3 if same else ratio > 100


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
    assert samples["C2"]["largest"] < samples["C2"]["second derivative"]["largest"] < samples["C2"]["bound"]
    assert all(x["Theorem 2 / largest"] > 1 for x in samples["e"])
    chosen, = (x for x in samples["e"] if (x["d"], x["K_p"]) == b.CHOICE)
    assert chosen["that corner, in 2 pi / a"] == [1, .5, 0] and chosen["at O"] < chosen["largest at a corner"]


def test_one_step_below_the_record():
    """The upper bounds miss the target at every whole K_p below the one of the record (Theorem 2 needs K_p >= 6, Theorem 2' K_p >= 2 to be
    defined). tables() starts its search at 18, and test_record runs it; here is the rest. That says nothing about the error itself."""
    for row in json.loads((HERE / "record.json").read_text())["smallest whole K_p that passes, by each theorem"]:
        for name, rule, start in (("Theorem 2", b.g.worst, 6), ("Theorem 2'", b.split, 2)):
            K = row[name]["K_p"]
            assert b.passes(rule(row["d"], K)) and not any(b.passes(rule(row["d"], r)) for r in range(start, 18))
