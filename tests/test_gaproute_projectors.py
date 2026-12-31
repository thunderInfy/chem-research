"""The two projector bounds for argon (experiments/gaproute_projectors): above direct samples and close to them, and errors made on purpose.

samples.py has the projectors as functions of G + k and knows nothing of the proof; bounds.py has them as functions of x."""
import hashlib
import importlib.util
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "experiments" / "gaproute_projectors"


def module(path):
    """Imported by path; estimate.py puts a directory in sys.path and leaves modules, so both are put back."""
    path_before, modules_before = list(sys.path), set(sys.modules)
    spec = importlib.util.spec_from_file_location(f"for_projector_bounds_{path.stem}", path)
    out = importlib.util.module_from_spec(spec)
    try:
        sys.modules[spec.name] = out
        spec.loader.exec_module(out)
    finally:
        sys.path[:] = path_before
        for name in set(sys.modules) - modules_before:
            if name.startswith("for_projector_bounds") or str(getattr(sys.modules[name], "__file__", None)).startswith(str(HERE.parent)):
                del sys.modules[name]
    return out


b, s = module(HERE / "bounds.py"), module(HERE / "samples.py")


@pytest.fixture(autouse=True)
def precision():
    with b.ctx.workprec(b.PREC):
        yield


def curvature_samples(count=4):
    rng, G = np.random.default_rng(7), s.lattice(16.0)
    return [s.curvature(G, s.place(rng, w), s.direction(rng)) for w in (list(s.CORNERS) * 2)[:count]]


def corner_sample(d, K, reach, w="OLKW"):
    middle = np.array([s.LD(x.numerator) / x.denominator for x in b.centre(w)[0]]) * s.S
    far = max((np.array(k, s.LD) * s.S for k in s.CORNERS[w]), key=lambda k: ((k - middle)**2).sum())
    return s.difference(s.lattice(reach), middle, far, d, K)


# --- the two programs describe the same projectors ---

def test_parameters_and_projectors_are_those_of_the_older_program():
    old = module(HERE.parent / "rhfnonlocal" / "estimate.py")
    assert [(l, float(r), tuple(tuple(map(float, x)) for x in h)) for l, r, h in b.CHANNELS] == [
        (l, r, tuple(tuple(map(float, x)) for x in np.atleast_2d(h))) for l, r, h in old.AR_NL]
    q = s.lattice(12.0)[::20] + np.array([.1, -.2, .3], s.LD)                 # some hundred waves: a full product in 80 bits takes a minute
    P, h = old.projectors(old.AR_NL, q.astype(float), float(s.OMEGA))
    mine = s.projectors(q)
    assert np.abs(mine @ s.H @ mine.T - P @ h @ P.T).max() < 1e-12                # the operator: the order of the columns is free


def test_gram_matrix_in_real_space_is_the_lattice_sum():
    """Lemma 1 and the Fourier transforms, with the derivative columns along z, at a k with no symmetry."""
    G, k, t = s.lattice(26.0), np.array([.3, .1, -.2], s.LD), s.LD("1e-4")
    z = np.array([0, 0, 1], s.LD)
    p, o, m = (s.projectors(G + k + x * t * z) for x in (1, 0, -1))
    X = np.concatenate([o, (p - m) / (2 * t), -(p - 2 * o + m) / t**2], 1)
    f = [b.times_z(c[3], power) for power in range(3) for c in b.columns()[0]]
    for i in range(15):
        for j in range(15):
            if (i // 5 - j // 5) % 2 == 0:                                       # for the others a factor i and a sign enter
                assert abs(float(b.inner(f[i], f[j])) - float(X[:, i] @ X[:, j])) < 1e-7


def test_images_are_above_the_direct_sum():
    n = np.stack(np.meshgrid(*[np.arange(-12, 13)] * 3, indexing="ij"), -1).reshape(-1, 3)
    j = (n * n).sum(1)[n.sum(1) % 2 == 0] // 2
    count = np.bincount(j[(j > 0) & (j <= 72)], minlength=73)
    assert count[1] == 12 and all(count[i] <= 57 * i * i for i in range(1, 73))
    for t in (.01, .1, .3):
        assert (count * t**np.arange(73)).sum() <= float(b.shells(b.arb(t)))


# --- the bounds ---

def test_curvature_is_above_the_samples_and_close():
    bound = float(b.curvature())
    assert all(x <= bound <= 1.001 * x for x in curvature_samples())


@pytest.mark.parametrize("d, K, reach, most", [(4, 32, 20.0, 3), (8, 32, 22.0, 3), (8, 27, 22.0, 3), (12, 20, 24.0, 300)])
def test_error_is_above_the_samples(d, K, reach, most):
    sample, bound = corner_sample(d, K, reach), float(b.error("OLKW", d, K)["e"])
    assert sample <= bound <= most * sample


def test_tail_is_above_the_rows_beyond_the_sphere():
    G = s.lattice(26.0)
    outside = (G * G).sum(1) > 400
    for k in [np.array(x, s.LD) * s.S for x in s.CORNERS["OLKW"]]:
        P = s.projectors(G[outside] + k)
        assert (P * P).sum() <= float(b.tail(20, False))


def test_the_smallest_degree():
    assert not b.small_enough(7, 40) and b.small_enough(8, 27) and not b.small_enough(8, 26)


def at_the_origin(d, K, reach):
    """The sampled error at k = 0 with the Taylor centre W / 2."""
    return s.difference(s.lattice(reach), np.array([.5, .25, 0], s.LD) * s.S, np.zeros(3, s.LD), d, K)


def test_degrees_0_to_7_are_excluded_whatever_the_sphere_is():
    assert [d for d in range(10) if b.excluded(d)] == list(range(8))
    assert all(b.centre(w)[0] == (Fr(1, 2), Fr(1, 4), 0) for w in b.WEDGES)
    for d in (3, 7):                                                              # 5.1 > 8 (2 pi / a) keeps every wave of the compression
        for K, reach in ((5.1, 9.0), (18, 18.0)):
            assert float(b.lower(d)[0]) <= at_the_origin(d, K, reach)
        assert at_the_origin(d, 18, 18.0) < 10 * float(b.lower(d)[0])                 # the compression keeps a good part of it
    assert float(b.lower(7)[1]) <= at_the_origin(7, 4.9, 9.0)                     # 4.9 < 8 (2 pi / a) leaves (0, 0, 8) out


def test_the_compression_is_that_of_the_sampled_projectors():
    """The two vectors of Lemma 3 are the p_z column at k = 0 and its Taylor polynomial, on the waves |G| <= 8 (2 pi / a)."""
    G, middle = s.lattice(5.02), np.array([.5, .25, 0], s.LD) * s.S
    for d in (2, 7):
        f, v = (x[:, 4] * np.sqrt(s.H[4, 4]) for x in (s.projectors(G), s.polynomial(G, middle, np.zeros(3, s.LD), d, 9.0)))
        a, c = f - v, f + v                                                        # (f.f)(v.v) - (f.v)^2 without cancellation
        assert abs(float(np.sqrt((a @ a) * (c @ c) - (a @ c)**2) / 2) / float(b.lower(d)[0]) - 1) < 1e-5


def test_shells_one_by_one_are_above_the_rows_and_below_the_integral():
    G = s.lattice(26.0)
    outside = (G * G).sum(1) > 400
    for k in [np.array(x, s.LD) * s.S for x in s.CORNERS["OLKW"]]:
        P = s.projectors(G[outside] + k)
        assert np.trace(P.T @ P @ s.H) <= float(b.shell_tail(20)) < float(b.tail(20)) / 50


@pytest.mark.parametrize("d, K, reach, most", [(8, 25, 28.0, 5), (12, 20, 24.0, 20)])
def test_the_second_bound_is_above_the_samples_and_below_the_first(d, K, reach, most):
    sample, bound = corner_sample(d, K, reach), float(b.split("OLKW", d, K))
    assert sample <= bound <= most * sample and bound < float(b.error("OLKW", d, K)["e"])


def test_degree_8_passes_at_25_only_with_the_second_bound():
    target = b.ball(Fr(1, 10**8))
    assert all(16 * b.split(w, 8, 25) < target for w in b.WEDGES) and not b.small_enough(8, 25)
    assert not 16 * b.split("OLKW", 8, 24) < target


def test_a_sphere_too_small_for_the_proof_is_refused():
    for bound in (b.tail, b.shell_tail):
        for reach in (.5, 1, 5):
            with pytest.raises(b.Bad):
                bound(reach)


# --- rounding of the coefficients ---

def under(x, target=Fr(1, 10**8)):
    """16 x < target or 16 x > target, decided in balls."""
    x, target = 16 * x, b.ball(target)
    assert bool(x < target) != bool(x > target)
    return bool(x < target)


def test_the_scalar_rule_has_no_room_at_25_and_the_block_rule_has_some():
    for w in b.WEDGES:
        assert not under(b.scalar(w, 8, 25)) and not under(b.scalar(w, 8, 25, 0, b.shell_tail))
        assert under(b.split(w, 8, 25, Fr(2, 10**13))) and not under(b.split(w, 8, 25, Fr(3, 10**13)))
        assert under(b.scalar(w, 9, 28, Fr(6, 10**11))) and not under(b.scalar(w, 9, 28, Fr(7, 10**11)))
        assert not b.scalar(w, 8, 25) < b.error(w, 8, 25)["e"]                    # without rounding it is Theorem 2


def test_the_room_is_where_the_rules_begin_to_fail():
    for d, K, which, rule, unit in ((8, 25, 1, b.split, Fr(1, 10**15)), (9, 28, 0, b.scalar, Fr(1, 10**13))):
        room = b.room("OLKW", d, K)[which]
        steps = int((room / b.ball(unit)).floor().unique_fmpz())
        assert under(rule("OLKW", d, K, steps * unit)) and not under(rule("OLKW", d, K, (steps + 1) * unit))
    assert b.room("OLKW", 8, 25)[0] < 0


def test_rounded_coefficients_stay_below_the_block_rule():
    """The column p_z of P~ made wrong by a factor 1 + x on the kept rows, x far larger than any rounding: the sample grows, the bound with it."""
    G, k, middle = s.lattice(26.0), np.array([1, .5, 0], s.LD) * s.S, np.array([.5, .25, 0], s.LD) * s.S
    P, T = s.projectors(G + k), s.polynomial(G, middle, k, 8, 25.0)
    R = T * s.LD("1e-6")
    eta = float(np.sqrt(np.linalg.eigvalsh((R.T @ R).astype(float))[-1] * np.linalg.eigvalsh(s.H.astype(float))[-1]))
    X, small = np.concatenate([P, T + R], 1), np.zeros((5, 5))
    M = np.block([[s.H.astype(float), small], [small, -s.H.astype(float)]])
    size = np.abs(np.linalg.eigvals((X.T @ X).astype(float) @ M)).max()
    assert float(b.split("OLKW", 8, 25)) < size <= float(b.split("OLKW", 8, 25, Fr(eta) * Fr(1001, 1000)))


# --- the spheres ---

def test_the_smallest_spheres_of_theorem_2(monkeypatch):
    """B decreases where Lemma 2 applies, so a strict failure one step below settles all smaller spheres. Without `upper` the balls hold the values."""
    values = [b.tail(K) for K in range(9, 33)]
    assert all(y < x for x, y in zip(values, values[1:]))
    with pytest.raises(b.Bad):
        b.tail(8)
    monkeypatch.setattr(b, "upper", lambda x: x)
    for d, K in ((8, 27), (9, 26), (10, 26)):
        assert under(b.worst(d, K)) and not under(b.worst(d, K - 1))


def test_without_the_rows_beyond_23_6_the_error_is_too_large():
    G, k, reach = s.lattice(25.0), np.array([1, .5, 0], s.LD) * s.S, Fr("23.6")
    bound = b.omitted(reach)
    assert not under(bound, Fr(13, 10**9))
    P = s.projectors(G + k)
    out = P[(G * G).sum(1) > s.LD("23.6")**2]
    assert len(out) == 10690
    direct = float(np.sqrt(np.linalg.eigvals((out.T @ out @ s.H @ (P.T @ P) @ s.H).astype(float)).real.max()))       # |Q V_nl(W)|
    assert float(bound) <= direct <= 1.1 * float(bound)
    assert float(bound) <= s.difference(s.lattice(28.0), np.array([.5, .25, 0], s.LD) * s.S, k, 8, 23.6)


# --- the wedges and the mesh ---

def test_wedges_fill_the_irreducible_part_and_their_corners_are_in_it():
    def volume(t):
        (a, d, g), (c, e, h), (f, i, j) = ([x - y for x, y in zip(k, t[0])] for k in t[1:])
        return abs(a * (e * j - h * i) - d * (c * j - h * f) + g * (c * i - e * f)) / 6
    assert sum(volume(t) for t in b.WEDGES.values()) == Fr(4, 48)                 # the zone has the volume 4, the group 48 elements
    assert all(1 >= x >= y >= z >= 0 and x + y + z <= Fr(3, 2) for t in b.WEDGES.values() for x, y, z in t)
    assert all(b.centre(w)[1] == Fr(5, 16) for w in b.WEDGES)
    assert all(b.points(m) == 3 * math.comb(m + 3, 3) - 2 * math.comb(m + 2, 2) for m in range(1, 7))
    for w in b.WEDGES:
        assert abs(b.chord(w, 2) - b.ball(Fr(3, 8) * Fr(5, 4) / 4) * b.unit()**2) < b.arb(10)**-50


# --- counts and printed decimals ---

def test_waves_are_counted_in_integers():
    assert [b.waves(b.Fr(x)) for x in ("23.6", "25", "26", "27", "28", "32")] == [56233, 66923, 75089, 84283, 93729, 139919]
    assert b.shell_counts(3)[:13] == [1, 0, 0, 8, 6, 0, 0, 0, 12, 0, 0, 24, 8]     # 000; 111; 200; 220; 311; 222
    with pytest.raises(b.Bad):
        b.shell_counts(b.unit() * b.arb(3).sqrt())                                  # the sphere passes through the shell of (1, 1, 1)


def test_printed_decimals_are_exact_ceilings_and_floors():
    for x, up, down in ((Fr(12345), "1.235e+04", "1.234e+04"), (Fr(1), "1.000e+00", "1.000e+00"), (Fr(99999, 2**60), "8.674e-14", "8.673e-14"),
                        (Fr(1000), "1.000e+03", "1.000e+03"), (Fr(99995), "1.000e+05", "9.999e+04"), (Fr(1, 2**200), "6.224e-61", "6.223e-61")):
        assert (b.digits(b.ball(x)), b.digits(b.ball(x), down=True)) == (up, down)
        assert Fr(down) <= x <= Fr(up)
    rng = np.random.default_rng(3)
    for n, e in zip(rng.integers(1, 2**60, 300), rng.integers(-250, 250, 300)):
        x = Fr(int(n)) * Fr(2)**int(e)
        up, down = Fr(b.digits(b.ball(x))), Fr(b.digits(b.ball(x), down=True))
        assert down <= x <= up and up - down <= x / 999


def test_the_eigenvalue_bound_refuses_a_matrix_h_that_is_not_positive():
    one = [[b.arb(1), b.arb(0)], [b.arb(0), b.arb(1)]]
    with pytest.raises(b.Bad):
        b.largest(one, [[b.arb(1), b.arb(2)], [b.arb(2), b.arb(1)]])
    with pytest.raises(b.Bad):
        b.cholesky(b.arb_mat(2, 2, [1, 2, 2, 1]))


# --- errors on purpose: each must be noticed by the comparison with the samples ---

def test_a_wrong_sign_of_the_square_of_the_first_derivative_is_noticed(monkeypatch):
    monkeypatch.setattr(b, "TERMS", ((1, 1, -2), (2, 0, -1), (0, 2, -1)))
    assert float(b.curvature()) < min(curvature_samples(1))


def test_a_wrong_sign_of_the_second_derivative_is_noticed(monkeypatch):
    """This one makes the bound larger, so it is not a false bound: the closeness finds it."""
    monkeypatch.setattr(b, "TERMS", ((1, 1, 2), (2, 0, 1), (0, 2, 1)))
    assert float(b.curvature()) > 1.001 * max(curvature_samples(1))


def test_the_sign_of_an_s_column_is_noticed(monkeypatch):
    """h goes with two radial functions that have positive constants. With the opposite sign of one, the operator is another one."""
    right = b.projector
    monkeypatch.setattr(b, "projector", lambda l, i, m, r: (r, {x: (-c if i else c) for x, c in right(l, i, m, r)[1].items()}))
    assert abs(float(b.curvature()) - 2.4715425) < 1e-6


def test_a_tail_left_out_is_noticed(monkeypatch):
    monkeypatch.setattr(b, "tail", lambda reach, weighted=True: b.arb(0))
    assert float(b.error("OLKW", 12, 20)["e"]) < corner_sample(12, 20, 24.0)


def test_a_degree_one_too_low_is_noticed():
    """The polynomial of degree 7 against the bound for degree 8."""
    assert float(b.error("OLKW", 8, 32)["e"]) < corner_sample(7, 32, 22.0)


# --- the records ---

def test_the_record_is_what_the_program_gives():
    fresh, kept = b.tables(), json.loads((HERE / "record.json").read_text())
    kept.pop("CPU s")
    assert json.loads(json.dumps(fresh)) == kept


def test_every_recorded_sample_is_below_its_bound():
    degree, sphere = (json.loads((HERE / f"samples-{x}.json").read_text()) for x in ("degree", "sphere"))
    assert degree["C2"]["bound"] == float(b.curvature()) and 1 <= degree["C2"]["bound / largest"] < 1.001
    assert [(x["d"], x["K_p"]) for x in degree["e"] + sphere["e"]] == [y for part in s.PARTS.values() for y in part]
    for x in degree["e"] + sphere["e"]:
        assert x["bound"] == float(b.worst(x["d"], b.Fr(str(x["K_p"]))))
        assert max(x["largest at a corner"], x["largest at random k"], x["largest at random k and f"]) <= x["bound"]


def test_the_readings_are_the_files_that_the_manifests_describe():
    for place, name in (("gaproute_projectors", "reading.md"), ("gaproute_projectors", "reading2.md"), ("gaproute_general", "reading.md")):
        path = HERE.parent / place / name
        manifest = json.loads(path.with_name(name + ".clean.json").read_text())
        found = hashlib.sha256(path.read_bytes()).hexdigest()
        assert found == manifest["output_sha256"] and found in path.with_name("README.md").read_text()
