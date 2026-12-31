"""The two projector bounds for argon (experiments/gaproute_projectors): above direct samples and close to them, and errors made on purpose.

samples.py has the projectors as functions of G + k and knows nothing of the proof; bounds.py has them as functions of x."""
import importlib.util
import json
import sys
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


def test_a_sphere_too_small_for_the_proof_is_refused():
    with pytest.raises(b.Bad):
        b.tail(8)
    with pytest.raises(b.Bad):
        b.tail(1)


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
