"""Tests of experiments/rhfpsp/kpoint.py: what it proves agrees with independent float calculations, and false claims are rejected.

Most run on a small model: the same potential cut at |G|^2 <= 48, for which every level can be found by full diagonalisation. The
real cutoffs are used at one k-point, L. The count that proves (3)' at the real cutoffs takes minutes and is not run here."""
import copy
import importlib.util
import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from flint import ctx
from scipy.integrate import quad
from scipy.special import erfc

PATH = Path(__file__).parents[1] / "experiments" / "rhfpsp" / "kpoint.py"
spec = importlib.util.spec_from_file_location("rhfpsp_kpoint", PATH)
q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)
UNIT = (2 * np.pi / 7.4)**2
Z, R0, C1, C2 = 2, 0.2, -9.11202340, 1.69836797


def v_float(n2):
    """V_G in Ry from a numerical radial transform of V(r), without formula (1)."""
    K = (UNIT * n2)**0.5
    f = quad(lambda r: 4 * np.pi * r * np.sin(K * r) / K * (Z / r * erfc(r / (2**0.5 * R0)) + np.exp(-(r / R0)**2 / 2) * (C1 + C2 * (r / R0)**2)),
             0, 12 * R0, epsabs=1e-13, limit=400)[0]
    return 2 * (f - 4 * np.pi * Z / K**2) / (7.4**3 / 4)


# --- a small model with every level known in floats ---------------------------------------------------------------------------

class Small:
    j, m, trial = (5, 2, 1), 12, 120
    options = {"E": 26, "F": 110, "c": 3}

    def __init__(self):
        self.rho = {G: x for G, x in q.read_rho().items() if sum(i * i for i in G) <= 48}
        self.pot = q.Potential(self.rho, g2=48, far=None)
        W = {}
        for G in self.pot.G.tolist():
            n2 = sum(i * i for i in G)
            W[tuple(G)] = v_float(n2) + 8 / (np.pi * 7.4) * float(self.rho[tuple(sorted(map(abs, G), reverse=True))]) / n2
        self.W = W
        self.G, self.levels, self.U = self.solve(self.j, self.m, 1.0)
        self.pairs = [(str(a), f"{0.01 - self.solve((0, 0, 0), 1, 1 - a)[1][0]:.4f}") for a in (0.35, 0.65)]
        self.x = np.rint(self.U[:, 0] * 2.0**30).astype(np.int64)
        self.nu, self.top = f"{self.levels[1] - 0.05:.5f}", f"{self.levels[0] + 0.01:.5f}"

    def solve(self, j, m, kinetic):
        G, t = q.waves(j, m, self.trial)
        at = {tuple(g): i for i, g in enumerate(G.tolist())}
        H = np.diag(kinetic * UNIT * t / m**2)
        for d, w in self.W.items():
            for i, g in enumerate(G.tolist()):
                k = at.get((g[0] + d[0], g[1] + d[1], g[2] + d[2]))
                if k is not None:
                    H[k, i] = w
        return G, *np.linalg.eigh(H)

    def check(self, x=None, pot=None, **changes):
        options = {**self.options, "pairs": self.pairs, "nu": self.nu, "U": self.top, **changes}
        return q.check(pot or self.pot, self.j, self.m, self.x if x is None else x, self.trial, **options)


@pytest.fixture(scope="module")
def small():
    return Small()


@pytest.fixture(scope="module")
def result(small):
    return small.check()


@pytest.fixture(scope="module")
def real():
    """The real cutoffs at L."""
    pot = q.Potential(q.read_rho())
    return pot, q.Solver(pot)((18, 18, 18), 36)


# --- enclosures ---------------------------------------------------------------------------------------------------------------

def test_enclosures_agree_with_floats(small, real):
    for n2 in (3, 4, 8, 48):
        assert float(small.pot.V[n2].mid()) == pytest.approx(v_float(n2), abs=1e-10)
    pot = real[0]
    n2 = np.array(list(pot.V))
    far = q.estimate.v_loc((UNIT * n2)**0.5, 7.4**3 / 4, q.estimate.HELIUM)
    assert np.allclose([float(x.mid()) for x in pot.V.values()], far, rtol=1e-11, atol=0)
    assert float(pot.unit.mid()) == pytest.approx(UNIT, rel=1e-14) and pot.radius < 1e-30
    assert len(pot.G) == 45910 and 0 < pot.delta * Fr(UNIT) < 1e-9


def test_rational_operator_is_within_delta(small):
    exact = sum(abs(small.W[tuple(G)] / UNIT - w / 2.0**q.WBITS) for G, w in zip(small.pot.G.tolist(), small.pot.W.tolist()))
    assert exact < float(small.pot.delta) + 1e-9
    worse = q.Potential(small.rho, g2=48, far=None, rational=[x + 2**20 for x in small.pot.rational])
    assert float(worse.delta) == pytest.approx(len(small.pot.G) * 2.0**(20 - q.WBITS), rel=1e-4)


def test_tail_is_above_the_direct_sum(real):
    n2 = (q.estimate.ball(60**2 / UNIT)**2).sum(1)
    sizes, counts = np.unique(n2[n2 > q.G2], return_counts=True)
    direct = (counts * abs(q.estimate.v_loc((UNIT * sizes)**0.5, 7.4**3 / 4, q.estimate.HELIUM))).sum()
    assert direct * (1 - 1e-9) <= float(real[0].tau) < direct * (1 + 1e-5)


@pytest.mark.parametrize("R", [12, 28, 36])
def test_tail_integral_against_quadrature(R):
    ctx.prec = 128
    p, c = {name: q.ball(x) for name, x in q.HELIUM.items()}, 5**0.5 / 2 * UNIT**0.5
    f = lambda s: 2 * np.exp(-(s * R0)**2 / 2) * (4 * np.pi * Z / s**2 + (2 * np.pi)**1.5 * R0**3 * (abs(C1 + 3 * C2) + C2 * (s * R0)**2))
    value = quad(lambda s: (s + c)**2 * f(s), R - 2 * c, R + 60, epsabs=0, epsrel=1e-11, limit=500)[0] / (2 * np.pi**2)
    assert float(q.tail_integral(p, q.ball(Fr(UNIT)), q.ball(R)).mid()) == pytest.approx(value, rel=1e-8)
    with pytest.raises(q.NotProven, match="tail"):
        q.tail_integral(p, q.ball(Fr(UNIT)), q.ball(8))


# --- pieces ---------------------------------------------------------------------------------------------------------------------

def test_list_of_waves_is_counted_independently():
    for j, m, cut in (((0, 0, 0), 1, 40), ((5, 2, 1), 12, 33), ((36, 18, 0), 36, 29)):
        r = range(-12, 13)
        brute = sum((x - y) % 2 == (y - z) % 2 == 0 and (m * x + j[0])**2 + (m * y + j[1])**2 + (m * z + j[2])**2 <= cut * m * m
                    for x in r for y in r for z in r)
        G, t = q.waves(j, m, cut)
        assert len(G) == brute == q.count_waves(j, m, cut)


def test_norm_of_a_rounded_block():
    """E1 = E2 = 1: the norm of [[1, 1], [1, 0]] is 1.618, above |[E1 E2]|_F = 1.414 and below the bound 1.732."""
    norm = np.linalg.norm([[1, 1], [1, 0]], 2)
    assert norm == pytest.approx(1.618, abs=1e-3) and norm > 2**0.5
    assert norm < q.rounding_norm(1, 1, Fr(1)) < 1.7321
    rng = np.random.default_rng(0)
    for n, k in ((3, 5), (6, 1), (4, 40)):
        E = np.sign(rng.normal(size=(n, n)))
        E = np.triu(E) + np.triu(E, 1).T
        F = np.sign(rng.normal(size=(n, k)))
        assert np.linalg.norm(np.block([[E, F], [F.T, np.zeros((k, k))]]), 2) <= q.rounding_norm(n, k, Fr(1))


def test_cholesky_margin():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(30, 60))
    A = np.rint(X @ X.T * 2.0**40).astype(np.int64).astype(object) * 2**20
    margin, _ = q.cholesky_margin(A, 60)
    low = np.linalg.eigvalsh(X @ X.T)[0]
    assert 0.99 * low < margin < low
    shifted = A.copy()
    shifted[np.diag_indices(30)] -= int(1.01 * low * 2**60)
    with pytest.raises(q.NotProven, match="not positive"):
        q.cholesky_margin(shifted, 60)
    A[0, 1] += 1
    with pytest.raises(q.NotProven, match="symmetric"):
        q.cholesky_margin(A, 60)


# --- true statements ------------------------------------------------------------------------------------------------------------

def test_small_model_against_full_diagonalisation(small, result):
    """The full matrix up to the cutoff of the trial vector: its lowest level is at most the Rayleigh quotient, and not below l."""
    low, high = float(result["l"].lower()), float(result["rayleigh"].upper())
    assert low <= small.levels[0] <= high + 1e-12
    assert high - low == pytest.approx(float(result["excess"]), rel=1e-2) and high - low < 1e-2
    assert high == pytest.approx(small.levels[0], abs=1e-9)
    assert result["margin"] > 0 and result["lambda"] > 0


def test_small_density_against_a_direct_sum(small, result):
    at = {tuple(g): x for g, x in zip(small.G.tolist(), small.U[:, 0])}
    for i in (0, 3, len(small.pot.orbits) - 1):
        members = small.pot.G[small.pot.orbit == i].tolist()
        direct = [2 * sum(x * at.get((g[0] + d[0], g[1] + d[1], g[2] + d[2]), 0) for g, x in at.items()) for d in members]
        assert result["density"][i] / 2.0**60 == pytest.approx(np.mean(direct), abs=1e-8)


def test_exact_quotient_does_not_depend_on_the_length_of_v(small, result):
    short = small.check(x=np.rint(small.U[:, 0] * 0.9 * 2.0**30).astype(np.int64))
    assert abs(float(short["l"].mid()) - float(result["l"].mid())) < 1e-6


def test_real_cutoffs_at_L(real):
    pot, x = real
    out = q.check(pot, (18, 18, 18), 36, x, claim_l="-0.14122", pairs=[("0.35", "1.48"), ("0.65", "5.0")], nu="0.625", U="-0.082")
    assert out["n"] == 272 and out["q"] == 8578 and float(out["excess"]) < 1e-6
    assert float(out["lambda"]) * UNIT < 1e-3 and float(out["eps_B"]) < 1e-5 and float(out["cholesky"]) < 1e-5


def test_defaults_are_those_of_the_certificate(real, monkeypatch, capsys):
    """The command line has no options for these numbers, so with others it would say NOT PROVEN for the present rho.json."""
    cert = json.loads((PATH.parent / "certificates" / "helium-40.json").read_text())
    model, proof = cert["model"], cert["proof"]
    assert (q.HELIUM, q.A_HE) == (model["pseudopotential"], model["a_bohr"])
    assert (q.G2, q.G2_FAR, q.TRIAL) == (proof["g2"], proof["far"], proof["trial"])
    assert q.DEFAULT == {"pairs": [(x["a"], x["b"]) for x in proof["kinetic"]], "nu": proof["nu"], "U": proof["U"], **proof["count"]}
    rho = {" ".join(map(str, G)): int(x * 2**proof["rho"]["bits"]) for G, x in q.read_rho().items()}
    assert rho == proof["rho"]["coefficients"]
    monkeypatch.setattr("sys.argv", ["kpoint.py", "check", "40", "20,20,20"])
    monkeypatch.setattr(q, "header", lambda: real[0])
    assert q.main() == 0, capsys.readouterr().out


# --- false claims, each with the reason for which it has to fail ------------------------------------------------------------------

def mixed(small, weight):
    v = np.sqrt(1 - weight) * small.U[:, 0] + np.sqrt(weight) * small.U[:, 1]
    return np.rint(v * 2.0**30).astype(np.int64)


def test_rejects_nu_above_the_second_level(small):
    with pytest.raises(q.NotProven, match="matrix not positive"):
        small.check(nu=f"{small.levels[1] + 1e-3:.6f}")


def test_rejects_b_that_leaves_nothing_positive(small):
    a, b = small.pairs[1]
    with pytest.raises(q.NotProven, match="not positive on Q"):
        small.check(pairs=[(a, "16")], sigma=(a, "16", 0))
    with pytest.raises(q.NotProven, match="A_K is not positive"):
        small.check(sigma=(a, b, 1))


def test_kinetic_bound_accepts_a_true_b_and_rejects_a_false_one(small):
    """b too small makes (3)' false."""
    a, b = small.pairs[0]
    true = Fr(b) - Fr(1, 100)
    assert q.kinetic(small.pot, a, true + Fr(1, 5), 40, 130)["margin"] > 0
    with pytest.raises(q.NotProven, match="matrix not positive"):
        q.kinetic(small.pot, a, true - Fr(1, 100), 40, 130)


def test_rejects_a_wrong_density(small, result):
    G = small.pot.orbits[0]
    value = Fr(result["density"][0], 2**60)
    small.check(claim_density=[(G, value, Fr(1, 10**9))])
    with pytest.raises(q.NotProven, match="density"):
        small.check(claim_density=[(G, value + Fr(1, 10**6), Fr(1, 10**9))])


def test_rejects_a_claim_that_a_perturbed_vector_does_not_support(small, result):
    claim = Fr(float(result["l"].lower()) - 1e-9)
    small.check(claim_l=claim)
    noise = np.random.default_rng(2).normal(size=len(small.x)) * 1e-5 * 2**30
    with pytest.raises(q.NotProven, match="claimed l"):
        small.check(x=small.x + np.rint(noise).astype(np.int64), claim_l=claim)


def test_rejects_too_much_of_the_second_level(small):
    """With nu 0.05 below lambda_2, a weight w of the second level leaves lambda_2 - w (lambda_2 - lambda_1) on the vector
    orthogonal to v. The bounds of the proof use up 0.022 u = 0.016 Ry of the 0.05 before that, so only a fifth of it is accepted."""
    enough = 0.05 / (small.levels[1] - small.levels[0])
    small.check(x=mixed(small, 0.2 * enough), U="0.1")
    with pytest.raises(q.NotProven, match="matrix not positive"):
        small.check(x=mixed(small, 1.2 * enough), U="0.1")


def test_rejects_U_below_the_quotient(small):
    with pytest.raises(q.NotProven, match="at most U"):
        small.check(U=f"{small.levels[0] - 1e-5:.6f}")
    with pytest.raises(q.NotProven, match="U < nu"):
        small.check(U=small.nu)


@pytest.mark.parametrize("change", ["missing", "twice", "wrong"])
def test_rejects_a_wrong_list_of_waves(small, change):
    G, t = q.waves(small.j, small.m, small.options["F"])
    i = len(G) - 5                                                            # in Q_1
    if change == "missing":
        G, t = np.delete(G, i, 0), np.delete(t, i)
    elif change == "twice":
        G[i], t[i] = G[i - 1], t[i - 1]
    else:
        t[i] += 1
    with pytest.raises(q.NotProven, match="wave"):
        small.check(waves_=(G, t))


def test_rejects_one_changed_coefficient(small, result):
    """In the list of rationals: delta grows by 4e-3 times the number of G in the orbit, and the claims no longer follow."""
    rational = list(small.pot.rational)
    rational[2] += 2**(q.WBITS - 8)
    wrong = q.Potential(small.rho, g2=48, far=None, rational=rational)
    assert wrong.delta >= Fr(1, 256) * int(small.pot.sizes[2])
    with pytest.raises(q.NotProven):
        small.check(pot=wrong, claim_l=Fr(float(result["l"].lower()) - 1e-9))


def test_rejects_a_matrix_that_disagrees_with_the_list(small):
    """There is no way to pass a matrix, so the coefficients of a finished Potential are tampered with, and its sums are not."""
    G = small.pot.G.tolist()
    one, larger = copy.copy(small.pot), copy.copy(small.pot)
    one.W, larger.W = small.pot.W.copy(), small.pot.W.copy()
    one.W[G.index([1, 1, 1])] += 2**20
    larger.W[[G.index([1, 1, 1]), G.index([-1, -1, -1])]] = 2**46
    with pytest.raises(q.NotProven, match="symmetric"):
        small.check(pot=one)
    with pytest.raises(q.NotProven, match="disagree"):
        q.positive(larger, small.j, small.m, 26, 110, 1, 0, 1, 0)


@pytest.mark.parametrize("change", [{"c": 2.5}, {"F": 13}, {"pairs": [("1", "5")]}])
def test_rejects_missing_hypotheses(small, change):
    with pytest.raises(q.NotProven):
        small.check(**change)


# --- inputs for which an earlier version accepted a false statement, or could have ------------------------------------------------

def made(w, g2, **changes):
    """The helium operator with a density that makes W_G/u equal to w on the given orbits and 0 elsewhere, up to 1e-24."""
    base = q.Potential({}, g2=g2, far=None)
    rho = {}
    for G in base.orbits:
        n2 = sum(i * i for i in G)
        x = n2 * (base.unit * q.ball(w.get(G, 0)) - base.V[n2]) / base.kappa
        rho[G] = Fr(round(q.fraction(x.mid()) * 10**30), 10**30)
    return q.Potential(rho, g2=g2, far=None, **changes)


def two_waves(pot, x=(2**29, 2**29), **changes):
    """k = (1/2, 1/2, 1/2) with two plane waves in the trial vector and in P. With w = -1/64 on (1, 1, 1) the levels of this 2 x 2
    block are 47/64 and 49/64 (times u: 0.52944 and 0.55196 Ry)."""
    options = {"E": 1, "F": 7, "c": 3, "pairs": [("0.95", "0.10")], "nu": "0.54", "U": "0.535", **changes}
    return q.check(pot, (1, 1, 1), 2, np.array(x, np.int64), 1, **options)


@pytest.fixture(scope="module")
def pair():
    return made({(1, 1, 1): Fr(-1, 64)}, 3)


def test_a_model_with_two_waves(pair):
    out = two_waves(pair)
    assert float(out["l"].lower()) < 47 / 64 * UNIT == pytest.approx(float(out["rayleigh"].mid()), abs=1e-12)


def test_rejects_the_most_negative_integer(pair):
    """Its square is 0 in 64 bits, and abs leaves it negative. Without a potential, at k = (1/3, 1/3, 1/3), v is almost the wave with
    |K|^2 = 4/3. Orthogonal to it is the wave with 1/3 < 0.9, so the form is not positive."""
    G, t = q.waves((1, 1, 1), 3, 4)
    x = np.zeros(len(G), np.int64)
    x[0], x[(G == -1).all(1)] = 2**30, -2**63
    with pytest.raises(q.NotProven, match="bad trial vector"):
        q.positive(made({}, 3), (1, 1, 1), 3, Fr(3, 2), 4, 1, Fr(9, 10), 1, 0, (G, x, 2**60 + 2**126), 3)
    with pytest.raises(q.NotProven, match="bad trial vector"):
        two_waves(pair, (-2**63, -2**63))


def test_rejects_vectors_that_wrap_to_zero():
    with pytest.raises(q.NotProven, match="outside the box"):
        q.Box(3).at(np.array([[-2**63, -2**63, -2**63]]))


def test_kinetic_energies_of_the_residual_do_not_wrap():
    """The constant wave gives lambda_1 <= 0. In 64 bits m^2 |K|^2 = 200 m^2 is negative, which gave l = +1.7e-5 Ry."""
    pot, m = made({(1, 1, 1): Fr(-1, 2**20), (10, 0, 0): Fr(1, 2**7), (14, 2, 0): Fr(1, 2**10)}, 200), 3 * 10**8
    assert 200 * m**2 > 2**63 and pot.modulus < Fr("0.06") / Fr(UNIT)                                  # so (3)' holds
    G, _ = q.waves((0, 0, 0), m, 3)
    x = np.where((G == 0).all(1), 2**30, np.where((G == 1).all(1), 1, 0))
    out = q.check(pot, (0, 0, 0), m, x, 3, E=1, F=1, c=3, pairs=[("0.9", "0.06")], nu="0.36", U="0.01")
    assert out["l"] <= 0


def test_every_denominator_of_the_lower_bound_is_checked():
    r, t = np.array([1, 1], object), np.array([0, -4], object)
    with pytest.raises(q.NotProven, match="A_K is not positive"):
        q.lower_bound(1, Fr(0), r, t, (0, 0, 0), 1, Fr(1, 2), Fr(1, 10), Fr(1, 2), Fr(1))


def test_rejects_weights_beyond_24_bits(pair):
    """Two levels lie below nu = 0.55162 (the second in P alone is at 0.55196, and the coupling to Q lowers it by 5.2e-4 u,
    more than the 4.8e-4 u needed).
    The pair (a, b) makes D = 2^-94 on the first shell of Q. Its weight, above 2^63, was cast to -2^63, and that shell dropped out."""
    nu, b = (q.above(q.ball(x) / pair.unit + q.ball(pair.delta)) for x in ("0.55162", "1.33"))
    shift = q.above(nu + q.rounding_norm(2, 20, Fr(1, 2**29) + Fr(1, 2**45)))
    with pytest.raises(q.NotProven, match="weight w is outside"):
        two_waves(pair, pairs=[((shift + b + Fr(1, 2**94)) / Fr(11, 4), "1.33")], nu="0.55162")


def test_cholesky_margin_needs_enough_bits():
    with pytest.raises(q.NotProven, match="bits"):
        q.cholesky_margin(np.array([[2**40]], object), 40)


def test_rational_needs_one_integer_per_orbit():
    """-2^38 + 1/2 was cut to an integer for the matrix and not for delta: the printed quotient missed the true one."""
    w = Fr(-2**39 + 1, 2)
    for wrong in ([w], [float(-2**38)], [], [1, 2], ["1"]):
        with pytest.raises(q.NotProven, match="one integer per orbit"):
            made({(1, 1, 1): w / 2**44}, 3, rational=wrong)
    pot = made({}, 3, rational=np.array([2**38]))                             # squares of numpy integers would wrap
    assert pot.square == 8 * 2**76 and pot.modulus == Fr(1, 8) and type(pot.rational[0]) is int


def test_only_sigma_is_free_in_the_choice_for_the_lower_bound(pair):
    """a = 1/2, b = -100 is no pair of (3)': it gave l = 0.52942 Ry, above a quotient that is below 0.52936 Ry."""
    with pytest.raises(q.NotProven, match="not one of the pairs"):
        two_waves(pair, sigma=(Fr(1, 2), -100, 1))
    with pytest.raises(q.NotProven, match="0 <= sigma <= 1"):
        two_waves(pair, sigma=("0.95", "0.10", 2))
    assert two_waves(pair, sigma=("0.95", "0.10", 0))["l"] < two_waves(pair)["rayleigh"]


def test_unknown_options_and_matrices_are_refused(pair):
    """A matrix could be passed as an option: a diagonal one gave a count for nu = 0.555, above two levels."""
    for option in ({"matrix": lambda W: W * 0}, {"typo": 1}):
        with pytest.raises(TypeError, match="unknown options"):
            two_waves(pair, **option)


def test_rejects_lists_whose_squares_do_not_fit():
    """32^2 m^2 = 2^64 is 0 in 64 bits, so one wrong wave passed for G = 0, the only wave up to the cut."""
    with pytest.raises(q.NotProven, match="so large"):
        q.check_list(np.array([[32, 0, 0]]), np.array([0]), (0, 0, 0), 2**27, 1)
    for G, t in ((np.zeros((1, 3)), np.zeros(1, np.int64)), (np.zeros((1, 3), np.int64), np.zeros((1, 1), np.int64))):
        with pytest.raises(q.NotProven, match="int64 arrays"):
            q.check_list(G, t, (0, 0, 0), 1, 1)


def test_rejects_a_wrong_norm_of_the_trial_vector(pair):
    G, _ = q.waves((1, 1, 1), 2, 7)
    with pytest.raises(q.NotProven, match="norm of the trial vector"):
        q.positive(pair, (1, 1, 1), 2, 1, 7, 1, 0, 1, 0, (G, np.full(len(G), 2**20), 2**60), 3)


def test_hypotheses_on_k_and_on_the_potential():
    for j, m in (((0, 0, 0), -2), ((0, 0, 0), 0), ((0, 0, 0), 2.0), ((0.5, 0, 0), 2), ((np.int64(1), 0, 0), 2), ((True, 0, 0), 2), ((1, 0), 2)):
        with pytest.raises(q.NotProven, match="three Python integers"):
            q.waves(j, m, 3)
        with pytest.raises(q.NotProven, match="three Python integers"):
            q.count_waves(j, m, 3)
    for wrong in ({"a": "-7.4"}, {"psp": {**q.HELIUM, "r": "-0.2"}}, {"psp": {**q.HELIUM, "Z": "-2"}}):
        with pytest.raises(q.NotProven, match="r_loc > 0"):
            q.Potential({}, g2=3, far=None, **wrong)


def test_printed_bounds_are_rounded_outward(capsys):
    """An interval of width 4e-18: rounded to nearest, both ends were printed as 0.080103923, below lambda_1."""
    pot = made({(1, 1, 1): Fr(1, 2**40)}, 3)
    G = q.waves((1, 0, 0), 3, 3)[0]
    x = np.where((G == 0).all(1), 2**30, np.where((G == [-1, 1, 1]).all(1), 1, 0))
    out = q.check(pot, (1, 0, 0), 3, x, 3, E=1, F=3, c=3, pairs=[("0.5", "0.01")], nu="0.2", U="0.1")
    q.report(pot, (1, 0, 0), 3, out, {})
    text = capsys.readouterr().out
    low, high = (Fr(y) for y in text.split("[")[1].split("]")[0].split(", "))
    assert low <= q.fraction(out["l"].lower()) and q.fraction(out["rayleigh"].upper()) <= high and high - low < Fr(2, 10**9)
    printed = {name: Fr(text.split(name + " ")[1].split()[0].strip(",;")) for name in ("width", "margin", "lambda", "B", "residual", "norm")}
    unit = q.fraction(pot.unit.mid())
    assert printed["width"] >= q.fraction(out["excess"]) and printed["margin"] <= out["margin"] * unit
    for name, key in (("lambda", "lambda"), ("B", "eps_B"), ("residual", "cholesky")):
        assert out[key] * unit <= printed[name] <= out[key] * unit * Fr(102, 100)
    assert printed["norm"]**2 >= q.fraction(out["density_far"])


def test_show_with_a_direction():
    assert [q.show(Fr(x), 3, up=up) for x in ("0.12345", "-0.12345") for up in (True, False)] == ["0.124", "0.123", "-0.123", "-0.124"]
    assert q.show(Fr(999999, 10**12), 3, up=True) == "0.00000100" and q.show(q.ball("0.5"), 3, up=False) == "0.5" and q.show(0, up=True) == "0"
