"""The inequalities of notes/lda-lower-bound.md on random states, and that the test can fail."""
import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "experiments" / "lda_modified_gap"


def load(name):
    spec = importlib.util.spec_from_file_location(f"lda_modified_gap_{name}_for_test", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


iq = load("inequality")


def test_random_states():
    worst = iq.run(300, seed=7)
    assert len(worst) == 6 and max(worst.values()) < 1e-9


def test_a_price_that_is_too_small_is_seen():
    rng = np.random.default_rng(7)
    low_u = max(iq.trial(rng, 1, 0.6, 0.3)["loss of exchange"] for _ in range(300))
    assert low_u > 1e-4


def test_scalar_inequalities():
    t = np.geomspace(1e-4, 1e4, 4000)
    assert (iq.h(1 + t) <= (8 / 9 * t**2 + t ** (8 / 3)) * (1 + 1e-12) + 1e-14).all()          # Lemma 2 (i)
    assert 0.99 < iq.split_constant() <= 1                                                      # and 1 cannot be lowered
    assert abs(iq.v(8 / 9) - 1 / 3) < 1e-6                                                      # Lemma 2 (ii)
    rho, share = np.geomspace(1e-6, 2, 50), 0.2                                                 # U_s against its closed bound
    U, bound = iq.potential(rho, share), 8 / 9 * iq.CX * rho ** (1 / 3) + iq.CX**2 / (4 * share * iq.K_LT)
    assert (U <= bound * (1 + 1e-4)).all() and (U >= 8 / 9 * iq.CX * rho ** (1 / 3)).all()


def test_the_price_with_few_excited_electrons():
    v = load("filling").prices(iq.h)
    a, t = np.random.default_rng(3).uniform(size=(2, 4000))
    for u, top in ((0.9, 0.05), (1.0, 0.2), (1.5, 1.0)):
        s = abs(np.sqrt(1 - top * a) - t)
        price = float(v(np.array([u]), np.array([top]))[0])
        assert price < 1 / 3 + 1e-6 and (iq.h(s) <= u * t**2 + (price + 2e-3) * top * a).all()


def plane_waves(m, top):
    """Side 2 pi. Wave vectors k + G on the midpoint grid of m^3 k-points, |G_i| <= top, and their kinetic energies."""
    one = (np.arange(m) + 0.5) / m - 0.5
    k = np.stack(np.meshgrid(one, one, one, indexing="ij"), -1).reshape(-1, 1, 3)
    line = np.arange(-top, top + 1)
    G = np.stack(np.meshgrid(line, line, line, indexing="ij"), -1).reshape(1, -1, 3)
    return G[0], ((k + G) ** 2).sum(-1) / 2


def test_the_proved_kinetic_constant():
    volume, C0 = (2 * np.pi) ** 3, 2**1.5 / (3 * np.pi**2)
    z = (np.arange(200000) + 0.5) / 200000
    assert abs(np.mean((1 - z**0.75) ** 2) - 9 / 35) < 1e-9
    assert abs(9 / 35 * C0 ** (-2 / 3) / iq.K_WEAK - 1) < 1e-12 and iq.K_WEAK < iq.K_LT

    _, T = plane_waves(8, 7)                                       # C0, with its factor 2 for spin, by counting over the zone
    low = T <= 18.0
    density = 2 * low.sum() / len(T) / volume
    assert abs(density / (C0 * 18.0**1.5) - 1) < 0.01
    spent = 2 * (T * low).sum() / len(T) / volume                  # the filled sea: K_CL, which is 7/3 of the proved constant
    assert abs(spent / density ** (5 / 3) / (7 / 3 * iq.K_WEAK) - 1) < 0.01

    # The inequality itself. On a finite grid of k the number of low states is larger than in the zone: use the grid's own C.
    G, T = plane_waves(4, 1)
    levels = np.unique(T.round(12))
    C = max(2 * (T <= E + 1e-9).sum() / len(T) / volume / E**1.5 for E in levels)
    points = np.stack(np.meshgrid(*[np.arange(5) * 2 * np.pi / 5] * 3, indexing="ij"), -1).reshape(-1, 3)
    wave = np.exp(1j * points @ G.T) / volume**0.5                 # 5 points a side integrate densities exactly, so the proof holds on them
    rng, ratios = np.random.default_rng(5), []

    def ratio(columns):
        """columns[k]: B_k = columns columns^*, a contraction."""
        rho = 2 * np.mean([(abs(wave @ c) ** 2).sum(1) for c in columns], axis=0)
        kinetic = 2 * np.mean([(t[:, None] * abs(c) ** 2).sum() for t, c in zip(T, columns)])
        return 9 / 35 * C ** (-2 / 3) * volume * np.mean(rho ** (5 / 3)) / kinetic

    for rank in (1, 3, 10):                                        # random contractions
        ratios.append(ratio([np.linalg.qr(rng.normal(size=(27, rank)) + 1j * rng.normal(size=(27, rank)))[0]
                             * rng.uniform(size=rank) for _ in T]))
    for E in levels[:12]:                                          # all low states, and one orbital per k piled up at x = 0
        ratios.append(ratio([np.eye(27)[:, t <= E + 1e-9] for t in T]))
        piled = [(t <= E + 1e-9).astype(float) for t in T]
        ratios.append(ratio([(p / max(np.linalg.norm(p), 1))[:, None] for p in piled]))
    assert max(ratios) <= 1                                        # the largest is the lowest level filled, where it is 9/35:
    assert abs(max(ratios) - 9 / 35) < 1e-9                        # a constant four times as large would be seen to fail


def test_exchange_alone_has_the_constant_one():
    c = load("correlation")
    assert abs(c.q(lambda r: -0.75 * (9 / (4 * np.pi**2)) ** (1 / 3) / r, 2.0) - 1) < 1e-5
    grid = np.geomspace(0.01, 10, 50)
    assert 0 < c.q(c.pw, grid).min() and c.q(c.pw, grid).max() < 0.25
    assert all(c.q(c.pw, r) <= c.reach(c.pw, r) < 1 for r in (1.5, 8.5, 100))
    assert abs(c.reach(lambda r: -0.75 * (9 / (4 * np.pi**2)) ** (1 / 3) / r, 2.0) - 1) < 1e-4
