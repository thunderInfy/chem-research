"""The float densities of experiments/rhfpsp: the three calculations that turn a lowest state into a density, each at one k that is not 0.

There the coefficients of the state are real but not even in G, so the state is complex in real space, and its density is |psi|^2 and
not psi^2. At k = 0 the two agree, and the error does not show in rho, whose coefficient at G = 0 is set by hand. So these tests look at
what each calculation really sums: they record the vector that `solve` returns and the array that goes into `symmetrise`."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parents[1] / "experiments" / "rhfpsp"
spec = importlib.util.spec_from_file_location("rhfpsp_measure_density", HERE / "measure.py")
measure = importlib.util.module_from_spec(spec)
spec.loader.exec_module(measure)
kpoint, e = measure.kpoint, measure.estimate
K, M = (5, 2, 1), 12                                                          # k = K/M, without any symmetry


class Stop(Exception):
    pass


def scf():
    e.Crystal(ecut=40).scf(M)


def mismatch():
    e.mismatch()


def step():
    measure.step(40, M)


@pytest.fixture
def one_k(monkeypatch):
    """Runs a calculation on a grid whose only point is k, until it has its first density: (G, vector), density, density symmetrised."""
    seen, solve, symmetrise, moved = {}, e.Crystal.solve, e.Crystal.symmetrise, e.moved

    def spy_solve(self, k, *args, **options):
        seen["state"] = out = solve(self, k, *args, **options)
        return out

    def spy_symmetrise(self, F):
        seen["raw"], seen["mean"], seen["crystal"] = F.copy(), symmetrise(self, F), self
        raise Stop

    monkeypatch.setattr(e, "grid", lambda m: ([tuple(x / M for x in K)], np.array([1])))
    monkeypatch.setattr(e.Crystal, "solve", spy_solve)
    monkeypatch.setattr(e.Crystal, "symmetrise", spy_symmetrise)

    def run(what):
        if what is mismatch:                                                  # its own density, not that of the scf before it; small cutoffs
            monkeypatch.setattr(e.Crystal, "scf", lambda self, m, tol: setattr(self, "ks", e.grid(m)[0]) or setattr(self, "sizes", np.array([1])) or self)
            monkeypatch.setattr(e, "moved", lambda c, ecut: moved(c, 40))
        with pytest.raises(Stop):
            what()
        return seen
    return run


@pytest.mark.parametrize("what", [scf, mismatch, step])
def test_density_of_a_state_holds_two_electrons(one_k, what):
    seen = one_k(what)
    assert seen["raw"][0, 0, 0] == pytest.approx(2, abs=1e-7)


@pytest.mark.parametrize("what", [scf, mismatch, step])
def test_density_of_a_state_is_the_one_of_the_checker(one_k, what):
    """kpoint.density convolves the coefficients in exact integers, without a Fourier transform."""
    seen = one_k(what)
    G, _, _, U = seen["state"]
    x = np.rint(U[:, 0] / np.linalg.norm(U[:, 0]) * 2.0**30).astype(np.int64)
    pot = kpoint.Potential({}, g2=48, far=None)
    values, _ = kpoint.density(pot, G, x, sum(int(y)**2 for y in x))
    assert not np.allclose(U[:, 0], [dict(zip(map(tuple, G.tolist()), U[:, 0])).get(tuple(-g), 0) for g in G], atol=1e-3)   # not even in G
    mine = seen["mean"].ravel()[seen["crystal"].index(np.array(pot.orbits))]
    assert mine == pytest.approx(np.array(values, float) / 2.0**60, abs=1e-7)


def test_a_density_without_two_electrons_stops(monkeypatch):
    d = e.Crystal(ecut=40)
    G = e.ball(40 / d.unit, tuple(x / M for x in K))
    v = np.random.default_rng(0).normal(size=len(G))
    assert d.density(G, v)[0, 0, 0] == pytest.approx(2, abs=1e-12)
    with pytest.raises(RuntimeError, match="electrons per cell, not 2"):       # a wave listed twice
        d.density(np.concatenate([G, G[:1]]), np.append(v, 1.0))
    monkeypatch.setattr(e, "abs", lambda x: x if np.iscomplexobj(x) else np.abs(x), raising=False)
    with pytest.raises(RuntimeError, match="electrons per cell, not 2"):       # psi^2 again
        d.density(G, v)
