"""Growth of bounds in moving coordinates, on linear problems where the answer is known."""
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import frames
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

VECTORS = np.array([[1.0, 1.0, 0.5], [0.5, -1.0, 1.0], [0.2, 0.3, -1.0]])
CONSTANT = VECTORS @ np.diag([1.0, -3.0, -40.0]) @ np.linalg.inv(VECTORS)
TURN = np.array([[0.0, 2.0, 0.0], [-2.0, 0.0, 1.0], [0.0, -1.0, 0.0]])
RATES = np.diag([1.0, -5.0, -60.0])


def data(times, js, q=None):
    logs = {"fixed": np.zeros((len(times), len(js[0])))}
    q = frames.moving_frame(times, js, logs["fixed"]) if q is None else q
    one = np.ones(len(js[0]))
    return frames.Data(times, js, logs, {"fixed": q}, one, one)


def constant(steps, end=8.0):
    times = np.linspace(0, end, 8 * steps + 1)
    return data(times, np.tile(CONSTANT, (len(times), 1, 1)))


def turning(times):
    """x' = J x with J = R D R^T + K, R = exp(K t): in the frame R it is z' = D z, D diagonal."""
    r = np.array([expm(TURN * t) for t in times])
    return data(times, r @ RATES @ r.transpose(0, 2, 1) + TURN, r)


def log_growth(m):
    return np.log10(np.abs(m).sum(1).max())


@pytest.mark.parametrize("size", [1.0, 30.0, 900.0])
def test_exponential_with_its_scale(size):
    m = size * np.array([[-2.0, 1.0], [0.5, 0.3]])
    found, log = frames.metzler_expm(m)
    values, v = np.linalg.eig(m)
    exact = v @ np.diag(np.exp(values - values.max())) @ np.linalg.inv(v)
    assert np.allclose(found * 10 ** (log - values.max() / np.log(10)), exact, rtol=1e-9)


@pytest.mark.parametrize("steps", [4, 40])
def test_eigenvectors_lose_nothing_for_constant_real_rates(steps):
    d = constant(steps)
    exact = log_growth(expm(CONSTANT * 8))
    assert d.true_and_b(steps)[0] == pytest.approx(exact, abs=1e-9)
    assert d.eigen(steps) == pytest.approx(exact, abs=1e-6)
    assert d.eigen(steps, box=True) == pytest.approx(exact, abs=1e-6)


def test_constant_problem_in_the_other_frames():
    d = constant(40)
    assert d.true_and_b(40)[1] == pytest.approx(log_growth(expm(frames.comparison(CONSTANT) * 8)), abs=1e-9)
    # The frame settles on the Schur vectors in the order of the rates. Signs do not matter to the bound.
    q = np.linalg.qr(VECTORS)[0]  # the eigenvectors are sorted from the largest rate down
    t = q.T @ CONSTANT @ q
    assert np.allclose(np.tril(t, -1), 0, atol=1e-12)
    assert np.allclose(np.abs(d.frames["fixed"][-1]), np.abs(q), atol=1e-8)
    settled = data(d.times, d.js, np.tile(q, (len(d.times), 1, 1)))
    exact = log_growth(np.abs(q) @ expm(frames.comparison(t) * 8) @ np.abs(q.T))
    for found in (settled.follow(40, "fixed"), settled.follow(40, "fixed", 4), settled.fixed(40, "fixed", box=True)):
        assert found == pytest.approx(exact, abs=1e-8)


def test_a_turning_frame_is_followed():
    d = turning(np.linspace(0, 4, 8 * 100 + 1))
    exact = log_growth(np.abs(expm(TURN * 4)) @ expm(RATES * 4))
    assert d.follow(100, "fixed") == pytest.approx(exact, abs=1e-6)
    assert d.follow(100, "fixed", 4) == pytest.approx(exact, abs=1e-3)
    assert exact < d.follow(100, "fixed", 4) < d.follow(100, "fixed", 2) < d.follow(50, "fixed", 2)
    assert d.fixed(100, "fixed") > exact + 1  # pays for the turn: 2.2 times 4 inside, and at the joints
    assert d.follow(100, "fixed", 4, 1e-3) > d.follow(100, "fixed", 4)
    q = frames.moving_frame(d.times, d.js, d.logs["fixed"])
    assert np.allclose(np.abs(q[400:]), np.abs(d.frames["fixed"][400:]), atol=2e-3)


def test_halving_pays_for_a_quick_turn():
    # A turn by 2.4 at t = 2 within about 0.1, where the rates differ by 61. The known frame is the turned one.
    times = np.linspace(0, 4, 8 * 1000 + 1)
    angle, speed = 1.2 * (1 + np.tanh((times - 2) / 0.05)), 24 / np.cosh((times - 2) / 0.05) ** 2
    c, s, o = np.cos(angle), np.sin(angle), np.zeros_like(times)
    r = np.moveaxis(np.array([[c, -s], [s, c]]), -1, 0)
    turn = np.moveaxis(np.array([[o, -speed], [speed, o]]), -1, 0)
    d = data(times, r @ np.diag([1.0, -60.0]) @ r.transpose(0, 2, 1) + turn, r)
    exact = d.follow(1000, "fixed")
    assert exact == pytest.approx(log_growth(np.abs(r[-1]) @ np.diag(np.exp([4.0, -240.0]))), abs=1e-3)
    assert d.follow(4, "fixed", 4) > exact + 5
    kept = frames.halved(d, 4, 0.3)
    fine = frames.between(d, kept["times"])
    fine.frames["fixed"] = kept["q"]
    steps = (len(fine.times) - 1) // 8
    assert 4 < steps < 200 and np.all(np.diff(fine.times) > 0) and fine.times[-1] == 4
    for a, _, b in fine.pieces(steps):
        rate = np.linalg.eigvals(fine.inside(a, b, "fixed", 4)).real.max()
        assert rate * (fine.times[b] - fine.times[a]) <= 0.3 + 1e-9
    assert fine.follow(steps, "fixed", 4) == pytest.approx(exact, abs=0.5)
