"""How wide does [a, b] get for a family of mechanisms? Linear theory in floats, no proof (notes/ignition-family.md).

    uv run python experiments/vign1/family_floats.py h2          # also gri30, gri30-10atm; [--steps 1500] [--rtol 1e-8]

Along a float trajectory x(t) up to T0 + 400 K, for delta = 1:

  true  S_r' = J S_r + F_r Q_r for every direction r. To first order the delays of the family fill tau (1 +- delta s),
        s = sum over r of |S_r,T| / (T' tau): the best that any proof can give.
  b)    w' = |J| w + G, the component-wise bound (J_ii with its sign), linear part only.

For methane b) is hopeless, as in validated-ignition.md, and family_frame.py treats the moving frame."""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).parent))
from family import columns, directions  # noqa: E402
from growth import comparison  # noqa: E402
from scaling import CASES, case_reactor, equal_steps  # noqa: E402


def trajectory(reactor, rtol=1e-8):
    """The float solution up to T0 + 400 K. The radicals start at 0 and the delay depends on them from the first moments, so the
    absolute tolerance is far below that of scaling.py."""
    at, t0 = reactor.at(float), float(reactor.t0)
    x0 = np.array([t0, *(float(reactor.start[n]) for n in reactor.free)])

    def event(t, x):
        return x[0] - t0 - 400
    event.terminal = True
    return solve_ivp(lambda t, x: at.f(x), (0, 1), x0, jac=lambda t, x: np.array(at.f(x, True)[1]), events=event, method="Radau",
                     dense_output=True, rtol=rtol, atol=[1e-7, *[1e-22] * (len(x0) - 1)], first_step=1e-13)


def propagator(j, h):
    """exp(J h) and the integral of exp(J s) over s from 0 to h."""
    n = len(j)
    block = np.zeros((2 * n, 2 * n))
    block[:n, :n], block[:n, n:] = j * h, np.eye(n) * h
    full = expm(block)
    return full[:n, :n], full[:n, n:]


def linear(reactor, steps, rtol=1e-8):
    """tau, T' there, the sensitivities S (variables x directions) at tau, w of b) there, and the largest w_i / x_i on the way."""
    at = reactor.at(float)
    begin = time.process_time()
    path = trajectory(reactor, rtol)
    print(f"trajectory: {len(path.t)} steps, {path.nfev} times f, {time.process_time() - begin:.0f} CPU s", flush=True)
    times, values = equal_steps(path, steps)
    size = np.maximum(np.abs(values).max(1), 1e-25)
    size[0] = 1.0
    s = w = 0.0
    worst = 0.0
    for a, b in zip(times, times[1:]):
        x = path.sol((a + b) / 2)
        j = np.array(at.f(x, True)[1]) / size[:, None] * size[None, :]
        source = np.array(columns(at, x)).T / size[:, None]
        grow, add = propagator(j, b - a)
        s = grow @ s + add @ source if np.ndim(s) else add @ source
        grow, add = propagator(comparison(j), b - a)
        w = grow @ w + add @ np.abs(source).sum(1) if np.ndim(w) else add @ np.abs(source).sum(1)
        now = np.abs(path.sol(b)) / size
        now[0] = 1.0
        worst = max(worst, (w / np.maximum(now, 1e-12)).max())
    end = path.sol(times[-1])
    return times[-1], at.f(end)[0], s * size[:, None], w * size, worst


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--steps", type=int, default=1500)
    parser.add_argument("--rtol", type=float, default=1e-8)
    args = parser.parse_args()
    begin = time.perf_counter()
    reactor = case_reactor(args.case)
    tau, slope, s, w, worst = linear(reactor, args.steps, args.rtol)
    share = np.abs(s[0]) / slope / tau
    print(f"{args.case}: {s.shape[1]} directions, {args.steps} steps, delay {tau:.6e} s, T' there {slope:.3e} K/s")
    print(f"  true: the delays of the family fill tau (1 +- {share.sum():.3g} delta), so a relative width of {2 * share.sum():.3g} delta")
    print(f"  true, all factors equal: {abs(s[0].sum()) / slope / tau:.5f} (exactly 1: time is only rescaled)")
    print(f"  b), linear: relative width {2 * w[0] / slope / tau:.3g} delta; the largest w_i / x_i on the way (1 K for T) {worst:.3g} delta")
    x = np.array([float(reactor.t0), *(float(reactor.start[n]) for n in reactor.free)])
    names = [(line, "backward" if back else "forward") for line, back, *_ in directions(reactor.at(float), x)]
    print("  largest shares:", ", ".join(f"line {names[k][0]} {names[k][1]} {-s[0][k] / slope / tau:+.3f}" for k in np.argsort(-share)[:6]))
    print(f"  {time.perf_counter() - begin:.0f} s")


if __name__ == "__main__":
    main()
