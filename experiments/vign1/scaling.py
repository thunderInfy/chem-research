"""What a certificate would cost for a larger mechanism, and how fast its bound b) would grow. Floats and timings, no proof.

    uv run python experiments/vign1/scaling.py {h2,gri30-c2,gri30,gri30-10atm} [--points 8]
    (and the other names of CASES)

One NASA range per species is used, the one that holds at T0, also beyond Tmid: good enough for growth and timings, not for a
proof. gri30-c2 is GRI-Mech 3.0 without the reactions of nitrogen and C3 species (LEAVE_OUT), a stand-in for a mechanism of 30 species.
Growth: products of matrix exponentials over short steps, for b) of the comparison matrix, for c) of |R| from Q1 R = exp(J h) Q0,
without what happens inside a step, which frames.py measures; c) with x in units of its largest or of its present value.
The numbers of pieces and subintervals are integrals along the trajectory of what search.py would choose at its default settings."""
import argparse
import dataclasses
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from flint import arb, arb_poly, arb_series, ctx  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.linalg import expm  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from check import COARSE, FINE, Model, kept  # noqa: E402
from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import read_thermo  # noqa: E402
from growth import comparison  # noqa: E402
from reactor import Reactor  # noqa: E402
from search import AIR, CACHE, H2_FILES, taylor  # noqa: E402

METHANE = {"CH4": "1", "O2": "2", "N2": "7.52"}
GRI30 = CACHE / "grimech30.dat", CACHE / "thermo30.dat"
ATM = 101325  # Pa
SMALL, FULL = ["CH4", "O2", "H2O", "CO2"], ["CH4", "O2", "H2O", "N2", "CO2"]
CASES = {  # files, T0, pressure in Pa, moles, base species
    "h2": (H2_FILES, 1100, ATM, AIR, ["h2", "o2", "h2o"]),
    "gri30-c2": (GRI30, 1500, ATM, METHANE, SMALL),
    "gri30-c2-10atm": (GRI30, 1500, 10 * ATM, METHANE, SMALL),
    "gri30-c2-1800K": (GRI30, 1800, ATM, METHANE, SMALL),
    "gri30": (GRI30, 1500, ATM, METHANE, FULL),
    "gri30-10atm": (GRI30, 1500, 10 * ATM, METHANE, FULL),
    "gri30-1800K": (GRI30, 1800, ATM, METHANE, FULL),
    "gri30-no-n": (GRI30, 1500, ATM, METHANE, SMALL),
    "gri30-no-n-10atm": (GRI30, 1500, 10 * ATM, METHANE, SMALL),
    "gri30-no-n-1800K": (GRI30, 1800, ATM, METHANE, SMALL),
}
# The cases with fewer reactions, and the rule of check.kept: no reaction that changes a species with N, and for gri30-c2 none that changes
# one with 3 or more C either.
LEAVE_OUT = {case: {"N": 1, "C": 3} for case in CASES if case.startswith("gri30-c2")}
LEAVE_OUT |= {case: {"N": 1} for case in CASES if case.startswith("gri30-no-n")}


def seconds(function, repeat):
    begin = time.perf_counter()
    for _ in range(repeat):
        function()
    return (time.perf_counter() - begin) / repeat


def step(rows, tolerance, h):
    """The rule of search.step. The last coefficients of a high degree are beyond the range of a float."""
    degree = len(rows[0]) - 1
    for _ in range(30):
        size = [1.0] + [max(float(abs(c)) * h**k for k, c in enumerate(row[:4])) for row in rows[1:]]
        new = min(float((arb(tolerance * s) / abs(row[k])).root(k)) for row, s in zip(rows, size) for k in (degree - 1, degree)
                  if row[k] != 0)
        done, h = abs(new / h - 1) < 0.01, new
        if done:
            break
    return h


def case_reactor(case):
    files, t0, pressure, moles, base = CASES[case]
    mechanism, thermo = read_mechanism(files[0].read_text(encoding="latin-1")), read_thermo(files[1], skip_unreadable=True)
    if case in LEAVE_OUT:
        mechanism = dataclasses.replace(mechanism, reactions=kept({"leave_out": LEAVE_OUT[case]}, mechanism, thermo))
    return Reactor(mechanism, thermo, Fraction(t0), Fraction(pressure), {n: Fraction(v) for n, v in moles.items()}, base)


def trajectory(reactor, rtol=1e-7, atol=1e-10):
    """The float solution up to T0 + 400 K; atol is for T, and a millionth of it for the concentrations."""
    at, t0 = reactor.at(float), float(reactor.t0)
    x0 = np.array([t0, *(float(reactor.start[k]) for k in reactor.free)])

    def event(t, x):
        return x[0] - t0 - 400
    event.terminal = True
    return solve_ivp(lambda t, x: at.f(x), (0, 1), x0, jac=lambda t, x: np.array(at.f(x, True)[1]), events=event, method="BDF",
                     dense_output=True, rtol=rtol, atol=atol * np.array([1.0, *[1e-6] * (len(x0) - 1)]))


def equal_steps(path, steps):
    """steps + 1 times, equally spaced in t / end + (T - T0) / 400: the end is fast. Also 20000 values of the solution."""
    end = path.t[-1]
    dense = np.linspace(0, end, 20000)
    values = path.sol(dense)
    clock = dense / end + np.maximum.accumulate(values[0] - values[0, 0]).clip(0) / 400
    return np.interp(np.linspace(clock[0], clock[-1], steps + 1), clock, dense), values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--points", type=int, default=8, help="where the step size is measured")
    parser.add_argument("--steps", type=int, default=1500, help="of the growth measurement")
    parser.add_argument("--tolerance", type=float, default=1e-16, help="of the Taylor pieces, as in search.py")
    parser.add_argument("--degree", type=int, default=24, help="of the Taylor pieces")
    parser.add_argument("--settle", type=int, default=5, help="Taylor steps before a step size is measured: they damp the error "
                        "of the float trajectory in the fast directions, which shortens the steps")
    args = parser.parse_args()
    _, t0, pressure, *_ = CASES[args.case]
    reactor = case_reactor(args.case)
    at = reactor.at(float)
    n = len(reactor.variables)
    path = trajectory(reactor)
    end = path.t[-1]
    print(f"{args.case}: {n} variables, {len(reactor.reactions)} reactions, {t0} K, {pressure / ATM:g} atm; T0 + 400 K at "
          f"{end:.4e} s; NASA window ({float(reactor.t_low):.0f}, {float(reactor.t_high):.0f}) K")

    times, values = equal_steps(path, args.steps)
    size = np.maximum(np.abs(values).max(1), 1e-25)
    size[0] = 400
    true = bound = np.eye(n)
    turn, moving = [np.eye(n)] * 2, [np.eye(n)] * 2
    first, before, rates = None, None, []
    marks = set(np.linspace(0, args.steps, 9).astype(int)[1:])
    print(f"  {'t/end':>7} {'T':>7} | fixed: {'true':>9} {'b':>9} {'c':>9} | local: {'true':>9} {'b':>9} {'c':>9} {'c, local':>9}")
    for k, (a, b) in enumerate(zip(times, times[1:]), 1):
        j = np.array(at.f(path.sol((a + b) / 2), True)[1]) / size[:, None] * size[None, :]
        rates.append(max(np.linalg.eigvals(j).real.max(), 0))
        now = np.maximum(np.abs(path.sol(b)), 1e-12 * size) / size
        now[0] = 1 / 400
        if first is None:
            first = before = now
        m = expm(j * (b - a))
        true, bound = m @ true, expm(comparison(j) * (b - a)) @ bound
        for c, over in enumerate((m, m / now[:, None] * before[None, :])):
            turn[c], factor = np.linalg.qr(over @ turn[c])
            moving[c] = np.abs(factor) @ moving[c]
        before = now
        if k in marks:
            back = [np.abs(q) @ z for q, z in zip(turn, moving)]
            fixed = [np.abs(m).sum(1).max() for m in (true, bound, back[0])]
            local = [np.abs(m / now[:, None] * first[None, :]).sum(1).max() for m in (true, bound, back[0])]
            local.append(back[1].sum(1).max())
            print(f"  {b / end:7.4f} {path.sol(b)[0]:7.1f} |        " + " ".join(f"{v:9.2e}" for v in fixed) + " |        "
                  + " ".join(f"{v:9.2e}" for v in local), flush=True)

    model = Model(reactor)
    bits = max(COARSE, 30 - int(np.log2(args.tolerance) * 1.5))
    middle = [arb(float(v)) for v in path.sol(times[args.steps // 2])]
    ctx.prec = COARSE
    jacobian = seconds(lambda: model.at.f(middle, True), 3)
    terms = args.degree // 2
    ctx.prec, ctx.cap = max(FINE, bits), terms + 1
    series = [arb_series([v, *[v / 3**k for k in range(1, terms + 1)]]) for v in middle]
    defect = 2 * seconds(lambda: model.at.f(series), 2)

    where = np.linspace(0, args.steps, args.points + 1).astype(int)
    where = (where[1:] + where[:-1]) // 2
    ctx.prec = bits
    steps, h, begin = [], 1e-7, time.perf_counter()
    for k in where:
        x = [arb(float(v)) for v in path.sol(times[k])]
        for _ in range(args.settle + 1):
            rows = taylor(model, x, args.degree)
            h = step(rows, args.tolerance, h)
            x = [arb_poly(row)(arb(h)).mid() for row in rows]
        steps.append(h)
    expand = (time.perf_counter() - begin) / args.points / (args.settle + 1)
    widths = np.diff(times)
    count = float((widths / np.interp(np.arange(args.steps), where, steps)).sum())
    parts = float(np.maximum(widths * rates / 0.05, np.diff(path.sol(times)[0]) / 2).sum())
    parts = parts * 1.4  # rounding up to a power of two, on average
    print(f"  J {jacobian:.4f} s, defect {defect:.4f} s, one piece {expand:.2f} s; explicit Taylor steps {min(steps):.1e} to "
          f"{max(steps):.1e} s, about {count:.0f} pieces; {parts:.0f} subintervals if the pieces do not limit them")
    print(f"  estimated: solution {count * expand:.0f} s; bounds, and the check again, {parts * (jacobian + defect):.0f} s with "
          f"these subintervals, {max(parts, count) * (jacobian + defect):.0f} s with one per piece at least")


if __name__ == "__main__":
    main()
