"""The chosen point with a second model code and integrator, and the error growth that rules 3 and 4 need. Floats, no proof.

    uv run python experiments/meas1/cost.py {growth,second,control}     # a few minutes each; results in cost.json

growth: the "local" true growth and the best case c) of experiments/vign1/scaling.py along the solution, with the Jacobian of the
ignition-delay checker (experiments/vign1/reactor.py, read-only here). control: the same for the certified methane case (354 there).
second: the delay with that model code and scipy's BDF instead of Cantera. The mixture has no nitrogen, so every species with N stays
exactly zero and its reactions are left out: the solution is that of the full mechanism."""
import argparse
import dataclasses
import json
import os
import sys
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import cantera as ct  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402
from scipy.linalg import expm  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "vign1")]
import scaling  # noqa: E402
from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import read_thermo  # noqa: E402
from delay import END, FILES, conditions, mechanism, points, tangent  # noqa: E402
from reactor import R, Reactor  # noqa: E402

ATM = 101325
RESULTS = HERE / "cost.json"


def reactor_of(row):
    mechanism, thermo = read_mechanism(FILES[0].read_text(encoding="latin-1")), read_thermo(FILES[1], skip_unreadable=True)
    keep = [r for r in mechanism.reactions if not any(thermo.species[n].composition.get("N") for n in r.nu)]
    x = Fraction(row["X_CH4"]), Fraction(row["X_O2"])
    return Reactor(dataclasses.replace(mechanism, reactions=keep), thermo, Fraction(row["T5_K"]), Fraction(row["p5_atm"]) * ATM,
                   dict(CH4=x[0], O2=x[1], AR=1 - sum(x)), ["CH4", "O2", "H2O", "CO2"])


def integrate(reactor, end, rtol):
    at = reactor.at(float)
    x0 = np.array([float(reactor.t0), *(float(reactor.start[n]) for n in reactor.free)])
    size = np.array([1.0, *[float(sum(reactor.start.values()))] * (len(x0) - 1)])
    return solve_ivp(lambda t, x: at.f(x), (0, end), x0, jac=lambda t, x: np.array(at.f(x, True)[1]), method="BDF", dense_output=True,
                     rtol=rtol, atol=1e-6 * rtol * size, first_step=1e-12)


def pressures(reactor, path):
    """p in atm and p' in atm/s at the steps of the integrator, p = R T sum c."""
    at, out = reactor.at(float), []
    for x in path.y.T:
        c, dc, *_ = at.amounts(x)
        rate = dict(zip(reactor.variables, at.f(x)))
        total, change = sum(c.values()), sum(d * rate[v] for row in dc.values() for v, d in row.items())
        out.append((x[0] * total, rate["T"] * total + x[0] * change))
    return np.array(out).T * float(R) * 1e6 / ATM


def cantera_path(reactor, row, end):
    """x(t) of the reactor's variables, in its units (K, mol/cm3), as a spline through the steps of Cantera's integrator."""
    gas = mechanism()
    t5, p5, mix = conditions(row)
    gas.TPX = t5, p5 * ct.one_atm, mix
    net = ct.ReactorNet([ct.IdealGasReactor(gas, clone=False)])
    net.rtol, net.atol = 1e-10, 1e-19
    index = [gas.species_index(n) for n in reactor.free]
    times, rows = [0.0], [[gas.T, *(gas.concentrations[index] * 1e-3)]]
    while net.time < end:
        net.step()
        times.append(net.time)
        rows.append([gas.T, *(gas.concentrations[index] * 1e-3)])
    return CubicSpline(times, np.array(rows))


def steps_of(solution, start, end, steps):
    """scaling.py's times: equal steps of (t - start)/(end - start) + rise/400 K."""
    dense = np.linspace(start, end, 20000)
    kelvin = np.array([solution(t)[0] for t in dense])
    clock = (dense - start) / (end - start) + np.maximum.accumulate(kelvin - kelvin[0]).clip(0) / 400
    return np.interp(np.linspace(clock[0], clock[-1], steps + 1), clock, dense)


def growth(reactor, solution, end, steps, later=None, more=0):
    """Growth of an error from the first step to `end`, and with `later` the largest growth between `end` and `later`: `true` and
    the best case of the moving frame (`frame`), relative to the present value of each component as in scaling.py; `fixed` is
    the true one relative to the largest values."""
    at = reactor.at(float)
    times = steps_of(solution, 0.0, end, steps)
    if later:
        times = np.concatenate([times, steps_of(solution, end, later, more)[1:]])
    size = np.maximum(np.abs([solution(t) for t in np.linspace(0, later or end, 20000)]).max(0), 1e-25)
    size[0] = 400
    true = turn = moving = np.eye(len(size))
    first, rows, worst = None, [], []
    for a, b in zip(times, times[1:]):
        j = np.array(at.f(solution((a + b) / 2).tolist(), True)[1]) / size[:, None] * size[None, :]
        now = np.maximum(np.abs(solution(b)), 1e-12 * size) / size
        now[0] = 1 / 400
        first = now if first is None else first
        m = expm(j * (b - a))
        true = m @ true
        turn, factor = np.linalg.qr(m @ turn)
        moving = np.abs(factor) @ moving
        local = [np.abs(g / now[:, None] * first[None, :]).sum(1) for g in (true, np.abs(turn) @ moving)]
        rows.append([*(g.max() for g in local), np.abs(true * first[None, :]).sum(1).max()])
        worst.append(reactor.variables[int(local[0].argmax())])
    rows = np.array(rows)
    out = dict(steps=steps, **dict(zip(("true", "frame", "fixed"), rows[steps - 1].tolist())))
    if later:
        k = steps + int(rows[steps:, 0].argmax())
        out["after"] = dict(steps=more, **dict(zip(("true", "frame", "fixed"), rows[steps:].max(0).tolist())), true_in=worst[k],
                            true_at_us=float(times[k + 1] * 1e6))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("part", choices=("growth", "second", "control"))
    part = parser.parse_args().part
    row = points()["pryor-1770"]
    if part == "control":
        reactor = scaling.case_reactor("gri30")
        path = scaling.trajectory(reactor)
        out = growth(reactor, path.sol, path.t[-1], 600)
    elif part == "second":
        reactor = reactor_of(row)
        path = integrate(reactor, 5e-4, 1e-10)
        star, tau = tangent(path.t, *pressures(reactor, path), (float(row["p5_atm"]), 0))
        out = dict(rtol=1e-10, steps=len(path.t) - 1, tangent=tau * 1e6, max_dpdt=star * 1e6)
    else:
        reactor = reactor_of(row)
        star = json.loads((HERE / "results.json").read_text())["chosen"]["nominal"]["max_dpdt"] * 1e-6
        solution = cantera_path(reactor, row, END)
        out = dict(variables=len(reactor.variables), reactions=len(reactor.reactions), nasa_range=[float(reactor.t_low), float(reactor.t_high)],
                   to_star=[growth(reactor, solution, star, 600), growth(reactor, solution, star, 1200, END, 600)])
    print(part, json.dumps(out, indent=1))
    kept = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    RESULTS.write_text(json.dumps(dict(sorted((kept | {part: out}).items())), indent=1) + "\n")


if __name__ == "__main__":
    main()
