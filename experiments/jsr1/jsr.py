"""Steady states of an isothermal, perfectly stirred reactor for the measurements in measured.csv. Floats, no proof.

    uv run python experiments/jsr1/jsr.py states     # first: every row: Cantera from two starts, residual by the second code -> states.json
    uv run python experiments/jsr1/jsr.py effects    # E, K, O and the slopes -> effects.json
    uv run python experiments/jsr1/jsr.py later      # the same at phi 0.5, 1025 K, picked after the results were seen -> effects-later.json
    uv run python experiments/jsr1/jsr.py proof      # conditioning, T interval of a Krawczyk step -> proof.json

First code: Cantera's reactor network, constant volume, energy equation off, inlet flow density(T, p, inlet) V/tau, outlet held at p.
Second code: Newton on F_k = (c0_k - c_k)/tau + w_k - (c_k/C) sum w = 0 (tau = V/Q_in; with `out` c0_k/C in the last term, tau =
V/Q_out), with production rates and Jacobian of experiments/vign1/reactor.py (read-only here) and all concentrations as variables.
F is also dc/dt at constant p and T, so the eigenvalues of its Jacobian decide stability. Reactions with N species are left out:
the feed has no nitrogen."""
import csv
import dataclasses
import json
import os
import sys
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import cantera as ct  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "vign1"), str(HERE.parent / "meas1")]
from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import read_thermo  # noqa: E402
from delay import FILES, mechanism  # noqa: E402
from reactor import R, Evaluator, Reactor  # noqa: E402

P, TAU = 107e3, 1.5  # Pa, s
MAIN = 2.0, 1175.0  # phi, K
SHOWN = "CH4 O2 CO CO2 H2 C2H2 C2H4 C2H6 H2O CH2O".split()
SETTLED, LONGEST = 1e-9, 1000  # largest relative change over 5 tau; in units of tau


def feed(phi):
    return dict(CH4=0.01, O2=0.02 / phi, AR=0.99 - 0.02 / phi)


def rows():
    with open(HERE / "measured.csv") as file:
        out = {}
        for r in csv.DictReader(line for line in file if not line.startswith("#")):
            out.setdefault((float(r["phi"]), float(r["T_K"])), {})[r["species"]] = float(r["x"]), float(r["error"])
        return out


# first code

def cantera_steady(gas, t, mix, burnt=False, p=P, tau=TAU, rtol=1e-10, atol=1e-18):
    """(mole fractions, time in tau or None if it did not settle, smallest and largest x over the last 20 tau)."""
    gas.TPX = t, p, mix
    inlet, flow = ct.Reservoir(gas, clone=True), gas.density / tau
    exhaust = ct.Reservoir(gas, clone=True)
    if burnt:
        gas.equilibrate("TP")
    tank = ct.IdealGasReactor(gas, energy="off", volume=1.0, clone=False)
    feed_line = ct.MassFlowController(inlet, tank, mdot=flow)
    outlet = ct.PressureController(tank, exhaust, primary=feed_line, K=100.0)  # p is off by about 1e-8
    net = ct.ReactorNet([tank])
    net.rtol, net.atol, net.max_steps = rtol, atol, 10**6
    trace = []
    for k in range(1, LONGEST + 1):
        net.advance(k * tau)
        trace.append(gas.X.copy())
        if k > 25 and k % 5 == 0:
            old, new = trace[-6], trace[-1]
            if np.max(np.abs(new - old) / np.maximum(np.abs(new), 1e-14)) < SETTLED:
                del outlet
                return new, k, None
    last = np.array(trace[-20:])
    return trace[-1], None, (last.min(axis=0), last.max(axis=0))


# second code

class Isothermal(Evaluator):
    """The reactor model with every concentration a variable, and T given."""

    def amounts(self, x):
        t, c = x[0], dict(zip(self.r.names, x[1:]))
        u, cv = ({n: g(n, t) for n in self.r.names} for g in (self._u, self._cv))
        return c, {n: {n: 1.0} for n in c}, u, cv, sum(c[n] * cv[n] for n in c)


class Tank:
    def __init__(self, t=MAIN[1]):
        mech, thermo = read_mechanism(FILES[0].read_text(encoding="latin-1")), read_thermo(FILES[1], skip_unreadable=True)
        self.place = [i for i, r in enumerate(mech.reactions) if not any(thermo.species[n].composition.get("N") for n in r.nu)]
        keep = [mech.reactions[i] for i in self.place]  # place: index in the file, which is Cantera's too
        r = Reactor(dataclasses.replace(mech, reactions=keep), thermo, Fraction(t), Fraction(P),
                    dict(CH4=Fraction(1), O2=Fraction(1), AR=Fraction(98)), ["CH4", "O2", "H2O", "CO2"])
        # argon as a variable too: the matrix then has the derivatives by its third-body terms
        r.active, r.inert = r.names, []
        r.free, r.variables = r.names, ["T", *r.names]
        self.r, self.names = r, r.names
        self.at = Isothermal(r, float)
        self.base = [(y["forward"], y["low"]) for y in self.at.rates]
        groups = {}  # duplicates count as one reaction and change together
        for i, (y, raw) in enumerate(zip(self.at.rates, keep)):
            groups.setdefault((tuple(sorted(raw.left.items())), tuple(sorted(raw.right.items()))), []).append(i)
        self.groups = {keep[g[0]].equation.replace(" ", ""): g for g in groups.values()}

    def scale(self, factors):
        """Multiply rate constants, forward and reverse together: {equation: factor}; every other one is as printed."""
        for y, (k, low) in zip(self.at.rates, self.base):
            y["forward"], y["low"] = k, low
        for name, f in factors.items():
            for i in self.groups[name]:
                for key in ("forward", "low"):
                    if k := self.at.rates[i][key]:
                        self.at.rates[i][key] = (k[0] + float(np.log(f)), *k[1:])

    def rates(self, t, c):
        return np.array(self.at.f([t, *map(float, c)])[1:])

    def equations(self, t, c, mix, p=P, tau=TAU, out=False, matrix=True):
        """F in mol/cm3/s, and dF/dc in 1/s."""
        total = p / (float(R) * t) * 1e-6
        c0 = np.array([mix.get(n, 0.0) for n in self.names])
        c0 = c0 / c0.sum() * total
        if not matrix:
            w = self.rates(t, c)
            return (c0 - c) / tau + w - (c0 if out else c) / total * w.sum()
        f, rows = self.at.f([t, *map(float, c)], True)
        w, dw = np.array(f[1:]), np.array(rows)[1:, 1:]
        carry = (c0 if out else c) / total
        value = (c0 - c) / tau + w - carry * w.sum()
        jac = dw - np.eye(len(c)) / tau - np.outer(carry, dw.sum(axis=0))
        return value, jac if out else jac - np.eye(len(c)) * w.sum() / total

    def newton(self, t, mix, x, p=P, tau=TAU, out=False):
        """Mole fractions of the root near x, and the last relative step. Raises ArithmeticError if there is none."""
        total = p / (float(R) * t) * 1e-6
        c = np.maximum(np.array(x, float), 1e-30) * total
        for k in range(60):
            f, jac = self.equations(t, c, mix, p, tau, out)
            size = np.maximum(np.abs(c), 1e-24 * total)
            step = np.linalg.solve(jac * size, -f)  # relative steps
            c = c + size * step * min(1.0, 0.7 / max(np.abs(step).max(), 1e-300))
            last = float(np.abs(step).max())
            if last < 1e-11:
                break
        if last > 1e-8 or c.min() < -1e-25 * total:  # rounding around zero is allowed
            raise ArithmeticError(f"Newton: last step {last:.1e}, smallest c {c.min():.1e}")
        return c / total, last

    def growth(self, t, mix, x, **more):
        """Largest real part of the eigenvalues of dF/dc, in 1/s: negative = stable."""
        total = more.get("p", P) / (float(R) * t) * 1e-6
        return float(np.linalg.eigvals(self.equations(t, np.array(x) * total, mix, **more)[1]).real.max())

    def sensitivities(self, t, mix, x, **more):
        """d ln x/d ln k of every reaction: array (species, reaction)."""
        total = more.get("p", P) / (float(R) * t) * 1e-6
        c = np.array(x) * total
        f, jac = self.equations(t, c, mix, **more)
        columns = []
        for name in self.groups:
            self.scale({name: 2.0})  # F is linear in k at fixed c
            columns.append(self.equations(t, c, mix, matrix=False, **more) - f)
        self.scale({})
        return np.linalg.solve(jac * np.maximum(np.abs(c), 1e-24 * total), -np.array(columns).T)


def pick(gas, x, tank):
    return np.array([x[gas.species_index(n)] for n in tank.names])


def states():
    gas, tank, out = mechanism(), Tank(), []
    for (phi, t), measured in rows().items():
        mix, entry = feed(phi), dict(phi=phi, T=t)
        tank = tank if t > 1000 else Tank(t)  # one NASA range per species: chosen at T
        for burnt in (False, True):
            x, k, swing = cantera_steady(gas, t, mix, burnt)
            v = pick(gas, x, tank)
            s = dict(settled_tau=k, x={n: float(v[tank.names.index(n)]) for n in SHOWN})
            if k:
                total = P / (float(R) * t) * 1e-6
                f, jac = tank.equations(t, v * total, mix)
                root, keep = tank.newton(t, mix, v)[0], v > 1e-14
                s.update(residual=float(np.abs(f[keep] / np.diag(jac)[keep] / (v[keep] * total)).max()),
                         newton_minus_cantera=float(np.abs(root[keep] / v[keep] - 1).max()), growth=tank.growth(t, mix, root))
            else:
                s["swing"] = {n: [float(a[gas.species_index(n)]) for a in swing] for n in ("CH4", "CO", "CO2")}
            entry["burnt" if burnt else "fresh"] = s
        a, b = entry["fresh"], entry["burnt"]
        entry["starts_agree"] = bool(a["settled_tau"] and b["settled_tau"]) and all(
            abs(a["x"][n] - b["x"][n]) < 1e-6 * b["x"][n] + 1e-12 for n in SHOWN)
        out.append(entry)
        print(phi, t, "agree" if entry["starts_agree"] else "DIFFER or unsettled", "settled", a["settled_tau"], b["settled_tau"],
              "residual", a.get("residual"), "newton-cantera", a.get("newton_minus_cantera"), "growth", a.get("growth"), b.get("growth"))
        print("   ", " ".join(f"{n} {a['x'][n]:.3g}/{b['x'][n]:.3g}" + (f" [{measured[n][0]:.3g}]" if n in measured else "") for n in SHOWN), flush=True)
    (HERE / "states.json").write_text(json.dumps(out, indent=1) + "\n")


# effects

def limits():
    with open(HERE / "limits.csv") as file:
        return {r["reaction"]: np.array([p.split(":") for p in r["limits"].split()], float).T
                for r in csv.DictReader(line for line in file if not line.startswith("#"))}


def log_factors(tank, t):
    """ln f of every reaction at t, by name."""
    table = limits()
    if set(table) - set(tank.groups):
        raise ValueError(f"limits.csv: not in the mechanism: {set(table) - set(tank.groups)}")
    return {n: float(np.interp(t, *table[n]) * np.log(10)) if n in table else float(np.log(1.5)) for n in tank.groups}


def fresh(gas, tank, t, mix, burnt=False, factors=None, p=P, tau=TAU):
    """Cantera from one of the two starts, finished by Newton with the second code. None if it does not settle."""
    gas.set_multiplier(1.0)
    for name, f in (factors or {}).items():
        for i in tank.groups[name]:
            gas.set_multiplier(f, tank.place[i])
    tank.scale(factors or {})
    x, k, _ = cantera_steady(gas, t, mix, burnt, p, tau)
    gas.set_multiplier(1.0)
    root = None
    if k:
        x = pick(gas, x, tank)
        root = tank.newton(t, mix, x, p, tau)[0]
        big = x > 1e-9
        if np.abs(root[big] / x[big] - 1).max() > 1e-3 or tank.growth(t, mix, root, p=p, tau=tau) > 0:
            raise ArithmeticError(f"the two codes disagree, or the state is not stable: {t} {factors} {p} {tau}")
    tank.scale({})
    return root


def curve(tank, mix, x, t, targets, p=P, tau=TAU):
    """Steady states with given x(H2O), T unknown: follows the branch through its folds. List of (T, x)."""
    i, out = tank.names.index("H2O"), []

    def total(t):
        return p / (float(R) * t) * 1e-6
    for target in targets:
        x = np.array(x)
        x[i] = target
        for _ in range(40):
            f, jac = tank.equations(t, x * total(t), mix, p, tau)
            by_t = (tank.equations(t + 0.01, x * total(t + 0.01), mix, p, tau, matrix=False)
                    - tank.equations(t - 0.01, x * total(t - 0.01), mix, p, tau, matrix=False)) / 0.02
            size = np.maximum(x, 1e-24)
            m = jac * size * total(t)
            m[:, i] = by_t  # x(H2O) is given, T takes its column
            step = np.linalg.solve(m, -f)
            dt, step[i] = float(step[i]), 0.0
            cut = min(1.0, 0.5 / max(np.abs(step).max(), abs(dt) / 20, 1e-300))
            x, t = x + size * step * cut, t + dt * cut
            if max(np.abs(step).max(), abs(dt)) < 1e-8:
                break
        else:
            raise ArithmeticError(f"no steady state with x(H2O) = {target}")
        out.append((t, x))
    return out


def fold(tank, mix, x, t, **more):
    """(T, x) of the end of the unignited branch: the largest T along the branch, by parabolas in ln x(H2O)."""
    a, h = np.log(x[tank.names.index("H2O")]), 0.03
    for _ in range(30):
        three = curve(tank, mix, x, t, np.exp([a - h, a, a + h]), **more)
        low, mid, high = (y[0] for y in three)
        t, x = three[1]
        bend = low - 2 * mid + high
        move = float(np.clip(h * (low - high) / (2 * bend), -0.3, 0.3)) if bend < 0 else 0.3 * float(np.sign(high - low))
        a += move
        if abs(move) < 1e-3 and bend < 0:
            return t, x
    raise ArithmeticError("no fold found")


def fold_slopes(tank, mix, t, x):
    """dT/d ln k of the fold in K, by the left null vector."""
    def f(t, **more):
        return tank.equations(t, x * P / (float(R) * t) * 1e-6, mix, **more)
    value, jac = f(t)
    size = np.maximum(x, 1e-24)
    left = np.linalg.svd(jac * size / size[:, None])[0][:, -1] / size
    by_t = left @ (f(t + 0.01, matrix=False) - f(t - 0.01, matrix=False)) / 0.02
    out = {}
    for n in tank.groups:
        tank.scale({n: 2.0})
        out[n] = float(-(left @ (f(t, matrix=False) - value)) / by_t)
    tank.scale({})
    return out


def rss(values):
    return float(np.sqrt(sum(v * v for v in values)))


def ends(phi, size=1.0):
    """The ends of box B, one quantity at a time: {part: (settings low, settings high)}."""
    def flow(n, by):
        return dict(mix={**feed(phi), n: feed(phi)[n] * (1 + by * size)})
    return {"T": (dict(dt=-5 * size), dict(dt=5 * size)), "tau": (dict(tau=TAU - 0.1 * size), dict(tau=TAU + 0.1 * size)),
            "p": (dict(p=P - 200 * size), dict(p=P + 200 * size)),
            **{f"inlet {n}": (flow(n, -5e-4), flow(n, 5e-4)) for n in ("CH4", "O2", "AR")}}


def rows_table(gas):
    """Every settled row from fresh gas: slopes, and E and K to first order."""
    out, tank, h = [], Tank(), 1e-4
    unsettled = {(r["phi"], r["T"]) for r in json.loads((HERE / "states.json").read_text()) if not r["fresh"]["settled_tau"]}
    for (phi, t), measured in rows().items():
        if t < 900:
            continue  # 650 K: no reaction
        tank, mix = tank if t > 1000 else Tank(t), feed(phi)
        x = None if (phi, t) in unsettled else fresh(gas, tank, t, mix)
        if x is None:
            out.append(dict(phi=phi, T=t, settled=False))
            continue

        def slope(change):
            a, b = (np.log(np.maximum(tank.newton(**{**dict(t=t, mix=mix, x=x), **change(s)})[0], 1e-30)) for s in (1 - h, 1 + h))
            return (b - a) / (2 * h)
        by = dict(T=slope(lambda s: dict(t=t * s)), tau=slope(lambda s: dict(tau=TAU * s)), p=slope(lambda s: dict(p=P * s)))
        inlet = [slope(lambda s, n=n: dict(mix={**mix, n: mix[n] * s})) for n in ("CH4", "O2", "AR")]
        s, lnf, names = tank.sensitivities(t, mix, x), log_factors(tank, t), list(tank.groups)
        for n in SHOWN:
            i = tank.names.index(n)
            top = np.argsort(-np.abs(s[i]))[:10]
            e = abs(by["T"][i]) * 5 / t + abs(by["tau"][i]) * 0.1 / TAU + abs(by["p"][i]) * 0.2 / 107 + sum(abs(a[i]) for a in inlet) * 5e-4
            row = dict(phi=phi, T=t, settled=True, species=n, model=float(x[i]), **{f"dlnx_dln{k}": float(v[i]) for k, v in by.items()},
                       E=float(e), K=rss(s[i, j] * lnf[names[j]] for j in top), top={names[j]: float(s[i, j]) for j in top})
            if n in measured:
                y, w = measured[n]
                row.update(measured=y, w=w, d=float(np.log(x[i] / y)))
            out.append(row)
    return out


def effects(phi=MAIN[0], t=MAIN[1], cold_t=1165.0):
    """cold_t: a temperature with an unignited state, where the walk to the fold begins."""
    gas, tank, main = mechanism(), Tank(), (phi, t) == MAIN
    mix, names = feed(phi), tank.names
    lnf = log_factors(tank, t)

    def show(x):
        return None if x is None else {n: float(x[names.index(n)]) for n in SHOWN}

    def run(dt=0.0, burnt=False, mix=mix, **more):
        return fresh(gas, tank, t + dt, mix, burnt, **more)
    base = run()
    table = rows_table(gas) if main else []
    print("rows done", flush=True)
    slope = np.abs(tank.sensitivities(t, mix, base))
    top = {n: [list(tank.groups)[j] for j in np.argsort(-slope[names.index(n)])[:10]] for n in SHOWN}
    box = {part: [show(run(**s)) for s in two] for part, two in ends(phi).items()}
    box_burnt = {part: [show(run(burnt=True, **s)) for s in two] for part, two in ends(phi).items()}
    doubled = {part: [show(run(**s)) for s in two] for part, two in ends(phi, 2.0).items()}
    print("box done", flush=True)
    kinetic = {n: [show(run(factors={n: float(np.exp(s * lnf[n]))})) for s in (-1, 1)]
               for n in dict.fromkeys(m for s in rows()[phi, t] for m in top[s])}
    print("kinetics done", flush=True)
    # the other reading, tau = V/Q_out: the same state as V/Q_in with 1/tau_in = 1/tau - sum w/C
    hot_out = tank.newton(t, mix, base, out=True)[0]
    total = P / (float(R) * t) * 1e-6
    tau_in = 1 / (1 / TAU - tank.rates(t, hot_out * total).sum() / total)
    other, big = run(tau=tau_in), hot_out > 1e-9
    if np.abs(np.log(other[big] / hot_out[big])).max() > 1e-6:
        raise ArithmeticError("the two forms of the outflow term disagree")
    omitted = dict(tau_out=show(other), p_106_7=show(run(p=106.7e3)))

    # the branch through both folds, at the nominal tau, p and inlet
    cold, i = fresh(gas, tank, cold_t, mix), names.index("H2O")
    t_fold, x_fold = fold(tank, mix, cold, cold_t)
    way = curve(tank, mix, cold, cold_t, np.exp(np.linspace(np.log(cold[i]), np.log(box["T"][1]["H2O"]), 240)))
    turn = min(way, key=lambda y: y[0])[1][i]  # between the two folds the states are unstable
    slopes = fold_slopes(tank, mix, t_fold, x_fold)
    ten = sorted(slopes, key=lambda n: -abs(slopes[n]))[:10]
    fold_box = {part: [fold(tank, s.get("mix", mix), x_fold, t_fold, **{k: v for k, v in s.items() if k != "mix"})[0] for s in two]
                for part, two in ends(phi).items() if part != "T"}
    ignition = dict(T=t_fold, x=show(x_fold), lower_end=min(y[0] for y in way), box=fold_box, slopes={n: slopes[n] for n in ten},
                    E=5 + sum(abs(a - b) / 2 for a, b in fold_box.values()), K_linear=rss(slopes[n] * lnf[n] for n in ten))

    verdict = {}
    for s, (y, w) in rows()[phi, t].items():
        j = names.index(s)

        def span(two):
            if not all(two):
                return float("inf")  # a run that does not settle
            v = [np.log(base[j])] + [np.log(a[s]) for a in two]
            return float(max(v) - min(v)) / 2
        d = float(np.log(base[j] / y))
        parts, kin = {k: span(v) for k, v in box.items()}, {n: span(kinetic[n]) for n in top[s]}
        o = {**{k: abs(float(np.log(v[s] / base[j]))) for k, v in omitted.items()}, "5 K more": parts["T"], "carbon": 0.02}
        e, k, o_sum = sum(parts.values()), rss(kin.values()), sum(o.values())
        e2 = sum(span(v) for v in doubled.values())

        def judge(d, w, e):
            return dict(inside=bool(1 - w <= np.exp(d) <= 1 + w), rule_1=bool(k >= 2 * (e + w)), rule_2=bool(abs(abs(d) - w) > e + o_sum))
        first = judge(d, w, e)
        same = all(v == first for v in (judge(d, 2 * w, e2), judge(float(np.log(other[j] / y)), w, e))) and first["rule_1"] and first["rule_2"]
        clean = y >= 30e-6 and all(a and b and all(abs(np.log(a[n] / b[n])) < 1e-6 for n in SHOWN)
                                   for part in box for a, b in zip(box[part], box_burnt[part]))
        inside = [(tt, bool(x[i] <= x_fold[i] or x[i] >= turn)) for tt, x in way if t - 5 <= tt <= t + 5 and y * (1 - w) <= x[j] <= y * (1 + w)]
        verdict[s] = dict(measured=y, w=w, model=float(base[j]), d=d, E=e, E_parts=parts, K=k, K_parts=kin, O=o_sum, O_parts=o, E_doubled=e2,
                          rule_1=first["rule_1"], rule_2=first["rule_2"], rule_3=bool(same), rule_4=bool(clean),
                          claim_N=first["inside"], claim_E_witness_T=float(min(inside)[0]) if inside else None,
                          claim_E_stable_witness_T=min((float(tt) for tt, ok in inside if ok), default=None))
        print(f"{s:5} d {d:+.2f} w {w} E {e:.3f} K {k:.3f} O {o_sum:.3f} E2 {e2:.3f}", first, same, clean, verdict[s]["claim_E_witness_T"], verdict[s]["claim_E_stable_witness_T"])
    print("ignition", ignition)
    result = dict(point=dict(phi=phi, T=t, x=show(base)), verdict=verdict, box=box, box_burnt=box_burnt, doubled=doubled, kinetic=kinetic,
                  factors={n: float(np.exp(lnf[n])) for n in kinetic}, omitted=omitted, ignition=ignition, rows=table)
    (HERE / ("effects.json" if main else "effects-later.json")).write_text(json.dumps(result, indent=1) + "\n")


# what a proof would meet

def proof():
    """[estimate] A Krawczyk step for the ignited root over intervals of T, tau, p, in relative variables. The spread of the
    preconditioned Jacobian is taken to first order, as the sum over all variables of |Y dJ/dz_j| r_j, the way interval arithmetic adds."""
    gas, tank = mechanism(), Tank()
    out, half = {}, np.array([5.0, 0.1, 200.0])  # box B without the inlet
    for phi, t in ((2.0, 1172.0), MAIN, (2.0, 1180.0), (2.0, 1200.0), (0.5, 1025.0)):
        mix = feed(phi)
        x = fresh(gas, tank, t, mix)
        total = P / (float(R) * t) * 1e-6
        live = [i for i, name in enumerate(tank.names) if name != "N2"]  # N2 is neither fed nor formed: zero
        n = len(live)
        one, zero = np.ones(n), np.zeros(3)

        def system(z, q):
            """F and dF/dz at c = z times the root, with offsets q of T, tau, p."""
            full = x * total
            full[live] *= z
            f, jac = tank.equations(t + q[0], full, mix, P + q[2], TAU + q[1])
            return f[live], (jac * x * total)[np.ix_(live, live)]
        jac = system(one, zero)[1]
        inverse, h = np.linalg.inv(jac), 1e-4
        pairs = [(system(one, s), system(one, -s)) for s in np.eye(3) * half * h]
        shift = np.array([np.abs(inverse @ (a[0] - b[0])) / (2 * h) for a, b in pairs])  # for the full half widths
        by_q = [np.abs(inverse @ (a[1] - b[1])) / (2 * h) for a, b in pairs]
        by_z = [np.abs(inverse @ (system(one + 1e-5 * e, zero)[1] - system(one - 1e-5 * e, zero)[1])) / 2e-5 for e in np.eye(n)]

        def accepts(size):
            a = size @ shift
            r = a
            for _ in range(300):
                spread = sum(s * k for s, k in zip(size, by_q)) + sum(s * k for s, k in zip(r, by_z))
                new = a + spread @ r
                if not np.all(new < 1):
                    return False
                if np.all(new <= r * (1 + 1e-6)):
                    return True
                r = new
            return False

        def largest(direction):
            direction, low, high = np.array(direction), 0.0, 1.0
            for _ in range(20):
                mid = (low + high) / 2
                low, high = (mid, high) if accepts(mid * direction) else (low, mid)
            return low
        out[f"phi {phi}, {t} K"] = dict(variables=n, condition_relative=float(np.linalg.cond(jac / np.abs(jac).max(axis=1)[:, None])),
                      condition_unscaled=float(np.linalg.cond(jac / (x[live] * total))),
                      smallest_x={tank.names[i]: float(x[i]) for i in sorted(live, key=lambda i: x[i])[:3]},
                      growth=tank.growth(t, mix, x), T_half_width_K=5 * largest([1.0, 0, 0]), box_part=largest([1.0, 1.0, 1.0]))
        print(phi, t, out[f"phi {phi}, {t} K"], flush=True)
    (HERE / "proof.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    # later: the same numbers at a point picked after the results were seen; the rule does not apply to it
    dict(states=states, effects=effects, proof=proof, later=lambda: effects(0.5, 1025.0, 960.0))[sys.argv[1]]()
