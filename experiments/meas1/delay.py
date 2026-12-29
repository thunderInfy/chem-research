"""The model's delay for the measured methane shots, by several definitions. Floats, no proof.

    uv run python experiments/meas1/delay.py          # writes experiments/meas1/results.json
    uv run python experiments/meas1/cost.py second    # the same delay from a second code; also `growth` and `control`

GRI-Mech 3.0 comes from cache/grimech30.dat and thermo30.dat (tools/fetch.py), converted with ck2yaml. Homogeneous adiabatic
reactor, ideal gas. The volume is constant, or follows the isentropic compression that would raise the pressure of the frozen
gas linearly by `rise` per ms, or the pressure is constant. All delays in microseconds. Definitions:

  tangent   largest dp/dt extrapolated to the baseline p5 (the claim); with `rise`, to the frozen gas's rising pressure
  flat      the same, always to p5
  ch4       mole fraction of CH4 at 1/3 of its initial value
  max_dpdt  time of the largest dp/dt
  half      half of the rise from p5 to the highest pressure, first time
  t400      T5 + 400 K, first time (what the checker encloses today)
  tangent_T largest dT/dt extrapolated to T5: stands in for `tangent` at constant pressure, where there is no pressure rise"""
import csv
import json
from pathlib import Path

import cantera as ct
import numpy as np
from cantera import ck2yaml

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1] / "cache"
FILES = CACHE / "grimech30.dat", CACHE / "thermo30.dat"
CONVERTED = CACHE / "meas1-gri30.yaml"  # git-ignored
RESULTS = HERE / "results.json"
END = 3e-3  # s, the range in which the claim takes the largest dp/dt
RTOL, ATOL = 1e-11, 1e-20


def mechanism(out=CONVERTED):
    if not out.exists():
        partial = out.with_suffix(".partial")
        ck2yaml.convert(FILES[0], FILES[1], out_name=partial, quiet=True, permissive=True)
        partial.rename(out)
    return ct.Solution(str(out))


def points():
    with open(HERE / "measured.csv") as file:
        return {r["id"]: r for r in csv.DictReader(line for line in file if not line.startswith("#"))}


def conditions(row):
    x = float(row["X_CH4"]), float(row["X_O2"])
    return float(row["T5_K"]), float(row["p5_atm"]), dict(CH4=x[0], O2=x[1], AR=1 - sum(x))


def crossing(t, y, level):
    """First time at which y reaches the level: inverse interpolation through the four nearest points."""
    s = np.sign(level - y[0])
    k = int(np.argmax(s * (y - level) >= 0))
    if k == 0:
        return None
    i = slice(max(k - 2, 0), k + 2)
    a, b = y[i], t[i]
    return float(sum(b[j] * np.prod([(level - a[m]) / (a[j] - a[m]) for m in range(len(a)) if m != j]) for j in range(len(a))))


def tangent(t, y, slope, base):
    """(time of the largest slope, where the tangent there meets the line base). `slope` is y' from the right-hand side."""
    k = int(np.argmax(slope))
    i = slice(k - 2, k + 3)
    unit = t[k + 1] - t[k - 1]
    fit = np.polyfit((t[i] - t[k]) / unit, slope[i], 4)
    near = np.linspace(-1, 1, 20001)
    near = near[(near * unit + t[k] >= t[k - 1]) & (near * unit + t[k] <= t[k + 1])]
    at = near[np.argmax(np.polyval(fit, near))]
    top, value = np.polyval(fit, at), y[k] + np.polyval(np.polyint(fit), at) * unit
    b0, b1 = base  # b0 + b1 t
    star = t[k] + at * unit
    return float(star), float((b0 - value + top * star) / (top - b1))


def simulate(gas, t5, atm, mix, rise=0.0, constant="volume", rtol=RTOL, atol=ATOL, end=END, trace=False):
    gas.TPX = t5, atm * ct.one_atm, mix
    p5, first, gamma, ch4 = gas.P, gas["CH4"].X[0], gas.cp / gas.cv, gas.species_index("CH4")
    kind = ct.IdealGasConstPressureReactor if constant == "pressure" else ct.IdealGasReactor
    r = kind(gas, clone=False)
    rate = rise * 1e3  # per s
    if rise:  # V = (1 + rate t)^(-1/gamma), V = 1 at the start
        outside = ct.Reservoir(ct.Solution("air.yaml", transport_model=None), clone=False)
        wall = ct.Wall(r, outside, A=1.0, velocity=lambda t: -rate / gamma * (1 + rate * t) ** (-1 / gamma - 1))
    net = ct.ReactorNet([r])
    net.rtol, net.atol, net.max_steps = rtol, atol, 10**6
    rows = []

    def record(t):
        w, c = gas.net_production_rates, gas.density_mole
        if constant == "pressure":
            warm, dp = -(gas.partial_molar_enthalpies @ w) / (c * gas.cp_mole), 0.0
        else:
            shrink = rate / gamma / (1 + rate * t)  # -V'/V
            warm = (gas.P * shrink - gas.partial_molar_int_energies @ w) / (c * gas.cv_mole)
            dp = gas.P * (w.sum() / c + warm / gas.T + shrink)
        rows.append((t, gas.T, gas.P, gas.X[ch4], warm, dp))
    record(0.0)
    while net.time < end:
        net.step()
        record(net.time)
    t, temp, p, x, warm, dp = np.array(rows).T
    out = dict(ch4=crossing(t, x, first / 3), t400=crossing(t, temp, t5 + 400), tangent_T=tangent(t, temp, warm, (t5, 0))[1])
    if constant == "volume":
        out["max_dpdt"], out["tangent"] = tangent(t, p, dp, (p5, p5 * rate))
        out["flat"] = tangent(t, p, dp, (p5, 0))[1]
        out["half"] = crossing(t, p, (p5 + p.max()) / 2)
    out = dict((k, v and v * 1e6) for k, v in out.items())
    later = dp[1:-1]
    out.update(T_star=float(temp[np.argmax(dp)]), T_max=float(temp.max()), p_max_atm=float(p.max() / ct.one_atm), steps=len(t) - 1,
               maxima=int(((later > dp[:-2]) & (later > dp[2:]) & (later > 1e-3 * dp.max())).sum()))
    return (out, (t, temp, p, x, dp)) if trace else out


def differences(gas, other):
    """Largest relative difference of the NASA coefficients and of the rate constants of two mechanisms, and where. A different
    middle temperature is listed apart; it has no effect where both ranges have the same coefficients (`unused`)."""
    assert gas.species_names == other.species_names
    assert [r.equation for r in gas.reactions()] == [r.equation for r in other.reactions()]
    a, b = (np.array([s.thermo.coeffs for s in g.species()]) for g in (gas, other))
    middle = [dict(species=gas.species_names[k], unused=bool((a[k, 1:8] == a[k, 8:]).all())) for k in np.flatnonzero(a[:, 0] != b[:, 0])]
    thermo = np.abs(a - b)[:, 1:] / np.maximum(np.abs(a[:, 1:]), 1e-300)
    worst, where = 0.0, ""
    for t in (1500.0, 1770.0, 2500.0):
        for g in (gas, other):
            g.TPX = t, ct.one_atm, "CH4:1, O2:2, AR:20, H2O:1, CO2:1, CO:1, H2:1, C2H6:1, N2:1"
        for name in ("forward_rate_constants", "reverse_rate_constants"):
            u, v = getattr(gas, name), getattr(other, name)
            d = np.abs(u - v) / np.maximum(np.abs(u), 1e-300)
            if d.max() > worst:
                worst, where = float(d.max()), gas.reaction(int(d.argmax())).equation
    return dict(thermo=float(thermo.max()), middle_temperature=middle, rates=worst, rates_reaction=where)


def study(gas, row):
    t5, p5, mix = conditions(row)

    def run(a=0.0, b=0.0, **more):  # a in K, b in atm
        return simulate(gas, t5 + a, p5 + b, mix, **more)
    out = dict(nominal=run())
    print("nominal", out["nominal"])
    out["tolerance"] = []
    for k in (6, 8, 9, 10, 11, 12):
        s = run(rtol=10.0**-k, atol=10.0**(-k - 9))
        out["tolerance"].append(dict(rtol=10.0**-k, **dict((n, s[n]) for n in ("tangent", "ch4", "max_dpdt", "t400", "half", "steps"))))
        print("tolerance", out["tolerance"][-1])
    out["constant_pressure"] = run(constant="pressure")
    out["rise_3_pct_per_ms"] = run(rise=0.03)
    out["T5_minus_plus_half_K"] = [run(a=d)["tangent"] for d in (-0.5, 0.5)]
    out["p5_minus_plus_half_mPa"] = [run(b=d)["tangent"] for d in (-0.0005, 0.0005)]
    for key, d in (("dlnT", (1e-3 * t5, 0.0)), ("dlnp", (0.0, 1e-3 * p5))):
        hi, lo = run(*d), run(-d[0], -d[1])
        out[key] = dict((n, float(np.log(hi[n] / lo[n]) / np.log(1.001 / 0.999))) for n in ("tangent", "ch4", "max_dpdt", "t400") if hi[n])
    for k in ("constant_pressure", "rise_3_pct_per_ms", "T5_minus_plus_half_K", "p5_minus_plus_half_mPa", "dlnT", "dlnp"):
        print(k, out[k])
    return out


def main():
    gas, rows = mechanism(), points()
    bundled = ct.Solution("gri30.yaml", transport_model=None)
    row = rows["pryor-1770"]
    t5, p5, mix = conditions(row)
    out = dict(cantera=ct.__version__, bundled=differences(gas, bundled))
    out["bundled"]["tangent"] = simulate(bundled, t5, p5, mix)["tangent"]
    print("bundled gri30.yaml against the converted files:", out["bundled"])
    out["chosen"] = study(gas, row)
    label = simulate(gas, t5, 0.756, mix)
    out["p5_0.756"] = dict(tangent=label["tangent"], ch4=label["ch4"])
    temps, press = np.linspace(-2, 2, 9), np.linspace(-2, 2, 5)
    grid = [[simulate(gas, t5 * (1 + a / 100), p5 * (1 + b / 100), mix, rtol=1e-9, atol=1e-18) for a in temps] for b in press]
    out["grid"] = dict(T_pct=temps.tolist(), p_pct=press.tolist())
    for n in ("tangent", "ch4"):
        out["grid"][n] = [[g[n] for g in line] for line in grid]
        for b, line in zip(press, grid):
            print(f"{n}, p5 {b:+.0f} %:", " ".join(f"{g[n]:6.1f}" for g in line))
    out["shots"] = {}
    for name, r in rows.items():
        s = simulate(gas, *conditions(r))
        out["shots"][name] = entry = dict(tangent=s["tangent"], ratio=s["tangent"] / float(r["tau_p_us"]), ch4=s["ch4"], T_max=s["T_max"])
        if name.startswith("pryor"):  # the CH4 delay of Shao is a tangent, not a threshold
            entry["ratio_ch4"] = s["ch4"] / float(r["tau_ch4_us"])
        else:
            t, p, m = conditions(r)
            entry["T5_minus_plus_1pct"] = [simulate(gas, t * f, p, m)["tangent"] for f in (0.99, 1.01)]
        print(name, entry)
    print("p5 = 0.756 atm", out["p5_0.756"])
    RESULTS.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
